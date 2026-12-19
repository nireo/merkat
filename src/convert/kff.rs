//! KFF files, as the KFF reference (version 1) describes them, with the sizes
//! of fields that its implementation in C++ gives them.
//!
//! A file starts with `KFF`, a version, how A, C, G and T are encoded (two bits
//! each, A highest), whether k-mers are unique and whether they are canonical,
//! and a block of free text after its length (4 bytes). Sections follow, each
//! starting with its kind, and `KFF` ends the file. All integers are
//! big-endian, and sequences are packed two bits a base, as numbers of whole
//! bytes: the last base lowest, and what bits are left over highest.
//!
//! - `v` sections declare values, as many as they say (8 bytes): a name that
//!   ends with a zero, and its value (8 bytes). Those of one hold until the next.
//! - `r` sections have blocks, as many as they say (8 bytes): the number of
//!   k-mers `n`, in bytes enough for `ceil(log2(max))` bits (none if `max` is
//!   1); their sequence, of `n + k - 1` bases; and `data_size` bytes of data
//!   for each, which here is its count.
//! - `m` sections are the same, but the sequence leaves out a minimizer of `m`
//!   bases that the section starts with, and says where it goes, in bytes
//!   enough for `ceil(log2(k + max - 1))` bits.
//! - `i` sections are an index of where sections are, which is not needed to
//!   read all of them.
//!
//! Files are written as KMC writes them: a block for every k-mer, in raw
//! sections, each in order (kmc_tools reads no others), of which an index
//! after them says where they are, and a footer where it is.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

use super::words::{self, words_of};
use super::{About, Chunk, Convert, Source, bytes_for, largest, write_chunks};
use crate::database::{Positioned, Summary};
use crate::histogram::Tallies;
use crate::sorted::{merge_records, sort_records};
use crate::{CountFilter, StrandMode, invalid};

/// K-mers of a chunk, about.
const CHUNK: u64 = 1 << 18;
/// A, C, G and T as 0 to 3.
const ENCODING: u8 = 0b00_01_10_11;
/// Bytes of the header of a file written, before its first section.
const HEADER: usize = 12;

fn damaged() -> io::Error {
    invalid("damaged KFF file")
}

/// Bytes of `bases` bases, two bits each.
fn packed(bases: usize) -> usize {
    bases.div_ceil(4)
}

/// The number in `bytes`, big-endian.
fn number(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0, |number, &byte| number << 8 | u64::from(byte))
}

/// Bytes of a field of numbers below `limit`: of `ceil(log2(limit))` bits.
fn field_bytes(limit: u64) -> usize {
    (u64::BITS - limit.saturating_sub(1).leading_zeros()).div_ceil(8) as usize
}

/// Reads a file from start to end through a buffer, failing where it ends too
/// soon.
struct Reader {
    file: BufReader<File>,
    at: u64,
    /// Bytes of the file.
    length: u64,
    bytes: Vec<u8>,
}

impl Reader {
    fn take(&mut self, length: usize) -> io::Result<&[u8]> {
        if length as u64 > self.length.saturating_sub(self.at) {
            return Err(damaged());
        }
        self.bytes.resize(length, 0);
        self.file.read_exact(&mut self.bytes).map_err(|_| damaged())?;
        self.at += length as u64;
        Ok(&self.bytes)
    }

    fn number(&mut self, length: usize) -> io::Result<u64> {
        self.take(length).map(number)
    }

    fn skip(&mut self, length: u64) -> io::Result<()> {
        if length > self.length.saturating_sub(self.at) {
            return Err(damaged());
        }
        self.file.seek_relative(i64::try_from(length).map_err(|_| damaged())?)?;
        self.at += length;
        Ok(())
    }

    /// A name that ends with a zero.
    fn name(&mut self) -> io::Result<Vec<u8>> {
        let mut name = Vec::new();
        self.file.read_until(0, &mut name)?;
        if name.pop() != Some(0) {
            return Err(damaged());
        }
        self.at += name.len() as u64 + 1;
        Ok(name)
    }
}

/// Reads bytes that have been read, failing where they end too soon.
struct Cursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, length: usize) -> io::Result<&'a [u8]> {
        let end = self.at.checked_add(length).filter(|&end| end <= self.bytes.len());
        let taken = &self.bytes[self.at..end.ok_or_else(damaged)?];
        self.at += length;
        Ok(taken)
    }

    fn number(&mut self, length: usize) -> io::Result<u64> {
        self.take(length).map(number)
    }
}

/// Blocks of a section that one chunk has.
#[derive(Clone)]
struct Run {
    /// Where the first is, the bytes of all, and how many there are.
    at: u64,
    bytes: u64,
    blocks: u64,
    /// Bytes of a count, and of the number of k-mers of a block (none if it
    /// has one).
    data: usize,
    numbers: usize,
    /// Of a minimizer section: its bases, how many, and the bytes that say
    /// where it goes.
    minimizer: Option<(Vec<u8>, usize, usize)>,
}

/// A KFF file.
pub(super) struct Kff {
    file: File,
    k: usize,
    canonical: bool,
    unique: bool,
    /// What every byte of a sequence is in A, C, G and T as 0 to 3, unless they
    /// are that.
    translate: Option<Box<[u8; 256]>>,
    runs: Vec<Run>,
    kmers: u64,
    most: u64,
}

impl Kff {
    pub(super) fn open(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut end = [0; 3];
        if length < 15 {
            return Err(damaged());
        }
        Positioned::read_exact_at(&file, &mut end, length - 3)?;
        let mut reader = Reader {
            file: BufReader::with_capacity(1 << 20, file.try_clone()?),
            at: 0,
            length,
            bytes: Vec::new(),
        };
        let header = reader.take(8)?;
        if header[..3] != *b"KFF" || end != *b"KFF" {
            return Err(damaged());
        }
        if header[3] != 1 {
            return Err(invalid("KFF file of another major version than 1"));
        }
        let (encoding, unique, canonical) = (header[5], header[6] == 1, header[7] == 1);
        let free = reader.number(4)?;
        reader.skip(free)?;
        // The code of each of A, C, G and T, and what each code is.
        let codes = [6, 4, 2, 0].map(|shift| encoding >> shift & 3);
        let mut base_of = [4; 4];
        for (base, &code) in codes.iter().enumerate() {
            base_of[usize::from(code)] = base as u8;
        }
        if base_of.contains(&4) {
            return Err(invalid("KFF file of an encoding of bases that is not one"));
        }
        let translate = (encoding != ENCODING).then(|| {
            Box::new(std::array::from_fn(|byte| {
                [6, 4, 2, 0].iter().fold(0, |out, &shift| {
                    out | base_of[byte >> shift & 3] << shift
                })
            }))
        });
        let mut values: HashMap<Vec<u8>, u64> = HashMap::new();
        let (mut k, mut named, mut kmers, mut most) = (None, None, 0, 0);
        let mut runs = Vec::new();
        while reader.at + 3 < length {
            let kind = reader.take(1)?[0];
            match kind {
                b'v' => {
                    values.clear();
                    for _ in 0..reader.number(8)? {
                        let name = reader.name()?;
                        values.insert(name, reader.number(8)?);
                    }
                    let k = values.get(b"k".as_slice()).and_then(|&k| usize::try_from(k).ok());
                    named = named.or(k.filter(|&k| k > 0));
                }
                b'i' => {
                    let sections = reader.number(8)?;
                    let bytes = sections.checked_mul(9).and_then(|bytes| bytes.checked_add(8));
                    reader.skip(bytes.ok_or_else(damaged)?)?;
                }
                b'r' | b'm' => {
                    let value = |name: &str| {
                        let value = values.get(name.as_bytes()).copied();
                        value.ok_or_else(|| invalid(format!("KFF section without the value {name}")))
                    };
                    let this = usize::try_from(value("k")?).ok().filter(|&k| k > 0);
                    let this = this.ok_or_else(|| invalid("KFF section of no k"))?;
                    if k.is_some_and(|k| k != this) {
                        return Err(invalid("KFF file of k-mers of more than one length"));
                    }
                    k = Some(this);
                    let (max, data) = (value("max")?, value("data_size")?);
                    if max == 0 || data > 8 {
                        return Err(invalid("KFF section of an unknown kind"));
                    }
                    let data = data as usize;
                    // No data: counts of 1.
                    most = most.max(match data {
                        0 => 1,
                        bytes => largest(bytes),
                    });
                    let minimizer = if kind == b'm' {
                        let m = usize::try_from(value("m")?).ok().filter(|&m| m <= this);
                        let m = m.ok_or_else(|| invalid("KFF section of an unknown kind"))?;
                        let bases = reader.take(packed(m))?.to_vec();
                        let limit = (this as u64).checked_add(max - 1).ok_or_else(damaged)?;
                        Some((bases, m, field_bytes(limit)))
                    } else {
                        None
                    };
                    let numbers = field_bytes(max);
                    let section = Run {
                        at: 0,
                        bytes: 0,
                        blocks: reader.number(8)?,
                        data,
                        numbers,
                        minimizer,
                    };
                    kmers += Self::runs(&mut reader, this, max, section, &mut runs)?;
                }
                _ => return Err(invalid("KFF file of an unknown kind of section")),
            }
        }
        if reader.at + 3 != length {
            return Err(damaged());
        }
        // Without any k-mers there is still the k of those that there are not.
        let k = k.or(named).ok_or_else(|| invalid("KFF file without a k"))?;
        Ok(Self {
            file,
            k,
            canonical,
            unique,
            translate,
            runs,
            kmers,
            most,
        })
    }

    /// Cut the blocks of a section into runs of some k-mers each, pass over
    /// them, and return how many k-mers there are.
    fn runs(
        reader: &mut Reader,
        k: usize,
        max: u64,
        section: Run,
        runs: &mut Vec<Run>,
    ) -> io::Result<u64> {
        let (blocks, data) = (section.blocks, section.data);
        if blocks > reader.length.saturating_sub(reader.at) {
            return Err(damaged());
        }
        let run = |at, bytes, blocks| Run {
            at,
            bytes,
            blocks,
            ..section.clone()
        };
        if section.numbers == 0 && section.minimizer.is_none() {
            // Every block has one k-mer, and the same length, so they need not
            // be read to be cut.
            let length = (packed(k) + data) as u64;
            reader.skip(blocks.checked_mul(length).ok_or_else(damaged)?)?;
            let start = reader.at - blocks * length;
            let mut done = 0;
            while done < blocks {
                let these = CHUNK.min(blocks - done);
                runs.push(run(start + done * length, these * length, these));
                done += these;
            }
            return Ok(blocks);
        }
        let (mut start, mut first, mut found, mut all) = (reader.at, 0, 0, 0);
        for block in 0..blocks {
            let n = match section.numbers {
                0 => 1,
                numbers => reader.number(numbers)?,
            };
            if n == 0 || n > max {
                return Err(damaged());
            }
            let mut bases = n as usize + k - 1;
            if let Some((_, m, index)) = section.minimizer {
                let at = reader.number(index)? as usize;
                bases = bases.checked_sub(m).filter(|&rest| at <= rest).ok_or_else(damaged)?;
            }
            let data = (n as usize).checked_mul(data).ok_or_else(damaged)?;
            reader.skip((packed(bases).checked_add(data).ok_or_else(damaged)?) as u64)?;
            found += n;
            if found >= CHUNK || block + 1 == blocks {
                runs.push(run(start, reader.at - start, block + 1 - first));
                all += found;
                (start, first, found) = (reader.at, block + 1, 0);
            }
        }
        Ok(all)
    }
}

impl Source for Kff {
    fn about(&self) -> About {
        About {
            k: self.k,
            strand: StrandMode::of(self.canonical),
            kmers: self.kmers,
            // Counts of a k-mer that comes more than once are added up.
            most: if self.unique { self.most } else { u64::MAX },
            unique: self.unique,
            // Sections may be in order, but their k-mers need not be: those
            // that blocks share, and those made canonical, are not.
            ordered: false,
        }
    }

    fn chunks(&self) -> usize {
        self.runs.len()
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        let run = &self.runs[index];
        let mut bytes = std::mem::take(&mut chunk.bytes);
        bytes.resize(run.bytes as usize, 0);
        Positioned::read_exact_at(&self.file, &mut bytes, run.at)?;
        let result = self.decode(run, &bytes, chunk);
        chunk.bytes = bytes;
        result
    }
}

impl Kff {
    /// Make `chunk` the k-mers of the blocks of a run, which are `bytes`.
    fn decode(&self, run: &Run, bytes: &[u8], chunk: &mut Chunk) -> io::Result<()> {
        let k = self.k;
        let (n_words, mask) = (words_of(k), words::first_mask(k));
        let mut cursor = Cursor { bytes, at: 0 };
        // The bases of a block, 0 to 3 each, and a k-mer along them.
        let (mut bases, mut kmer) = (Vec::new(), vec![0; n_words]);
        let mut translated = Vec::new();
        let translate = |byte: u8| match &self.translate {
            Some(table) => table[usize::from(byte)],
            None => byte,
        };
        for _ in 0..run.blocks {
            let n = if run.numbers == 0 { 1 } else { cursor.number(run.numbers)? as usize };
            let mut length = n.checked_add(k - 1).ok_or_else(damaged)?;
            let mut inserted = None;
            if let Some((minimizer, m, index)) = &run.minimizer {
                inserted = Some((minimizer, *m, cursor.number(*index)? as usize));
                length = length.checked_sub(*m).ok_or_else(damaged)?;
            }
            let sequence = cursor.take(packed(length))?;
            if n == 1 && inserted.is_none() {
                // A k-mer alone is a number.
                let at = chunk.keys.len();
                chunk.keys.resize(at + n_words, 0);
                let words = &mut chunk.keys[at..];
                match &self.translate {
                    None => words::from_be(sequence, words),
                    Some(table) => {
                        translated.clear();
                        translated.extend(sequence.iter().map(|&byte| table[usize::from(byte)]));
                        words::from_be(&translated, words);
                    }
                }
                words[0] &= mask;
            } else {
                bases.clear();
                let skip = 4 * sequence.len() - length;
                for position in skip..4 * sequence.len() {
                    let byte = translate(sequence[position / 4]);
                    bases.push(byte >> (6 - 2 * (position % 4)) & 3);
                }
                if let Some((minimizer, m, index)) = inserted {
                    if index > bases.len() {
                        return Err(damaged());
                    }
                    let skip = 4 * minimizer.len() - m;
                    let codes = (skip..4 * minimizer.len()).map(|position| {
                        translate(minimizer[position / 4]) >> (6 - 2 * (position % 4)) & 3
                    });
                    bases.splice(index..index, codes);
                }
                for (at, &base) in bases.iter().enumerate() {
                    words::shift_in(&mut kmer, u64::from(base), mask);
                    if at + 1 >= k {
                        chunk.keys.extend_from_slice(&kmer);
                    }
                }
            }
            let counts = cursor.take(n * run.data)?;
            if run.data == 0 {
                chunk.counts.extend(std::iter::repeat_n(1, n));
            } else {
                chunk.counts.extend(counts.chunks_exact(run.data).map(number));
            }
        }
        // A count of 0 is no k-mer (KMC 3.2 writes some).
        if chunk.counts.contains(&0) {
            let mut kept = 0;
            for index in 0..chunk.counts.len() {
                if chunk.counts[index] != 0 {
                    chunk.counts[kept] = chunk.counts[index];
                    let from = index * n_words;
                    chunk.keys.copy_within(from..from + n_words, kept * n_words);
                    kept += 1;
                }
            }
            chunk.counts.truncate(kept);
            chunk.keys.truncate(kept * n_words);
        }
        // Canonical k-mers are those of A, C, G and T in that order.
        if self.canonical {
            for words in chunk.keys.chunks_exact_mut(n_words) {
                words::canonicalize(words, k, &mut kmer);
            }
        }
        Ok(())
    }
}

/// Write a file of the k-mers of a conversion, a raw section for every chunk
/// of the source, sorted by itself unless it is in order.
pub(super) fn write(convert: &Convert, writer: &mut dyn Write) -> io::Result<Summary> {
    let about = convert.source.about();
    let k = about.k;
    let sections = Sections::new(k, about.most, convert.filter);
    let mut file = KffFile::new(writer, about.strand, about.unique, sections)?;
    let (n, tallies) = (words_of(k), Tallies::default());
    let width = n + 1;
    write_chunks(&*convert.source, convert.threads, &mut file, |_, chunk, output| {
        let Chunk {
            keys,
            counts,
            records,
            ..
        } = chunk;
        records.clear();
        for (words, &count) in keys.chunks_exact(n).zip(counts.iter()) {
            records.extend_from_slice(words);
            records.push(count);
        }
        if !about.ordered || !about.unique {
            sort_records(records, width);
        }
        let kept = match about.unique {
            true => records.len() / width,
            false => merge_records(records, width),
        };
        let records = &records[..kept * width];
        tallies.with(|tally| records.chunks_exact(width).for_each(|record| tally.add(record[n], 1)));
        sections.push(records, output.buffer());
        output.added()
    })?;
    file.finish()?;
    Ok(Summary::of(tallies.finish(), convert.filter))
}

/// How k-mers and their counts are written in raw sections.
#[derive(Clone, Copy)]
pub(crate) struct Sections {
    k: usize,
    /// Bytes of a k-mer and of a count, and the largest count that holds.
    sequence: usize,
    data: usize,
    largest: u64,
    filter: CountFilter,
}

impl Sections {
    /// Sections of k-mers of k bases of those whose counts, up to `most`, match
    /// `filter`; larger counts are written as the largest that the bytes
    /// for `most` hold.
    pub(crate) fn new(k: usize, most: u64, filter: CountFilter) -> Self {
        let data = bytes_for(most);
        Self {
            k,
            sequence: packed(k),
            data,
            largest: largest(data),
            filter,
        }
    }

    /// Append a raw section of records, each the words of a k-mer (see
    /// `super::words`) and its count, in order, of those whose counts match
    /// the filter, unless there are none.
    pub(crate) fn push(&self, records: &[u64], buffer: &mut Vec<u8>) {
        let width = words_of(self.k) + 1;
        let start = buffer.len();
        buffer.push(b'r');
        buffer.extend_from_slice(&[0; 8]);
        let mut blocks = 0_u64;
        for record in records.chunks_exact(width) {
            let count = record[width - 1];
            if !self.filter.matches(count) {
                continue;
            }
            blocks += 1;
            words::push_be(&record[..width - 1], self.sequence, buffer);
            buffer.extend_from_slice(&count.min(self.largest).to_be_bytes()[8 - self.data..]);
        }
        if blocks == 0 {
            buffer.truncate(start);
            return;
        }
        buffer[start + 1..start + 9].copy_from_slice(&blocks.to_be_bytes());
    }
}

/// A KFF file being written: its header first, then raw sections that pass
/// through it, of [`Sections`], whose places are noted for the index.
pub(crate) struct KffFile<'a> {
    writer: &'a mut dyn Write,
    sections: Sections,
    /// Bytes written, and where each section starts.
    position: u64,
    starts: Vec<u64>,
    kmers: u64,
    /// Bytes of the section being written that are yet to come, and of its
    /// header, those that have.
    rest: u64,
    header: [u8; 9],
    have: usize,
}

impl<'a> KffFile<'a> {
    /// Write the header of a file of k-mers of one strand or canonical, and
    /// whether no k-mer comes twice.
    pub(crate) fn new(
        writer: &'a mut dyn Write,
        strand: StrandMode,
        unique: bool,
        sections: Sections,
    ) -> io::Result<Self> {
        let mut header = Vec::new();
        header.extend_from_slice(b"KFF");
        header.extend_from_slice(&[1, 0, ENCODING]);
        header.push(u8::from(unique));
        header.push(u8::from(strand.is_canonical()));
        header.extend_from_slice(&0_u32.to_be_bytes());
        debug_assert_eq!(header.len(), HEADER);
        let values = [
            ("k", sections.k as u64),
            ("max", 1),
            ("data_size", sections.data as u64),
            ("ordered", 1),
        ];
        push_values(&mut header, &values);
        writer.write_all(&header)?;
        Ok(Self {
            writer,
            sections,
            position: header.len() as u64,
            starts: Vec::new(),
            kmers: 0,
            rest: 0,
            header: [0; 9],
            have: 0,
        })
    }

    /// Note where the sections are that `bytes` hold, or parts of them.
    fn note(&mut self, mut bytes: &[u8]) -> io::Result<()> {
        let block = (self.sections.sequence + self.sections.data) as u64;
        while !bytes.is_empty() {
            if self.rest > 0 {
                let skip = self.rest.min(bytes.len() as u64);
                (self.rest, self.position) = (self.rest - skip, self.position + skip);
                bytes = &bytes[skip as usize..];
                continue;
            }
            if self.have == 0 {
                self.starts.push(self.position);
            }
            let take = (9 - self.have).min(bytes.len());
            self.header[self.have..self.have + take].copy_from_slice(&bytes[..take]);
            (self.have, self.position) = (self.have + take, self.position + take as u64);
            bytes = &bytes[take..];
            if self.have == 9 {
                if self.header[0] != b'r' {
                    return Err(io::Error::other("a KFF section was written in parts"));
                }
                let blocks = u64::from_be_bytes(self.header[1..].try_into().unwrap());
                (self.kmers, self.rest, self.have) = (self.kmers + blocks, blocks * block, 0);
            }
        }
        Ok(())
    }

    /// Write the index of the sections, of where they start less where it
    /// ends, and a footer that says where it is, as KMC writes them.
    pub(crate) fn finish(self) -> io::Result<()> {
        if self.rest > 0 || self.have > 0 {
            return Err(io::Error::other("a KFF section was not written whole"));
        }
        let at = self.position;
        let mut sections = vec![(b'v', HEADER as u64)];
        sections.extend(self.starts.iter().map(|&start| (b'r', start)));
        let end = at + (1 + 8 + 9 * (sections.len() as u64 + 1) + 8);
        sections.push((b'v', end));
        let mut tail = vec![b'i'];
        tail.extend_from_slice(&(sections.len() as u64).to_be_bytes());
        for (kind, start) in sections {
            tail.push(kind);
            tail.extend_from_slice(&(start.wrapping_sub(end)).to_be_bytes());
        }
        tail.extend_from_slice(&0_u64.to_be_bytes());
        let filter = self.sections.filter;
        let footer = [
            ("first_index", at),
            ("nb_kmers", self.kmers),
            ("min_count", filter.min_count.max(1)),
            ("max_count", filter.max_count.unwrap_or(self.sections.largest)),
            ("counter_size", self.sections.data as u64),
        ];
        let length = 1 + 8 + footer.iter().map(|(name, _)| name.len() + 9).sum::<usize>() + 20;
        push_values(&mut tail, &[footer.as_slice(), &[("footer_size", length as u64)]].concat());
        tail.extend_from_slice(b"KFF");
        self.writer.write_all(&tail)
    }
}

/// Takes the sections of [`Sections`], in any parts.
impl Write for KffFile<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.note(bytes)?;
        self.writer.write_all(bytes)?;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

/// Append a section of these values.
fn push_values(bytes: &mut Vec<u8>, values: &[(&str, u64)]) {
    bytes.push(b'v');
    bytes.extend_from_slice(&(values.len() as u64).to_be_bytes());
    for (name, value) in values {
        bytes.extend_from_slice(name.as_bytes());
        bytes.push(0);
        bytes.extend_from_slice(&value.to_be_bytes());
    }
}
