//! FastK's k-mer tables, as FastK's README describes them, and as FastK 1.2
//! writes them.
//!
//! A table is a stub, `<name>.ktab`, and parts beside it, `.<name>.ktab.1` to
//! `.<name>.ktab.N`, whose k-mers follow one another in order. FastK writes a
//! part for each of its threads; merkat writes one.
//!
//! The stub has four 4-byte integers: k, the number of parts, the least count
//! kept, and the bytes `p` of the prefix of a k-mer that an index has; then
//! the index, an 8-byte integer for each of the `256^p` prefixes: where the
//! k-mers of the next one start, so where its own end. The k-mers of a prefix
//! are in one part.
//!
//! A part has k (4 bytes) and its number of k-mers (8 bytes), and then a record
//! of each: its bases after the prefix, and its count (2 bytes, up to 32767).
//! A k-mer's bases are two bits each, the first highest, in `ceil(k / 4)` bytes
//! with zeros after the last (A, C, G and T are 0 to 3). All integers are
//! little-endian. The k-mers are canonical, and in order.

use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use super::words::{self, words_of};
use super::{About, Chunk, Convert, Source};
use crate::database::{Positioned, Summary};
use crate::query::revcomp64;
use crate::sink::Output;
use crate::{CountFilter, StrandMode, invalid, refused};

/// The shortest k-mers that FastK counts.
pub(super) const MIN_K: usize = 5;
/// The largest count a table holds.
const MOST_COUNT: u64 = 32_767;
/// Bytes of the header of a stub and of a part.
const STUB: usize = 16;
const PART: usize = 12;
/// Records of a chunk, about.
const CHUNK: u64 = 1 << 18;
/// Records encoded at a time.
const BATCH: usize = 4096;

fn damaged() -> io::Error {
    invalid("damaged FastK table")
}

/// The stub of the FastK table that `path` names, with `.ktab` or without,
/// and the part with that number.
pub fn fastk_paths(path: impl AsRef<Path>, part: usize) -> (PathBuf, PathBuf) {
    let path = path.as_ref();
    let stem = match path.extension().and_then(|extension| extension.to_str()) {
        Some("ktab") => path.with_extension(""),
        _ => path.to_owned(),
    };
    let mut stub = stem.clone().into_os_string();
    stub.push(".ktab");
    let mut hidden = std::ffi::OsString::from(".");
    hidden.push(stem.file_name().unwrap_or_default());
    hidden.push(format!(".ktab.{part}"));
    (PathBuf::from(stub), stem.with_file_name(hidden))
}

/// Bytes of the prefixes that the index of a table of `kmers` k-mers of k
/// bases has: those of whole bases, up to three, and more only where the
/// index, 8 bytes a prefix, takes less room than a byte of each record.
fn prefix_bytes(k: usize, kmers: u64) -> usize {
    let mut bytes = 1;
    while bytes < 3 && 4 * (bytes + 1) <= k && 8_u64 << (8 * (bytes + 1)) <= kmers {
        bytes += 1;
    }
    bytes
}

/// A count as a table has it.
#[inline(always)]
fn clip(count: u64) -> u16 {
    count.min(MOST_COUNT) as u16
}

/// A FastK table.
pub(super) struct Fastk {
    parts: Vec<File>,
    k: usize,
    /// Bytes of a prefix, of a suffix, and of a record.
    prefix: usize,
    suffix: usize,
    record: usize,
    kmers: u64,
    /// Where the records of every prefix end.
    ends: Vec<u64>,
    /// Where every part starts, and the last ends.
    starts: Vec<u64>,
    /// The prefixes that chunks start at, and the end of the last.
    chunks: Vec<usize>,
}

impl Fastk {
    pub(super) fn open(path: &Path) -> io::Result<Self> {
        let (stub, _) = fastk_paths(path, 1);
        let bytes = std::fs::read(&stub)?;
        let word = |at: usize| i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        if bytes.len() < STUB {
            return Err(damaged());
        }
        let (k, parts, prefix) = (word(0), word(4), word(12));
        let valid = k >= 1 && (1..=3).contains(&prefix) && (1..=1 << 16).contains(&parts);
        let (k, prefix) = (k as usize, prefix as usize);
        let kbyte = k.div_ceil(4);
        if !valid || prefix > kbyte {
            return Err(invalid("FastK table of an unknown kind"));
        }
        if bytes.len() != STUB + (8 << (8 * prefix)) {
            return Err(damaged());
        }
        let ends: Vec<u64> = bytes[STUB..]
            .as_chunks::<8>()
            .0
            .iter()
            .map(|&entry| u64::from_le_bytes(entry))
            .collect();
        let (suffix, record) = (kbyte - prefix, kbyte - prefix + 2);
        let mut files = Vec::with_capacity(parts as usize);
        let mut starts = vec![0];
        for part in 1..=parts as usize {
            let file = File::open(fastk_paths(path, part).1)?;
            let mut header = [0; PART];
            Positioned::read_exact_at(&file, &mut header, 0)?;
            let n = u64::from_le_bytes(header[4..].try_into().unwrap());
            let length = n
                .checked_mul(record as u64)
                .and_then(|bytes| bytes.checked_add(PART as u64));
            if header[..4] != (k as i32).to_le_bytes() || length != Some(file.metadata()?.len()) {
                return Err(damaged());
            }
            starts.push(starts.last().unwrap() + n);
            files.push(file);
        }
        let kmers = *starts.last().unwrap();
        let ascends = ends.windows(2).all(|pair| pair[0] <= pair[1]);
        if !ascends || ends.last() != Some(&kmers) {
            return Err(damaged());
        }
        // Chunks of whole prefixes of one part, of some records each.
        let (mut chunks, mut part) = (vec![0], 0);
        for entry in 0..ends.len() {
            let start = if entry == 0 { 0 } else { ends[entry - 1] };
            if start == ends[entry] {
                continue;
            }
            while starts[part + 1] <= start {
                part += 1;
            }
            if ends[entry] > starts[part + 1] {
                return Err(damaged());
            }
            let first = *chunks.last().unwrap();
            let from = if first == 0 { 0 } else { ends[first - 1] };
            if entry > first && (start == starts[part] || start - from >= CHUNK) {
                chunks.push(entry);
            }
        }
        chunks.push(ends.len());
        Ok(Self {
            parts: files,
            k,
            prefix,
            suffix,
            record,
            kmers,
            ends,
            starts,
            chunks,
        })
    }

    /// Where the records of a prefix start.
    fn start(&self, entry: usize) -> u64 {
        if entry == 0 { 0 } else { self.ends[entry - 1] }
    }
}

impl Source for Fastk {
    fn about(&self) -> About {
        About {
            k: self.k,
            strand: StrandMode::Canonical,
            kmers: self.kmers,
            most: u64::from(u16::MAX),
            unique: true,
            ordered: true,
        }
    }

    fn chunks(&self) -> usize {
        self.chunks.len() - 1
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        let (k, suffix, record) = (self.k, self.suffix, self.record);
        let (first, end) = (self.chunks[index], self.chunks[index + 1]);
        let (start, stop) = (self.start(first), self.start(end));
        if start == stop {
            return Ok(());
        }
        let part = self.starts.partition_point(|&begins| begins <= start) - 1;
        let offset = PART as u64 + (start - self.starts[part]) * record as u64;
        let mut bytes = std::mem::take(&mut chunk.bytes);
        bytes.resize((stop - start) as usize * record, 0);
        Positioned::read_exact_at(&self.parts[part], &mut bytes, offset)?;
        // Bits after the last base, which are 0.
        let kbyte = k.div_ceil(4);
        let pad = (8 * kbyte - 2 * k) as u32;
        let n = words_of(k);
        let mut kmer = vec![0_u8; kbyte];
        let mut rest = bytes.as_slice();
        for entry in first..end {
            let (records, after) =
                rest.split_at((self.ends[entry] - self.start(entry)) as usize * record);
            rest = after;
            let prefix = (entry as u64).to_be_bytes();
            kmer[..self.prefix].copy_from_slice(&prefix[8 - self.prefix..]);
            for record in records.chunks_exact(record) {
                let count = u16::from_le_bytes([record[suffix], record[suffix + 1]]);
                if count == 0 {
                    return Err(damaged());
                }
                chunk.counts.push(u64::from(count));
                if k <= 32 {
                    let bits = record[..suffix]
                        .iter()
                        .fold(entry as u64, |bits, &byte| bits << 8 | u64::from(byte));
                    let key = bits >> pad;
                    if bits != key << pad {
                        return Err(damaged());
                    }
                    if revcomp64(key, k) < key {
                        return Err(invalid(
                            "FastK table of k-mers of both strands, such as Symmex makes: \
                             merkat reads tables of canonical k-mers",
                        ));
                    }
                    chunk.keys.push(key);
                } else {
                    kmer[self.prefix..].copy_from_slice(&record[..suffix]);
                    let at = chunk.keys.len();
                    chunk.keys.resize(at + n, 0);
                    let kmer_words = &mut chunk.keys[at..];
                    words::from_be(&kmer, kmer_words);
                    if !words::shift_right(kmer_words, pad) {
                        return Err(damaged());
                    }
                }
            }
        }
        chunk.bytes = bytes;
        Ok(())
    }
}

/// Write a converted table, of one part.
pub(super) fn write<P: Write + Seek>(
    convert: &Convert,
    stub: &mut dyn Write,
    part: &mut P,
) -> io::Result<Summary> {
    let about = convert.source.about();
    let k = about.k;
    let fastk = FastkWriter::new(k, about.strand, about.kmers, convert.filter, part)?;
    let summary = if k <= 32 {
        let sorter = convert.sorter(2 * k as u32, about.kmers)?;
        convert.sort_packed(
            sorter,
            |key| key,
            part,
            |kept, output| fastk.encode_packed(kept, output),
        )?
    } else {
        let width = words_of(k) + 1;
        let sorter = convert.long_sorter(width, words::first_bits(k), about.kmers)?;
        let record = |words: &[u64], record: &mut [u64], _: &mut Vec<u8>| {
            record.copy_from_slice(words);
        };
        convert.sort_long(sorter, record, part, |_, records, output| {
            fastk.encode_words(records, width, output)
        })?
    };
    fastk.finish(stub, part)?;
    Ok(summary)
}

/// The prefix of the records that are being encoded, and how many of them
/// there have been since it changed.
struct Run<'a> {
    counts: &'a [AtomicU64],
    prefix: usize,
    records: u64,
}

impl<'a> Run<'a> {
    fn new(counts: &'a [AtomicU64]) -> Self {
        Self {
            counts,
            prefix: 0,
            records: 0,
        }
    }

    #[inline(always)]
    fn add(&mut self, prefix: u64) {
        if prefix as usize != self.prefix {
            self.end();
            self.prefix = prefix as usize;
        }
        self.records += 1;
    }

    fn end(&mut self) {
        if self.records > 0 {
            self.counts[self.prefix].fetch_add(self.records, Ordering::Relaxed);
            self.records = 0;
        }
    }
}

/// Writes a FastK table of one part, of k-mers that are given in order: the
/// header of the part when it is made, then their records, and when it is
/// finished, the number of them in that header, and the stub.
pub(crate) struct FastkWriter {
    k: usize,
    filter: CountFilter,
    /// Bytes of a prefix, and of a suffix.
    prefix: usize,
    suffix: usize,
    /// Records of every prefix.
    counts: Vec<AtomicU64>,
}

impl FastkWriter {
    /// A writer of up to about `kmers` canonical k-mers of k bases, of those
    /// whose counts match `filter`, to `part`.
    pub(crate) fn new(
        k: usize,
        strand: StrandMode,
        kmers: u64,
        filter: CountFilter,
        part: &mut dyn Write,
    ) -> io::Result<Self> {
        super::Format::Fastk.check(k, strand)?;
        let prefix = prefix_bytes(k, kmers);
        // The number of k-mers is written when it is known.
        part.write_all(&(k as i32).to_le_bytes())?;
        part.write_all(&0_u64.to_le_bytes())?;
        Ok(Self {
            k,
            filter,
            prefix,
            suffix: k.div_ceil(4) - prefix,
            counts: (0..1_usize << (8 * prefix))
                .map(|_| AtomicU64::new(0))
                .collect(),
        })
    }

    /// Add the records of k-mers of up to 32 bases, as numbers, in order, and
    /// after those added before.
    pub(crate) fn encode_packed(
        &self,
        mut kmers: impl Iterator<Item = (u64, u64)>,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        debug_assert!(self.k <= 32);
        // A k-mer's bits as the first of a word; the prefix, the bytes of the
        // index, are its highest.
        let shift = 64 - 2 * self.k as u32;
        let (cut, index) = (8 * self.prefix as u32, 64 - 8 * self.prefix as u32);
        let (suffix, record) = (self.suffix, self.suffix + 2);
        let mut run = Run::new(&self.counts);
        loop {
            let buffer = output.buffer();
            // Each record is written as eight bytes and a count, which the
            // next one writes over.
            buffer.reserve(BATCH * record + 8);
            let start = buffer.len();
            // SAFETY: there is room for `BATCH` records and eight bytes more,
            // and the bytes up to the new length have been written.
            let written = unsafe {
                let first = buffer.as_mut_ptr().add(start);
                let mut at = first;
                for (key, count) in kmers.by_ref().take(BATCH) {
                    let bits = key << shift;
                    run.add(bits >> index);
                    at.cast::<u64>().write_unaligned((bits << cut).to_be());
                    at.add(suffix)
                        .cast::<u16>()
                        .write_unaligned(clip(count).to_le());
                    at = at.add(record);
                }
                let written = at.offset_from(first) as usize;
                buffer.set_len(start + written);
                written
            };
            output.added()?;
            if written < BATCH * record {
                break;
            }
        }
        run.end();
        Ok(())
    }

    /// Add the records of longer k-mers, as their words (see `super::words`)
    /// and their counts, `width` words a record, in order, and after those
    /// added before.
    pub(crate) fn encode_words(
        &self,
        records: &[u64],
        width: usize,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let n = width - 1;
        debug_assert_eq!(n, words_of(self.k));
        // The bits that the first word does not hold, which the words are
        // shifted by to have the first base highest.
        let shift = 64 * n as u32 - 2 * self.k as u32;
        let (cut, index) = (8 * self.prefix as u32, 64 - 8 * self.prefix as u32);
        let (prefix, suffix, record) = (self.prefix, self.suffix, self.suffix + 2);
        let mut run = Run::new(&self.counts);
        for batch in records.chunks(BATCH * width) {
            let buffer = output.buffer();
            buffer.reserve(BATCH * record + 8 * n);
            let start = buffer.len();
            // SAFETY: there is room for `BATCH` records and the words of one
            // more, and the bytes up to the new length have been written.
            unsafe {
                let first = buffer.as_mut_ptr().add(start);
                let mut at = first;
                for kmer in batch.chunks_exact(width) {
                    // Bits of the next word, but none of the count.
                    let word = |index: usize| match shift {
                        0 => kmer[index],
                        _ if index + 1 == n => kmer[index] << shift,
                        _ => kmer[index] << shift | kmer[index + 1] >> (64 - shift),
                    };
                    let highest = word(0);
                    run.add(highest >> index);
                    at.cast::<u64>().write_unaligned((highest << cut).to_be());
                    for index in 1..n {
                        at.add(8 * index - prefix)
                            .cast::<u64>()
                            .write_unaligned(word(index).to_be());
                    }
                    at.add(suffix)
                        .cast::<u16>()
                        .write_unaligned(clip(kmer[n]).to_le());
                    at = at.add(record);
                }
                buffer.set_len(start + at.offset_from(first) as usize);
            }
            output.added()?;
        }
        run.end();
        Ok(())
    }

    /// Write the number of k-mers in the header of the part, and then the
    /// stub.
    pub(crate) fn finish<P: Write + Seek + ?Sized>(
        self,
        stub: &mut dyn Write,
        part: &mut P,
    ) -> io::Result<()> {
        let kmers: u64 = self
            .counts
            .iter()
            .map(|count| count.load(Ordering::Relaxed))
            .sum();
        part.seek(SeekFrom::Start(4))?;
        part.write_all(&kmers.to_le_bytes())?;
        part.seek(SeekFrom::End(0))?;
        let least = clip(self.filter.min_count.max(1));
        let mut bytes = Vec::with_capacity(STUB + 8 * self.counts.len().min(1 << 13));
        for word in [self.k as i32, 1, i32::from(least), self.prefix as i32] {
            bytes.extend_from_slice(&word.to_le_bytes());
        }
        let mut end = 0_u64;
        for count in &self.counts {
            end += count.load(Ordering::Relaxed);
            bytes.extend_from_slice(&end.to_le_bytes());
            if bytes.len() >= 1 << 16 {
                stub.write_all(&bytes)?;
                bytes.clear();
            }
        }
        stub.write_all(&bytes)
    }
}

/// Refuse what a FastK table cannot hold.
pub(super) fn check(k: usize, strand: StrandMode) -> io::Result<()> {
    if k < MIN_K {
        return Err(refused("FastK tables hold k-mers of 5 bases or more"));
    }
    if strand != StrandMode::Canonical {
        return Err(refused(
            "FastK tables hold canonical k-mers: leave out --forward",
        ));
    }
    Ok(())
}
