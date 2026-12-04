//! KMC's databases, as the documentation of KMC's API (version 3) describes
//! them, and as KMC 3.2 writes them.
//!
//! A database is two files. `.kmc_suf` has a record of every k-mer between
//! two markers `KMCS`: the bases of its suffix, two bits each, the first
//! highest (A, C, G and T are 0 to 3), and its count, little-endian. `.kmc_pre`
//! has, between two markers `KMCP`, tables of where the records of each prefix
//! start, eight bytes each, and a header after them. Records of one prefix are
//! in order. All integers are little-endian.
//!
//! The first version has one table, so all records are in order. The second
//! (KMC 2 and 3) has bins by the minimizers of k-mers ("signatures"), each
//! with a table; after the last comes one more entry, where the records end,
//! and a map from signatures to bins, which reading all records does not need.
//!
//! The header has 4-byte integers: k, a mode (0 for counts), the bytes of a
//! count, the bases of a prefix, in the second version those of a signature,
//! the least and the greatest count kept; then the number of k-mers (8 bytes),
//! whether k-mers are of one strand (1 byte; 0 if they are canonical), 3 + 24
//! bytes that are not used, and the version (0 or 0x200): 64 or 68 bytes. Its
//! length follows it. Databases are written in the first version, as
//! `kmc_tools transform ... sort` writes them.

use std::fs::File;
use std::io::{self, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

use super::words::{self, words_of};
use super::{About, Chunk, Convert, Format, Source, bytes_for};
use crate::database::{Positioned, Summary, invalid};
use crate::query::revcomp64;
use crate::sink::Output;
use crate::{CountFilter, StrandMode};

/// The longest k-mers KMC holds.
pub(super) const MAX_K: usize = 256;
/// Bytes of the header of each version.
const FIRST: usize = 64;
const SECOND: usize = 68;
const SECOND_VERSION: u32 = 0x200;
/// Records of a chunk, about.
const CHUNK: u64 = 1 << 18;
/// The most bases of a prefix that are written: the table has 8 bytes for
/// each prefix there may be.
const MOST_PREFIX: usize = 12;
/// The largest count KMC holds.
const MOST_COUNT: u64 = u32::MAX as u64;

fn damaged() -> io::Error {
    invalid("damaged KMC database")
}

/// A KMC database.
pub(super) struct Kmc {
    suffixes: File,
    k: usize,
    /// Bases of a prefix, bytes of a suffix and of a count, and of a record.
    prefix: usize,
    suffix: usize,
    counter: usize,
    record: usize,
    canonical: bool,
    max_count: u64,
    kmers: u64,
    /// Where the records of every prefix of every bin start, and where the
    /// last ends.
    starts: Vec<u64>,
    /// The entries of `starts` that chunks start at, and where the last ends.
    chunks: Vec<usize>,
}

impl Kmc {
    pub(super) fn open(prefixes: &Path, suffixes: &Path) -> io::Result<Self> {
        let pre = std::fs::read(prefixes)?;
        let length = pre.len();
        if length < 12 || pre[..4] != *b"KMCP" || pre[length - 4..] != *b"KMCP" {
            return Err(damaged());
        }
        let size = u32::from_le_bytes(pre[length - 8..length - 4].try_into().unwrap()) as usize;
        let start = length.checked_sub(8 + size).filter(|&start| start >= 4);
        let start = start.ok_or_else(damaged)?;
        let header = &pre[start..start + size];
        let word = |at: usize| u32::from_le_bytes(header[at..at + 4].try_into().unwrap());
        let wide = |at: usize| u64::from_le_bytes(header[at..at + 8].try_into().unwrap());
        // The second version has the bases of a signature after those of a
        // prefix, and all after them are four bytes on.
        let (signature, on) = match size {
            FIRST => (0, 0),
            SECOND => (word(16) as usize, 4),
            _ => return Err(invalid("KMC database of an unknown version")),
        };
        let version = word(size - 4);
        if (size, version) != (FIRST, 0) && (size, version) != (SECOND, SECOND_VERSION) {
            return Err(invalid("KMC database of an unknown version"));
        }
        if word(4) != 0 {
            return Err(invalid("KMC databases of quality-aware counts are not supported"));
        }
        let (k, counter, prefix) = (word(0) as usize, word(8) as usize, word(12) as usize);
        let max_count = u64::from(word(20 + on));
        let kmers = wide(24 + on);
        let canonical = header[32 + on] == 0;
        let valid = (1..=MAX_K).contains(&k)
            && (1..=8).contains(&counter)
            && prefix <= k.min(16)
            && (k - prefix).is_multiple_of(4)
            && signature <= 16;
        if !valid {
            return Err(invalid("KMC database of an unknown kind"));
        }
        // The tables, and the map after them in the second version.
        let each = 1_usize << (2 * prefix);
        let tables_end = match size {
            FIRST => start,
            _ => start.checked_sub(((1 << (2 * signature)) + 1) * 4).ok_or_else(damaged)?,
        };
        let entries = (tables_end.checked_sub(4).ok_or_else(damaged)?) / 8;
        let whole = match size {
            FIRST => entries == each,
            _ => entries > 0 && (entries - 1).is_multiple_of(each),
        };
        if !whole || (tables_end - 4) % 8 != 0 {
            return Err(damaged());
        }
        let mut starts: Vec<u64> = pre[4..4 + 8 * entries]
            .chunks_exact(8)
            .map(|entry| u64::from_le_bytes(entry.try_into().unwrap()))
            .collect();
        if size == FIRST {
            starts.push(kmers);
        }
        let ascends = starts.windows(2).all(|pair| pair[0] <= pair[1]);
        if !ascends || starts.first() != Some(&0) || starts.last() != Some(&kmers) {
            return Err(damaged());
        }
        let suffix = (k - prefix) / 4;
        let record = suffix + counter;
        let suffixes = File::open(suffixes)?;
        let length = suffixes.metadata()?.len();
        let expected = kmers.checked_mul(record as u64).and_then(|bytes| bytes.checked_add(8));
        if expected != Some(length) {
            return Err(damaged());
        }
        let (mut first, mut last) = ([0; 4], [0; 4]);
        Positioned::read_exact_at(&suffixes, &mut first, 0)?;
        Positioned::read_exact_at(&suffixes, &mut last, length - 4)?;
        if first != *b"KMCS" || last != *b"KMCS" {
            return Err(damaged());
        }
        // Chunks of whole prefixes of one bin, so that each is in order, of
        // some records each.
        let mut chunks = vec![0];
        for entry in 1..starts.len() - 1 {
            if entry % each == 0 || starts[entry] - starts[*chunks.last().unwrap()] >= CHUNK {
                chunks.push(entry);
            }
        }
        chunks.push(starts.len() - 1);
        Ok(Self {
            suffixes,
            k,
            prefix,
            suffix,
            counter,
            record,
            canonical,
            max_count,
            kmers,
            starts,
            chunks,
        })
    }
}

impl Source for Kmc {
    fn about(&self) -> About {
        let most = match self.counter {
            8 => u64::MAX,
            bytes => (1 << (8 * bytes)) - 1,
        };
        About {
            k: self.k,
            strand: if self.canonical { StrandMode::Canonical } else { StrandMode::Forward },
            kmers: self.kmers,
            most: most.min(self.max_count),
            unique: true,
            ordered: true,
        }
    }

    fn chunks(&self) -> usize {
        self.chunks.len() - 1
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        chunk.clear();
        let (k, suffix, record) = (self.k, self.suffix, self.record);
        let each = 1_usize << (2 * self.prefix);
        let (first, end) = (self.chunks[index], self.chunks[index + 1]);
        // The records of a chunk follow one another.
        let offset = 4 + self.starts[first] * record as u64;
        let mut bytes = std::mem::take(&mut chunk.bytes);
        bytes.resize((self.starts[end] - self.starts[first]) as usize * record, 0);
        Positioned::read_exact_at(&self.suffixes, &mut bytes, offset)?;
        let n = words_of(k);
        let mut rest = bytes.as_slice();
        for entry in first..end {
            let (start, stop) = (self.starts[entry], self.starts[entry + 1]);
            let prefix = (entry & (each - 1)) as u64;
            let (records, after) = rest.split_at((stop - start) as usize * record);
            rest = after;
            for record in records.chunks_exact(record) {
                let mut count = [0; 8];
                count[..self.counter].copy_from_slice(&record[suffix..]);
                let count = u64::from_le_bytes(count);
                if count == 0 {
                    return Err(damaged());
                }
                chunk.counts.push(count);
                if k <= 32 {
                    // The prefix, and then the bytes of the suffix after it.
                    let key = record[..suffix]
                        .iter()
                        .fold(prefix, |key, &byte| key << 8 | u64::from(byte));
                    if self.canonical && revcomp64(key, k) < key {
                        return Err(invalid("KMC database of canonical k-mers has another"));
                    }
                    chunk.keys.push(key);
                } else {
                    let at = chunk.keys.len();
                    chunk.keys.resize(at + n, 0);
                    let words = &mut chunk.keys[at..];
                    words::from_be(&record[..suffix], words);
                    words::add_at(words, prefix, 8 * suffix);
                }
            }
        }
        chunk.bytes = bytes;
        Ok(())
    }
}

/// Bases of the prefixes of a database of `kmers` k-mers of k bases: some
/// eight records each, as `k - prefix` has to be a multiple of four. There is
/// at least one base: kmc_tools never finishes reading a database of none (KMC
/// writes four for k = 4).
fn prefix_bases(k: usize, kmers: u64) -> usize {
    let mut prefix = match k % 4 {
        0 => 4,
        rest => rest,
    };
    while prefix + 4 <= k.min(MOST_PREFIX) && 1_u64 << (2 * (prefix + 4)) <= kmers / 8 {
        prefix += 4;
    }
    prefix
}

/// Write a converted database in the first version.
pub(super) fn write(
    convert: &Convert,
    prefixes: &mut dyn Write,
    suffixes: &mut dyn Write,
) -> io::Result<Summary> {
    let about = convert.source.about();
    let k = about.k;
    // Counts of a k-mer that comes twice are added, so may be larger.
    let most = if about.unique { about.most } else { u64::MAX };
    let kmc = KmcWriter::new(k, about.strand, about.kmers, most, convert.filter)?;
    suffixes.write_all(b"KMCS")?;
    let summary = if k <= 32 {
        let sorter = convert.sorter(2 * k as u32, about.kmers)?;
        convert.sort_packed(sorter, |key| key, suffixes, |pieces, output| {
            while let Some(records) = pieces.next() {
                let kmers = records.values.iter().map(|&key| [key]);
                kmc.encode(kmers.zip(records.counts.iter().copied()), output)?;
            }
            Ok(())
        })?
    } else {
        let width = words_of(k) + 1;
        let sorter = convert.long_sorter(width, words::first_bits(k), about.kmers)?;
        let record = |words: &[u64], record: &mut [u64], _: &mut Vec<u8>| {
            record.copy_from_slice(words);
        };
        convert.sort_long(sorter, record, suffixes, |_, records, output| {
            let kmers = records.chunks_exact(width).map(|record| (&record[..width - 1], record[width - 1]));
            kmc.encode(kmers, output)
        })?
    };
    suffixes.write_all(b"KMCS")?;
    kmc.finish(prefixes)?;
    Ok(summary)
}

/// Writes a KMC database of the first version, of k-mers that are given in
/// order: the records of the file of suffixes, after its marker, and then the
/// file of prefixes.
pub(crate) struct KmcWriter {
    k: usize,
    strand: StrandMode,
    filter: CountFilter,
    /// Bases of a prefix, and bytes of a suffix and of a count.
    prefix: usize,
    suffix: usize,
    counter: usize,
    /// The largest count that a counter holds.
    largest: u64,
    /// Records of every prefix.
    counts: Vec<AtomicU64>,
}

impl KmcWriter {
    /// A writer of up to `kmers` k-mers of k bases, whose counts are up to
    /// `most`, of those whose counts match `filter`.
    pub(crate) fn new(
        k: usize,
        strand: StrandMode,
        kmers: u64,
        most: u64,
        filter: CountFilter,
    ) -> io::Result<Self> {
        Format::Kmc.check_k(k)?;
        let prefix = prefix_bases(k, kmers);
        let counter = bytes_for(most.min(MOST_COUNT));
        Ok(Self {
            k,
            strand,
            filter,
            prefix,
            suffix: (k - prefix) / 4,
            counter,
            largest: match counter {
                4 => MOST_COUNT,
                bytes => (1 << (8 * bytes)) - 1,
            },
            counts: (0..1_usize << (2 * prefix)).map(|_| AtomicU64::new(0)).collect(),
        })
    }

    /// Add the records of k-mers, as words (see `super::words`), in order, and
    /// after those added before.
    #[inline]
    pub(crate) fn encode<W: AsRef<[u64]>>(
        &self,
        kmers: impl Iterator<Item = (W, u64)>,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let (suffix, bits) = (self.suffix, 2 * self.prefix as u32);
        let (mut current, mut run) = (0, 0);
        for (index, (words, count)) in kmers.enumerate() {
            let words = words.as_ref();
            let prefix = words::bits_at(words, 8 * suffix, bits);
            if prefix != current || index == 0 {
                if run > 0 {
                    self.counts[current as usize].fetch_add(run, Ordering::Relaxed);
                }
                (current, run) = (prefix, 0);
            }
            run += 1;
            let buffer = output.buffer();
            words::push_be(words, suffix, buffer);
            buffer.extend_from_slice(&count.min(self.largest).to_le_bytes()[..self.counter]);
            if index % 4096 == 4095 {
                output.added()?;
            }
        }
        if run > 0 {
            self.counts[current as usize].fetch_add(run, Ordering::Relaxed);
        }
        output.added()
    }

    /// Write the file of prefixes: the table, then the header.
    pub(crate) fn finish(self, prefixes: &mut dyn Write) -> io::Result<()> {
        let mut bytes = Vec::with_capacity(4 + 8 * self.counts.len() + FIRST + 8);
        bytes.extend_from_slice(b"KMCP");
        let mut start = 0_u64;
        for count in &self.counts {
            bytes.extend_from_slice(&start.to_le_bytes());
            start += count.load(Ordering::Relaxed);
        }
        let clamp = |count: u64| count.min(MOST_COUNT) as u32;
        let filter = self.filter;
        for word in [
            self.k as u32,
            0,
            self.counter as u32,
            self.prefix as u32,
            clamp(filter.min_count.max(1)),
            clamp(filter.max_count.unwrap_or(MOST_COUNT)),
        ] {
            bytes.extend_from_slice(&word.to_le_bytes());
        }
        bytes.extend_from_slice(&start.to_le_bytes());
        bytes.push(u8::from(self.strand == StrandMode::Forward));
        // Unused, and the version, 0.
        bytes.resize(bytes.len() + 3 + 24 + 4, 0);
        bytes.extend_from_slice(&(FIRST as u32).to_le_bytes());
        bytes.extend_from_slice(b"KMCP");
        prefixes.write_all(&bytes)
    }
}
