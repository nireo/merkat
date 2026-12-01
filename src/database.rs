//! kbolt database format, version 3. All integers are little-endian.
//!
//! A database is a header, sections of records, a footer, and an end. It is
//! written and can be read from start to end, through a pipe for instance; of
//! a file, the footer can be read by itself ([`DatabaseInfo::read`]).
//!
//! The **header** has 32 bytes: magic `KBOLTDB\0` (8 bytes), version (u16, 3),
//! flags (u8: bit 0 = canonical, bit 1 = sections ascend), key order (u8, see
//! below), a checksum of the header (u32), k (u64), and the seed of the hash
//! (u64, zero unless keys are in hash order, and then 0x6b626f6c74207632, so
//! that the same k-mer has the same hash in all databases). Unknown versions,
//! flags, orders, or seeds are rejected.
//!
//! A **section** starts with 16 bytes: its number of records (u32, at least
//! one), the number of bytes that follow (u32), and a checksum of those (u64).
//! Sections can be read, checked and decoded independently of each other, on
//! several threads, or skipped. Their bytes are blocks of 256 records, of
//! which the last block may have fewer, in an encoding described in
//! `src/block.rs`; then, for every block, where it starts among the bytes
//! (u32); and then, for every block whose keys are values, the first value
//! (u64), so that the block a value is in can be found. A writer closes a
//! section after 64 blocks, some 100 KB.
//!
//! How the key of a record is stored depends on k and the key order:
//!
//! - **0, none** (k > 32): whole, as ceil(k/4) bytes, in unspecified order.
//!   The key is a little-endian base-4 integer: A=0, C=1, G=2, T=3, with the
//!   first DNA base most significant and unused high bits zero.
//! - **1, hash** (k <= 32): as a value, the hash of the key. The values of a
//!   section ascend. The hash is a permutation of the 2k-bit keys, so the key
//!   is recovered from it and never stored.
//! - **2, k-mer**: the records of a section ascend by k-mer (A < C < G < T),
//!   which is the order of the keys as integers. For k <= 32 the value is the
//!   key itself; longer keys are stored whole, as under order 0.
//!
//! With `sections ascend` set, every section also continues where the one
//! before it ended, so that the whole database is in order. kbolt writes its
//! in-memory counts in hash order so, split at fixed hash boundaries: the
//! same k-mers then always give the same bytes, whatever the number of
//! threads. A database counted on disk (see `crate::disk`) holds one run of
//! ascending sections per part of its input, without the flag. Databases in
//! k-mer order (see `crate::sorted`) always have it.
//!
//! The hash of a key of `b = 2k` bits, with `s = ceil(b / 2)` and all
//! arithmetic modulo 2^b, is:
//!
//! ```text
//! x = key ^ seed;  x ^= x >> s;  x *= 0xbf58476d1ce4e5b9;
//! x ^= x >> s;     x *= 0x94d049bb133111eb;  hash = x ^ (x >> s)
//! ```
//!
//! The **footer** looks like a section of no records. Its bytes are the number
//! of records in the database (u64), the smallest and largest count it may
//! hold (u64 each; k-mers with others were left out), and the histogram of
//! all k-mers that were counted, including those: the number of rows (u64),
//! and for each, by ascending count, the count less that of the row before
//! and the number of k-mers that have it, both as LEB128 varints.
//!
//! The **end** has 16 bytes: the length of the footer with its 16 first bytes
//! (u64) and the magic `KBOLTEND`. Nothing follows it. A database without it
//! is incomplete.
//!
//! The checksum of a section or the footer is made of its bytes, padded with
//! zeros to a multiple of 64, as little-endian words `w`, with all arithmetic
//! modulo 2^64:
//!
//! ```text
//! h[0..8] = 1..=8
//! for every w:  h[i % 8] = rotl(h[i % 8] ^ w, 29) * 0x9e3779b97f4a7c15
//! sum = records ^ (bytes << 32)
//! for every h:  sum = rotl(sum ^ h, 29) * 0x9e3779b97f4a7c15
//! checksum = sum ^ (sum >> 32)
//! ```
//!
//! That of the header is the low half of the checksum of its bytes, with zeros
//! in its place, as if they were those of a section of no records.
//!
//! Keys must be unique and canonical when flagged.
//!
//! [`DatabaseReader`] streams entries with reusable buffers. It validates the
//! header, checksums, records, and the footer, but does not track duplicate
//! keys. [`Counter::read_binary`] additionally rejects duplicates while
//! loading. Finish reading the stream to validate it.

use std::io::{self, Read, Seek, SeekFrom, Write};

use crate::block::{self, BLOCK, Block, Encoder, Keys};
use crate::histogram::{Histogram, Tallies, Tally};
use crate::sink::{Output, push_row};
use crate::table::{self, Mixer};
use crate::table_wide::{HighKey, PackedCountsWide};
use crate::{CountFilter, Counter, Counts, OutputTable, StrandMode, dispatch_wide};

const MAGIC: &[u8; 8] = b"KBOLTDB\0";
const END_MAGIC: &[u8; 8] = b"KBOLTEND";
/// The only version read or written.
const VERSION: u16 = 3;
pub(crate) const HEADER_BYTES: usize = 32;
pub(crate) const SECTION_HEADER: usize = 16;
const END_BYTES: usize = 16;
/// Blocks after which a writer closes a section.
const SECTION_BLOCKS: usize = 64;
/// Bytes of whole keys after which it does, with fewer blocks or a block of
/// fewer records.
const SECTION_KEY_BYTES: usize = if cfg!(test) { 64 << 10 } else { 4 << 20 };
const FLAG_CANONICAL: u8 = 1 << 0;
const FLAG_ASCENDING: u8 = 1 << 1;
const ALL_FLAGS: u8 = FLAG_CANONICAL | FLAG_ASCENDING;

pub(crate) fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn buffer(size: usize) -> io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    bytes.try_reserve_exact(size).map_err(io::Error::other)?;
    bytes.resize(size, 0);
    Ok(bytes)
}

/// The checksum of the bytes of a section; see the module documentation.
pub(crate) fn checksum(records: u32, bytes: &[u8]) -> u64 {
    const FACTOR: u64 = 0x9e37_79b9_7f4a_7c15;
    #[inline(always)]
    fn mix(hash: u64, word: u64) -> u64 {
        (hash ^ word).rotate_left(29).wrapping_mul(FACTOR)
    }
    // Eight sums that do not wait for each other.
    let mut sums: [u64; 8] = std::array::from_fn(|index| index as u64 + 1);
    let mut add = |words: &[u8; 64]| {
        for (sum, word) in sums.iter_mut().zip(words.as_chunks::<8>().0) {
            *sum = mix(*sum, u64::from_le_bytes(*word));
        }
    };
    let (whole, rest) = bytes.as_chunks::<64>();
    whole.iter().for_each(&mut add);
    if !rest.is_empty() {
        let mut last = [0; 64];
        last[..rest.len()].copy_from_slice(rest);
        add(&last);
    }
    let start = u64::from(records) ^ ((bytes.len() as u64) << 32);
    let sum = sums.into_iter().fold(start, mix);
    sum ^ (sum >> 32)
}

/// The header of a section or the footer with these bytes.
fn section_header(records: u32, bytes: &[u8]) -> io::Result<[u8; SECTION_HEADER]> {
    let length =
        u32::try_from(bytes.len()).map_err(|_| invalid("database section too long"))?;
    let mut header = [0; SECTION_HEADER];
    header[..4].copy_from_slice(&records.to_le_bytes());
    header[4..8].copy_from_slice(&length.to_le_bytes());
    header[8..].copy_from_slice(&checksum(records, bytes).to_le_bytes());
    Ok(header)
}

/// What a section's header says: records, bytes and checksum.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SectionHeader {
    pub(crate) records: u32,
    pub(crate) bytes: u32,
    checksum: u64,
}

impl SectionHeader {
    pub(crate) fn new(header: &[u8; SECTION_HEADER]) -> Self {
        Self {
            records: u32::from_le_bytes(header[..4].try_into().unwrap()),
            bytes: u32::from_le_bytes(header[4..8].try_into().unwrap()),
            checksum: u64::from_le_bytes(header[8..].try_into().unwrap()),
        }
    }

    /// Whether these are the bytes it is the header of.
    pub(crate) fn check(&self, bytes: &[u8]) -> io::Result<()> {
        if checksum(self.records, bytes) == self.checksum {
            Ok(())
        } else {
            Err(invalid("damaged database section"))
        }
    }
}

/// Writes records as the sections of a database, into the buffer that is
/// going to be written.
pub(crate) struct SectionWriter {
    encoder: Encoder,
    /// Records that do not fill a block yet: values or the bytes of whole
    /// keys, and counts.
    values: Vec<u64>,
    keys: Vec<u8>,
    counts: Vec<u64>,
    /// The open section, if it has any block: where it starts in the buffer,
    /// where its blocks start in it, the values they start with, and its
    /// records.
    start: usize,
    offsets: Vec<u32>,
    firsts: Vec<u64>,
    records: u32,
    /// What the records' counts add up to, if that is wanted.
    tally: Option<Tally>,
}

impl SectionWriter {
    pub(crate) fn new() -> Self {
        Self {
            encoder: Encoder::new(),
            values: Vec::with_capacity(BLOCK),
            keys: Vec::new(),
            counts: Vec::with_capacity(BLOCK),
            start: 0,
            offsets: Vec::with_capacity(SECTION_BLOCKS),
            firsts: Vec::with_capacity(SECTION_BLOCKS),
            records: 0,
            tally: None,
        }
    }

    /// Add the counts of all records to `tally`, which [`Self::finish`]
    /// returns.
    pub(crate) fn with_tally(tally: Tally) -> Self {
        Self {
            tally: Some(tally),
            ..Self::new()
        }
    }

    /// Add records with keys as values, which ascend.
    pub(crate) fn add(
        &mut self,
        mut values: &[u64],
        mut counts: &[u64],
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        assert_eq!(values.len(), counts.len());
        // Complete the block that was begun, then encode whole blocks from
        // where they are, and begin another with the rest.
        if !self.values.is_empty() {
            let taken = values.len().min(BLOCK - self.values.len());
            self.values.extend_from_slice(&values[..taken]);
            self.counts.extend_from_slice(&counts[..taken]);
            (values, counts) = (&values[taken..], &counts[taken..]);
            if self.values.len() < BLOCK {
                return Ok(());
            }
            self.flush_values(output)?;
        }
        while values.len() >= BLOCK {
            let (block, block_counts);
            (block, values) = values.split_at(BLOCK);
            (block_counts, counts) = counts.split_at(BLOCK);
            self.block(block, block_counts, output)?;
        }
        self.values.extend_from_slice(values);
        self.counts.extend_from_slice(counts);
        Ok(())
    }

    /// Add a record with its key as a value, greater than that of the record
    /// before it.
    #[inline(always)]
    pub(crate) fn add_one(
        &mut self,
        value: u64,
        count: u64,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        self.values.push(value);
        self.counts.push(count);
        if self.values.len() == BLOCK {
            self.flush_values(output)?;
        }
        Ok(())
    }

    /// Add a record whose whole key `push` appends to the bytes it is given.
    #[inline(always)]
    pub(crate) fn add_key(
        &mut self,
        count: u64,
        output: &mut Output<'_>,
        push: impl FnOnce(&mut Vec<u8>),
    ) -> io::Result<()> {
        push(&mut self.keys);
        self.counts.push(count);
        if self.counts.len() == BLOCK || self.keys.len() >= SECTION_KEY_BYTES {
            self.flush_keys(output)?;
        }
        Ok(())
    }

    fn flush_values(&mut self, output: &mut Output<'_>) -> io::Result<()> {
        let values = std::mem::take(&mut self.values);
        let counts = std::mem::take(&mut self.counts);
        let result = self.block(&values, &counts, output);
        (self.values, self.counts) = (values, counts);
        self.values.clear();
        self.counts.clear();
        result
    }

    fn flush_keys(&mut self, output: &mut Output<'_>) -> io::Result<()> {
        let keys = std::mem::take(&mut self.keys);
        let counts = std::mem::take(&mut self.counts);
        let buffer = self.begin(output);
        let most = block::max_raw_block(keys.len());
        buffer.reserve(most);
        let start = buffer.len();
        let spare = &mut buffer.spare_capacity_mut()[..most];
        let tally = &mut self.tally;
        let length = self.encoder.encode_raw(&keys, &counts, spare, |count, kmers| {
            if let Some(tally) = tally {
                tally.add(count, kmers);
            }
        });
        // SAFETY: a block of that length has been written.
        unsafe { buffer.set_len(start + length) };
        self.records += counts.len() as u32;
        let full = counts.len() < BLOCK || start + length - self.start >= SECTION_KEY_BYTES;
        (self.keys, self.counts) = (keys, counts);
        self.keys.clear();
        self.counts.clear();
        self.close_if(full, output)
    }

    /// Open a section, if none is, and begin a block at the end of what the
    /// buffer, which is returned, holds.
    #[inline(always)]
    fn begin<'o>(&mut self, output: &'o mut Output<'_>) -> &'o mut Vec<u8> {
        let buffer = output.buffer();
        if self.offsets.is_empty() {
            self.start = buffer.len();
            self.encoder.restart();
            buffer.extend_from_slice(&[0; SECTION_HEADER]);
        }
        self.offsets
            .push((buffer.len() - self.start - SECTION_HEADER) as u32);
        buffer
    }

    fn block(
        &mut self,
        values: &[u64],
        counts: &[u64],
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let buffer = self.begin(output);
        buffer.reserve(block::MAX_BLOCK);
        let start = buffer.len();
        let spare = &mut buffer.spare_capacity_mut()[..block::MAX_BLOCK];
        let encoder = &mut self.encoder;
        let length = match &mut self.tally {
            Some(tally) => encoder.encode(values, counts, spare, |count, kmers| {
                tally.add(count, kmers);
            }),
            None => encoder.encode(values, counts, spare, |_, _| ()),
        };
        // SAFETY: a block of that length has been written.
        unsafe { buffer.set_len(start + length) };
        self.firsts.push(values[0]);
        self.records += values.len() as u32;
        self.close_if(values.len() < BLOCK, output)
    }

    /// Close the section if it is full, with as many blocks as it may have or
    /// a last one.
    #[inline(always)]
    fn close_if(&mut self, last: bool, output: &mut Output<'_>) -> io::Result<()> {
        if last || self.offsets.len() == SECTION_BLOCKS {
            self.close(output)?;
        }
        Ok(())
    }

    fn close(&mut self, output: &mut Output<'_>) -> io::Result<()> {
        if self.offsets.is_empty() {
            return Ok(());
        }
        let buffer = output.buffer();
        for offset in self.offsets.drain(..) {
            buffer.extend_from_slice(&offset.to_le_bytes());
        }
        for first in self.firsts.drain(..) {
            buffer.extend_from_slice(&first.to_le_bytes());
        }
        let (_, section) = buffer.split_at_mut(self.start);
        let (header, bytes) = section.split_at_mut(SECTION_HEADER);
        header.copy_from_slice(&section_header(self.records, bytes)?);
        self.records = 0;
        output.added()
    }

    /// Write what is left, and return the tally.
    pub(crate) fn finish(mut self, output: &mut Output<'_>) -> io::Result<Option<Tally>> {
        if !self.values.is_empty() {
            self.flush_values(output)?;
        }
        if !self.counts.is_empty() {
            self.flush_keys(output)?;
        }
        self.close(output)?;
        Ok(self.tally)
    }
}

/// How the records of a database are ordered, and with that how their keys
/// are stored; see the [module documentation](self).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeyOrder {
    /// No order (k > 32).
    Unordered,
    /// Within a section, by the hash of the key (k <= 32).
    Hash,
    /// Within a section, by k-mer: A < C < G < T.
    Kmer,
}

impl KeyOrder {
    fn from_byte(byte: u8) -> io::Result<Self> {
        match byte {
            0 => Ok(Self::Unordered),
            1 => Ok(Self::Hash),
            2 => Ok(Self::Kmer),
            _ => Err(invalid("unsupported database key order")),
        }
    }

    const fn as_byte(self) -> u8 {
        match self {
            Self::Unordered => 0,
            Self::Hash => 1,
            Self::Kmer => 2,
        }
    }
}

/// What a kbolt database holds, as its header says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DatabaseHeader {
    pub k: usize,
    pub strand: StrandMode,
    /// The order of records within a section.
    pub order: KeyOrder,
    /// Whether the sections follow each other in that order too, so that
    /// the whole database is sorted.
    pub ascending: bool,
}

impl DatabaseHeader {
    fn to_bytes(self) -> [u8; HEADER_BYTES] {
        let mut header = [0; HEADER_BYTES];
        header[..8].copy_from_slice(MAGIC);
        header[8..10].copy_from_slice(&VERSION.to_le_bytes());
        let canonical = self.strand == StrandMode::Canonical;
        header[10] = if canonical { FLAG_CANONICAL } else { 0 }
            | if self.ascending { FLAG_ASCENDING } else { 0 };
        header[11] = self.order.as_byte();
        header[16..24].copy_from_slice(&(self.k as u64).to_le_bytes());
        if self.order == KeyOrder::Hash {
            header[24..].copy_from_slice(&table::SEED.to_le_bytes());
        }
        let checksum = checksum(0, &header) as u32;
        header[12..16].copy_from_slice(&checksum.to_le_bytes());
        header
    }

    /// Read and validate the header.
    fn read(reader: &mut impl Read) -> io::Result<Self> {
        let mut bytes = [0; HEADER_BYTES];
        // The magic and version first, so that other files are named as such
        // even when shorter than a header.
        reader.read_exact(&mut bytes[..10])?;
        if &bytes[..8] != MAGIC {
            return Err(invalid("expected a kbolt binary database"));
        }
        if u16::from_le_bytes(bytes[8..10].try_into().unwrap()) != VERSION {
            return Err(invalid("unsupported kbolt database version"));
        }
        reader.read_exact(&mut bytes[10..])?;
        let mut unchecked = bytes;
        unchecked[12..16].fill(0);
        if bytes[12..16] != (checksum(0, &unchecked) as u32).to_le_bytes() {
            return Err(invalid("damaged database header"));
        }
        let flags = bytes[10];
        let order = KeyOrder::from_byte(bytes[11])?;
        let seed = u64::from_le_bytes(bytes[24..].try_into().unwrap());
        if flags & !ALL_FLAGS != 0
            || seed != if order == KeyOrder::Hash { table::SEED } else { 0 }
            || (order == KeyOrder::Unordered && flags & FLAG_ASCENDING != 0)
        {
            return Err(invalid("unsupported database flags or hash"));
        }
        let k = usize::try_from(u64::from_le_bytes(bytes[16..24].try_into().unwrap()))
            .map_err(|_| invalid("database k does not fit this platform"))?;
        if k == 0 {
            return Err(invalid("database k must be greater than zero"));
        }
        match order {
            KeyOrder::Hash if k > 32 => {
                return Err(invalid("database keys in hash order need k <= 32"));
            }
            KeyOrder::Unordered if k <= 32 => {
                return Err(invalid("database keys without an order need k > 32"));
            }
            _ => {}
        }
        let header = Self {
            k,
            strand: if flags & FLAG_CANONICAL != 0 {
                StrandMode::Canonical
            } else {
                StrandMode::Forward
            },
            order,
            ascending: flags & FLAG_ASCENDING != 0,
        };
        Ok(header)
    }

    /// The hash of its keys, if they are in hash order.
    pub(crate) fn mixer(&self) -> Mixer {
        Mixer::new(table::key_bits(self.k.min(32)), table::SEED)
    }

    /// How the keys of its blocks are stored.
    pub(crate) fn keys(&self) -> Keys {
        if self.k <= 32 {
            Keys::Values
        } else {
            Keys::Raw(self.k.div_ceil(4))
        }
    }
}

/// What has been counted, and how much of it written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Summary {
    /// The number of distinct k-mers that were written.
    pub entries: u64,
    /// Which those were; others were counted, but left out.
    pub filter: CountFilter,
    /// The histogram of all k-mers counted.
    pub histogram: Histogram,
}

impl Summary {
    /// What is written of the k-mers with this histogram.
    pub fn of(histogram: Histogram, filter: CountFilter) -> Self {
        Self {
            entries: histogram.filtered(filter).distinct(),
            filter,
            histogram,
        }
    }

    fn to_bytes(&self) -> Vec<u8> {
        let rows = self.histogram.rows();
        let mut bytes = Vec::with_capacity(32 + 8 * rows.len());
        for field in [
            self.entries,
            self.filter.min_count,
            self.filter.max_count.unwrap_or(u64::MAX),
            rows.len() as u64,
        ] {
            bytes.extend_from_slice(&field.to_le_bytes());
        }
        let mut push = |mut value: u64| {
            while value >= 0x80 {
                bytes.push(value as u8 | 0x80);
                value >>= 7;
            }
            bytes.push(value as u8);
        };
        let mut previous = 0;
        for &(count, kmers) in rows {
            push(count - previous);
            push(kmers);
            previous = count;
        }
        bytes
    }

    fn from_bytes(bytes: &[u8]) -> io::Result<Self> {
        let damaged = || invalid("invalid database footer");
        let (fields, mut rest) = bytes.split_at_checked(32).ok_or_else(damaged)?;
        let mut fields = fields
            .as_chunks::<8>()
            .0
            .iter()
            .map(|field| u64::from_le_bytes(*field));
        let mut field = || fields.next().unwrap_or(0);
        let (entries, min_count, max_count, length) = (field(), field(), field(), field());
        let mut take = || {
            let mut value = 0;
            for shift in (0..64).step_by(7) {
                let (&byte, after) = rest.split_first()?;
                rest = after;
                let part = u64::from(byte & 0x7f);
                value |= part << shift;
                if byte < 0x80 {
                    return ((part << shift) >> shift == part).then_some(value);
                }
            }
            None
        };
        // Rows take two bytes at least, whatever their number is said to be.
        let mut rows = Vec::with_capacity(length.min(bytes.len() as u64) as usize);
        let mut count = 0_u64;
        for _ in 0..length {
            let (step, kmers) = take().zip(take()).ok_or_else(damaged)?;
            count = count.checked_add(step).ok_or_else(damaged)?;
            if step == 0 || kmers == 0 {
                return Err(damaged());
            }
            rows.push((count, kmers));
        }
        if !rest.is_empty() {
            return Err(damaged());
        }
        let filter = CountFilter {
            min_count,
            max_count: (max_count != u64::MAX).then_some(max_count),
        };
        let summary = Self::of(Histogram::from_rows(rows), filter);
        if summary.entries != entries {
            return Err(damaged());
        }
        Ok(summary)
    }
}

/// Write the header of a database.
pub(crate) fn write_header(writer: &mut dyn Write, header: DatabaseHeader) -> io::Result<()> {
    writer.write_all(&header.to_bytes())
}

/// Write the footer of a database and its end.
pub(crate) fn write_footer(writer: &mut dyn Write, summary: &Summary) -> io::Result<()> {
    let bytes = summary.to_bytes();
    writer.write_all(&section_header(0, &bytes)?)?;
    writer.write_all(&bytes)?;
    let length = (SECTION_HEADER + bytes.len()) as u64;
    writer.write_all(&length.to_le_bytes())?;
    writer.write_all(END_MAGIC)
}

/// What a database holds, by its header and its footer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DatabaseInfo {
    pub header: DatabaseHeader,
    pub summary: Summary,
}

impl DatabaseInfo {
    /// Read the header and the footer of a database, and nothing between them.
    /// Leaves the reader where the sections start.
    pub fn read(reader: &mut (impl Read + Seek)) -> io::Result<Self> {
        Ok(Self::read_with_footer(reader)?.0)
    }

    /// Do that, and return where the footer is, too.
    pub(crate) fn read_with_footer(reader: &mut (impl Read + Seek)) -> io::Result<(Self, u64)> {
        let start = reader.stream_position()?;
        let header = DatabaseHeader::read(reader)?;
        let incomplete = || invalid("incomplete database");
        let length = reader.seek(SeekFrom::End(0))? - start;
        let after_header = length
            .checked_sub((HEADER_BYTES + SECTION_HEADER + END_BYTES) as u64)
            .ok_or_else(incomplete)?;
        reader.seek(SeekFrom::End(-(END_BYTES as i64)))?;
        let mut end = [0; END_BYTES];
        reader.read_exact(&mut end)?;
        let footer = u64::from_le_bytes(end[..8].try_into().unwrap());
        if &end[8..] != END_MAGIC || footer > after_header + SECTION_HEADER as u64 {
            return Err(incomplete());
        }
        let footer_start = reader.seek(SeekFrom::End(-(END_BYTES as i64) - footer as i64))?;
        let mut section = [0; SECTION_HEADER];
        reader.read_exact(&mut section)?;
        let section = SectionHeader::new(&section);
        if section.records != 0 || u64::from(section.bytes) + SECTION_HEADER as u64 != footer {
            return Err(incomplete());
        }
        let mut bytes = buffer(section.bytes as usize)?;
        reader.read_exact(&mut bytes)?;
        section.check(&bytes)?;
        let summary = Summary::from_bytes(&bytes)?;
        reader.seek(SeekFrom::Start(start + HEADER_BYTES as u64))?;
        Ok((Self { header, summary }, footer_start))
    }
}

impl DatabaseInfo {
    /// Read a database from start to end, which need not be a file, and
    /// verify its checksums, but not decode it.
    pub fn read_through(reader: impl Read) -> io::Result<Self> {
        let mut sections = Sections::new(reader)?;
        let mut bytes = Vec::new();
        while let Some(section) = sections.next(&mut bytes)? {
            section.check(&bytes[..section.bytes as usize])?;
            bytes.clear();
        }
        let header = sections.header;
        let summary = sections.summary.expect("the footer has been read");
        Ok(Self { header, summary })
    }
}

/// Reads the sections of a database one after the other.
pub(crate) struct Sections<R> {
    reader: R,
    pub(crate) header: DatabaseHeader,
    /// The header of the section that comes next.
    next: SectionHeader,
    /// Records of the sections so far.
    records: u64,
    summary: Option<Summary>,
}

impl<R: Read> Sections<R> {
    /// Read and validate the header.
    pub(crate) fn new(mut reader: R) -> io::Result<Self> {
        let header = DatabaseHeader::read(&mut reader)?;
        let mut next = [0; SECTION_HEADER];
        reader.read_exact(&mut next)?;
        Ok(Self {
            reader,
            header,
            next: SectionHeader::new(&next),
            records: 0,
            summary: None,
        })
    }

    /// Append the bytes of the next section to `bytes`, followed by at least
    /// [`block::SLACK`] more, and return its header; or read the footer, and
    /// return `None`. The checksum of the section is not verified.
    pub(crate) fn next(&mut self, bytes: &mut Vec<u8>) -> io::Result<Option<SectionHeader>> {
        if self.summary.is_some() {
            return Ok(None);
        }
        let section = self.next;
        if section.records == 0 {
            self.finish()?;
            return Ok(None);
        }
        // A section is always followed by the header of another, or of the
        // footer, and they are read at once.
        self.read(bytes, section.bytes as usize + SECTION_HEADER)?;
        let header = bytes.last_chunk().expect("a header has just been read");
        self.next = SectionHeader::new(header);
        self.records = self
            .records
            .checked_add(u64::from(section.records))
            .ok_or_else(|| invalid("too many database records"))?;
        Ok(Some(section))
    }

    /// Append `length` bytes, reading through `take` so that a length that is
    /// not true cannot reserve more than the stream holds.
    fn read(&mut self, bytes: &mut Vec<u8>, length: usize) -> io::Result<()> {
        // What sections usually have is read at once.
        if length <= 1 << 20 {
            let start = bytes.len();
            bytes.resize(start + length, 0);
            return self.reader.read_exact(&mut bytes[start..]);
        }
        let read = (&mut self.reader).take(length as u64).read_to_end(bytes)?;
        if read == length {
            Ok(())
        } else {
            Err(io::ErrorKind::UnexpectedEof.into())
        }
    }

    fn finish(&mut self) -> io::Result<()> {
        let footer = self.next;
        let length = footer.bytes as usize;
        let mut bytes = Vec::new();
        self.read(&mut bytes, length + END_BYTES)?;
        let (bytes, end) = bytes.split_at(length);
        footer.check(bytes)?;
        let whole = (SECTION_HEADER + length) as u64;
        if end[..8] != whole.to_le_bytes() || &end[8..] != END_MAGIC {
            return Err(invalid("invalid end of database"));
        }
        let summary = Summary::from_bytes(bytes)?;
        if summary.entries != self.records {
            return Err(invalid("database has another number of records than it says"));
        }
        if self.reader.read(&mut [0])? != 0 {
            return Err(invalid("trailing data after database"));
        }
        self.summary = Some(summary);
        Ok(())
    }

    /// What the footer says, once it has been read.
    pub(crate) fn summary(&self) -> Option<&Summary> {
        self.summary.as_ref()
    }
}

/// A section that has been read whole.
pub(crate) struct Section<'a> {
    /// Its bytes, and at least [`block::SLACK`] more.
    bytes: &'a [u8],
    records: usize,
    keys: Keys,
    /// Where its blocks end, which is where their offsets start.
    blocks: usize,
}

impl<'a> Section<'a> {
    /// The section of `records` records with these bytes, `length` of them,
    /// and at least [`block::SLACK`] more.
    pub(crate) fn new(
        bytes: &'a [u8],
        length: usize,
        records: usize,
        keys: Keys,
    ) -> io::Result<Self> {
        assert!(bytes.len() >= length + block::SLACK);
        let count = records.div_ceil(BLOCK);
        let entry = if keys == Keys::Values { 12 } else { 4 };
        let blocks = count
            .checked_mul(entry)
            .and_then(|index| length.checked_sub(index))
            .ok_or_else(|| invalid("database section shorter than its records"))?;
        Ok(Self {
            bytes,
            records,
            keys,
            blocks,
        })
    }

    pub(crate) fn blocks(&self) -> usize {
        self.records.div_ceil(BLOCK)
    }

    /// Where block `index` starts; one past the last is where the blocks end.
    fn offset(&self, index: usize) -> usize {
        if index == self.blocks() {
            return self.blocks;
        }
        let at = self.blocks + 4 * index;
        u32::from_le_bytes(self.bytes[at..at + 4].try_into().unwrap()) as usize
    }

    /// The first value of block `index`, of blocks that have values.
    fn first(&self, index: usize) -> u64 {
        let at = self.blocks + 4 * self.blocks() + 8 * index;
        u64::from_le_bytes(self.bytes[at..at + 8].try_into().unwrap())
    }

    /// Block `index`.
    #[inline(always)]
    pub(crate) fn block(&self, index: usize) -> io::Result<Block<'a>> {
        let (start, end) = (self.offset(index), self.offset(index + 1));
        let records = (self.records - index * BLOCK).min(BLOCK);
        let found = if start <= end && end <= self.blocks && (index > 0 || start == 0) {
            Block::new(&self.bytes[start..end + block::SLACK], self.keys)
        } else {
            None
        };
        found
            .filter(|block| block.records() == records)
            .ok_or_else(|| invalid("invalid block in database section"))
    }

    /// Decode the values of block `index`, which has been found, and check
    /// that they have no more than `bits` bits and come after `previous`,
    /// which becomes the last of them.
    #[inline(always)]
    pub(crate) fn values(
        &self,
        index: usize,
        block: &Block<'_>,
        bits: u32,
        previous: &mut Option<u64>,
        values: &mut [u64; BLOCK],
    ) -> io::Result<usize> {
        let first = self.first(index);
        let n = block
            .values(first, values)
            .ok_or_else(|| invalid("invalid keys in database section"))?;
        if previous.is_some_and(|previous| previous >= first) {
            return Err(invalid("database keys out of order"));
        }
        let last = values[n - 1];
        if last >> 1 >> (bits - 1) != 0 {
            return Err(invalid("database key beyond its length"));
        }
        *previous = Some(last);
        Ok(n)
    }
}

pub(crate) fn invalid_counts() -> io::Error {
    invalid("invalid counts in database section")
}

/// A streaming database reader. Memory use is proportional to a section (some
/// 100 KB, or a block of k-mers if that is more), not the entry count.
pub struct DatabaseReader<R> {
    sections: Sections<R>,
    mixer: Mixer,
    /// The current section's bytes, and how far it has been decoded.
    bytes: Vec<u8>,
    length: usize,
    records: usize,
    block: usize,
    /// The current block's records, and how far they have been returned.
    values: Box<[u64; BLOCK]>,
    counts: Box<[u64; BLOCK]>,
    keys: Vec<u8>,
    decoded: usize,
    position: usize,
    /// The last value, or the last key if those are whole and ordered.
    previous: Option<u64>,
    before: Vec<u8>,
    sequence: Vec<u8>,
}

impl<R: Read> DatabaseReader<R> {
    /// Read and validate the header. No count table is allocated.
    pub fn new(reader: R) -> io::Result<Self> {
        Ok(Self::with_sections(Sections::new(reader)?))
    }

    fn with_sections(sections: Sections<R>) -> Self {
        Self {
            mixer: sections.header.mixer(),
            sections,
            bytes: Vec::new(),
            length: 0,
            records: 0,
            block: 0,
            values: Box::new([0; BLOCK]),
            counts: Box::new([0; BLOCK]),
            keys: Vec::new(),
            decoded: 0,
            position: 0,
            previous: None,
            before: Vec::new(),
            sequence: Vec::new(),
        }
    }

    pub fn header(&self) -> DatabaseHeader {
        self.sections.header
    }

    /// What the footer says, once all entries have been read.
    pub fn summary(&self) -> Option<&Summary> {
        self.sections.summary()
    }

    /// Decode the next block. Returns false at the end of the database.
    fn next_block(&mut self) -> io::Result<bool> {
        let header = self.sections.header;
        if self.block * BLOCK >= self.records {
            self.bytes.clear();
            let Some(section) = self.sections.next(&mut self.bytes)? else {
                return Ok(false);
            };
            self.length = section.bytes as usize;
            section.check(&self.bytes[..self.length])?;
            (self.records, self.block) = (section.records as usize, 0);
            if !header.ascending {
                self.previous = None;
                self.before.clear();
            }
        }
        let section = Section::new(&self.bytes, self.length, self.records, header.keys())?;
        let block = section.block(self.block)?;
        match header.keys() {
            Keys::Values => {
                let bits = table::key_bits(header.k);
                let previous = &mut self.previous;
                section.values(self.block, &block, bits, previous, &mut self.values)?;
            }
            Keys::Raw(_) => {
                self.keys.clear();
                self.keys.extend_from_slice(block.raw());
            }
        }
        let counts = block.counts(&mut self.counts);
        self.decoded = counts.ok_or_else(invalid_counts)?;
        self.position = 0;
        self.block += 1;
        Ok(true)
    }

    /// Read the next record. Returns false only after checking the footer and
    /// that nothing follows.
    fn advance(&mut self) -> io::Result<bool> {
        self.position += 1;
        if self.position < self.decoded {
            return Ok(true);
        }
        let more = self.next_block()?;
        if !more {
            (self.decoded, self.position) = (0, 0);
        }
        Ok(more)
    }

    /// Read one uppercase DNA key and its count, borrowing a reusable buffer.
    /// Returns None only after checking the footer and that nothing follows.
    /// Discard on any error. Duplicate detection is left to consumers that
    /// build a count table.
    pub fn next_entry(&mut self) -> io::Result<Option<(&[u8], u64)>> {
        if !self.advance()? {
            return Ok(None);
        }
        let header = self.sections.header;
        let canonical = header.strand == StrandMode::Canonical;
        let noncanonical = || invalid("noncanonical key in canonical database");
        self.sequence.clear();
        match header.keys() {
            Keys::Values => {
                let key = self.packed_key();
                if canonical && crate::query::revcomp64(key, header.k) < key {
                    return Err(noncanonical());
                }
                self.sequence
                    .extend_from_slice(&crate::decode_packed32(key, header.k)[..header.k]);
            }
            Keys::Raw(size) => {
                let key = &self.keys[self.position * size..][..size];
                let used = (header.k % 4) * 2;
                if used != 0 && key[size - 1] >> used != 0 {
                    return Err(invalid("nonzero padding in database key"));
                }
                self.sequence.extend((0..header.k).rev().map(|base| {
                    b"ACGT"[usize::from(key[base / 4] >> (2 * (base % 4)) & 3)]
                }));
                if canonical {
                    let reverse = self.sequence.iter().rev().map(|&base| match base {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        _ => b'A',
                    });
                    if self.sequence.iter().copied().cmp(reverse).is_gt() {
                        return Err(noncanonical());
                    }
                }
                if header.order == KeyOrder::Kmer {
                    if !self.before.is_empty() && self.sequence <= self.before {
                        return Err(invalid("database keys out of order"));
                    }
                    self.before.clear();
                    self.before.extend_from_slice(&self.sequence);
                }
            }
        }
        Ok(Some((&self.sequence, self.counts[self.position])))
    }

    /// The current record's key, for k <= 32.
    fn packed_key(&self) -> u64 {
        let value = self.values[self.position];
        match self.sections.header.order {
            KeyOrder::Hash => self.mixer.unmix(value),
            _ => value,
        }
    }

    /// Export all entries as TSV without loading a count table. Does not flush.
    /// Invalid input or write failures can leave partial output. [`crate::Dump`]
    /// does the same on several threads.
    pub fn write_tsv(mut self, mut writer: impl Write) -> io::Result<()> {
        let mut write = |buffer: &mut Vec<u8>| {
            writer.write_all(buffer)?;
            buffer.clear();
            Ok(())
        };
        let mut output = Output::new(Vec::new(), &mut write);
        while let Some((key, count)) = self.next_entry()? {
            push_row(key.len(), count, &mut output, |bases| bases.copy_from_slice(key))?;
        }
        output.finish().map(drop)
    }
}

impl Counter {
    /// Write a database with exact counts and no per-entry allocation. For
    /// k <= 32 it is in hash order throughout, and the same k-mers and counts
    /// always give the same bytes; otherwise it is unordered. Does not flush;
    /// write failures may leave partial output.
    pub fn write_binary(&self, writer: impl Write) -> io::Result<Summary> {
        self.write_binary_filtered(CountFilter::default(), writer)
    }

    /// Write a database containing only k-mers whose counts match `filter`.
    /// Behavior is otherwise identical to [`Counter::write_binary`].
    pub fn write_binary_filtered(
        &self,
        filter: CountFilter,
        mut writer: impl Write,
    ) -> io::Result<Summary> {
        let (order, unit) = match &self.counts {
            Counts::Packed(counts) => (KeyOrder::Hash, self.serial_partition(counts)),
            _ => (KeyOrder::Unordered, 1),
        };
        write_header(
            &mut writer,
            DatabaseHeader {
                k: self.k,
                strand: self.strand,
                order,
                ascending: order == KeyOrder::Hash,
            },
        )?;
        let summary = self.write_sections(filter, unit, &mut writer)?;
        write_footer(&mut writer, &summary)?;
        Ok(summary)
    }

    fn write_sections(
        &self,
        filter: CountFilter,
        unit: usize,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let key_bytes = self.k.div_ceil(4);
        let tallies = Tallies::default();
        // Partitions encode independently; see `Counter::write_tables`.
        self.write_tables(writer, unit, |table, output| {
            let mut sections = SectionWriter::new();
            let mut tally = tallies.take();
            match table {
                OutputTable::Packed(counts, first, tables) => {
                    let mut scratch = Default::default();
                    for partition in first..first + tables {
                        let (keys, found) =
                            counts.filtered_partition(partition, filter, &mut tally, &mut scratch);
                        sections.add(keys, found, output)?;
                    }
                }
                OutputTable::Wide(counts, first, tables) => {
                    fn encode_wide<H: HighKey>(
                        counts: &PackedCountsWide<H>,
                        partitions: std::ops::Range<usize>,
                        key_bytes: usize,
                        filter: CountFilter,
                        tally: &mut Tally,
                        sections: &mut SectionWriter,
                        output: &mut Output<'_>,
                    ) -> io::Result<()> {
                        for partition in partitions {
                            for (l_rem, h, count) in counts.tables()[partition].iter() {
                                tally.add(count, 1);
                                if filter.matches(count) {
                                    let (hi, lo) = counts.key(partition, l_rem, h);
                                    sections.add_key(count, output, |keys| {
                                        hi.push_le(lo, key_bytes, keys);
                                    })?;
                                }
                            }
                        }
                        Ok(())
                    }
                    let partitions = first..first + tables;
                    let (tally, sections) = (&mut tally, &mut sections);
                    dispatch_wide!(counts, c => {
                        encode_wide(c, partitions, key_bytes, filter, tally, sections, output)
                    })?;
                }
                OutputTable::Bytes(counts) => {
                    for (key, &count) in counts {
                        tally.add(count, 1);
                        if filter.matches(count) {
                            sections.add_key(count, output, |keys| pack_bases(key, keys))?;
                        }
                    }
                }
            }
            tallies.put(tally);
            sections.finish(output).map(drop)
        })?;
        Ok(Summary::of(tallies.finish(), filter))
    }

    /// Load a database into RAM, validating records and rejecting duplicate keys.
    /// The declared entry count is never used for an upfront table allocation.
    pub fn read_binary(reader: impl Read) -> io::Result<Self> {
        Ok(Self::read_sections(Sections::new(reader)?, 1)?.0)
    }

    /// Load a database of which the header has been read, and return what its
    /// footer says too. The counter writes its output on `threads` threads.
    pub(crate) fn read_sections<R: Read>(
        sections: Sections<R>,
        threads: usize,
    ) -> io::Result<(Self, Summary)> {
        let mut reader = DatabaseReader::with_sections(sections);
        let header = reader.header();
        let mut counter = Self::new(header.k, header.strand).map_err(io::Error::other)?;
        while let Some((key, count)) = reader.next_entry()? {
            let inserted = match &mut counter.counts {
                Counts::Packed(counts) => counts.insert_new(reader.packed_key(), count),
                Counts::Wide(counts) => {
                    fn insert_wide<H: HighKey>(
                        counts: &mut PackedCountsWide<H>,
                        bytes: &[u8],
                        count: u64,
                    ) -> Result<bool, crate::Error> {
                        let (hi, lo) = H::read_le(bytes);
                        counts.insert_new(hi, lo, count)
                    }
                    let size = header.k.div_ceil(4);
                    let bytes = &reader.keys[reader.position * size..][..size];
                    dispatch_wide!(counts, c => insert_wide(c, bytes, count))
                }
                Counts::Bytes(counts) => counts.insert_new(key, count),
            };
            if !inserted.map_err(io::Error::other)? {
                return Err(invalid("duplicate key in database"));
            }
        }
        counter.output_threads = threads;
        let summary = reader.summary().cloned();
        Ok((counter, summary.expect("the footer has been read")))
    }
}

/// Append the uppercase DNA `key` as the key bytes of a record.
pub(crate) fn pack_bases(key: &[u8], packed: &mut Vec<u8>) {
    let start = packed.len();
    packed.resize(start + key.len().div_ceil(4), 0);
    let packed = &mut packed[start..];
    for (index, base) in key.iter().rev().enumerate() {
        let value = crate::DNA_BASES[*base as usize];
        packed[index / 4] |= value << (2 * (index % 4));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;
    use std::io::{BufReader, Cursor};

    const HASH: KeyOrder = KeyOrder::Hash;
    const KMER: KeyOrder = KeyOrder::Kmer;

    fn header(k: usize, canonical: bool, order: KeyOrder, ascending: bool) -> DatabaseHeader {
        let strand = if canonical {
            StrandMode::Canonical
        } else {
            StrandMode::Forward
        };
        DatabaseHeader {
            k,
            strand,
            order,
            ascending,
        }
    }

    /// A database of sections that `write` makes, and of records with those
    /// counts.
    fn database(
        header: DatabaseHeader,
        counts: &[u64],
        write: impl FnOnce(&mut Output<'_>) -> io::Result<()>,
    ) -> Vec<u8> {
        let mut bytes = Vec::new();
        write_header(&mut bytes, header).unwrap();
        let mut append = |buffer: &mut Vec<u8>| {
            bytes.append(buffer);
            Ok(())
        };
        let mut output = Output::new(Vec::new(), &mut append);
        write(&mut output).unwrap();
        output.finish().unwrap();
        let histogram = Histogram::from_rows(counts.iter().map(|&count| (count, 1)));
        write_footer(&mut bytes, &Summary::of(histogram, CountFilter::default())).unwrap();
        bytes
    }

    /// A database of sections with these values, all seen once.
    fn of_values(header: DatabaseHeader, sections: &[&[u64]]) -> Vec<u8> {
        let records = sections.iter().map(|values| values.len()).sum();
        database(header, &vec![1; records], |output| {
            for values in sections {
                let mut section = SectionWriter::new();
                section.add(values, &vec![1; values.len()], output)?;
                section.finish(output)?;
            }
            Ok(())
        })
    }

    /// Likewise, with these whole keys of nine bytes.
    fn of_keys(header: DatabaseHeader, sections: &[&[[u8; 9]]]) -> Vec<u8> {
        let records = sections.iter().map(|keys| keys.len()).sum();
        database(header, &vec![1; records], |output| {
            for keys in sections {
                let mut section = SectionWriter::new();
                for key in *keys {
                    section.add_key(1, output, |bytes| bytes.extend_from_slice(key))?;
                }
                section.finish(output)?;
            }
            Ok(())
        })
    }

    fn read(bytes: &[u8]) -> io::Result<Vec<(Vec<u8>, u64)>> {
        let mut reader = DatabaseReader::new(bytes)?;
        let mut entries = Vec::new();
        while let Some((key, count)) = reader.next_entry()? {
            entries.push((key.to_vec(), count));
        }
        assert!(reader.next_entry()?.is_none());
        let entries_said = reader.summary().expect("read to the end").entries;
        assert_eq!(entries_said, entries.len() as u64);
        Ok(entries)
    }

    fn random_sequence(length: usize, mut state: u64) -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn matches_documented_wire_format() {
        // The checksum of the documentation, written out.
        let checksum = |records: u32, bytes: &[u8]| {
            let factor = 0x9e37_79b9_7f4a_7c15_u64;
            let mut padded = bytes.to_vec();
            padded.resize(bytes.len().next_multiple_of(64), 0);
            let mut sums: Vec<u64> = (1..=8).collect();
            for (index, word) in padded.chunks(8).enumerate() {
                let word = u64::from_le_bytes(word.try_into().unwrap());
                let sum = &mut sums[index % 8];
                *sum = (*sum ^ word).rotate_left(29).wrapping_mul(factor);
            }
            let mut all = u64::from(records) ^ ((bytes.len() as u64) << 32);
            for sum in sums {
                all = (all ^ sum).rotate_left(29).wrapping_mul(factor);
            }
            all ^ (all >> 32)
        };
        let section = |records: u32, payload: &[u8]| {
            let mut bytes = records.to_le_bytes().to_vec();
            bytes.extend_from_slice(&(payload.len() as u32).to_le_bytes());
            bytes.extend_from_slice(&checksum(records, payload).to_le_bytes());
            bytes.extend_from_slice(payload);
            bytes
        };
        let header = |k: u64, flags: u8, order: u8, seed: u64| {
            let mut bytes = b"KBOLTDB\0\x03\x00".to_vec();
            bytes.extend_from_slice(&[flags, order, 0, 0, 0, 0]);
            bytes.extend_from_slice(&k.to_le_bytes());
            bytes.extend_from_slice(&seed.to_le_bytes());
            let check = checksum(0, &bytes) as u32;
            bytes[12..16].copy_from_slice(&check.to_le_bytes());
            bytes
        };
        let footer = |entries: u64, rows: &[u8], count: u64| {
            let mut payload = Vec::new();
            for field in [entries, 1, u64::MAX, count] {
                payload.extend_from_slice(&field.to_le_bytes());
            }
            payload.extend_from_slice(rows);
            let mut bytes = section(0, &payload);
            bytes.extend_from_slice(&(payload.len() as u64 + 16).to_le_bytes());
            bytes.extend_from_slice(b"KBOLTEND");
            bytes
        };
        // The hash of the documentation, written out for six bits.
        let hash = |key: u64| {
            let mut x = key ^ (table::SEED & 63);
            x ^= x >> 3;
            x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9) & 63;
            x ^= x >> 3;
            x = x.wrapping_mul(0x94d0_49bb_1331_11eb) & 63;
            x ^ (x >> 3)
        };
        // ACG = 0b000110 and CGT = 0b011011, seen once and 300 times.
        let mut counter = Counter::new(3, StrandMode::Forward).unwrap();
        counter.add_record(b"ACG").unwrap();
        for _ in 0..300 {
            counter.add_record(b"CGT").unwrap();
        }
        let mut actual = Vec::new();
        let summary = counter.write_binary(&mut actual).unwrap();
        assert_eq!(summary.histogram.rows(), [(1, 1), (300, 1)]);
        // Blocks of one record: no unary part and low bits. A count of one is
        // marked, and 300 takes the nine bits of 298.
        let mut records = [
            (hash(0b000110), vec![0, 0, 0, 0, 0, 0, 0, 0, 1]),
            (hash(0b011011), vec![0, 0, 0, 9, 0, 0, 0, 0, 0, 42, 1]),
        ];
        records.sort();
        let mut expected = header(3, 2, 1, table::SEED);
        // These keys fall in different partitions, each in its own section.
        for (hash, mut block) in records {
            block.extend_from_slice(&0_u32.to_le_bytes());
            block.extend_from_slice(&hash.to_le_bytes());
            expected.extend(section(1, &block));
        }
        // Rows: one of count 1, one of 299 more.
        expected.extend(footer(2, &[1, 1, 0xab, 0x02, 1], 2));
        assert_eq!(actual, expected);

        // Longer keys are stored whole, the first base most significant.
        let sequence = [b"T".as_slice(), &[b'A'; 32], b"CG"].concat();
        let mut counter = Counter::new(35, StrandMode::Forward).unwrap();
        counter.add_record(&sequence).unwrap();
        let mut actual = Vec::new();
        counter.write_binary(&mut actual).unwrap();
        let mut expected = header(35, 0, 0, 0);
        let mut block = vec![0, 0, 0, 0, 0, 0, 0, 0];
        block.extend_from_slice(&[0x06, 0, 0, 0, 0, 0, 0, 0, 0x30, 1]);
        block.extend_from_slice(&0_u32.to_le_bytes());
        expected.extend(section(1, &block));
        expected.extend(footer(1, &[1, 1], 1));
        assert_eq!(actual, expected);
    }

    #[test]
    fn packed_databases_are_in_hash_order_and_the_same_for_any_partitioning() {
        let sequence = random_sequence(60_000, 7);
        for k in [1, 5, 16, 31, 32] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let mut serial = Counter::new(k, strand).unwrap();
                serial.add_record(&sequence).unwrap();
                let mut expected = Vec::new();
                serial.write_binary(&mut expected).unwrap();
                // Hashes ascend from the first record to the last.
                let mixer = Mixer::new(table::key_bits(k), table::SEED);
                let mut reader = DatabaseReader::new(expected.as_slice()).unwrap();
                let header = reader.header();
                assert_eq!((header.order, header.ascending), (HASH, true));
                let mut previous = None;
                while reader.next_entry().unwrap().is_some() {
                    let mixed = mixer.mix(reader.packed_key());
                    assert!(previous < Some(mixed), "k={k}");
                    previous = Some(mixed);
                }
                // Counting on several threads partitions the keys more
                // finely, which must not show in the output.
                for threads in [2, 5] {
                    let mut parallel = crate::ParallelCounter::new(k, strand, threads).unwrap();
                    for part in sequence.chunks(7_001) {
                        parallel.add_sequence(part).unwrap();
                    }
                    let parallel = parallel.finish().unwrap();
                    let mut actual = Vec::new();
                    parallel.write_binary(&mut actual).unwrap();
                    assert!(actual == expected, "k={k} threads={threads}");
                    let (mut serial_tsv, mut parallel_tsv) = (Vec::new(), Vec::new());
                    serial.write_tsv(&mut serial_tsv).unwrap();
                    parallel.write_tsv(&mut parallel_tsv).unwrap();
                    assert!(serial_tsv == parallel_tsv, "k={k} threads={threads}");
                }
            }
        }
    }

    #[test]
    fn any_damage_is_found() {
        let mut counter = Counter::new(21, StrandMode::Canonical).unwrap();
        counter.add_record(&random_sequence(700, 3)).unwrap();
        counter.add_record(&random_sequence(300, 3)).unwrap();
        let mut bytes = Vec::new();
        counter.write_binary_sorted(CountFilter::default(), &mut bytes).unwrap();
        let entries = read(&bytes).unwrap();
        assert_eq!(entries.len(), 680);
        let info = DatabaseInfo::read(&mut Cursor::new(&bytes)).unwrap();
        assert_eq!(info, DatabaseInfo::read_through(bytes.as_slice()).unwrap());
        assert_eq!(info.summary.entries, 680);
        for at in 0..bytes.len() {
            for bit in 0..8 {
                let mut damaged = bytes.clone();
                damaged[at] ^= 1 << bit;
                assert!(read(&damaged).is_err(), "byte {at} bit {bit}");
                assert!(DatabaseInfo::read_through(damaged.as_slice()).is_err());
            }
        }
        for end in 0..bytes.len() {
            assert!(read(&bytes[..end]).is_err(), "end={end}");
            assert!(DatabaseInfo::read(&mut Cursor::new(&bytes[..end])).is_err());
        }
        let mut longer = bytes.clone();
        longer.push(0);
        assert!(read(&longer).is_err());
        assert!(DatabaseInfo::read(&mut Cursor::new(&longer)).is_err());
    }

    #[test]
    fn lengths_that_are_not_true_reserve_nothing() {
        let valid = of_values(header(3, false, KMER, true), &[&[6, 27]]);
        for length in [1 << 21, u32::MAX] {
            let mut huge = valid.clone();
            huge[HEADER_BYTES + 4..HEADER_BYTES + 8].copy_from_slice(&length.to_le_bytes());
            assert!(read(&huge).is_err());
        }
        // Records that a section has no room for.
        for records in [0, 1, 3, 300, u32::MAX] {
            let mut wrong = valid.clone();
            wrong[HEADER_BYTES..HEADER_BYTES + 4].copy_from_slice(&records.to_le_bytes());
            let end = HEADER_BYTES + SECTION_HEADER;
            let length = u32::from_le_bytes(wrong[end - 12..end - 8].try_into().unwrap());
            let sum = checksum(records, &wrong[end..end + length as usize]);
            wrong[end - 8..end].copy_from_slice(&sum.to_le_bytes());
            assert!(read(&wrong).is_err(), "{records}");
        }
        let mut footer = Summary::of(Histogram::default(), CountFilter::default()).to_bytes();
        footer[24..32].copy_from_slice(&u64::MAX.to_le_bytes());
        assert!(Summary::from_bytes(&footer).is_err());
    }

    #[test]
    fn rejects_values_out_of_order_or_beyond_their_length() {
        // k = 3: values below 64.
        for order in [HASH, KMER] {
            let with = |ascending: bool, sections: &[&[u64]]| {
                read(&of_values(header(3, false, order, ascending), sections))
            };
            assert_eq!(with(true, &[&[5, 6], &[10]]).unwrap().len(), 3);
            assert_eq!(with(true, &[&[0, 63]]).unwrap().len(), 2);
            for sections in [
                &[&[64][..]][..],
                &[&[5, 64]],
                &[&[5, u64::MAX]],
                &[&[9], &[9]],
                &[&[9], &[3]],
            ] {
                assert!(with(true, sections).is_err(), "{sections:?}");
            }
            // Without the flag, sections need not follow each other in order.
            assert_eq!(with(false, &[&[9], &[3]]).unwrap().len(), 2);
        }
        let keys = read(&of_values(header(3, false, KMER, true), &[&[6, 27, 63]])).unwrap();
        let keys: Vec<_> = keys.into_iter().map(|(key, _)| key).collect();
        assert_eq!(keys, [b"ACG", b"CGT", b"TTT"]);
        // Values of one block that descend, as no encoder makes them: the low
        // bits of the two after the first, 4 and 5, are exchanged.
        let mut bytes = of_values(header(3, false, KMER, true), &[&[0, 4, 5]]);
        let block = HEADER_BYTES + SECTION_HEADER;
        assert_eq!(bytes[block..block + 3], [2, 1, 1]);
        let lows = block + 8 + 8;
        assert_eq!(bytes[lows], 0b10);
        bytes[lows] = 0b01;
        let length = u32::from_le_bytes(bytes[block - 12..block - 8].try_into().unwrap());
        let sum = checksum(3, &bytes[block..block + length as usize]);
        bytes[block - 8..block].copy_from_slice(&sum.to_le_bytes());
        assert!(read(&bytes).is_err());
    }

    #[test]
    fn rejects_whole_keys_out_of_order_or_padded() {
        // k = 33: the last base in the lowest bits, the first in the ninth byte.
        let key = |last: u8| {
            let mut key = [0; 9];
            key[0] = last;
            key
        };
        let with = |ascending: bool, order: KeyOrder, sections: &[&[[u8; 9]]]| {
            read(&of_keys(header(33, false, order, ascending), sections))
        };
        let apart = [&[key(2)][..], &[key(1)]];
        assert_eq!(with(true, KMER, &[&[key(0), key(1)], &[key(3)]]).unwrap().len(), 3);
        assert!(with(true, KMER, &[&[key(1), key(1)]]).is_err());
        assert!(with(true, KMER, &[&[key(2), key(1)]]).is_err());
        assert!(with(true, KMER, &apart).is_err());
        // Without the flag, only the records of a section are in order.
        assert_eq!(with(false, KMER, &apart).unwrap().len(), 2);
        assert_eq!(with(false, KeyOrder::Unordered, &[&[key(2), key(1)]]).unwrap().len(), 2);
        let mut padded = key(0);
        padded[8] = 4;
        assert!(with(false, KeyOrder::Unordered, &[&[padded]]).is_err());
    }

    #[test]
    fn rejects_headers_of_other_files_and_orders_that_do_not_fit() {
        let changed = |change: fn(&mut DatabaseHeader)| {
            let mut header = header(3, false, KMER, true);
            change(&mut header);
            of_values(header, &[])
        };
        assert!(read(&changed(|_| ())).unwrap().is_empty());
        assert!(read(&changed(|header| header.k = 0)).is_err());
        assert!(read(&changed(|header| header.order = KeyOrder::Unordered)).is_err());
        assert!(
            read(&changed(|header| {
                (header.k, header.order) = (33, HASH);
            }))
            .is_err()
        );
        assert!(
            read(&changed(|header| {
                (header.k, header.order) = (33, KeyOrder::Unordered);
            }))
            .is_err(),
            "unordered, but ascending"
        );
        let error = read(b"not a database").unwrap_err().to_string();
        assert!(error.contains("expected a kbolt"), "{error}");
        let mut older = changed(|_| ());
        older[8] = 2;
        let error = read(&older).unwrap_err().to_string();
        assert!(error.contains("version"), "{error}");
        // The seed without hash order, with the right checksum.
        let mut seeded = changed(|_| ());
        seeded[24] = 1;
        seeded[12..16].fill(0);
        let sum = checksum(0, &seeded[..HEADER_BYTES]) as u32;
        seeded[12..16].copy_from_slice(&sum.to_le_bytes());
        let error = read(&seeded).unwrap_err().to_string();
        assert!(error.contains("hash"), "{error}");
    }

    #[test]
    fn rejects_noncanonical_and_repeated_keys() {
        let noncanonical = of_values(header(1, true, KMER, true), &[&[3]]);
        assert!(Counter::read_binary(noncanonical.as_slice()).is_err());
        let mut last = [0xff; 9];
        last[8] = 3;
        let noncanonical = of_keys(header(33, true, KeyOrder::Unordered, false), &[&[last]]);
        assert!(Counter::read_binary(noncanonical.as_slice()).is_err());
        let repeated = of_values(header(3, false, KMER, false), &[&[6], &[6]]);
        let error = Counter::read_binary(repeated.as_slice()).err().unwrap();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("duplicate"));
    }

    #[test]
    fn rejects_another_number_of_records_than_the_footer_says() {
        for counts in [&[1][..], &[1, 1, 1]] {
            let wrong = database(header(3, false, KMER, true), counts, |output| {
                let mut section = SectionWriter::new();
                section.add(&[6, 27], &[1, 1], output)?;
                section.finish(output).map(drop)
            });
            assert!(read(&wrong).is_err());
        }
    }

    #[test]
    fn round_trips_all_backends_and_strands_and_streams_tsv() {
        for k in [
            1, 2, 3, 4, 5, 31, 32, 33, 34, 35, 36, 40, 41, 48, 49, 63, 64, 65, 96, 97, 128, 129,
            200,
        ] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let mut counter = Counter::new(k, strand).unwrap();
                for sequence in [
                    b"acgTTacGAGTCAGATTCGAC".repeat(20),
                    vec![b'A'; 205],
                    vec![b'T'; 205],
                    b"ACGTNACGT.--ACGT".repeat(20),
                ] {
                    counter.add_record(&sequence).unwrap();
                }
                let expected = counter.counts().collect::<HashMap<_, _>>();
                let mut bytes = Vec::new();
                let written = counter.write_binary(&mut bytes).unwrap();
                assert_eq!(written.entries, expected.len() as u64);
                assert_eq!(written.histogram, counter.histogram());
                let mut reader =
                    DatabaseReader::new(BufReader::with_capacity(1, bytes.as_slice())).unwrap();
                let order = if k <= 32 { HASH } else { KeyOrder::Unordered };
                let canonical = strand == StrandMode::Canonical;
                let expected_header = header(k, canonical, order, k <= 32);
                assert_eq!(reader.header(), expected_header);
                let mut streamed = HashMap::new();
                while let Some((key, count)) = reader.next_entry().unwrap() {
                    assert!(streamed.insert(key.to_vec(), count).is_none());
                }
                assert!(reader.next_entry().unwrap().is_none());
                assert_eq!(streamed, expected);
                assert_eq!(reader.summary(), Some(&written));
                let info = DatabaseInfo::read(&mut Cursor::new(&bytes)).unwrap();
                assert_eq!((info.header, info.summary), (expected_header, written));

                let loaded = Counter::read_binary(bytes.as_slice()).unwrap();
                assert_eq!(loaded.k, k);
                assert_eq!(loaded.strand, strand);
                assert_eq!(loaded.counts().collect::<HashMap<_, _>>(), expected);
                let mut actual_tsv = Vec::new();
                DatabaseReader::new(bytes.as_slice())
                    .unwrap()
                    .write_tsv(&mut actual_tsv)
                    .unwrap();
                let mut expected_tsv = Vec::new();
                counter.write_tsv(&mut expected_tsv).unwrap();
                assert_eq!(actual_tsv, expected_tsv);
            }
        }
    }

    #[test]
    fn packed_output_preserves_records_across_multiple_output_batches() {
        let sequence = random_sequence(60_000, 42);
        for k in [17, 31, 32, 33, 63, 64, 130] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let mut counter = Counter::new(k, strand).unwrap();
                counter.add_record(&sequence).unwrap();
                let mut expected = Vec::new();
                for (key, count) in counter.counts() {
                    expected.extend_from_slice(&key);
                    writeln!(expected, "\t{count}").unwrap();
                }
                let mut actual = Vec::new();
                counter.write_tsv(&mut actual).unwrap();
                // The same rows; packed keys are written in hash order.
                let rows = |tsv: &[u8]| {
                    let mut rows: Vec<Vec<u8>> =
                        tsv.split(|&b| b == b'\n').map(Vec::from).collect();
                    rows.sort();
                    rows
                };
                assert_eq!(rows(&actual), rows(&expected));
                let mut binary = Vec::new();
                counter.write_binary(&mut binary).unwrap();
                let mut dumped = Vec::new();
                DatabaseReader::new(binary.as_slice())
                    .unwrap()
                    .write_tsv(&mut dumped)
                    .unwrap();
                assert_eq!(dumped, actual);
                let loaded = Counter::read_binary(binary.as_slice()).unwrap();
                assert_eq!(
                    loaded.counts().collect::<HashMap<_, _>>(),
                    counter.counts().collect::<HashMap<_, _>>()
                );
                // In k-mer order, sections are full.
                let mut sorted = Vec::new();
                counter
                    .write_binary_sorted(CountFilter::default(), &mut sorted)
                    .unwrap();
                let mut expected = rows(&expected);
                expected.retain(|row| !row.is_empty());
                let keys = read(&sorted).unwrap().into_iter().map(|(key, _)| key);
                let expected = expected.into_iter().map(|row| row[..k].to_vec());
                assert!(keys.eq(expected), "k={k}");
            }
        }
    }

    #[test]
    fn records_are_the_same_however_they_are_added() {
        let values: Vec<u64> = (0..40_000).map(|index| index * 977).collect();
        let counts: Vec<u64> = values.iter().map(|value| value % 7 % 4 + 1).collect();
        let write = |sizes: &[usize]| {
            database(header(16, false, KMER, true), &counts, |output| {
                let mut sections = SectionWriter::with_tally(Tally::default());
                let (mut at, mut sizes) = (0, sizes.iter().cycle());
                while at < values.len() {
                    let end = (at + sizes.next().unwrap()).min(values.len());
                    if end - at == 1 {
                        sections.add_one(values[at], counts[at], output)?;
                    } else {
                        sections.add(&values[at..end], &counts[at..end], output)?;
                    }
                    at = end;
                }
                let tally = sections.finish(output)?.unwrap();
                let expected = counts.iter().map(|&count| (count, 1));
                assert_eq!(tally.finish(), Histogram::from_rows(expected));
                Ok(())
            })
        };
        let expected = write(&[40_000]);
        assert_eq!(read(&expected).unwrap().len(), 40_000);
        for sizes in [&[1][..], &[255, 1, 2], &[256], &[257], &[1000, 1, 5000]] {
            assert!(write(sizes) == expected, "{sizes:?}");
        }
    }

    #[test]
    fn preserves_full_width_keys_and_maximum_counts() {
        for k in [1, 31, 32, 33, 40, 48, 63, 64, 65, 96, 97, 128, 129] {
            let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
            counter.add_record(&vec![b'T'; k]).unwrap();
            counter.counts.set_counts(u64::MAX);
            let mut bytes = Vec::new();
            let summary = counter.write_binary(&mut bytes).unwrap();
            assert_eq!(summary.histogram.rows(), [(u64::MAX, 1)]);
            assert_eq!(summary.histogram.total(), u128::from(u64::MAX));
            let loaded = Counter::read_binary(bytes.as_slice()).unwrap();
            assert_eq!(
                loaded.counts().collect::<Vec<_>>(),
                [(vec![b'T'; k], u64::MAX)]
            );
        }
    }

    #[test]
    fn long_keys_close_sections_before_they_are_full() {
        let k = 4 * SECTION_KEY_BYTES / 3;
        let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
        counter.add_record(&random_sequence(k + 9, 17)).unwrap();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let entries: HashMap<_, _> = read(&bytes).unwrap().into_iter().collect();
        assert_eq!(entries, counter.counts().collect());
    }

    #[test]
    fn empty_databases_need_no_key_allocation() {
        for k in [1, 33, usize::MAX] {
            let counter = Counter::new(k, StrandMode::Canonical).unwrap();
            let mut bytes = Vec::new();
            counter.write_binary(&mut bytes).unwrap();
            assert_eq!(bytes.len(), HEADER_BYTES + SECTION_HEADER + 32 + END_BYTES);
            assert!(Counter::read_binary(bytes.as_slice()).unwrap().is_empty());
        }
    }

    #[test]
    fn filters_are_recorded_and_the_histogram_is_of_all_kmers() {
        for k in [9, 40] {
            let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
            for times in 1..=5 {
                for _ in 0..times {
                    counter.add_record(&random_sequence(200, times)).unwrap();
                }
            }
            let filter = CountFilter::between(2, 4);
            let expected = counter.counts_filtered(filter).collect::<HashMap<_, _>>();
            let (mut plain, mut sorted) = (Vec::new(), Vec::new());
            let written = counter.write_binary_filtered(filter, &mut plain).unwrap();
            let histogram = counter.histogram();
            counter.write_binary_sorted(filter, &mut sorted).unwrap();
            for bytes in [plain, sorted] {
                let summary = DatabaseInfo::read_through(bytes.as_slice()).unwrap().summary;
                assert_eq!(summary, written);
                assert_eq!(summary.filter, filter);
                assert_eq!(summary.histogram, histogram);
                assert_eq!(summary.entries, expected.len() as u64);
                let entries: HashMap<_, _> = read(&bytes).unwrap().into_iter().collect();
                assert_eq!(entries, expected);
            }
        }
    }

    #[test]
    fn handles_short_reads_interruptions_and_io_failures() {
        struct ShortRead<R>(R);
        impl<R: Read> Read for ShortRead<R> {
            fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
                let len = bytes.len().min(1);
                self.0.read(&mut bytes[..len])
            }
        }
        struct InterruptedOnce<R> {
            inner: R,
            interrupted: bool,
        }
        impl<R: Read> Read for InterruptedOnce<R> {
            fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
                if !self.interrupted {
                    self.interrupted = true;
                    return Err(io::ErrorKind::Interrupted.into());
                }
                self.inner.read(bytes)
            }
        }
        struct FailingRead;
        impl Read for FailingRead {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::other("injected read failure"))
            }
        }
        let bytes = of_values(header(3, false, KMER, true), &[&[6]]);
        let loaded = Counter::read_binary(InterruptedOnce {
            inner: ShortRead(bytes.as_slice()),
            interrupted: false,
        })
        .unwrap();
        assert_eq!(loaded.counts().collect::<Vec<_>>(), [(b"ACG".to_vec(), 1)]);
        // Fail after a complete database: an I/O error must not look like EOF.
        let error = Counter::read_binary(Cursor::new(&bytes).chain(FailingRead))
            .err()
            .unwrap();
        assert_eq!(error.kind(), io::ErrorKind::Other);
    }

    #[test]
    fn binary_writing_handles_short_writes_and_errors_without_flushing() {
        struct Writer {
            bytes: Vec<u8>,
            remaining: usize,
        }
        impl Write for Writer {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                if self.remaining == 0 {
                    return Err(io::Error::other("injected write failure"));
                }
                let len = bytes.len().min(2).min(self.remaining);
                self.bytes.extend_from_slice(&bytes[..len]);
                self.remaining -= len;
                Ok(len)
            }
            fn flush(&mut self) -> io::Result<()> {
                panic!("caller owns flushing")
            }
        }
        for k in [3, 33] {
            let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
            counter.add_record(&vec![b'T'; k]).unwrap();
            let mut expected = Vec::new();
            counter.write_binary(&mut expected).unwrap();
            for limit in [0, 2, 40, expected.len() - 1, expected.len()] {
                let mut writer = Writer {
                    bytes: Vec::new(),
                    remaining: limit,
                };
                let result = counter.write_binary(&mut writer);
                assert_eq!(result.is_ok(), limit == expected.len());
                assert_eq!(writer.bytes, expected[..limit]);
            }
        }
    }
}
