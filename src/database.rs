//! merkat database format, version 4. All integers are little-endian.
//!
//! A database is made to be looked things up in without reading the rest of
//! it ([`crate::Database`]), and also to be read from start to end, through a
//! pipe for instance ([`DatabaseReader`], [`crate::Dump`]).
//!
//! # Values, bins and groups
//!
//! Every key has a **value** of `V` bits, a hash that spreads evenly:
//!
//! - For k <= 32, `V = 2k`, and the value is a permutation of the key, which is
//!   the base-4 integer with A=0, C=1, G=2, T=3 and the first base most
//!   significant. The key is recovered from it and not stored. With `s =
//!   ceil(V / 2)` and arithmetic modulo `2^V`:
//!
//!   ```text
//!   x = key ^ 0x6b626f6c74207632;  x ^= x >> s;  x *= 0xbf58476d1ce4e5b9;
//!   x ^= x >> s;  x *= 0x94d049bb133111eb;  value = x ^ (x >> s)
//!   ```
//! - For k from 33 to 128, `V = 64`. The value is the same permutation of the
//!   lowest 64 bits of the key, xored before with a hash of the bits above
//!   them (`crate::table_wide`). Those bits are stored beside the value, in
//!   `ceil((2k - 64) / 8)` bytes.
//! - For longer keys, `V = 64`, the value is a hash of the whole key
//!   ([`hash_whole`]), and the whole key is stored, in `ceil(k / 4)` bytes.
//!
//! K-mers are divided into **bins**, by the top bits of their values, or by
//! their minimizer (k <= 256; `crate::superkmer`), as they are counted. A bin
//! that was counted in several **passes** has as many groups, each of the
//! values that leave some remainder modulo the number of passes; others have
//! one. Within a **group**, values are less the least of the bin, and the
//! range they have is cut into **blocks** of `2^shift` values each, as many as
//! there have to be for 112 to 224 records in each, on average (fewer of k >
//! 128, if those would take more than 64 KiB). So which block a value is in
//! follows from the value. A block stores its records as `src/block.rs`
//! describes. 64 blocks, one after the other, are a **section**; of k > 128
//! each is one.
//!
//! # The file
//!
//! The header has 32 bytes: magic `MERKATDB` (8 bytes), version (u16, 4),
//! flags (u8: bit 0 = canonical), how bins are made (u8: 0 = by minimizer, 1 =
//! by the top bits of values), a checksum of the header (u32), k (u64), the
//! number of bins (u32, a power of two), and zeros (4 bytes).
//!
//! After it come parts, of a header of 32 bytes and a multiple of eight bytes
//! of contents. The header of a part is:
//!
//! | bytes | |
//! |---|---|
//! | 4 | bytes of contents |
//! | 4 | records |
//! | 4 | bin |
//! | 2 | pass |
//! | 2 | passes of the bin |
//! | 4 | for a section, its number in its group |
//! | 1 | kind: 0 = section, 1 = directory, 2 = index, 3 = footer |
//! | 1 | `shift` of the group |
//! | 2 | zeros |
//! | 8 | a checksum of these 24 bytes and the contents |
//!
//! What does not apply is zero. Sections can be read, checked and decoded
//! independently of each other, or skipped. Those without records are left
//! out, as are blocks in a section.
//!
//! After the sections of a group follows its **directory**, four bytes for
//! every block of the group: where it ends in the contents of its section, in
//! units of eight bytes (u16), and its number of records (u16). A block without
//! records ends where the one before it does. (Of k > 128 it ends where its
//! section does, and the former is zero.)
//!
//! The **index** is after all groups: the number of groups and that of sections
//! (u64 each); for every bin, its first group and its number of passes (u32
//! each; no passes if it has no records); for every group, where the contents
//! of its directory are in the file (u64, zero if it has no records) and its
//! first section and `shift` (u64, the latter in the top byte); and for every
//! section, where its contents are in the file, in units of eight bytes, and
//! their length in the same (u64, the latter in the low 17 bits, all ones if it
//! does not fit; zero if it has no records).
//!
//! The **footer** has the number of records in the database (u64), the smallest
//! and largest count it may hold (u64 each; k-mers with others were left out),
//! and the histogram of all k-mers that were counted, including those: the
//! number of rows (u64), and for each, by ascending count, the count less that
//! of the row before and the number of k-mers that have it, both as LEB128
//! varints; then zeros.
//!
//! The **end** has 24 bytes: the bytes of the index and of the footer, with
//! their headers (u64 each), and the magic `MRKT_END`. Nothing follows it. A
//! database without it is incomplete.
//!
//! The checksum of a part is made of its contents, as little-endian words `w`
//! padded with zeros to a multiple of eight of them, and of the first three
//! words `t` of its header, with all arithmetic modulo 2^64:
//!
//! ```text
//! h[0..8] = 1..=8
//! for every w:  h[i % 8] = rotl(h[i % 8] ^ w, 29) * 0x9e3779b97f4a7c15
//! sum = 0
//! for every t, then every h:  sum = rotl(sum ^ it, 29) * 0x9e3779b97f4a7c15
//! checksum = sum ^ (sum >> 32)
//! ```
//!
//! That of the header of the file is the low half of the checksum of its
//! bytes, with zeros in its place, as contents, where `t` are zeros.

use std::borrow::Borrow;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};

use crate::histogram::Histogram;
use crate::table::{self, Mixer};
use crate::{CountFilter, StrandMode, invalid};

mod read;
#[cfg(test)]
pub(crate) mod tests;
mod write;

pub use read::DatabaseReader;
pub(crate) use read::{Decoded, Section, Sections};
pub(crate) use write::{
    DatabaseWriter, Group, Records, SectionWriter, compare, value_bin_bits,
};

pub(crate) const MAGIC: &[u8; 8] = b"MERKATDB";
const END_MAGIC: &[u8; 8] = b"MRKT_END";
/// The version of the format that is written, and the only one read.
pub const VERSION: u16 = 4;
pub(crate) const HEADER_BYTES: usize = 32;
pub(crate) const PART_HEADER: usize = 32;
const END_BYTES: usize = 24;
/// Bits of an entry of the index that hold the length of a section.
pub(crate) const LENGTH_BITS: u32 = 17;
pub(crate) const LONG: u64 = (1 << LENGTH_BITS) - 1;
/// Bytes of a section of several blocks, at most, so that where they end can be
/// said.
const MAX_SECTION: usize = 8 * u16::MAX as usize;
const FLAG_CANONICAL: u8 = 1 << 0;

pub(crate) fn damaged() -> io::Error {
    invalid("damaged database")
}

/// The checksum of contents with that header; see the module documentation.
fn checksum(header: &[u8; 24], contents: &[u8]) -> u64 {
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
    let (whole, rest) = contents.as_chunks::<64>();
    whole.iter().for_each(&mut add);
    if !rest.is_empty() {
        let mut last = [0; 64];
        last[..rest.len()].copy_from_slice(rest);
        add(&last);
    }
    let header = header
        .as_chunks::<8>()
        .0
        .iter()
        .map(|word| u64::from_le_bytes(*word));
    let sum = header.chain(sums).fold(0, mix);
    sum ^ (sum >> 32)
}

/// What a part of a database holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Section,
    Directory,
    Index,
    Footer,
}

/// The header of a part.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PartHeader {
    pub(crate) bytes: u32,
    pub(crate) records: u32,
    pub(crate) bin: u32,
    pub(crate) pass: u16,
    pub(crate) passes: u16,
    pub(crate) number: u32,
    pub(crate) kind: Kind,
    pub(crate) shift: u8,
    checksum: u64,
}

impl PartHeader {
    /// The header of a part of this kind, and nothing more to say of it.
    fn of(kind: Kind) -> Self {
        Self {
            bytes: 0,
            records: 0,
            bin: 0,
            pass: 0,
            passes: 0,
            number: 0,
            kind,
            shift: 0,
            checksum: 0,
        }
    }

    fn first_bytes(&self) -> [u8; 24] {
        let mut header = [0; 24];
        header[..4].copy_from_slice(&self.bytes.to_le_bytes());
        header[4..8].copy_from_slice(&self.records.to_le_bytes());
        header[8..12].copy_from_slice(&self.bin.to_le_bytes());
        header[12..14].copy_from_slice(&self.pass.to_le_bytes());
        header[14..16].copy_from_slice(&self.passes.to_le_bytes());
        header[16..20].copy_from_slice(&self.number.to_le_bytes());
        header[20] = self.kind as u8;
        header[21] = self.shift;
        header
    }

    /// The bytes of the header of these contents.
    fn to_bytes(mut self, contents: &[u8]) -> io::Result<[u8; PART_HEADER]> {
        debug_assert!(contents.len().is_multiple_of(8));
        self.bytes =
            u32::try_from(contents.len()).map_err(|_| invalid("database part too long"))?;
        let mut header = [0; PART_HEADER];
        let first = self.first_bytes();
        header[..24].copy_from_slice(&first);
        header[24..].copy_from_slice(&checksum(&first, contents).to_le_bytes());
        Ok(header)
    }

    pub(crate) fn read(header: &[u8; PART_HEADER]) -> io::Result<Self> {
        let four = |at: usize| u32::from_le_bytes(header[at..at + 4].try_into().unwrap());
        let two = |at: usize| u16::from_le_bytes(header[at..at + 2].try_into().unwrap());
        let kind = match header[20] {
            0 => Kind::Section,
            1 => Kind::Directory,
            2 => Kind::Index,
            3 => Kind::Footer,
            _ => return Err(invalid("damaged database part")),
        };
        let part = Self {
            bytes: four(0),
            records: four(4),
            bin: four(8),
            pass: two(12),
            passes: two(14),
            number: four(16),
            kind,
            shift: header[21],
            checksum: u64::from_le_bytes(header[24..].try_into().unwrap()),
        };
        let valid = header[22..24] == [0, 0]
            && part.bytes.is_multiple_of(8)
            && part.shift <= 64
            && (kind == Kind::Section) == (part.records > 0);
        valid
            .then_some(part)
            .ok_or_else(|| invalid("damaged database part"))
    }

    /// Whether these are the contents it is the header of.
    pub(crate) fn check(&self, contents: &[u8]) -> io::Result<()> {
        if checksum(&self.first_bytes(), contents) == self.checksum {
            Ok(())
        } else {
            Err(invalid("damaged database part"))
        }
    }
}

/// How k-mers are divided into bins.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Binning {
    Minimizer,
    Value,
}

/// How a key is stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Keys {
    /// k <= 32: the value is all there is.
    Packed,
    /// k <= 128: the bits above the lowest 64 are beside the value.
    Wide,
    /// The whole key is beside the value.
    Whole,
}

/// What a merkat database holds, as its header says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DatabaseHeader {
    pub k: usize,
    pub strand: StrandMode,
    pub(crate) binning: Binning,
    pub(crate) bins: u32,
}

impl DatabaseHeader {
    fn to_bytes(self) -> [u8; HEADER_BYTES] {
        let mut header = [0; HEADER_BYTES];
        header[..8].copy_from_slice(MAGIC);
        header[8..10].copy_from_slice(&VERSION.to_le_bytes());
        let canonical = self.strand == StrandMode::Canonical;
        header[10] = if canonical { FLAG_CANONICAL } else { 0 };
        header[11] = self.binning as u8;
        header[16..24].copy_from_slice(&(self.k as u64).to_le_bytes());
        header[24..28].copy_from_slice(&self.bins.to_le_bytes());
        let checksum = checksum(&[0; 24], &header) as u32;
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
            return Err(invalid("expected a merkat database"));
        }
        if u16::from_le_bytes([bytes[8], bytes[9]]) != VERSION {
            return Err(invalid("database of another version of merkat"));
        }
        reader.read_exact(&mut bytes[10..])?;
        let mut unchecked = bytes;
        unchecked[12..16].fill(0);
        if bytes[12..16] != (checksum(&[0; 24], &unchecked) as u32).to_le_bytes() {
            return Err(invalid("damaged database header"));
        }
        let k = usize::try_from(u64::from_le_bytes(bytes[16..24].try_into().unwrap()))
            .map_err(|_| invalid("database k does not fit this platform"))?;
        let header = Self {
            k,
            strand: if bytes[10] == FLAG_CANONICAL {
                StrandMode::Canonical
            } else {
                StrandMode::Forward
            },
            binning: if bytes[11] == Binning::Minimizer as u8 {
                Binning::Minimizer
            } else {
                Binning::Value
            },
            bins: u32::from_le_bytes(bytes[24..28].try_into().unwrap()),
        };
        // (What comes back as it was read has nothing else in it.)
        let bins = match header.binning {
            Binning::Minimizer => {
                k <= crate::superkmer::MAX_K && header.bins as usize == crate::superkmer::BINS
            }
            Binning::Value => {
                header.bins.is_power_of_two()
                    && header.bins <= 1 << 16
                    && k > 0
                    && header.bins.trailing_zeros() < header.value_bits()
            }
        };
        if k == 0 || !bins || header.to_bytes() != bytes {
            return Err(invalid("unsupported kind of database"));
        }
        Ok(header)
    }

    pub(crate) fn keys(&self) -> Keys {
        match self.k {
            ..=32 => Keys::Packed,
            33..=128 => Keys::Wide,
            _ => Keys::Whole,
        }
    }

    pub(crate) fn value_bits(&self) -> u32 {
        table::key_bits(self.k.clamp(1, 32))
    }

    /// Bytes of a key beside its value.
    pub(crate) fn extra(&self) -> usize {
        match self.keys() {
            Keys::Packed => 0,
            Keys::Wide => (2 * self.k - 64).div_ceil(8),
            Keys::Whole => self.k.div_ceil(4),
        }
    }

    /// Blocks of a section, as a power of two.
    pub(crate) fn section_bits(&self) -> u32 {
        match self.keys() {
            Keys::Packed | Keys::Wide => 6,
            Keys::Whole => 0,
        }
    }

    /// Bits of the values of a bin less its least.
    pub(crate) fn bin_bits(&self) -> u32 {
        match self.binning {
            Binning::Minimizer => self.value_bits(),
            Binning::Value => self.value_bits() - self.bins.trailing_zeros(),
        }
    }

    /// The least value a bin may have.
    pub(crate) fn base(&self, bin: u32) -> u64 {
        match self.binning {
            Binning::Minimizer => 0,
            Binning::Value if self.bins == 1 => 0,
            Binning::Value => u64::from(bin) << self.bin_bits(),
        }
    }

    /// The permutation that makes the values of keys of k <= 32.
    pub(crate) fn mixer(&self) -> Mixer {
        Mixer::new(self.value_bits(), table::SEED)
    }
}

/// The value of a key of k > 128, of which these are the bytes: two bits a
/// base, the last base lowest in the first byte.
pub(crate) fn hash_whole(key: &[u8]) -> u64 {
    let mut hash = key.len() as u64;
    for part in key.chunks(8) {
        let mut word = [0; 8];
        word[..part.len()].copy_from_slice(part);
        hash = (hash ^ u64::from_le_bytes(word))
            .rotate_left(29)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
    table::Mixer::new(64, table::SEED).mix(hash)
}

/// Append the uppercase DNA `key` as the bytes of a whole key.
pub(crate) fn pack_bases(key: &[u8], packed: &mut Vec<u8>) {
    let start = packed.len();
    packed.resize(start + key.len().div_ceil(4), 0);
    let packed = &mut packed[start..];
    for (index, base) in key.iter().rev().enumerate() {
        let value = crate::DNA_BASES[*base as usize];
        packed[index / 4] |= value << (2 * (index % 4));
    }
}

/// Write the bases of a whole key.
pub(crate) fn unpack_bases(key: &[u8], bases: &mut [u8]) {
    /// The four bases of every byte, of which the lowest bits are the last.
    const FOUR: [[u8; 4]; 256] = {
        let mut four = [[0; 4]; 256];
        let mut at = 0;
        while at < 4 * 256 {
            four[at / 4][at % 4] = b"ACGT"[((at / 4) >> (6 - 2 * (at % 4))) & 3];
            at += 1;
        }
        four
    };
    // From the last; the first byte may have fewer.
    let (first, fours) = bases.as_rchunks_mut();
    let mut key = key.iter().map(|&byte| FOUR[usize::from(byte)]);
    for (bases, four) in fours.iter_mut().rev().zip(&mut key) {
        *bases = four;
    }
    if let Some(four) = key.next() {
        first.copy_from_slice(&four[4 - first.len()..]);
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
        let mut bytes = Vec::with_capacity(40 + 8 * rows.len());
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
        bytes.resize(bytes.len().next_multiple_of(8), 0);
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
        if rest.len() > 7 || rest.iter().any(|&byte| byte != 0) {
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

/// What a database holds, by its header and its footer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DatabaseInfo {
    pub header: DatabaseHeader,
    pub summary: Summary,
}

/// A file that is read from a position of its own, so that others may read it
/// at the same time.
pub struct Positioned<F> {
    file: F,
    at: u64,
}

impl<F: Borrow<File>> Positioned<F> {
    /// From the start of the file on.
    pub(crate) fn new(file: F) -> Self {
        Self { file, at: 0 }
    }

    /// Read exactly these bytes.
    pub(crate) fn read_exact_at(file: F, bytes: &mut [u8], at: u64) -> io::Result<()> {
        Self { file, at }.read_exact(bytes)
    }
}

impl<F: Borrow<File>> Read for Positioned<F> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let read = crate::pargz::read_at(self.file.borrow(), bytes, self.at)?;
        self.at += read as u64;
        Ok(read)
    }
}

impl<F: Borrow<File>> Seek for Positioned<F> {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let at = match to {
            SeekFrom::Start(at) => Some(at),
            SeekFrom::Current(by) => self.at.checked_add_signed(by),
            SeekFrom::End(by) => self.file.borrow().metadata()?.len().checked_add_signed(by),
        };
        self.at = at.ok_or_else(|| invalid("before the start of the file"))?;
        Ok(self.at)
    }
}

/// The parts of a database after its sections and directories.
pub(crate) struct Tail {
    pub(crate) info: DatabaseInfo,
    /// Where the index starts, and its contents, if wanted.
    pub(crate) index_at: u64,
    pub(crate) index: Vec<u8>,
}

impl DatabaseInfo {
    /// Read the header and the footer of a database, and nothing between them.
    pub fn read(reader: &mut (impl Read + Seek)) -> io::Result<Self> {
        Ok(Tail::read(reader, false)?.info)
    }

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
        let summary = sections.into_summary().expect("the footer has been read");
        Ok(Self { header, summary })
    }
}

impl Tail {
    /// Read the header, the footer, and the index if it is wanted.
    pub(crate) fn read(reader: &mut (impl Read + Seek), with_index: bool) -> io::Result<Self> {
        reader.rewind()?;
        let header = DatabaseHeader::read(reader)?;
        let incomplete = || invalid("incomplete database");
        let length = reader.seek(SeekFrom::End(0))?;
        let parts = length
            .checked_sub((HEADER_BYTES + END_BYTES) as u64)
            .ok_or_else(incomplete)?;
        reader.seek(SeekFrom::End(-(END_BYTES as i64)))?;
        let mut end = [0; END_BYTES];
        reader.read_exact(&mut end)?;
        let index = u64::from_le_bytes(end[..8].try_into().unwrap());
        let footer = u64::from_le_bytes(end[8..16].try_into().unwrap());
        let both = index.checked_add(footer).filter(|&both| both <= parts);
        if &end[16..] != END_MAGIC || both.is_none() {
            return Err(incomplete());
        }
        let mut part = |at: u64, length: u64, kind: Kind, wanted: bool| {
            reader.seek(SeekFrom::Start(at))?;
            let mut head = [0; PART_HEADER];
            reader.read_exact(&mut head)?;
            let head = PartHeader::read(&head)?;
            if head.kind != kind || u64::from(head.bytes) + PART_HEADER as u64 != length {
                return Err(incomplete());
            }
            let mut contents = Vec::new();
            if wanted {
                contents
                    .try_reserve_exact(head.bytes as usize)
                    .map_err(io::Error::other)?;
                contents.resize(head.bytes as usize, 0);
                reader.read_exact(&mut contents)?;
                head.check(&contents)?;
            }
            Ok(contents)
        };
        let footer_at = length - END_BYTES as u64 - footer;
        let summary = Summary::from_bytes(&part(footer_at, footer, Kind::Footer, true)?)?;
        let index_at = footer_at - index;
        let index = part(index_at, index, Kind::Index, with_index)?;
        Ok(Self {
            info: DatabaseInfo { header, summary },
            index_at,
            index,
        })
    }
}
