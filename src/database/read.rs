//! Reading databases from start to end.

use std::io::{self, Read, Write};

use super::{
    DatabaseHeader, END_BYTES, END_MAGIC, Keys, Kind, PART_HEADER, PartHeader, Summary,
    hash_whole, unpack_bases,
};
use crate::block::{Block, MAX_RECORDS, SLACK};
use crate::simd::vectorized;
use crate::sink::{Output, push_row};
use crate::table::{Mixer, PackedCounts};
use crate::table_wide::{HighKey, PackedCountsWide, unmix_lo};
use crate::{Counter, Counts, decode_packed32, dispatch_wide, invalid};

/// Reads the sections of a database one after the other.
pub(crate) struct Sections<R> {
    reader: R,
    pub(crate) header: DatabaseHeader,
    /// The header of the part that comes next.
    next: PartHeader,
    /// Records of the sections so far, and the bytes of the index.
    records: u64,
    index: u64,
    summary: Option<Summary>,
}

impl<R: Read> Sections<R> {
    /// Read and validate the header.
    pub(crate) fn new(mut reader: R) -> io::Result<Self> {
        let header = DatabaseHeader::read(&mut reader)?;
        let mut next = [0; PART_HEADER];
        reader.read_exact(&mut next)?;
        Ok(Self {
            reader,
            header,
            next: PartHeader::read(&next)?,
            records: 0,
            index: 0,
            summary: None,
        })
    }

    /// Append the contents of the next section to `bytes`, followed by at least
    /// [`SLACK`] more, and return its header; or read the footer, and return
    /// `None`. The checksum of the section is not verified.
    pub(crate) fn next(&mut self, bytes: &mut Vec<u8>) -> io::Result<Option<PartHeader>> {
        while self.summary.is_none() {
            let part = self.next;
            if part.kind == Kind::Footer {
                self.finish()?;
                break;
            }
            // A part is always followed by the header of another, and they
            // are read at once.
            let start = bytes.len();
            let length = part.bytes as usize;
            self.read(bytes, length + PART_HEADER)?;
            let (contents, next) = bytes[start..].split_at(length);
            self.next = PartHeader::read(next.try_into().expect("as much as was read"))?;
            let follows = match part.kind {
                Kind::Section => {
                    self.records = self
                        .records
                        .checked_add(u64::from(part.records))
                        .ok_or_else(|| invalid("too many database records"))?;
                    return Ok(Some(part));
                }
                Kind::Index => {
                    self.index = (length + PART_HEADER) as u64;
                    self.next.kind == Kind::Footer
                }
                _ => self.next.kind != Kind::Footer,
            };
            part.check(contents)?;
            if !follows {
                return Err(invalid("parts of database out of order"));
            }
            bytes.truncate(start);
        }
        Ok(None)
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
        let (contents, end) = bytes.split_at(length);
        footer.check(contents)?;
        let whole = (PART_HEADER + length) as u64;
        if self.index == 0
            || end[..8] != self.index.to_le_bytes()
            || end[8..16] != whole.to_le_bytes()
            || &end[16..] != END_MAGIC
        {
            return Err(invalid("invalid end of database"));
        }
        let summary = Summary::from_bytes(contents)?;
        if summary.entries != self.records {
            return Err(invalid(
                "database has another number of records than it says",
            ));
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

    pub(crate) fn into_summary(self) -> Option<Summary> {
        self.summary
    }
}

/// A section that has been read whole.
pub(crate) struct Section<'a> {
    /// Its contents, and at least [`SLACK`] bytes more.
    bytes: &'a [u8],
    header: PartHeader,
    bits: u32,
    base: u64,
    extra: usize,
    /// How many blocks there may be.
    blocks: usize,
    /// How far it has been read, and the block and records up to there.
    at: usize,
    after: usize,
    records: u32,
}

impl<'a> Section<'a> {
    /// The section with that header, which these bytes start with, of a
    /// database.
    pub(crate) fn new(
        database: &DatabaseHeader,
        header: PartHeader,
        bytes: &'a [u8],
    ) -> io::Result<Self> {
        let length = header.bytes as usize;
        assert!(bytes.len() >= length + SLACK);
        let bits = u32::from(header.shift);
        // The section's first block, and that number of values.
        let first = u64::from(header.number) << database.section_bits();
        let group = database.bin_bits().checked_sub(bits);
        let blocks = group.map_or(0, |bits| (1_u128 << bits).saturating_sub(first.into()));
        if header.bin >= database.bins || blocks == 0 {
            return Err(invalid("database section of no bin"));
        }
        Ok(Self {
            bytes: &bytes[..length + SLACK],
            header,
            bits,
            base: database.base(header.bin) + (u128::from(first) << bits) as u64,
            extra: database.extra(),
            blocks: blocks.min(1 << database.section_bits()) as usize,
            at: 0,
            after: 0,
            records: 0,
        })
    }

    /// The next block, and the least value it may have.
    #[inline(always)]
    pub(crate) fn next(&mut self) -> io::Result<Option<(Block<'a>, u64)>> {
        let length = self.header.bytes as usize;
        if self.at == length {
            return if self.records == self.header.records {
                Ok(None)
            } else {
                Err(invalid(
                    "section has another number of records than it says",
                ))
            };
        }
        let block = Block::new(&self.bytes[self.at..], self.bits, self.extra)
            .filter(|block| {
                let end = self.at + block.length();
                let number = block.number();
                end <= length && (self.after..self.blocks).contains(&number)
            })
            .ok_or_else(|| invalid("invalid block in database section"))?;
        self.at += block.length();
        self.after = block.number() + 1;
        self.records = self.records.wrapping_add(block.records() as u32);
        let above = (block.number() as u64) << (self.bits / 2) << (self.bits - self.bits / 2);
        Ok(Some((block, self.base.wrapping_add(above))))
    }
}

/// Decoded records of a block.
pub(crate) struct Decoded {
    pub(crate) values: [u64; MAX_RECORDS],
    pub(crate) counts: [u64; MAX_RECORDS],
}

impl Default for Box<Decoded> {
    fn default() -> Self {
        Self::new(Decoded {
            values: [0; MAX_RECORDS],
            counts: [0; MAX_RECORDS],
        })
    }
}

impl Decoded {
    /// Decode a block, and return how many records it has.
    #[inline(always)]
    pub(crate) fn decode(&mut self, block: &Block<'_>, base: u64) -> io::Result<usize> {
        vectorized!(_simd => self.decode_with(block, base))
    }

    #[inline(always)]
    fn decode_with(&mut self, block: &Block<'_>, base: u64) -> io::Result<usize> {
        let n = block
            .values(base, &mut self.values)
            .ok_or_else(|| invalid("invalid keys in database section"))?;
        block
            .counts(&mut self.counts)
            .ok_or_else(|| invalid("invalid counts in database section"))?;
        Ok(n)
    }
}

/// A streaming database reader. Memory use is proportional to a section (some
/// 100 KB, or a block of k-mers if that is more), not the entry count.
pub struct DatabaseReader<R> {
    sections: Sections<R>,
    mixer: Mixer,
    /// The records of the current section, and how far they have been
    /// returned.
    values: Vec<u64>,
    counts: Vec<u64>,
    extra: Vec<u8>,
    position: usize,
    bytes: Vec<u8>,
    decoded: Box<Decoded>,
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
            values: Vec::new(),
            counts: Vec::new(),
            extra: Vec::new(),
            position: 0,
            bytes: Vec::new(),
            decoded: Box::default(),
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

    /// Decode the next section. Returns false at the end of the database.
    fn next_section(&mut self) -> io::Result<bool> {
        self.values.clear();
        self.counts.clear();
        self.extra.clear();
        self.position = 0;
        self.bytes.clear();
        let Some(header) = self.sections.next(&mut self.bytes)? else {
            return Ok(false);
        };
        header.check(&self.bytes[..header.bytes as usize])?;
        let mut section = Section::new(&self.sections.header, header, &self.bytes)?;
        while let Some((block, base)) = section.next()? {
            let n = self.decoded.decode(&block, base)?;
            self.values.extend_from_slice(&self.decoded.values[..n]);
            self.counts.extend_from_slice(&self.decoded.counts[..n]);
            self.extra.extend_from_slice(block.extra());
        }
        Ok(true)
    }

    /// Read the next record. Returns false only after checking the footer and
    /// that nothing follows.
    fn advance(&mut self) -> io::Result<bool> {
        self.position += 1;
        if self.position < self.values.len() {
            return Ok(true);
        }
        self.next_section()
    }

    /// The bytes that the current record has beside its value.
    fn extra(&self) -> &[u8] {
        let size = self.sections.header.extra();
        &self.extra[self.position * size..][..size]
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
        let mut sequence = std::mem::take(&mut self.sequence);
        sequence.clear();
        match header.keys() {
            Keys::Packed => {
                sequence.extend_from_slice(&decode_packed32(self.packed_key(), header.k));
                sequence.truncate(header.k);
            }
            Keys::Wide => {
                sequence.resize(header.k, 0);
                let value = self.values[self.position];
                decode_wide(value, self.extra(), &mut sequence);
            }
            Keys::Whole => {
                let key = self.extra();
                let used = (header.k % 4) * 2;
                if used != 0 && key[key.len() - 1] >> used != 0 {
                    return Err(invalid("nonzero padding in database key"));
                }
                if hash_whole(key) != self.values[self.position] {
                    return Err(invalid("database key with the hash of another"));
                }
                sequence.resize(header.k, 0);
                unpack_bases(key, &mut sequence);
            }
        }
        self.sequence = sequence;
        if header.strand.is_canonical() {
            let reverse = self.sequence.iter().rev().map(|&base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            });
            if self.sequence.iter().copied().cmp(reverse).is_gt() {
                return Err(invalid("noncanonical key in canonical database"));
            }
        }
        Ok(Some((&self.sequence, self.counts[self.position])))
    }

    /// The current record's key, for k <= 32.
    fn packed_key(&self) -> u64 {
        self.mixer.unmix(self.values[self.position])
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
            push_row(key, count, &mut output)?;
        }
        output.finish().map(drop)
    }
}

/// Write the bases of a key of 33 to 128 bases, of which that is the value and
/// what is beside it.
fn decode_wide(value: u64, extra: &[u8], bases: &mut [u8]) {
    fn decode<H: HighKey>(value: u64, extra: &[u8], bases: &mut [u8]) {
        let hi = H::from_extra(extra);
        hi.decode_into(unmix_lo(hi, value), bases);
    }
    match bases.len() {
        ..=40 => decode::<u16>(value, extra, bases),
        41..=48 => decode::<u32>(value, extra, bases),
        49..=64 => decode::<u64>(value, extra, bases),
        65..=96 => decode::<[u64; 2]>(value, extra, bases),
        _ => decode::<[u64; 3]>(value, extra, bases),
    }
}

/// Insert the entries that are left of a database into `tables`: `key` is the
/// table of the entry just read and its key there, and `insert` puts entries
/// into a table, unless the table has one of them.
///
/// The entries of a table come one after the other where the database is in
/// the order of its values, which is that of the tables. They are held until
/// all are read, so that `insert` can make room for all of them first.
fn load<R: Read, T, K>(
    reader: &mut DatabaseReader<R>,
    tables: &mut T,
    key: impl Fn(&DatabaseReader<R>, &T) -> (usize, K),
    insert: impl Fn(&mut T, usize, &[(K, u64)]) -> Result<bool, crate::Error>,
) -> io::Result<()> {
    let (mut table, mut held) = (0, Vec::new());
    loop {
        let count = reader.next_entry()?.map(|(_, count)| count);
        let next = count.map(|count| (key(reader, tables), count));
        if next.as_ref().is_none_or(|((to, _), _)| *to != table) {
            if !insert(tables, table, &held)? {
                return Err(invalid("duplicate key in database"));
            }
            held.clear();
        }
        let Some(((to, key), count)) = next else {
            return Ok(());
        };
        table = to;
        held.push((key, count));
    }
}

/// The table of the current entry of a database of k from 33 to 256, and its
/// key there.
fn wide_key<R: Read, H: HighKey>(
    reader: &DatabaseReader<R>,
    tables: &PackedCountsWide<H>,
) -> (usize, (u64, H)) {
    let (hi, lo) = if reader.sections.header.keys() == Keys::Whole {
        // The bytes of the key are those of its words, the lowest first.
        let mut words = [0; 8];
        for (word, bytes) in words.iter_mut().zip(reader.extra().chunks(8)) {
            let mut le = [0; 8];
            le[..bytes.len()].copy_from_slice(bytes);
            *word = u64::from_le_bytes(le);
        }
        H::of_words(&words)
    } else {
        let hi = H::from_extra(reader.extra());
        (hi, unmix_lo(hi, reader.values[reader.position]))
    };
    let (table, l_rem) = tables.route(hi, lo);
    (table, (l_rem, hi))
}

impl Counter {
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
        let mut counter = Self::new(header.k, header.strand)?;
        match &mut counter.counts {
            Counts::Packed(counts) => {
                let key = |reader: &DatabaseReader<R>, counts: &PackedCounts| {
                    counts.route(reader.packed_key())
                };
                load(&mut reader, counts, key, PackedCounts::insert_table)?;
            }
            Counts::Wide(counts) => {
                dispatch_wide!(counts, c => load(&mut reader, c, wide_key, PackedCountsWide::insert_table))?;
            }
            Counts::Bytes(counts) => {
                while let Some((key, count)) = reader.next_entry()? {
                    if !counts.insert_new(key, count)? {
                        return Err(invalid("duplicate key in database"));
                    }
                }
            }
        }
        counter.output_threads = threads;
        let summary = reader.summary().cloned();
        Ok((counter, summary.expect("the footer has been read")))
    }
}
