//! Writing databases.

use std::cmp::Ordering;
use std::io::{self, Write};

use super::{
    Binning, DatabaseHeader, END_MAGIC, HEADER_BYTES, Keys, Kind, LENGTH_BITS, LONG, MAX_SECTION,
    PART_HEADER, PartHeader, Summary, hash_whole, pack_bases,
};
use crate::block::{self, Encoder, MAX_RECORDS, TARGET_RECORDS, mask};
use crate::histogram::{Tallies, Tally};
use crate::simd::vectorized;
use crate::sink::{Output, write_ordered};
use crate::table::{self, PackedCounts};
use crate::sortcount::sort_updates;
use crate::table_wide::{HighKey, MAX_EXTRA, PackedCountsWide};
use crate::{ByteCounts, CountFilter, Counter, Counts, PACKED_PARTITION_BITS, dispatch_wide};

/// Bytes of a block, more or less, if its keys are long.
const BLOCK_BYTES: u64 = 64 * 1024;
/// Bits of values that say which part is the first, whose number of records
/// says how many there are.
const SAMPLE: u32 = 5;
/// Records for which a bin by the top bits of values is made.
const BIN_RECORDS: usize = 8 * 1024;

fn uneven() -> io::Error {
    io::Error::other("k-mers are too unevenly distributed for a database")
}

/// The records that a [`SectionWriter`] writes.
#[derive(Clone, Copy)]
pub(crate) struct Group {
    pub(crate) bin: u32,
    pub(crate) pass: u16,
    pub(crate) passes: u16,
    /// Their least value, and the bits that all have less that.
    pub(crate) base: u64,
    pub(crate) bits: u32,
    /// Bytes of a key beside its value.
    pub(crate) extra: usize,
    /// Blocks of a section, as a power of two.
    pub(crate) section_bits: u32,
    /// Records that are added one time are all those whose values agree in the
    /// bits above these, if they are the same every time.
    pub(crate) added_bits: u32,
}

impl Group {
    /// The records of a bin that was counted in one pass.
    pub(crate) fn of_bin(header: &DatabaseHeader, bin: u32) -> Self {
        Self {
            added_bits: 0,
            bin,
            pass: 0,
            passes: 1,
            base: header.base(bin),
            bits: header.bin_bits(),
            extra: header.extra(),
            section_bits: header.section_bits(),
        }
    }
}

/// Records of which the values ascend.
#[derive(Clone, Default)]
pub(crate) struct Records {
    pub(crate) values: Vec<u64>,
    pub(crate) counts: Vec<u64>,
    /// What every key has beside its value, the same number of bytes each.
    pub(crate) extra: Vec<u8>,
}

impl Records {
    pub(crate) fn len(&self) -> usize {
        self.values.len()
    }

    pub(crate) fn append(&mut self, values: &[u64], counts: &[u64], extra: &[u8]) {
        self.values.extend_from_slice(values);
        self.counts.extend_from_slice(counts);
        self.extra.extend_from_slice(extra);
    }

    /// Add the record of `from` at `index`, with keys of `size` bytes beside
    /// their values, and that count.
    #[inline(always)]
    pub(crate) fn push(&mut self, from: &Self, index: usize, size: usize, count: u64) {
        self.values.push(from.values[index]);
        self.counts.push(count);
        self.extra
            .extend_from_slice(&from.extra[index * size..][..size]);
    }

    pub(crate) fn clear(&mut self) {
        self.values.clear();
        self.counts.clear();
        self.extra.clear();
    }

    /// Have it be these entries, of keys with `size` bytes beside their
    /// values. Returns whether every value is greater than the one before.
    fn fill_wide<H: HighKey>(
        &mut self,
        size: usize,
        entries: impl ExactSizeIterator<Item = (u64, H, u64)>,
    ) -> bool {
        let n = entries.len();
        self.values.resize(n, 0);
        self.counts.resize(n, 0);
        // There is room for more than is kept of the last.
        self.extra.resize(n * size + MAX_EXTRA, 0);
        let (mut last, mut ascend) = (0, true);
        for (index, (value, hi, count)) in entries.enumerate() {
            ascend &= last < value || index == 0;
            last = value;
            self.values[index] = value;
            self.counts[index] = count;
            if let Some(extra) = self.extra[index * size..].first_chunk_mut() {
                *extra = hi.to_extra();
            }
        }
        self.extra.truncate(n * size);
        ascend
    }
}

/// How two keys compare: by their values, and then by what keys have beside
/// them, as a little-endian number for k <= 128, and by its bytes for longer k.
#[inline(always)]
pub(crate) fn compare(keys: Keys, size: usize, a: &Records, i: usize, b: &Records, j: usize) -> Ordering {
    a.values[i].cmp(&b.values[j]).then_with(|| {
        let (x, y) = (&a.extra[i * size..][..size], &b.extra[j * size..][..size]);
        match keys {
            Keys::Packed => Ordering::Equal,
            Keys::Wide => x.iter().rev().cmp(y.iter().rev()),
            Keys::Whole => x.cmp(y),
        }
    })
}

/// Writes the records of a group as sections and a directory, into the buffer
/// that is going to be written.
///
/// How many blocks there are has to be known before the first is written, and
/// depends on the number of records. As values are spread evenly, the first
/// part of their range says nearly how many that is.
pub(crate) struct SectionWriter {
    group: Group,
    encoder: Box<Encoder>,
    /// Records that have not been written: the first part, or a block that may
    /// not be complete.
    pending: Records,
    /// The bits of the values of a block, once they are known.
    shift: Option<u32>,
    directory: Vec<u32>,
    /// The open section, if there is one: where it starts in the buffer, its
    /// number and its records.
    start: usize,
    number: Option<usize>,
    records: u32,
    /// What the records' counts add up to, if that is wanted.
    tally: Option<Tally>,
}

impl SectionWriter {
    /// A writer of a group, which adds its counts to `tally`, if there is one.
    pub(crate) fn new(group: Group, tally: Option<Tally>) -> Self {
        Self {
            group,
            encoder: Encoder::new(),
            pending: Records::default(),
            shift: None,
            directory: Vec::new(),
            start: 0,
            number: None,
            records: 0,
            tally,
        }
    }

    /// Add records, whose values ascend, also from those added before.
    #[inline]
    pub(crate) fn add(
        &mut self,
        mut values: &[u64],
        mut counts: &[u64],
        mut extra: &[u8],
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        assert!(values.len() == counts.len() && extra.len() == values.len() * self.group.extra);
        let shift = match self.shift {
            Some(shift) => shift,
            None => {
                let part = match self.group.bits.checked_sub(SAMPLE) {
                    Some(bits) if bits < 64 => 1 << bits,
                    _ => u64::MAX,
                };
                let base = self.group.base;
                let within = values.partition_point(|value| value - base < part);
                let (first, rest) = values.split_at(within);
                let (first_counts, rest_counts) = counts.split_at(within);
                let (first_extra, rest_extra) = extra.split_at(within * self.group.extra);
                self.pending.append(first, first_counts, first_extra);
                if rest.is_empty() {
                    return Ok(());
                }
                (values, counts, extra) = (rest, rest_counts, rest_extra);
                let estimate = (self.pending.values.len() as u64) << SAMPLE;
                self.choose_shift(estimate, output)?
            }
        };
        let whole = self.group.added_bits >= shift;
        self.write(values, counts, extra, shift, whole, output)
    }

    /// Set the number of blocks for about that many records, and write those
    /// that have been waiting for it.
    fn choose_shift(&mut self, records: u64, output: &mut Output<'_>) -> io::Result<u32> {
        // Blocks of whole keys should not become too long to look for one, nor
        // sections of others longer than they may be, where there are some more
        // records than it seems or their counts are large.
        let room = BLOCK_BYTES.min((MAX_SECTION as u64 * 5 / 7) >> self.group.section_bits);
        let target = (room / (self.group.extra as u64 + 8)).clamp(1, TARGET_RECORDS);
        let blocks = records.div_ceil(target).max(1).next_power_of_two();
        let shift = self.group.bits - blocks.trailing_zeros().min(self.group.bits);
        self.shift = Some(shift);
        self.directory.clear();
        let pending = std::mem::take(&mut self.pending);
        self.write(
            &pending.values,
            &pending.counts,
            &pending.extra,
            shift,
            false,
            output,
        )?;
        Ok(shift)
    }

    #[inline(always)]
    fn block_of(&self, value: u64, shift: u32) -> usize {
        ((value - self.group.base) >> (shift / 2) >> (shift - shift / 2)) as usize
    }

    /// Write records, but not the last block, which may go on, unless it is
    /// known to be `whole`.
    fn write(
        &mut self,
        mut values: &[u64],
        mut counts: &[u64],
        mut extra: &[u8],
        shift: u32,
        whole: bool,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let size = self.group.extra;
        let mut expected = TARGET_RECORDS as usize;
        while let Some(&first) = values.first() {
            let block = self.block_of(first, shift);
            let last = first | mask(shift);
            let end = end_of_block(values, last, expected);
            expected = end;
            let (block_values, block_counts) = (&values[..end], &counts[..end]);
            let block_extra = &extra[..end * size];
            (values, counts, extra) = (&values[end..], &counts[end..], &extra[end * size..]);
            let begun = self
                .pending
                .values
                .first()
                .map(|&value| self.block_of(value, shift));
            if begun.is_some_and(|begun| begun != block) {
                self.flush(shift, output)?;
            }
            if self.pending.values.is_empty() && (whole || !values.is_empty()) {
                // All of it is here.
                self.block(
                    block,
                    block_values,
                    block_counts,
                    block_extra,
                    shift,
                    output,
                )?;
                continue;
            }
            self.pending.append(block_values, block_counts, block_extra);
        }
        Ok(())
    }

    /// Write the block that has been waiting for more records.
    fn flush(&mut self, shift: u32, output: &mut Output<'_>) -> io::Result<()> {
        let Some(&first) = self.pending.values.first() else {
            return Ok(());
        };
        let mut pending = std::mem::take(&mut self.pending);
        let block = self.block_of(first, shift);
        self.block(
            block,
            &pending.values,
            &pending.counts,
            &pending.extra,
            shift,
            output,
        )?;
        pending.clear();
        self.pending = pending;
        Ok(())
    }

    fn block(
        &mut self,
        block: usize,
        values: &[u64],
        counts: &[u64],
        extra: &[u8],
        shift: u32,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let n = values.len();
        if n > MAX_RECORDS {
            return Err(uneven());
        }
        let section_bits = self.group.section_bits;
        let number = block >> section_bits;
        if self.number != Some(number) {
            self.close(output)?;
            self.directory.resize(number << section_bits, 0);
            let buffer = output.buffer();
            self.start = buffer.len();
            buffer.extend_from_slice(&[0; PART_HEADER]);
            self.encoder.restart();
            self.number = Some(number);
        }
        // Blocks in between have no records.
        let before = self.end_in_section(output);
        self.directory.resize(block, before);
        let records = block::Records {
            values,
            base: self.group.base + ((block as u64) << (shift / 2) << (shift - shift / 2)),
            bits: shift,
            counts,
            extra,
            number: (block - (number << section_bits)) as u8,
        };
        let buffer = output.buffer();
        let most = block::max_bytes(n, self.group.extra);
        buffer.reserve(most);
        let start = buffer.len();
        let spare = &mut buffer.spare_capacity_mut()[..most];
        let encoder = &mut self.encoder;
        let length = match &mut self.tally {
            Some(tally) => vectorized!(_simd => {
                encoder.encode(&records, spare, |count, kmers| {
                    tally.add(count, kmers);
                })
            }),
            None => vectorized!(_simd => encoder.encode(&records, spare, |_, _| ())),
        };
        // SAFETY: a block of that length has been written.
        unsafe { buffer.set_len(start + length) };
        if section_bits > 0 && start + length - self.start - PART_HEADER > MAX_SECTION {
            return Err(uneven());
        }
        let end = self.end_in_section(output);
        self.directory.push(end | (n as u32) << 16);
        self.records += n as u32;
        Ok(())
    }

    /// How far the open section goes, as the directory says it.
    fn end_in_section(&mut self, output: &mut Output<'_>) -> u32 {
        if self.group.section_bits == 0 {
            return 0;
        }
        ((output.buffer().len() - self.start - PART_HEADER) / 8) as u32
    }

    /// The header of a part of the group.
    fn header(&self, kind: Kind) -> PartHeader {
        PartHeader {
            bin: self.group.bin,
            pass: self.group.pass,
            passes: self.group.passes,
            shift: self.shift.unwrap_or(0) as u8,
            ..PartHeader::of(kind)
        }
    }

    /// Complete the open section, if there is one.
    fn close(&mut self, output: &mut Output<'_>) -> io::Result<()> {
        let Some(number) = self.number.take() else {
            return Ok(());
        };
        let end = self.end_in_section(output);
        self.directory.resize((number + 1) << self.group.section_bits, end);
        let header = PartHeader {
            records: std::mem::take(&mut self.records),
            number: number as u32,
            ..self.header(Kind::Section)
        };
        let (header_bytes, contents) = output.buffer()[self.start..].split_at_mut(PART_HEADER);
        header_bytes.copy_from_slice(&header.to_bytes(contents)?);
        output.added()
    }

    /// Write what is left, and the directory, and return the tally.
    pub(crate) fn finish(mut self, output: &mut Output<'_>) -> io::Result<Option<Tally>> {
        let shift = match self.shift {
            Some(shift) => shift,
            None if self.pending.values.is_empty() => return Ok(self.tally),
            None => self.choose_shift(self.pending.values.len() as u64, output)?,
        };
        self.flush(shift, output)?;
        self.close(output)?;
        self.directory.resize(1 << (self.group.bits - shift), 0);
        let mut contents = Vec::with_capacity(4 * self.directory.len() + 4);
        for entry in &self.directory {
            contents.extend_from_slice(&entry.to_le_bytes());
        }
        contents.resize(contents.len().next_multiple_of(8), 0);
        let header = self.header(Kind::Directory).to_bytes(&contents)?;
        output.buffer().extend_from_slice(&header);
        output.buffer().extend_from_slice(&contents);
        output.added()?;
        Ok(self.tally)
    }
}

/// How many of `values`, which ascend, are up to `last`, if probably as many as
/// `expected`.
#[inline(always)]
fn end_of_block(values: &[u64], last: u64, expected: usize) -> usize {
    const AROUND: usize = 32;
    // Counting some takes less time than searching all.
    let start = expected.saturating_sub(AROUND);
    if let Some((around, _)) = values[start.min(values.len())..].split_first_chunk::<{ 2 * AROUND }>()
        && around[0] <= last
        && around[2 * AROUND - 1] > last
    {
        let within = around.iter().map(|&value| u64::from(value <= last));
        return start + within.sum::<u64>() as usize;
    }
    values.partition_point(|&value| value <= last)
}

/// Writes the parts of a database, and the index to those that went by.
pub(crate) struct DatabaseWriter<'a> {
    writer: &'a mut dyn Write,
    header: DatabaseHeader,
    position: u64,
    /// Sections and directories: their group (bin and pass) and number, and
    /// where they are.
    sections: Vec<(u32, u16, u32, u64)>,
    groups: Vec<(u32, u16, u16, u8, u64)>,
}

impl<'a> DatabaseWriter<'a> {
    /// Write the header.
    pub(crate) fn new(writer: &'a mut dyn Write, header: DatabaseHeader) -> io::Result<Self> {
        writer.write_all(&header.to_bytes())?;
        Ok(Self {
            writer,
            header,
            position: HEADER_BYTES as u64,
            sections: Vec::new(),
            groups: Vec::new(),
        })
    }

    /// Note where the parts are that `bytes` hold.
    fn note(&mut self, bytes: &[u8]) -> io::Result<()> {
        let mut at = 0;
        while let Some(header) = bytes[at..].first_chunk::<PART_HEADER>() {
            let part = PartHeader::read(header)?;
            let contents = self.position + (at + PART_HEADER) as u64;
            match part.kind {
                Kind::Section => {
                    let length = u64::from(part.bytes / 8).min(LONG);
                    let packed = (contents / 8) << LENGTH_BITS | length;
                    self.sections
                        .push((part.bin, part.pass, part.number, packed));
                }
                _ => {
                    let group = (part.bin, part.pass, part.passes, part.shift, contents);
                    self.groups.push(group);
                }
            }
            at += PART_HEADER + part.bytes as usize;
        }
        debug_assert_eq!(at, bytes.len());
        self.position += bytes.len() as u64;
        Ok(())
    }

    /// The contents of the index.
    fn index(&mut self) -> io::Result<Vec<u8>> {
        self.sections.sort_unstable();
        self.groups.sort_unstable();
        let bits = self.header.bin_bits();
        let mut bins = vec![(0_u32, 0_u32); self.header.bins as usize];
        let (mut groups, mut sections) = (Vec::<(u64, u64)>::new(), Vec::<u64>::new());
        let mut rest = self.sections.as_slice();
        for &(bin, pass, passes, shift, directory) in &self.groups {
            let entry = &mut bins[bin as usize];
            if entry.1 == 0 {
                *entry = (groups.len() as u32, u32::from(passes));
                groups.resize(groups.len() + usize::from(passes), (0, 0));
            }
            let first = sections.len() as u64;
            groups[entry.0 as usize + usize::from(pass)] =
                (directory, first | u64::from(shift) << 56);
            let blocks = 1_usize << (bits - u32::from(shift));
            let each = 1 << self.header.section_bits();
            sections.resize(sections.len() + blocks.div_ceil(each), 0);
            while let Some((&(_, _, number, packed), after)) = rest
                .split_first()
                .filter(|((other, other_pass, ..), _)| (*other, *other_pass) == (bin, pass))
            {
                sections[first as usize + number as usize] = packed;
                rest = after;
            }
        }
        let mut index = Vec::new();
        let words = 2 + bins.len() + 2 * groups.len() + sections.len();
        index
            .try_reserve_exact(8 * words)
            .map_err(io::Error::other)?;
        let mut push = |word: u64| index.extend_from_slice(&word.to_le_bytes());
        push(groups.len() as u64);
        push(sections.len() as u64);
        bins.iter()
            .for_each(|&(group, passes)| push(u64::from(group) | u64::from(passes) << 32));
        for (directory, first) in groups {
            push(directory);
            push(first);
        }
        sections.into_iter().for_each(push);
        Ok(index)
    }

    /// Write the index, the footer, and the end.
    pub(crate) fn finish(mut self, summary: &Summary) -> io::Result<()> {
        let index = self.index()?;
        let footer = summary.to_bytes();
        let mut end = Vec::new();
        for (kind, contents) in [(Kind::Index, &index), (Kind::Footer, &footer)] {
            self.writer
                .write_all(&PartHeader::of(kind).to_bytes(contents)?)?;
            self.writer.write_all(contents)?;
            end.extend_from_slice(&((PART_HEADER + contents.len()) as u64).to_le_bytes());
        }
        end.extend_from_slice(END_MAGIC);
        self.writer.write_all(&end)
    }
}

/// Takes whole parts at a time.
impl Write for DatabaseWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.note(bytes)?;
        self.writer.write_all(bytes)?;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

/// How many bins by values a database of `entries` records of k-mers of `k`
/// bases has, as a power of two: up to as many as there are partitions of
/// tables, so that each is one or more of them.
pub(crate) fn value_bin_bits(k: usize, entries: u64) -> u32 {
    let most = match k {
        ..=32 => table::partition_bits(table::key_bits(k), PACKED_PARTITION_BITS),
        _ => PACKED_PARTITION_BITS,
    };
    let entries = usize::try_from(entries).unwrap_or(usize::MAX);
    (entries / BIN_RECORDS).max(1).ilog2().min(most)
}

impl Counter {
    /// Write a database. The same k-mers and counts always give the same
    /// bytes. Does not flush; write failures may leave partial output.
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
        let entries = self.len_filtered(filter) as u64;
        let header = DatabaseHeader {
            k: self.k,
            strand: self.strand,
            binning: Binning::Value,
            bins: 1 << value_bin_bits(self.k, entries),
        };
        let mut writer = DatabaseWriter::new(&mut writer, header)?;
        let tallies = Tallies::default();
        match &self.counts {
            Counts::Packed(counts) => self.write_bins(
                header,
                counts.tables().len(),
                &mut writer,
                &tallies,
                |bin, sections, tally, output| {
                    write_packed(counts, bin, filter, sections, tally, output)
                },
            ),
            Counts::Wide(counts) if header.keys() == Keys::Whole => {
                let keys = tallies.with(|tally| {
                    dispatch_wide!(counts, c => hashed_wide_keys(c, self.k, filter, tally))
                });
                self.write_bins(header, 1, &mut writer, &tallies, |bin, sections, _, output| {
                    write_whole(&keys, bin, &header, sections, output)
                })
            }
            Counts::Wide(counts) => dispatch_wide!(counts, c => {
                let partitions = c.tables().len();
                self.write_bins(header, partitions, &mut writer, &tallies, |bin, sections, tally, output| {
                    write_wide(c, bin, &header, filter, sections, tally, output)
                })
            }),
            Counts::Bytes(counts) => {
                let keys = tallies.with(|tally| hashed_keys(counts, filter, tally));
                self.write_bins(header, 1, &mut writer, &tallies, |bin, sections, _, output| {
                    write_whole(&keys, bin, &header, sections, output)
                })
            }
        }?;
        let summary = Summary::of(tallies.finish(), filter);
        writer.finish(&summary)?;
        Ok(summary)
    }

    /// Write every bin as `encode` adds its records.
    fn write_bins(
        &self,
        header: DatabaseHeader,
        partitions: usize,
        writer: &mut dyn Write,
        tallies: &Tallies,
        encode: impl Fn(Bin, &mut SectionWriter, &mut Tally, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        let bins = header.bins as usize;
        // Partitions are added one at a time.
        let added_bits = header.value_bits() - partitions.ilog2();
        write_ordered(self.output_threads, bins, writer, |bin, output| {
            let group = Group {
                added_bits,
                ..Group::of_bin(&header, bin as u32)
            };
            let mut sections = SectionWriter::new(group, None);
            tallies.with(|tally| encode(Bin { bin, bins }, &mut sections, tally, output))?;
            sections.finish(output).map(drop)
        })
    }
}

/// One of the bins by the top bits of values.
#[derive(Clone, Copy)]
struct Bin {
    bin: usize,
    bins: usize,
}

impl Bin {
    /// The partitions of `partitions` whose values it has.
    fn partitions(self, partitions: usize) -> std::ops::Range<usize> {
        let each = partitions / self.bins;
        self.bin * each..(self.bin + 1) * each
    }
}

fn write_packed(
    counts: &PackedCounts,
    bin: Bin,
    filter: CountFilter,
    sections: &mut SectionWriter,
    tally: &mut Tally,
    output: &mut Output<'_>,
) -> io::Result<()> {
    let mut scratch = Default::default();
    for partition in bin.partitions(counts.tables().len()) {
        let (values, found) = counts.filtered_partition(partition, filter, tally, &mut scratch);
        sections.add(values, found, &[], output)?;
    }
    Ok(())
}

fn write_wide<H: HighKey>(
    counts: &PackedCountsWide<H>,
    bin: Bin,
    header: &DatabaseHeader,
    filter: CountFilter,
    sections: &mut SectionWriter,
    tally: &mut Tally,
    output: &mut Output<'_>,
) -> io::Result<()> {
    let mut scratch = WideScratch {
        found: Vec::new(),
        order: Vec::new(),
        sorted: Vec::new(),
        buckets: Vec::new(),
    };
    let mut records = Records::default();
    for partition in bin.partitions(counts.tables().len()) {
        let table = &counts.tables()[partition];
        scratch.found.clear();
        scratch.found.reserve(table.len());
        for (l_rem, hi, count) in table.iter() {
            tally.add(count, 1);
            if filter.matches(count) {
                scratch
                    .found
                    .push((counts.mixed(partition, l_rem), hi, count));
            }
        }
        scratch.sort(
            counts.tables().len().ilog2(),
            header.extra(),
            &mut records,
        );
        sections.add(&records.values, &records.counts, &records.extra, output)?;
    }
    Ok(())
}

/// The entries of a partition of wide keys: values, the rest, and counts.
struct WideScratch<H> {
    found: Vec<(u64, H, u64)>,
    order: Vec<u64>,
    sorted: Vec<u64>,
    buckets: Vec<u32>,
}

impl<H: HighKey> WideScratch<H> {
    /// Set `records` to the entries by value, of which the top `same` bits are
    /// the same. Keys have `size` bytes besides.
    fn sort(&mut self, same: u32, size: usize, records: &mut Records) {
        let n = self.found.len();
        // Sort the top bits of the rest, with where the entry is below them.
        let place = mask(usize::BITS - n.leading_zeros());
        self.order.clear();
        let entries = self.found.iter().enumerate();
        self.order
            .extend(entries.map(|(index, entry)| entry.0 << same & !place | index as u64));
        self.sorted.resize(n, 0);
        sort_updates(&self.order, &mut self.sorted, &mut self.buckets);
        let sorted = self.sorted.iter();
        let ascend = records.fill_wide(
            size,
            sorted.map(|order| self.found[(order & place) as usize]),
        );
        if !ascend {
            // Some agree in the bits that were sorted. Equal values are in no
            // order but that of the rest of their keys, so that the same
            // k-mers give the same bytes.
            self.found
                .sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp_key(0, b.1, 0)));
            records.fill_wide(size, self.found.iter().copied());
        }
    }
}

/// The keys of k > 128 whose counts match `filter`, by value and packed.
fn hashed_keys(
    counts: &ByteCounts,
    filter: CountFilter,
    tally: &mut Tally,
) -> Vec<(u64, Vec<u8>, u64)> {
    let mut keys = Vec::new();
    for (key, &count) in counts.maps.iter().flatten() {
        tally.add(count, 1);
        if filter.matches(count) {
            let mut packed = Vec::with_capacity(key.len().div_ceil(4));
            pack_bases(key, &mut packed);
            keys.push((hash_whole(&packed), packed, count));
        }
    }
    keys.sort_unstable();
    keys
}

/// [`hashed_keys`] of keys of 129 to 256 bases in wide tables: their bytes are
/// those of their words, the lowest first, as many as the bases take.
fn hashed_wide_keys<H: HighKey>(
    counts: &PackedCountsWide<H>,
    k: usize,
    filter: CountFilter,
    tally: &mut Tally,
) -> Vec<(u64, Vec<u8>, u64)> {
    let mut keys = Vec::new();
    let mut words = Vec::with_capacity(8);
    for ((hi, lo), count) in counts.entries() {
        tally.add(count, 1);
        if filter.matches(count) {
            words.clear();
            hi.push_words(lo, &mut words);
            let mut packed: Vec<u8> = words.iter().rev().flat_map(|word| word.to_le_bytes()).collect();
            packed.truncate(k.div_ceil(4));
            keys.push((hash_whole(&packed), packed, count));
        }
    }
    keys.sort_unstable();
    keys
}

fn write_whole(
    keys: &[(u64, Vec<u8>, u64)],
    bin: Bin,
    header: &DatabaseHeader,
    sections: &mut SectionWriter,
    output: &mut Output<'_>,
) -> io::Result<()> {
    debug_assert_eq!(header.keys(), Keys::Whole);
    let bits = header.bin_bits();
    let number = |value: u64| {
        if bits == 64 {
            0
        } else {
            (value >> bits) as usize
        }
    };
    let start = keys.partition_point(|key| number(key.0) < bin.bin);
    let length = keys[start..].partition_point(|key| number(key.0) == bin.bin);
    let keys = &keys[start..start + length];
    let values: Vec<u64> = keys.iter().map(|key| key.0).collect();
    let counts: Vec<u64> = keys.iter().map(|key| key.2).collect();
    let extra: Vec<u8> = keys.iter().flat_map(|key| &key.1).copied().collect();
    sections.add(&values, &counts, &extra, output)
}

// (A part's length is said in four bytes; a section's is far below that.)
const _: () = assert!(MAX_SECTION < 1 << (LENGTH_BITS + 3));
