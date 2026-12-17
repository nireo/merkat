//! The distinct records of a bin of several samples, and how many copies of
//! each every sample has.
//!
//! Samples that are alike, such as genomes of a species, have most of their
//! records in common. Each distinct one is expanded once, whichever samples it
//! is of, and its k-mers labelled with its number, so what it takes to count
//! them grows with how much the samples differ rather than with how many there
//! are.

use std::io;

use super::{Entry, Keys, Updates, for_each_marked};
use crate::Error;
use crate::simd::vectorized;

/// How many copies of a record a sample has.
#[derive(Clone, Copy, Default)]
pub(crate) struct SampleCount {
    pub(crate) sample: u32,
    pub(crate) count: u32,
}

/// How many copies of a record each sample has: of those that have any, or of
/// all, in order.
pub(crate) enum Copies<'a> {
    Sparse(&'a [SampleCount]),
    Dense(&'a [u32]),
}

/// The records of a bin: first added block by block, then finished, after which
/// those of each number, from 0 on, can be asked for.
pub(crate) struct SampleRecords<const R: usize> {
    distinct: Vec<Entry<R>>,
    /// The number of a record, plus one, by its hash.
    table: Vec<u32>,
    /// K-mers of the distinct records.
    kmers: u64,
    /// The number of every record added.
    numbers: Vec<u32>,
    /// The samples of those, in stretches, each with where it starts.
    stretches: Vec<(usize, u32)>,
    /// For every distinct record, where its counts start, and an end.
    starts: Vec<u32>,
    counts: Vec<SampleCount>,
    /// Or if this many samples are more than none, as many counts for every
    /// distinct record: as samples are alike, few of them are zero.
    dense: usize,
    rows: Vec<u32>,
    /// Where the last count of each sample is, plus one.
    last: Vec<u32>,
}

impl<const R: usize> SampleRecords<R> {
    const LEAST_TABLE: usize = if cfg!(test) { 4 } else { 1 << 12 };

    pub(crate) fn new() -> Self {
        Self {
            distinct: Vec::new(),
            table: Vec::new(),
            kmers: 0,
            numbers: Vec::new(),
            stretches: Vec::new(),
            starts: Vec::new(),
            counts: Vec::new(),
            dense: 0,
            rows: Vec::new(),
            last: Vec::new(),
        }
    }

    /// Bytes that `records` records take, of which `distinct` are distinct.
    pub(crate) fn needed(records: u64, distinct: u64) -> u64 {
        let each = size_of::<u32>() + size_of::<SampleCount>();
        // A table is an eighth to a half full, of which a quarter is likely.
        let of_distinct = size_of::<Entry<R>>() + 5 * size_of::<u32>();
        records * each as u64 + distinct * of_distinct as u64
    }

    /// Drop all records, for another bin.
    pub(crate) fn clear(&mut self) {
        self.distinct.clear();
        self.table.clear();
        self.table.resize(Self::LEAST_TABLE, 0);
        self.kmers = 0;
        self.numbers.clear();
        self.stretches.clear();
    }

    /// Add the records of a block of k-mers of `k` bases, which starts with a
    /// mark.
    #[inline(never)]
    pub(crate) fn add_block(&mut self, block: &[u8], k: usize) -> io::Result<()> {
        vectorized!(_simd => {
            for_each_marked::<R, true>(block, k, |sample, kmers, words| {
                match sample {
                    Some(sample) => self.stretches.push((self.numbers.len(), sample)),
                    None => {
                        let number = self.number(Entry::new(words, kmers, k))?;
                        self.numbers.push(number);
                    }
                }
                Ok(())
            })
        })
    }

    /// The number of a record, which it gets if it is new.
    #[inline(always)]
    fn number(&mut self, record: Entry<R>) -> Result<u32, Error> {
        let mask = self.table.len() - 1;
        let mut slot = record.hash() as usize & mask;
        loop {
            let found = self.table[slot];
            if found == 0 {
                return self.insert(record, slot);
            }
            if self.distinct[found as usize - 1].same_record(&record) {
                return Ok(found - 1);
            }
            slot = (slot + 1) & mask;
        }
    }

    fn insert(&mut self, record: Entry<R>, slot: usize) -> Result<u32, Error> {
        let number = u32::try_from(self.distinct.len()).map_err(|_| Error::ReserveFailed)?;
        self.kmers += record.kmers() as u64;
        self.distinct.push(record);
        self.table[slot] = number.checked_add(1).ok_or(Error::ReserveFailed)?;
        if 2 * self.distinct.len() > self.table.len() {
            let mask = 4 * self.table.len() - 1;
            self.table.clear();
            self.table.resize(mask + 1, 0);
            for (index, record) in self.distinct.iter().enumerate() {
                let mut slot = record.hash() as usize & mask;
                while self.table[slot] != 0 {
                    slot = (slot + 1) & mask;
                }
                self.table[slot] = index as u32 + 1;
            }
        }
        Ok(number)
    }

    /// Count the copies of each distinct record in each of `samples` samples,
    /// once all blocks have been added.
    pub(crate) fn finish(&mut self, samples: usize) -> Result<(), Error> {
        u32::try_from(self.numbers.len()).map_err(|_| Error::ReserveFailed)?;
        let Self {
            numbers,
            starts,
            counts,
            rows,
            last,
            ..
        } = self;
        // The samples of records from each stretch's start to the next one's.
        let ends = self.stretches.iter().skip(1).map(|next| next.0).chain([numbers.len()]);
        let stretches = (self.stretches.iter().zip(ends)).map(|(&(start, sample), end)| (start..end, sample));
        // Dense rows where they take no more memory.
        let cells = self.distinct.len().saturating_mul(samples);
        self.dense = if cells <= 2 * numbers.len() { samples } else { 0 };
        if self.dense > 0 {
            rows.clear();
            rows.resize(cells, 0);
            for (stretch, sample) in stretches {
                for &number in &numbers[stretch] {
                    rows[number as usize * samples + sample as usize] += 1;
                }
            }
            return Ok(());
        }
        // Divide the samples of all records by the number of the record.
        starts.clear();
        starts.resize(self.distinct.len() + 1, 0);
        for &number in numbers.iter() {
            starts[number as usize] += 1;
        }
        let mut total = 0;
        for start in starts.iter_mut() {
            (*start, total) = (total, total + *start);
        }
        counts.clear();
        counts.resize(numbers.len(), SampleCount::default());
        for (stretch, sample) in stretches {
            for &number in &numbers[stretch] {
                let cursor = &mut starts[number as usize];
                counts[*cursor as usize] = SampleCount { sample, count: 1 };
                *cursor += 1;
            }
        }
        // Each record's now end where `starts` says. Put those of one sample
        // together, in their place or before it.
        last.clear();
        last.resize(samples, 0);
        let (mut at, mut kept) = (0, 0);
        for start in &mut starts[..self.distinct.len()] {
            let (first, end) = (kept, *start);
            while at < end {
                let sample = counts[at as usize].sample;
                let last = &mut last[sample as usize];
                if *last > first {
                    counts[*last as usize - 1].count += 1;
                } else {
                    counts[kept as usize] = SampleCount { sample, count: 1 };
                    kept += 1;
                    *last = kept;
                }
                at += 1;
            }
            *start = first;
        }
        starts[self.distinct.len()] = kept;
        Ok(())
    }

    /// How many records were added, and how many of them are distinct.
    pub(crate) fn len(&self) -> (u64, u64) {
        (self.numbers.len() as u64, self.distinct.len() as u64)
    }

    /// K-mers of the distinct records.
    pub(crate) fn kmers(&self) -> u64 {
        self.kmers
    }

    /// How many copies of the record of this number the samples have; of one
    /// bin, all are [`Copies::Dense`] or none are.
    #[inline(always)]
    pub(crate) fn copies(&self, number: u32) -> Copies<'_> {
        let number = number as usize;
        match self.dense {
            0 => Copies::Sparse(&self.counts[self.starts[number] as usize..self.starts[number + 1] as usize]),
            samples => Copies::Dense(&self.rows[number * samples..][..samples]),
        }
    }

    /// Add the k-mers of every distinct record to `updates`, labelled with its
    /// number.
    #[inline(never)]
    pub(crate) fn expand<K: Keys>(&self, updates: &mut Updates<K, R>) -> Result<(), Error> {
        vectorized!(_simd => {
            for (number, record) in self.distinct.iter().enumerate() {
                updates.add(&record.words, record.kmers(), number as u64)?;
            }
            Ok(())
        })
    }
}
