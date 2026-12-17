//! Counting several samples apart, in one pass: for every k-mer, its count in
//! each.
//!
//! The records of a bin are merged whichever sample they are of, and each
//! distinct one is expanded once (see [`SampleRecords`]). Its k-mers are sorted
//! with the number of the record, and then the counts of a k-mer are the sums
//! of those of the records it is in.

use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Condvar, Mutex, PoisonError};

use super::{BINS, DiskCounts, Turns};
use crate::lock;
use crate::matrix::{Limits, MatrixSummary};
use crate::sink::Output;
use crate::sortcount::{Copies, Keys, SampleCount, SampleRecords, Shape, Updates, label};
use crate::superkmer::MAX_K;
use crate::table::Buckets;

/// Takes a row: the value of a k-mer in a database, what it has there beside
/// it, and its count in every sample.
pub(crate) type Encode<'a> =
    &'a (dyn Fn(u64, &[u8], &[u64], &mut Output<'_>) -> io::Result<()> + Sync);

/// Memory for the records of bins. It is taken before that for updates, which
/// no thread waits for this with, so one of them can always go on.
struct Share {
    left: Mutex<u64>,
    most: u64,
    released: Condvar,
}

struct Taken<'a>(&'a Share, u64);

impl Share {
    fn new(bytes: u64) -> Self {
        Self {
            left: Mutex::new(bytes),
            most: bytes,
            released: Condvar::new(),
        }
    }

    /// Wait for `bytes` bytes, or if there never are as many, for all.
    fn take(&self, bytes: u64) -> Taken<'_> {
        let bytes = bytes.min(self.most);
        let mut left = lock(&self.left);
        while *left < bytes {
            left = self.released.wait(left).unwrap_or_else(PoisonError::into_inner);
        }
        *left -= bytes;
        Taken(self, bytes)
    }
}

impl Drop for Taken<'_> {
    fn drop(&mut self) {
        *lock(&self.0.left) += self.1;
        self.0.released.notify_all();
    }
}

/// The counts of a k-mer in every sample.
struct Row {
    cells: Vec<u64>,
    /// The samples of cells that may not be zero, unless it was made of dense
    /// counts.
    present: Vec<u32>,
}

impl Row {
    /// All zeros, which it must be before the first of sparse counts.
    fn clear(&mut self) {
        self.cells.fill(0);
        self.present.clear();
    }

    /// Make this the sums of `copies`, or zero where those are less than
    /// `least`. Returns how many samples have more than zero.
    #[inline(always)]
    fn sum<'a>(&mut self, copies: impl Iterator<Item = Copies<'a>>, least: u64) -> usize {
        let Self { cells, present } = self;
        for sample in present.drain(..) {
            cells[sample as usize] = 0;
        }
        for (index, copies) in copies.enumerate() {
            match copies {
                Copies::Dense(counts) if index == 0 => {
                    for (cell, &count) in cells.iter_mut().zip(counts) {
                        *cell = u64::from(count);
                    }
                }
                Copies::Dense(counts) => {
                    for (cell, &count) in cells.iter_mut().zip(counts) {
                        *cell += u64::from(count);
                    }
                }
                Copies::Sparse(counts) => {
                    for &SampleCount { sample, count } in counts {
                        let cell = &mut cells[sample as usize];
                        if *cell == 0 {
                            present.push(sample);
                        }
                        *cell += u64::from(count);
                    }
                }
            }
        }
        // None are present if the counts were dense: every k-mer is of one
        // record or more, and sparse ones have a sample each.
        if present.is_empty() {
            let mut have = 0;
            for cell in cells {
                let kept = *cell >= least;
                *cell = if kept { *cell } else { 0 };
                have += u64::from(kept);
            }
            return have as usize;
        }
        let mut have = present.len();
        if least > 1 {
            for &sample in present.iter() {
                let cell = &mut cells[sample as usize];
                if *cell < least {
                    *cell = 0;
                    have -= 1;
                }
            }
        }
        have
    }
}

impl DiskCounts {
    /// Count every bin, of records marked with their samples, of which there
    /// are `samples`, and `encode` a row for every k-mer that `limits` keep.
    /// If bins are written in order, it is that of databases.
    pub(crate) fn write_samples(
        &self,
        writer: &mut dyn Write,
        samples: usize,
        limits: Limits,
        encode: Encode<'_>,
    ) -> io::Result<MatrixSummary> {
        match self.k.div_ceil(32) {
            1 => self.samples::<Shape<1, 2>, 3>(writer, samples, limits, encode),
            2 => self.samples::<Shape<2, 3>, 4>(writer, samples, limits, encode),
            3 => self.samples::<Shape<3, 4>, 5>(writer, samples, limits, encode),
            4 => self.samples::<Shape<4, 5>, 6>(writer, samples, limits, encode),
            5 => self.samples::<Shape<5, 7>, 7>(writer, samples, limits, encode),
            6 => self.samples::<Shape<6, 8>, 8>(writer, samples, limits, encode),
            7 => self.samples::<Shape<7, 9>, 9>(writer, samples, limits, encode),
            8 => self.samples::<Shape<8, 10>, 10>(writer, samples, limits, encode),
            _ => unreachable!("k up to {MAX_K}"),
        }
    }

    fn samples<K: Keys, const R: usize>(
        &self,
        writer: &mut dyn Write,
        samples: usize,
        limits: Limits,
        encode: Encode<'_>,
    ) -> io::Result<MatrixSummary> {
        let for_records = self.memory / 8;
        let share = Share::new(for_records);
        let mut order: Vec<usize> = (0..BINS).collect();
        if !self.ordered {
            // The largest first, so that none is left for the end.
            let sizes: Vec<u64> = self.of_bins(|bin| bin.kmers).collect();
            order.sort_by_key(|&index| std::cmp::Reverse(sizes[index]));
        }
        let (rows, kmers) = (AtomicU64::new(0), AtomicU64::new(0));
        self.on_threads(writer, for_records, order, |turns| {
            let mut made = MatrixSummary::default();
            self.count_samples::<K, R>(&turns, &share, samples, limits, encode, &mut made)?;
            rows.fetch_add(made.rows, Ordering::Relaxed);
            kmers.fetch_add(made.kmers, Ordering::Relaxed);
            Ok(())
        })?;
        Ok(MatrixSummary {
            rows: rows.into_inner(),
            kmers: kmers.into_inner(),
        })
    }

    /// One counting thread: take bins until none are left.
    fn count_samples<K: Keys, const R: usize>(
        &self,
        turns: &Turns<'_, K, R>,
        share: &Share,
        samples: usize,
        limits: Limits,
        encode: Encode<'_>,
        made: &mut MatrixSummary,
    ) -> io::Result<()> {
        let (budget, canonical) = (turns.budget, self.strand.is_canonical());
        let mut records = SampleRecords::<R>::new();
        // Distinct records of the last bin, in 256ths of all.
        let mut distinct = 256;
        let mut block = Buckets::new();
        let (mut values, mut extra) = (Vec::new(), Vec::new());
        let mut row = Row { cells: vec![0; samples], present: Vec::new() };
        self.each_bin(turns, |_, bin, output| {
            let needed = SampleRecords::<R>::needed(bin.records, bin.records * distinct / 256);
            let _taken = share.take(needed);
            self.advise_bin(&bin);
            records.clear();
            self.read_bin(&bin, &mut block, |block| records.add_block(block, self.k))?;
            records.finish(samples)?;
            let freed = Self::bin_bytes(&bin);
            drop(bin);
            budget.credit_bin_bytes(freed);
            row.clear();
            let (all, different) = records.len();
            distinct = (different * 288 / all).clamp(1, 256);
            // As in `count_bins`, but it is known how many updates there are.
            let passes = Updates::<K, R>::needed(records.kmers()).div_ceil(budget.max_limit);
            let updates_per_pass = records.kmers().div_ceil(passes);
            let needed = Updates::<K, R>::needed(updates_per_pass);
            let mut lease = budget.acquire(self.k, canonical, needed, || {
                self.spill_held(turns.progress, budget)
            })?;
            let updates = lease.updates();
            let shape = updates.keys();
            for pass in 0..passes {
                updates.reserve(updates_per_pass)?;
                updates.set_pass(pass, passes);
                records.expand(updates)?;
                updates.drain_labelled(|key, same| {
                    made.kmers += 1;
                    let have = row.sum(same.iter().map(|update| records.copies(label(update))), limits.min_count);
                    if limits.keep(have) {
                        made.rows += 1;
                        extra.clear();
                        let value = shape.columns(std::slice::from_ref(key), &mut values, &mut extra)[0];
                        encode(value, &extra, &row.cells, output)?;
                        output.added()?;
                    }
                    Ok(())
                })?;
            }
            Ok(())
        })
    }
}
