//! Sorting records of several words: of k-mers of more than 32 bases, as
//! numbers, or of their values in a database and what is beside them, each
//! with a count, its last word.
//!
//! As [`super::Sorter`] does for one word, records are dropped into buckets by
//! the leading bits of what they are sorted by, and the buckets are sorted and
//! written one after the other, on several threads. A bucket's records wait
//! in blocks of their own, in memory or in a temporary file; a bucket is read
//! into memory only when it is sorted.

use std::io::{self, Write};
use std::path::Path;
use std::sync::Mutex;

use super::{MAX_BUCKET_BITS, Storage, WORD, bytes, bytes_mut, fits, poisoned, scatter};
use crate::sink::{Output, write_ordered};

/// Records a bucket should hold when all are in memory: what sorts in a
/// core's cache, or nearly.
const BUCKET_RECORDS: u64 = 1 << 15;
/// Records collected before they are grouped by bucket.
const BATCH: usize = 1 << 14;

/// Run `$body` with `$width`, which is a constant there for the usual ones.
macro_rules! with_width {
    ($width:ident => $body:expr) => {
        $crate::sorted::long::with_width!(@each $width, $body, 3 4 5 6 7 8 9)
    };
    (@each $width:ident, $body:expr, $($n:literal)*) => {
        match $width {
            $($n => {
                let $width = $n;
                $body
            })*
            _ => $body,
        }
    };
}
use with_width;

/// One bucket's records, in no order.
#[derive(Default)]
struct Bucket {
    /// The latest records.
    open: Vec<u64>,
    /// Earlier ones in memory, or in the file: offset and words.
    held: Vec<Vec<u64>>,
    written: Vec<(u64, usize)>,
    records: u64,
}

/// Records on their way to a sorter.
#[derive(Default)]
pub(crate) struct LongBatch {
    /// Each record's bucket, and the records, one after the other.
    buckets: Vec<u32>,
    words: Vec<u64>,
    grouped: Vec<u64>,
    starts: Vec<usize>,
}

/// Collects records of `width` words, of which the last is a count, and
/// returns them a bucket at a time, each sorted by its other words, those
/// that are the same made one: together, in order.
pub(crate) struct LongSorter {
    width: usize,
    /// Bits of the first word that are used: the leading bits of a record
    /// are its bucket.
    first_bits: u32,
    bits: u32,
    buckets: Vec<Mutex<Bucket>>,
    /// Words at which a bucket's open records are moved on.
    block: usize,
    storage: Storage,
}

impl LongSorter {
    /// A sorter that keeps `records` records in memory.
    pub(crate) fn in_memory(width: usize, first_bits: u32, records: u64) -> Self {
        Self::new(width, first_bits, Storage::in_memory(records.div_ceil(BUCKET_RECORDS)))
    }

    /// A sorter of up to `records` records in `memory`, if they fit, and
    /// otherwise with a temporary file under `directory`, that sorts them on
    /// `threads` threads.
    pub(crate) fn within(
        width: usize,
        first_bits: u32,
        records: u64,
        memory: u64,
        threads: usize,
        directory: &Path,
    ) -> io::Result<Self> {
        let bytes = (width * WORD) as u64;
        if fits(records, bytes, memory) {
            return Ok(Self::in_memory(width, first_bits, records));
        }
        let storage = Storage::on_disk(records, bytes, memory, threads, directory)?;
        Ok(Self::new(width, first_bits, storage))
    }

    fn new(width: usize, first_bits: u32, storage: Storage) -> Self {
        assert!(width >= 3 && (1..=64).contains(&first_bits));
        let buckets = storage.buckets.max(1).next_power_of_two();
        let bits = buckets.trailing_zeros().min(MAX_BUCKET_BITS);
        Self {
            width,
            first_bits,
            bits,
            buckets: (0..1_usize << bits).map(|_| Mutex::default()).collect(),
            block: (storage.block / WORD / width).max(1) * width,
            storage,
        }
    }

    /// Words of a record.
    pub(crate) fn width(&self) -> usize {
        self.width
    }

    /// Buckets, a power of two: those of records are their leading bits.
    pub(crate) fn buckets(&self) -> usize {
        self.buckets.len()
    }

    pub(crate) fn is_in_memory(&self) -> bool {
        self.storage.spill.is_none()
    }

    /// Keep up to `bytes` of records in memory if they would otherwise all go
    /// to a temporary file, and only what does not fit there.
    pub(crate) fn holding(mut self, bytes: u64) -> Self {
        self.storage.hold = bytes;
        self
    }

    #[inline(always)]
    fn bucket_of(&self, record: &[u64]) -> u32 {
        if self.bits == 0 {
            return 0;
        }
        let top = match self.first_bits {
            64 => record[0],
            bits => record[0] << (64 - bits) | record[1] >> bits,
        };
        (top >> (64 - self.bits)) as u32
    }

    /// Add a record to `batch`, handing the batch on when it is full.
    #[inline]
    pub(crate) fn push(&self, batch: &mut LongBatch, record: &[u64]) -> io::Result<()> {
        self.push_with(batch, |words| words.extend_from_slice(record))
    }

    /// Add to `batch` the record whose words `push` pushes.
    #[inline(always)]
    pub(crate) fn push_with(
        &self,
        batch: &mut LongBatch,
        push: impl FnOnce(&mut Vec<u64>),
    ) -> io::Result<()> {
        let start = batch.words.len();
        push(&mut batch.words);
        debug_assert_eq!(batch.words.len() - start, self.width);
        batch.buckets.push(self.bucket_of(&batch.words[start..]));
        if batch.buckets.len() >= BATCH {
            self.flush(batch)?;
        }
        Ok(())
    }

    /// Hand the records of `batch` to their buckets, leaving it empty.
    pub(crate) fn flush(&self, batch: &mut LongBatch) -> io::Result<()> {
        let width = self.width;
        let LongBatch {
            buckets,
            words,
            grouped,
            starts,
        } = batch;
        // Group the records by bucket, so that each bucket is locked once.
        grouped.resize(words.len(), 0);
        with_width!(width => {
            let records = words.chunks_exact(width);
            scatter(buckets, records, self.buckets.len(), starts, |at, record| {
                grouped[at * width..][..width].copy_from_slice(record);
            });
        });
        buckets.clear();
        words.clear();
        for (bucket, bounds) in self.buckets.iter().zip(starts.windows(2)) {
            let mut run = &grouped[bounds[0] * width..bounds[1] * width];
            if run.is_empty() {
                continue;
            }
            let mut bucket = bucket.lock().map_err(poisoned)?;
            bucket.records += (bounds[1] - bounds[0]) as u64;
            // Blocks are filled to their size, and not beyond, so that none
            // takes more memory than it holds.
            while !run.is_empty() {
                if bucket.open.capacity() == 0 {
                    bucket.open.reserve_exact(self.block);
                }
                let room = self.block - bucket.open.len();
                let (now, later) = run.split_at(room.min(run.len()));
                bucket.open.extend_from_slice(now);
                run = later;
                if bucket.open.len() == self.block {
                    self.move_on(&mut bucket)?;
                }
            }
        }
        Ok(())
    }

    /// Move a bucket's open block to memory or the file.
    fn move_on(&self, bucket: &mut Bucket) -> io::Result<()> {
        let size = (bucket.open.capacity() * WORD) as u64;
        match &self.storage.spill {
            Some(spill) if !self.storage.keep(size) => {
                let offset = spill.append(bytes(&bucket.open))?;
                bucket.written.push((offset, bucket.open.len()));
                bucket.open.clear();
            }
            _ => {
                let block = std::mem::take(&mut bucket.open);
                bucket.held.push(block);
            }
        }
        Ok(())
    }

    /// Sort the buckets on up to `threads` threads and write each, in order,
    /// as `encode` makes of its number and its records, those of the same key
    /// made one with the sum of their counts, which it may change.
    pub(crate) fn write(
        &self,
        threads: usize,
        writer: &mut dyn Write,
        encode: impl Fn(usize, &mut [u64], &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        let width = self.width;
        write_ordered(threads, self.buckets.len(), writer, |index, output| {
            let records = self.buckets[index].lock().map_err(poisoned)?.records;
            self.storage.admit(index, records * (width * WORD) as u64, || {
                let bucket = std::mem::take(&mut *self.buckets[index].lock().map_err(poisoned)?);
                let mut words = Vec::new();
                words
                    .try_reserve_exact(records as usize * width)
                    .map_err(io::Error::other)?;
                for block in bucket.held {
                    words.extend_from_slice(&block);
                }
                for &(offset, length) in &bucket.written {
                    let start = words.len();
                    words.resize(start + length, 0);
                    let spill = self.storage.spill.as_ref().expect("written blocks have a file");
                    spill.read(bytes_mut(&mut words[start..]), offset)?;
                }
                words.extend_from_slice(&bucket.open);
                drop(bucket.open);
                sort_records(&mut words, width);
                let kept = with_width!(width => merge_records(&mut words, width));
                encode(index, &mut words[..kept * width], output)
            })
        })
    }
}

/// Sort records of `width` words by all but the last, a count.
pub(crate) fn sort_records(words: &mut [u64], width: usize) {
    macro_rules! sort_as {
        ($($n:literal)*) => {
            match width {
                // Their first words are all there is to compare.
                2 => words.as_chunks_mut::<2>().0.sort_unstable_by_key(|record| record[0]),
                3 => words
                    .as_chunks_mut::<3>()
                    .0
                    .sort_unstable_by_key(|record| u128::from(record[0]) << 64 | u128::from(record[1])),
                $($n => words.as_chunks_mut::<$n>().0.sort_unstable(),)*
                _ => {
                    let mut order: Vec<usize> = (0..words.len() / width).collect();
                    let record = |index: usize| &words[index * width..][..width];
                    order.sort_unstable_by(|&a, &b| record(a).cmp(record(b)));
                    let sorted: Vec<u64> =
                        order.iter().flat_map(|&index| record(index)).copied().collect();
                    words.copy_from_slice(&sorted);
                }
            }
        };
    }
    sort_as!(4 5 6 7 8 9 10 11 12);
}

/// Make the sorted records of the same key one, of the sum of their counts,
/// and return how many records are left.
#[inline(always)]
pub(crate) fn merge_records(words: &mut [u64], width: usize) -> usize {
    let key = width - 1;
    let records = words.len() / width;
    let mut kept = 0;
    for index in 0..records {
        let at = index * width;
        if kept > 0 {
            let last = (kept - 1) * width;
            if words[last..last + key] == words[at..at + key] {
                words[last + key] = words[last + key].saturating_add(words[at + key]);
                continue;
            }
        }
        if kept != index {
            words.copy_within(at..at + width, kept * width);
        }
        kept += 1;
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::random;

    /// Records of `width` words, the first `first_bits` bits wide, from a
    /// generator, some of them repeated.
    fn records(width: usize, first_bits: u32, n: usize, seed: u64) -> Vec<Vec<u64>> {
        let mut state = seed;
        let mut next = move || {
            random(&mut state)
        };
        let mask = u64::MAX >> (64 - first_bits);
        let mut all: Vec<Vec<u64>> = (0..n)
            .map(|_| {
                let mut record: Vec<u64> = (0..width).map(|_| next()).collect();
                record[0] &= mask;
                // Few distinct counts, some large.
                record[width - 1] = match next() % 5 {
                    0 => u64::MAX - next() % 3,
                    _ => next() % 7 + 1,
                };
                record
            })
            .collect();
        for index in 0..n / 10 {
            let mut again = all[index * 3].clone();
            again[width - 1] = next() % 4 + 1;
            all.push(again);
        }
        all
    }

    fn expected(all: &[Vec<u64>]) -> Vec<u64> {
        let width = all[0].len();
        let mut sorted = all.to_vec();
        sorted.sort_unstable_by(|a, b| a[..width - 1].cmp(&b[..width - 1]));
        let mut merged: Vec<Vec<u64>> = Vec::new();
        for record in sorted {
            match merged.last_mut() {
                Some(last) if last[..width - 1] == record[..width - 1] => {
                    last[width - 1] = last[width - 1].saturating_add(record[width - 1]);
                }
                _ => merged.push(record),
            }
        }
        merged.concat()
    }

    fn sorted_by(sorter: &LongSorter, all: &[Vec<u64>], threads: usize) -> (Vec<u64>, Vec<usize>) {
        std::thread::scope(|scope| {
            for part in all.chunks(all.len().div_ceil(threads)) {
                scope.spawn(move || {
                    let mut batch = LongBatch::default();
                    for record in part {
                        sorter.push(&mut batch, record).unwrap();
                    }
                    sorter.flush(&mut batch).unwrap();
                });
            }
        });
        let found = Mutex::new(Vec::new());
        let mut written = Vec::new();
        sorter
            .write(threads, &mut written, |bucket, records, output| {
                found.lock().unwrap().push((bucket, records.len()));
                for word in records {
                    output.buffer().extend_from_slice(&word.to_le_bytes());
                }
                output.added()
            })
            .unwrap();
        let words = written
            .chunks_exact(8)
            .map(|eight| u64::from_le_bytes(eight.try_into().unwrap()))
            .collect();
        let mut buckets: Vec<(usize, usize)> = found.into_inner().unwrap();
        buckets.sort_unstable();
        (words, buckets.into_iter().map(|(_, n)| n).collect())
    }

    #[test]
    fn records_come_out_sorted_and_merged() {
        let directory = std::env::temp_dir();
        for (width, first_bits) in [(3, 64), (3, 2), (4, 62), (5, 34), (9, 64), (13, 10), (14, 64)] {
            let all = records(width, first_bits, 30_000, width as u64 * 31 + 7);
            let expected = expected(&all);
            let n = all.len() as u64;
            for threads in [1, 4] {
                let on_disk = |memory| {
                    let bytes = (width * WORD) as u64;
                    let storage = Storage::on_disk(n, bytes, memory, threads, &directory).unwrap();
                    LongSorter::new(width, first_bits, storage)
                };
                let sorters = [
                    LongSorter::in_memory(width, first_bits, n),
                    LongSorter::in_memory(width, first_bits, 0),
                    on_disk(1 << 20),
                    on_disk(64 << 20),
                    on_disk(1 << 20).holding(64 << 10),
                    on_disk(1 << 20).holding(u64::MAX),
                ];
                for sorter in sorters {
                    let (words, buckets) = sorted_by(&sorter, &all, threads);
                    assert!(words == expected, "width={width} first_bits={first_bits}");
                    assert_eq!(buckets.len(), sorter.buckets());
                }
            }
        }
    }

    #[test]
    fn buckets_are_the_leading_bits() {
        let sorter = LongSorter::in_memory(3, 6, 1 << 20);
        let bits = sorter.bits;
        assert!(bits >= 5);
        // Six bits in the first word, then the second.
        let record = [0b10_1101, 0b1011 << 60, 1];
        let expected = (0b10_1101_u64 << 58 | 0b1011 << 54) >> (64 - bits);
        assert_eq!(u64::from(sorter.bucket_of(&record)), expected);
    }
}
