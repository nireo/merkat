//! How many k-mers were seen how many times.

use std::collections::HashMap;
use std::io::{self, Write};
use std::sync::Mutex;

use crate::CountFilter;

/// Counts below this are tallied in an array.
pub(crate) const DIRECT: usize = 4096;

/// A count histogram, or k-mer spectrum: for every count, how many distinct
/// k-mers have it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Histogram {
    /// Counts and how many k-mers have them, by ascending count. Neither is
    /// ever zero.
    rows: Vec<(u64, u64)>,
}

impl Histogram {
    /// A histogram of `(count, k-mers)` rows, in any order. Rows of the same
    /// count are added up, and those of no count or no k-mers left out.
    pub fn from_rows(rows: impl IntoIterator<Item = (u64, u64)>) -> Self {
        let mut rows: Vec<_> = rows
            .into_iter()
            .filter(|&(count, kmers)| count > 0 && kmers > 0)
            .collect();
        rows.sort_unstable();
        rows.dedup_by(|next, row| {
            let same = next.0 == row.0;
            if same {
                row.1 = row.1.saturating_add(next.1);
            }
            same
        });
        Self { rows }
    }

    /// The counts that occur, ascending, and how many k-mers have each.
    pub fn rows(&self) -> &[(u64, u64)] {
        &self.rows
    }

    /// How many k-mers were seen `count` times.
    pub fn get(&self, count: u64) -> u64 {
        self.rows
            .binary_search_by_key(&count, |row| row.0)
            .map_or(0, |at| self.rows[at].1)
    }

    /// The number of distinct k-mers.
    pub fn distinct(&self) -> u64 {
        self.rows
            .iter()
            .fold(0, |sum, &(_, kmers)| sum.saturating_add(kmers))
    }

    /// The number of k-mers, counting every time one was seen.
    pub fn total(&self) -> u128 {
        self.rows
            .iter()
            .map(|&(count, kmers)| u128::from(count) * u128::from(kmers))
            .sum()
    }

    /// The largest count, or zero if there are no k-mers.
    pub fn max_count(&self) -> u64 {
        self.rows.last().map_or(0, |row| row.0)
    }

    /// The rows with counts that match `filter`.
    pub fn filtered(&self, filter: CountFilter) -> Self {
        let matching = |row: &&(u64, u64)| filter.matches(row.0);
        Self {
            rows: self.rows.iter().filter(matching).copied().collect(),
        }
    }

    /// Write a `COUNT<TAB>KMERS` row for every count that occurs, which is
    /// what GenomeScope reads. Does not flush.
    pub fn write_tsv(&self, mut writer: impl Write) -> io::Result<()> {
        self.rows
            .iter()
            .try_for_each(|(count, kmers)| writeln!(writer, "{count}\t{kmers}"))
    }

    /// As [`Self::write_tsv`], but with a row for every count from one to the
    /// largest, or those that match `filter`, whether it occurs or not.
    pub fn write_full_tsv(&self, filter: CountFilter, mut writer: impl Write) -> io::Result<()> {
        let mut next = filter.min_count.max(1);
        for &(count, kmers) in self.filtered(filter).rows() {
            for empty in next..count {
                writeln!(writer, "{empty}\t0")?;
            }
            writeln!(writer, "{count}\t{kmers}")?;
            next = count.saturating_add(1);
        }
        Ok(())
    }
}

/// Adds up a histogram.
pub(crate) struct Tally {
    direct: Box<[u64; DIRECT]>,
    large: HashMap<u64, u64, foldhash::fast::RandomState>,
}

impl Default for Tally {
    fn default() -> Self {
        Self {
            direct: Box::new([0; DIRECT]),
            large: HashMap::default(),
        }
    }
}

impl Tally {
    /// Add `kmers` k-mers seen `count` times.
    #[inline(always)]
    pub(crate) fn add(&mut self, count: u64, kmers: u64) {
        if count < DIRECT as u64 {
            self.direct[count as usize] += kmers;
        } else {
            self.add_large(count, kmers);
        }
    }

    #[cold]
    #[inline(never)]
    fn add_large(&mut self, count: u64, kmers: u64) {
        *self.large.entry(count).or_insert(0) += kmers;
    }

    /// Add a k-mer for every count.
    ///
    /// Most counts of a read set are one, and adding to the same number again
    /// and again, each addition waiting for the one before, is slow. The ones
    /// are found by vector instructions and counted, and only the rest added
    /// one at a time.
    #[inline(always)]
    pub(crate) fn add_all(&mut self, counts: &[u64]) {
        for chunk in counts.chunks(64) {
            let mut ones = [0_u8; 64];
            for (one, &count) in ones.iter_mut().zip(chunk) {
                *one = u8::from(count == 1);
            }
            let ones = crate::block::squeeze(&ones);
            self.direct[1] += u64::from(ones.count_ones());
            let mut rest = !ones & (u64::MAX >> (64 - chunk.len()));
            while rest != 0 {
                self.add(chunk[rest.trailing_zeros() as usize], 1);
                rest &= rest - 1;
            }
        }
    }

    pub(crate) fn merge(&mut self, other: Self) {
        for (sum, kmers) in self.direct.iter_mut().zip(other.direct.iter()) {
            *sum += kmers;
        }
        for (count, kmers) in other.large {
            self.add_large(count, kmers);
        }
    }

    pub(crate) fn finish(self) -> Histogram {
        let direct = self.direct.iter().enumerate();
        Histogram::from_rows(
            direct
                .map(|(count, &kmers)| (count as u64, kmers))
                .chain(self.large),
        )
    }
}

/// Tallies that threads take one at a time and return, or merge at the end.
#[derive(Default)]
pub(crate) struct Tallies(Mutex<Vec<Tally>>);

impl Tallies {
    fn lock(&self) -> std::sync::MutexGuard<'_, Vec<Tally>> {
        self.0.lock().unwrap_or_else(|poison| poison.into_inner())
    }

    /// A tally, perhaps one that has been added to.
    pub(crate) fn take(&self) -> Tally {
        self.lock().pop().unwrap_or_default()
    }

    pub(crate) fn put(&self, tally: Tally) {
        self.lock().push(tally);
    }

    /// Take a tally for `work` to add to, and put it back.
    pub(crate) fn with<T>(&self, work: impl FnOnce(&mut Tally) -> T) -> T {
        let mut tally = self.take();
        let result = work(&mut tally);
        self.put(tally);
        result
    }

    /// All of them together.
    pub(crate) fn finish(&self) -> Histogram {
        let mut all = Tally::default();
        self.lock().drain(..).for_each(|tally| all.merge(tally));
        all.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tallies_add_up() {
        let tallies = Tallies::default();
        let mut state = 5_u64;
        let counts: Vec<u64> = (0..5_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                match state % 100 {
                    0..60 => 1,
                    60..98 => 2 + (state >> 20) % 70,
                    98 => 4090 + (state >> 20) % 12,
                    _ => u64::MAX - (state >> 20) % 3,
                }
            })
            .collect();
        for part in counts.chunks(331) {
            let mut tally = tallies.take();
            tally.add_all(part);
            let other = tallies.take();
            tallies.put(tally);
            tallies.put(other);
        }
        let histogram = tallies.finish();
        let expected = Histogram::from_rows(counts.iter().map(|&count| (count, 1)));
        assert_eq!(histogram, expected);
        assert_eq!(histogram.distinct(), 5_000);
        assert_eq!(
            histogram.total(),
            counts.iter().map(|&count| u128::from(count)).sum()
        );
        assert_eq!(histogram.max_count(), *counts.iter().max().unwrap());
        assert_eq!(
            histogram.get(1),
            counts.iter().filter(|&&count| count == 1).count() as u64
        );
        assert_eq!(histogram.get(100), 0);
        let few = histogram.filtered(CountFilter::between(2, 4));
        assert!(few.rows().iter().all(|row| (2..=4).contains(&row.0)));
    }

    #[test]
    fn rows_are_sorted_joined_and_written() {
        let histogram = Histogram::from_rows([(7, 2), (1, 5), (7, 1), (0, 9), (4, 0)]);
        assert_eq!(histogram.rows(), [(1, 5), (7, 3)]);
        let mut text = Vec::new();
        histogram.write_tsv(&mut text).unwrap();
        assert_eq!(text, b"1\t5\n7\t3\n");
        let mut full = Vec::new();
        let filter = CountFilter::between(5, 9);
        histogram.write_full_tsv(filter, &mut full).unwrap();
        assert_eq!(full, b"5\t0\n6\t0\n7\t3\n");
        let empty = Histogram::default();
        assert_eq!((empty.distinct(), empty.total(), empty.max_count()), (0, 0, 0));
    }
}
