//! Pairs of k-mers that differ at one base, as Smudgeplot's `hetmers` counts
//! them.
//!
//! Smudgeplot's `hetmers` reads a FastK table of the k-mers of both strands
//! (made so by `Symmex`, of those counted at least a threshold) and finds the
//! pairs of them that are the same but at one base, of counts that add up to
//! 1000 or less. It keeps the pairs whose k-mers are in no other such pair,
//! and counts them by the sum and the smaller of their two counts: that is
//! the `.smu` file that Smudgeplot plots.
//!
//! This finds the same pairs, and writes the same file, without its table:
//!
//! - Both strands of every k-mer are sorted together. Two k-mers that differ
//!   at a base of the second half (from base `h = k / 2` on) share their first
//!   `h` bases, so they are next to each other, in a run of k-mers of those
//!   bases; most runs hold one k-mer or two.
//! - A pair that differs in the first half is the reverse complement of one
//!   that differs in the second, so it is counted with that one, as half of
//!   an edge between two canonical k-mers. For odd k, the pairs that differ at
//!   the middle base are their own kind of mirror, found twice, and counted
//!   once.
//! - How many pairs each canonical k-mer is in comes from sorting the ends of
//!   the edges.

use std::io::{self, Write};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

use super::words::{first_bits, words_of};
use super::{Batch, Convert, LongBatch, each_chunk};
use crate::query::revcomp64;
use crate::sorted::poisoned;
use crate::{CountFilter, StrandMode, refused};

/// The largest sum of the counts of a pair that is counted.
const MOST_SUM: usize = 1000;
/// The smaller count of a pair that is written is less than this.
const MOST_LESS: usize = 500;
/// The longest k-mers whose pairs are found.
pub(crate) const MAX_K: usize = 64;

/// Counts above this are all too large for any pair, and are kept as this.
const CLIP: u64 = MOST_SUM as u64 + 1;
/// Runs of up to this many k-mers are compared two at a time.
const SMALL: usize = 8;
/// Ends of edges are sorted in this many parts.
const PARTS: usize = 1 << 10;

/// What [`Convert::hetmers`] finds: how many pairs of k-mers that differ at
/// one base have each sum and smaller count.
pub struct Hetmers {
    /// By sum, then by the smaller count, up to `MOST_SUM / 2`.
    plot: Vec<u64>,
    /// The pairs found, of a sum of up to 1000, and those that are counted:
    /// whose k-mers are in no other pair.
    pairs: u64,
    counted: u64,
}

impl Hetmers {
    /// The pairs found of counts that add up to 1000 or less, those of both
    /// strands counted as one.
    pub fn pairs(&self) -> u64 {
        self.pairs
    }

    /// The pairs whose k-mers are in no other pair, as the `.smu` file counts
    /// them: of both strands, so twice, but for the few that are the reverse
    /// complements of themselves.
    pub fn counted(&self) -> u64 {
        self.counted
    }

    /// Rows of the smaller count, the larger, and how many pairs have them,
    /// in the order of their sums and then of the smaller counts, for those of
    /// a smaller count below 500: Smudgeplot's `.smu` file.
    pub fn rows(&self) -> impl Iterator<Item = (u64, u64, u64)> + '_ {
        (0..=MOST_SUM).flat_map(move |sum| {
            (0..MOST_LESS).filter_map(move |less| {
                let pairs = self.plot[sum * (MOST_SUM / 2 + 1) + less];
                (pairs > 0).then_some((less as u64, (sum - less) as u64, pairs))
            })
        })
    }

    /// Write the rows (see [`Hetmers::rows`]) as Smudgeplot's `.smu` file:
    /// tab-separated, without a header. Returns the number of rows.
    pub fn write_smu(&self, mut writer: impl Write) -> io::Result<u64> {
        let mut rows = 0;
        for (less, more, pairs) in self.rows() {
            writeln!(writer, "{less}\t{more}\t{pairs}")?;
            rows += 1;
        }
        Ok(rows)
    }
}

impl Convert {
    /// Find the pairs of k-mers that differ at one base, of those whose counts
    /// match the filter, as Smudgeplot's `hetmers` does of a FastK table of
    /// k-mers counted at least the filter's least count. The k-mers must be
    /// canonical, of up to 64 bases. Sorting stays within the memory,
    /// with a temporary file for what does not fit.
    pub fn hetmers(&self) -> io::Result<Hetmers> {
        let about = self.source.about();
        if about.strand != StrandMode::Canonical {
            return Err(refused(
                "pairs are of canonical k-mers: count them without --forward",
            ));
        }
        if about.k > MAX_K {
            return Err(refused(format!(
                "pairs are of k-mers of up to {MAX_K} bases"
            )));
        }
        match about.k {
            ..=32 => self.short_pairs(),
            _ => self.long_pairs(),
        }
    }

    /// The pairs of k-mers of k <= 32.
    fn short_pairs(&self) -> io::Result<Hetmers> {
        let about = self.source.about();
        let (k, filter, unique) = (about.k, self.filter, about.unique);
        // A pair that differs in the second half shares the first, so those
        // k-mers are in one bucket. The sorter is made for all k-mers, of
        // which the filter leaves few: it keeps what it can in memory.
        let sorter = self
            .sorter(2 * k as u32, about.kmers.saturating_mul(2))?
            .grouping(2 * (k / 2) as u32)
            .holding(self.memory / 4);
        let batches = each_chunk(
            &*self.source,
            self.threads,
            Batch::default,
            |batch, chunk| {
                for (&kmer, &count) in chunk.keys.iter().zip(&chunk.counts) {
                    // K-mers that come twice are counted once they are one.
                    let count = match unique {
                        true if !filter.matches(count) => continue,
                        true => count.min(CLIP),
                        false => count,
                    };
                    let reverse = revcomp64(kmer, k);
                    sorter.push(batch, [(kmer, count)])?;
                    if reverse != kmer {
                        sorter.push(batch, [(reverse, count)])?;
                    }
                }
                Ok(())
            },
        )?;
        for mut batch in batches {
            sorter.flush(&mut batch)?;
        }
        let (edges, pool) = (Edges::new(), Pool::default());
        sorter.write(self.threads, &mut io::sink(), |entries, _| {
            pool.with(|kept| edges.add(kept.find(k, filter, entries)))
        })?;
        edges.count(self.threads)
    }

    /// The pairs of k-mers of 33 to 64 bases.
    fn long_pairs(&self) -> io::Result<Hetmers> {
        let about = self.source.about();
        let (k, filter, unique) = (about.k, self.filter, about.unique);
        debug_assert_eq!(words_of(k), 2);
        let sorter = self
            .long_sorter(3, first_bits(k), about.kmers.saturating_mul(2))?
            .holding(self.memory / 4);
        let batches = each_chunk(
            &*self.source,
            self.threads,
            LongBatch::default,
            |batch, chunk| {
                for (key, &count) in chunk.keys.as_chunks::<2>().0.iter().zip(&chunk.counts) {
                    let count = match unique {
                        true if !filter.matches(count) => continue,
                        true => count.min(CLIP),
                        false => count,
                    };
                    let kmer = u128::from(key[0]) << 64 | u128::from(key[1]);
                    let reverse = kmer.reverse_complement(k);
                    sorter.push(batch, &[key[0], key[1], count])?;
                    if reverse != kmer {
                        sorter.push(batch, &[(reverse >> 64) as u64, reverse as u64, count])?;
                    }
                }
                Ok(())
            },
        )?;
        for mut batch in batches {
            sorter.flush(&mut batch)?;
        }
        let (edges, pool) = (Edges::new(), Pool::default());
        sorter.write(self.threads, &mut io::sink(), |_, records, _| {
            let records = records.as_chunks::<3>().0.iter();
            let entries = records.map(|r| (u128::from(r[0]) << 64 | u128::from(r[1]), r[2]));
            pool.with(|kept| edges.add(kept.find(k, filter, entries)))
        })?;
        edges.count(self.threads)
    }
}

/// The k-mers of a bucket that are kept, with their counts, up to [`CLIP`].
struct Entries<K> {
    keys: Vec<K>,
    counts: Vec<u16>,
}

impl<K: Kmer> Entries<K> {
    /// The edges of the pairs of `entries`, k-mers of both strands of one
    /// bucket, sorted, of those whose counts match `filter`.
    fn find(
        &mut self,
        k: usize,
        filter: CountFilter,
        entries: impl Iterator<Item = (K, u64)>,
    ) -> Found<K> {
        self.keys.clear();
        self.counts.clear();
        let mut entries = entries.peekable();
        while let Some((key, mut count)) = entries.next() {
            // K-mers that come twice are made one.
            while let Some((_, more)) = entries.next_if(|&(next, _)| next == key) {
                count += more;
            }
            if filter.matches(count) {
                self.keys.push(key);
                self.counts.push(count.min(CLIP) as u16);
            }
        }
        let mut pairs = Pairs::new(k);
        pairs.bucket(&self.keys, &self.counts);
        pairs.found
    }
}

/// Buffers of entries, for each thread to use one at a time.
struct Pool<K>(Mutex<Vec<Entries<K>>>);

impl<K> Default for Pool<K> {
    fn default() -> Self {
        Self(Mutex::default())
    }
}

impl<K: Kmer> Pool<K> {
    fn with<T>(&self, work: impl FnOnce(&mut Entries<K>) -> io::Result<T>) -> io::Result<T> {
        let entries = self.0.lock().map_err(poisoned)?.pop();
        let mut entries = entries.unwrap_or_else(|| Entries {
            keys: Vec::new(),
            counts: Vec::new(),
        });
        let result = work(&mut entries);
        self.0.lock().map_err(poisoned)?.push(entries);
        result
    }
}

/// A k-mer of up to 32 bases, or of up to 64, of two bits a base, the first
/// highest.
trait Kmer: Copy + Ord + Send + Sync + 'static {
    /// The bits from `shift` up.
    fn above(self, shift: u32) -> Self;
    /// The bits below `shift`.
    fn below(self, shift: u32) -> Self;
    /// The base whose lower bit is `shift`.
    fn base(self, shift: u32) -> usize;
    /// Where `self` and `other` differ, as the lower bit of the base, if they
    /// differ at one base.
    fn one_apart(self, other: Self) -> Option<u32>;
    fn reverse_complement(self, k: usize) -> Self;
    /// Bits of the k-mer that are spread over all values.
    fn mixed(self) -> u64;
}

const LOW_BITS: u64 = 0x5555_5555_5555_5555;

impl Kmer for u64 {
    #[inline(always)]
    fn above(self, shift: u32) -> Self {
        self.checked_shr(shift).unwrap_or(0)
    }

    #[inline(always)]
    fn below(self, shift: u32) -> Self {
        self & !(u64::MAX.checked_shl(shift).unwrap_or(0))
    }

    #[inline(always)]
    fn base(self, shift: u32) -> usize {
        (self >> shift) as usize & 3
    }

    #[inline(always)]
    fn one_apart(self, other: Self) -> Option<u32> {
        let apart = self ^ other;
        let bases = (apart | apart >> 1) & LOW_BITS;
        (bases.count_ones() == 1).then(|| bases.trailing_zeros())
    }

    #[inline(always)]
    fn reverse_complement(self, k: usize) -> Self {
        revcomp64(self, k)
    }

    #[inline(always)]
    fn mixed(self) -> u64 {
        self.wrapping_mul(0x9e37_79b9_7f4a_7c15)
    }
}

impl Kmer for u128 {
    #[inline(always)]
    fn above(self, shift: u32) -> Self {
        self.checked_shr(shift).unwrap_or(0)
    }

    #[inline(always)]
    fn below(self, shift: u32) -> Self {
        self & !(u128::MAX.checked_shl(shift).unwrap_or(0))
    }

    #[inline(always)]
    fn base(self, shift: u32) -> usize {
        (self >> shift) as usize & 3
    }

    #[inline(always)]
    fn one_apart(self, other: Self) -> Option<u32> {
        let apart = self ^ other;
        let bases = (apart | apart >> 1) & (u128::from(LOW_BITS) << 64 | u128::from(LOW_BITS));
        (bases.count_ones() == 1).then(|| bases.trailing_zeros())
    }

    #[inline(always)]
    fn reverse_complement(self, k: usize) -> Self {
        // Both words, of 32 bases each, reversed and swapped, less the bases
        // above the k-mer's.
        let (high, low) = ((self >> 64) as u64, self as u64);
        let whole = u128::from(revcomp64(low, 32)) << 64 | u128::from(revcomp64(high, 32));
        whole >> (2 * (64 - k))
    }

    #[inline(always)]
    fn mixed(self) -> u64 {
        ((self >> 64) as u64 ^ (self as u64).rotate_left(29)).wrapping_mul(0x9e37_79b9_7f4a_7c15)
    }
}

/// An edge: the sum of the counts of a pair, the smaller of them, and how
/// many pairs of both strands it is, in one word.
#[inline(always)]
fn edge(sum: u64, less: u64, pairs: u32) -> u32 {
    (sum as u32) << 12 | (less as u32) << 2 | pairs
}

/// A canonical k-mer at an end of an edge, and a tag: the number of the edge,
/// shifted by two, and how many pairs of the edge the k-mer is in.
type End<K> = (K, u64);

/// The edges and their ends that one bucket found.
struct Found<K> {
    edges: Vec<u32>,
    ends: Vec<End<K>>,
}

impl<K> Default for Found<K> {
    fn default() -> Self {
        Self {
            edges: Vec::new(),
            ends: Vec::new(),
        }
    }
}

/// Finds the pairs of the sorted k-mers of both strands of one bucket.
struct Pairs<K> {
    k: usize,
    /// The shift of the first base of the second half, and of the middle base
    /// of odd k.
    half: u32,
    middle: Option<u32>,
    found: Found<K>,
}

impl<K: Kmer> Pairs<K> {
    fn new(k: usize) -> Self {
        let middle = (k % 2 == 1).then_some(2 * (k as u32 / 2));
        // The second half begins after the first k / 2 bases.
        let half = 2 * (k - k / 2) as u32;
        Self {
            k,
            half,
            middle,
            found: Found::default(),
        }
    }

    /// Find the pairs of `keys`, sorted, whose counts are `counts`.
    fn bucket(&mut self, keys: &[K], counts: &[u16]) {
        let mut start = 0;
        while start < keys.len() {
            let first = keys[start].above(self.half);
            let mut end = start + 1;
            while end < keys.len() && keys[end].above(self.half) == first {
                end += 1;
            }
            if end - start > 1 {
                self.run(&keys[start..end], &counts[start..end], self.half - 2);
            }
            start = end;
        }
    }

    /// Find the pairs of `keys`, which share their bases above `shift`, that
    /// differ at the base at `shift` or below.
    fn run(&mut self, keys: &[K], counts: &[u16], shift: u32) {
        if keys.len() <= SMALL {
            for (i, &x) in keys.iter().enumerate() {
                for (j, &y) in keys.iter().enumerate().skip(i + 1) {
                    if let Some(at) = x.one_apart(y) {
                        self.pair(x, counts[i], y, counts[j], at);
                    }
                }
            }
            return;
        }
        // Those of each base at `shift`, each sorted by the bases below.
        let mut bounds = [0; 5];
        for (base, bound) in bounds.iter_mut().enumerate().skip(1) {
            *bound = keys.partition_point(|key| key.base(shift) < base);
        }
        bounds[4] = keys.len();
        // Those of the same bases below differ at `shift` only.
        let mut at = [bounds[0], bounds[1], bounds[2], bounds[3]];
        loop {
            let mut least: Option<K> = None;
            for base in 0..4 {
                if at[base] < bounds[base + 1] {
                    let below = keys[at[base]].below(shift);
                    least = Some(least.map_or(below, |least: K| least.min(below)));
                }
            }
            let Some(least) = least else { break };
            let mut same = [0; 4];
            let mut n = 0;
            for base in 0..4 {
                if at[base] < bounds[base + 1] && keys[at[base]].below(shift) == least {
                    same[n] = at[base];
                    n += 1;
                    at[base] += 1;
                }
            }
            for i in 0..n {
                for j in i + 1..n {
                    let (x, y) = (same[i], same[j]);
                    self.pair(keys[x], counts[x], keys[y], counts[y], shift);
                }
            }
        }
        if shift > 0 {
            for base in 0..4 {
                let range = bounds[base]..bounds[base + 1];
                if range.len() > 1 {
                    self.run(&keys[range.clone()], &counts[range], shift - 2);
                }
            }
        }
    }

    /// Count a pair of k-mers that differ at the base at `shift`.
    #[inline]
    fn pair(&mut self, x: K, x_count: u16, y: K, y_count: u16, shift: u32) {
        let (x_count, y_count) = (u64::from(x_count), u64::from(y_count));
        let sum = x_count + y_count;
        if sum > MOST_SUM as u64 {
            return;
        }
        let (x_reverse, y_reverse) = (x.reverse_complement(self.k), y.reverse_complement(self.k));
        // Of a pair that differs at the middle base, and its reverse
        // complements, the one of the least k-mer is counted, as both: but a
        // pair of a k-mer and its own reverse complement is one.
        let pairs = match self.middle == Some(shift) {
            true => match x.min(y).cmp(&x_reverse.min(y_reverse)) {
                std::cmp::Ordering::Less => 2,
                std::cmp::Ordering::Equal => 1,
                std::cmp::Ordering::Greater => return,
            },
            false => 2,
        };
        let number = self.found.edges.len() as u64;
        self.found
            .edges
            .push(edge(sum, x_count.min(y_count), pairs));
        let (a, b) = (x.min(x_reverse), y.min(y_reverse));
        if a == b {
            self.found.ends.push((a, number << 2 | 1));
        } else {
            // A k-mer that is its own reverse complement is in both pairs.
            let tag = |palindrome: bool| number << 2 | if palindrome { 2 } else { 1 };
            self.found.ends.push((a, tag(x == x_reverse)));
            self.found.ends.push((b, tag(y == y_reverse)));
        }
    }
}

/// Edges found by all buckets, numbered in the order they come in.
struct Edges<K> {
    next: AtomicU64,
    found: Mutex<Vec<(u64, Found<K>)>>,
}

impl<K: Kmer> Edges<K> {
    fn new() -> Self {
        Self {
            next: AtomicU64::new(0),
            found: Mutex::new(Vec::new()),
        }
    }

    /// Number the edges of `found`, and keep them.
    fn add(&self, mut found: Found<K>) -> io::Result<()> {
        if found.edges.is_empty() {
            return Ok(());
        }
        let first = self
            .next
            .fetch_add(found.edges.len() as u64, Ordering::Relaxed);
        for (_, tag) in &mut found.ends {
            *tag += first << 2;
        }
        self.found.lock().map_err(poisoned)?.push((first, found));
        Ok(())
    }

    /// Count the edges whose ends are in no other, on `threads` threads.
    fn count(self, threads: usize) -> io::Result<Hetmers> {
        let edges = self.next.into_inner();
        let mut found = self.found.into_inner().map_err(poisoned)?;
        // Each thread puts the ends of some buckets into parts of its own, by
        // their k-mers, and each part is then sorted, of all threads.
        let ends: Vec<Mutex<Vec<End<K>>>> = found
            .iter_mut()
            .map(|(_, found)| Mutex::new(std::mem::take(&mut found.ends)))
            .collect();
        let parts: Vec<Mutex<Vec<Vec<End<K>>>>> = (0..PARTS).map(|_| Mutex::default()).collect();
        let next = AtomicUsize::new(0);
        run(threads, || {
            let mut own: Vec<Vec<End<K>>> = (0..PARTS).map(|_| Vec::new()).collect();
            while let Some(ends) = ends.get(next.fetch_add(1, Ordering::Relaxed)) {
                for end in std::mem::take(&mut *ends.lock().map_err(poisoned)?) {
                    own[(end.0.mixed() >> 54) as usize % PARTS].push(end);
                }
            }
            for (part, own) in parts.iter().zip(own) {
                if !own.is_empty() {
                    part.lock().map_err(poisoned)?.push(own);
                }
            }
            Ok(())
        })?;
        drop(ends);
        // An edge is left out if a k-mer at an end of it is in another pair,
        // or in both pairs of it.
        let shared: Vec<AtomicU64> = (0..edges.div_ceil(64)).map(|_| AtomicU64::new(0)).collect();
        let next = AtomicUsize::new(0);
        run(threads, || {
            let mut ends = Vec::new();
            while let Some(part) = parts.get(next.fetch_add(1, Ordering::Relaxed)) {
                ends.clear();
                for own in std::mem::take(&mut *part.lock().map_err(poisoned)?) {
                    ends.extend_from_slice(&own);
                }
                ends.sort_unstable_by_key(|&(kmer, _)| kmer);
                for run in ends.chunk_by(|a, b| a.0 == b.0) {
                    if run.len() > 1 || run[0].1 & 3 > 1 {
                        for &(_, tag) in run {
                            let number = tag >> 2;
                            shared[(number / 64) as usize]
                                .fetch_or(1 << (number % 64), Ordering::Relaxed);
                        }
                    }
                }
            }
            Ok(())
        })?;
        let mut plot = vec![0; (MOST_SUM + 1) * (MOST_SUM / 2 + 1)];
        let mut counted = 0;
        for &(first, ref found) in &found {
            for (number, &edge) in (first..).zip(&found.edges) {
                let left_out =
                    shared[(number / 64) as usize].load(Ordering::Relaxed) >> (number % 64) & 1;
                if left_out == 0 {
                    let (sum, less, pairs) = (edge >> 12, edge >> 2 & 0x3ff, u64::from(edge & 3));
                    plot[sum as usize * (MOST_SUM / 2 + 1) + less as usize] += pairs;
                    counted += pairs;
                }
            }
        }
        Ok(Hetmers {
            plot,
            pairs: edges,
            counted,
        })
    }
}

/// Run `work` on `threads` threads, and return the first error.
fn run(threads: usize, work: impl Fn() -> io::Result<()> + Sync) -> io::Result<()> {
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads.max(1)).map(|_| scope.spawn(&work)).collect();
        workers
            .into_iter()
            .try_for_each(|worker| worker.join().map_err(poisoned)?)
    })
}
