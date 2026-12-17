//! Counting the k-mers of one bin by sorting, for k from 33 to
//! [`MAX_K`](crate::superkmer::MAX_K).
//!
//! It goes as `super` describes for k <= 32, but a k-mer of `N` words takes an
//! update of `W` words. An update is made of the k-mer's **sort key**: its
//! value in a database (see `crate::database`) in the first word, and in the
//! words after it what its key there has beside the value, as a number, and
//! zeros below. So keys sort as a database has them, and the value spreads
//! keys evenly over groups and buckets.
//!
//! - Of k <= 128, beside the value are the bits of the k-mer above its lowest
//!   64, of which the value is a permutation: `W = N`.
//! - Of longer k, beside the value, a hash, are all the bases: `W = N + 1`.
//!
//! The top bits of the value choose the group of an update and are not kept
//! in it: the update is the sort key shifted up by as many bits, and the bits
//! that this frees at the bottom, with those that were zero, hold its weight.
//! Updates then sort as arrays of words do, and those of one k-mer are next to
//! each other.
//!
//! With one word more than that, which is zero in a sort key, any `u32` fits
//! where the weight is: such updates are **labelled**, with the record that
//! they are of, say, and are drained with their labels rather than summed (see
//! [`Updates::drain_labelled`]). Those of k <= 32 are too, as `W = 2`.

use std::io;

use super::{Keys, LARGE_BUCKET, Update, Updates, divide, insertion_sort, reverse_bases};
use crate::Error;
use crate::convert::first_bits;
use crate::sink::{Output, push_words_row};
use crate::superkmer::MAX_RUN;
use crate::table::{C1, C2, Mixer, SEED, key_bits};
use crate::table_wide::{M3, mix_folded, unmix_folded};

/// Words of a k-mer of `k` bases.
#[inline(always)]
pub(crate) const fn words_of(k: usize) -> usize {
    k.div_ceil(32)
}

/// How k-mers of `N` words are made sort keys of `W` words, and back. With a
/// word for labels, `N` may be 1.
///
/// A k-mer is a number of 2k bits, two a base (A, C, G and T are 0 to 3), the
/// first base highest: in `N` words, the most significant first, which holds
/// what is left over, lowest.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Shape<const N: usize, const W: usize> {
    k: usize,
    /// Bits of the first word of a k-mer, 2 to 64.
    top: u32,
    /// Low bits of a sort key that are zero, but for the word of a label.
    free: u32,
    /// Bytes that a key has beside its value in a database.
    extra: usize,
    /// The permutation that makes the values of whole keys of their hash, or
    /// of k-mers of one word.
    mixer: Mixer,
}

impl<const N: usize, const W: usize> Shape<N, W> {
    /// Whether keys have the k-mer's high bits beside the value (k <= 128),
    /// rather than all of it.
    const WIDE: bool = N <= 4;
    /// Whether there is a word for a label after the sort key.
    const LABELLED: bool = W == if Self::WIDE { N + 1 } else { N + 2 };

    /// What the words of a k-mer above its lowest come to, as
    /// `crate::table_wide::HighKey::fold` has it.
    #[inline(always)]
    fn fold(kmer: &[u64; N]) -> u64 {
        // The words above the lowest, the lowest of them first.
        const FACTORS: [u64; 3] = [C1, C2, M3];
        let mut fold = 0;
        for index in 0..N - 1 {
            fold ^= kmer[N - 2 - index].wrapping_mul(FACTORS[index % 3]);
        }
        fold
    }

    /// The sort key of a k-mer.
    #[inline(always)]
    pub(crate) fn sort_key(&self, kmer: &[u64; N]) -> [u64; W] {
        let mut key = [0; W];
        if N == 1 {
            key[0] = self.mixer.mix(kmer[0]) << self.free;
        } else if Self::WIDE {
            key[0] = mix_folded(Self::fold(kmer), kmer[N - 1]);
            // The high words, shifted to the top. A shift by 64 in two steps,
            // for when there is none to do.
            let shift = self.free;
            for index in 0..N - 1 {
                let next = if index + 2 < N { kmer[index + 1] } else { 0 };
                key[1 + index] = (kmer[index] << shift) | ((next >> 1) >> (63 - shift));
            }
        } else {
            // `crate::database::hash_whole` of the bytes of the key, which are
            // those of the words, little-endian, the lowest first; and those
            // bytes, eight to a big-endian word.
            let mut hash = self.k.div_ceil(4) as u64;
            for index in 0..N {
                let word = kmer[N - 1 - index];
                hash = (hash ^ word)
                    .rotate_left(29)
                    .wrapping_mul(0x9e37_79b9_7f4a_7c15);
                key[1 + index] = word.swap_bytes();
            }
            key[0] = self.mixer.mix(hash);
        }
        key
    }

    /// Append what the key of a k-mer has beside its value in a database,
    /// [`Self::extra`] bytes, of its sort key.
    #[inline(always)]
    pub(crate) fn push_extra(&self, key: &[u64; W], extra: &mut Vec<u8>) {
        let start = extra.len();
        if Self::WIDE {
            // The words above the lowest, as a little-endian number.
            let kmer = self.kmer_high(key);
            for index in 0..N - 1 {
                extra.extend_from_slice(&kmer[N - 2 - index].to_le_bytes());
            }
        } else {
            for word in &key[1..] {
                extra.extend_from_slice(&word.to_be_bytes());
            }
        }
        extra.truncate(start + self.extra);
    }

    /// The words of the k-mer of a sort key of k <= 128 but its lowest.
    #[inline(always)]
    fn kmer_high(&self, key: &[u64; W]) -> [u64; N] {
        let shift = self.free;
        let mut kmer = [0; N];
        for index in 0..N - 1 {
            let before = if index > 0 { key[index] } else { 0 };
            kmer[index] = (key[1 + index] >> shift) | ((before << 1) << (63 - shift));
        }
        kmer
    }
}

impl<const N: usize, const W: usize> Keys for Shape<N, W> {
    type Update = [u64; W];
    type Kmer = [u64; N];

    fn new(k: usize) -> Self {
        const {
            assert!(Self::LABELLED || N >= 2 && W == if Self::WIDE { N } else { N + 1 });
        }
        assert!(words_of(k) == N, "k = {k} has other words");
        let top = first_bits(k);
        let (free, extra) = match Self::WIDE {
            true => (64 - top, (2 * k).saturating_sub(64).div_ceil(8)),
            false => (64 - 8 * top.div_ceil(8), k.div_ceil(4)),
        };
        let mixer = Mixer::new(if N == 1 { key_bits(k) } else { 64 }, SEED);
        Self { k, top, free, extra, mixer }
    }

    #[inline(always)]
    fn k(&self) -> usize {
        self.k
    }

    fn free(&self) -> u32 {
        self.free + if Self::LABELLED { 64 } else { 0 }
    }

    #[inline(always)]
    fn kmer(&self, key: &[u64; W]) -> [u64; N] {
        if N == 1 {
            return [self.mixer.unmix(key[0] >> self.free); N];
        }
        if Self::WIDE {
            let mut kmer = self.kmer_high(key);
            kmer[N - 1] = unmix_folded(Self::fold(&kmer), key[0]);
            return kmer;
        }
        std::array::from_fn(|index| key[N - index].swap_bytes())
    }

    fn columns<'a>(
        &self,
        keys: &'a [[u64; W]],
        values: &'a mut Vec<u64>,
        extra: &mut Vec<u8>,
    ) -> &'a [u64] {
        values.clear();
        for key in keys {
            values.push(if N == 1 { key[0] >> self.free } else { key[0] });
            self.push_extra(key, extra);
        }
        values
    }

    fn push_rows(
        &self,
        keys: &[[u64; W]],
        counts: &[u64],
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        for (key, &count) in keys.iter().zip(counts) {
            push_words_row(self.kmer(key), self.k, count, output.buffer());
            output.added()?;
        }
        Ok(())
    }

    #[inline(always)]
    fn expand<const R: usize, const CANONICAL: bool, const RARE: bool>(
        updates: &mut Updates<Self, R>,
        words: &[u64; R],
        kmers: usize,
        copies: u64,
    ) -> Result<(), Error> {
        const { assert!(R >= (MAX_RUN + 32 * N - 1).div_ceil(32)) };
        let (k, top) = (updates.keys.k, updates.keys.top);
        let mask = u64::MAX >> (64 - top);
        // The first k-mer: the first 2k bits. Shifts by 64 are done in two
        // steps, for when there is none to do.
        let mut forward = [0; N];
        forward[0] = words[0] >> (64 - top);
        for index in 1..N {
            forward[index] = ((words[index - 1] << (top - 1)) << 1) | (words[index] >> (64 - top));
        }
        // Its reverse complement: that of all bits of its words, less the
        // bases beyond k, which come last.
        let mut reverse = [0; N];
        if CANONICAL {
            let flipped: [u64; N] =
                std::array::from_fn(|index| reverse_bases(forward[N - 1 - index]));
            let shift = 64 - top;
            for index in 0..N {
                let before = if index > 0 { flipped[index - 1] } else { 0 };
                reverse[index] = (flipped[index] >> shift) | ((before << 1) << (63 - shift));
            }
        }
        // The bases after the first k-mer, 32 at a time.
        let after = |chunk: usize| {
            let bit = 2 * k + 64 * chunk;
            let (index, shift) = (bit / 64, (bit % 64) as u32);
            let low = if index + 1 < R { words[index + 1] } else { 0 };
            (words[index] << shift) | ((low >> 1) >> (63 - shift))
        };
        let high = top - 2;
        let mut left = kmers;
        let mut chunk = 0;
        loop {
            let mut bases = after(chunk);
            for _ in 0..left.min(32) {
                updates.emit::<CANONICAL, RARE>(&forward, &reverse, copies)?;
                let base = bases >> 62;
                bases <<= 2;
                for index in 0..N - 1 {
                    forward[index] = (forward[index] << 2) | (forward[index + 1] >> 62);
                }
                forward[N - 1] = (forward[N - 1] << 2) | base;
                forward[0] &= mask;
                if CANONICAL {
                    for index in (1..N).rev() {
                        reverse[index] = (reverse[index] >> 2) | (reverse[index - 1] << 62);
                    }
                    reverse[0] = (reverse[0] >> 2) | ((base ^ 3) << high);
                }
            }
            if left <= 32 {
                return Ok(());
            }
            left -= 32;
            chunk += 1;
        }
    }
}

impl<const N: usize, const W: usize, const R: usize> Updates<Shape<N, W>, R> {
    /// Add the update of the canonical one of a k-mer and its reverse
    /// complement, or of the k-mer, with `copies` occurrences.
    #[inline(always)]
    fn emit<const CANONICAL: bool, const RARE: bool>(
        &mut self,
        forward: &[u64; N],
        reverse: &[u64; N],
        copies: u64,
    ) -> Result<(), Error> {
        let kmer = if CANONICAL {
            // Whether the reverse complement is less, without branches: from
            // the lowest word up, less in this one, or the same and less below.
            let mut less = false;
            for index in (0..N).rev() {
                less =
                    (reverse[index] < forward[index]) | ((reverse[index] == forward[index]) & less);
            }
            let chosen = u64::from(less).wrapping_neg();
            std::array::from_fn(|index| (reverse[index] & chosen) | (forward[index] & !chosen))
        } else {
            *forward
        };
        let key = self.keys.sort_key(&kmer);
        let (group_bits, weight_bits) = (self.group_bits, self.weight_bits);
        let heaviest = u64::MAX >> (64 - weight_bits);
        if RARE {
            // Of the value, as the low bits of a key of one word are zero.
            let value = if N == 1 { key[0] >> self.keys.free } else { key[0] };
            if self.passes > 1 && value % self.passes != self.pass {
                return Ok(());
            }
            if copies > heaviest {
                self.heavy.push((key, copies - heaviest));
            }
        }
        // The group bits leave at the top, and the weight comes in below.
        let mut update = [0; W];
        for word in 0..W - 1 {
            update[word] = (key[word] << group_bits) | (key[word + 1] >> (64 - group_bits));
        }
        update[W - 1] = (key[W - 1] << group_bits) | copies.min(heaviest);
        // SAFETY: there are `1 << group_bits` groups, and the index has that
        // many bits.
        unsafe { self.push((key[0] >> (64 - group_bits)) as usize, update) }
    }
}

impl<const W: usize> Update for [u64; W] {
    const ZERO: Self = [0; W];

    #[inline(always)]
    fn first(&self) -> u64 {
        self[0]
    }

    #[inline(always)]
    fn last(&self) -> u64 {
        self[W - 1]
    }

    fn flipped(mut self) -> Self {
        self[0] = !self[0];
        self
    }

    #[inline(always)]
    fn same_key(&self, other: &Self, weight_bits: u32) -> bool {
        let mut differ = (self[W - 1] ^ other[W - 1]) >> weight_bits;
        for word in 0..W - 1 {
            differ |= self[word] ^ other[word];
        }
        differ == 0
    }

    #[inline(always)]
    fn low_bits(group_bits: u32, _: u32) -> u32 {
        64 - group_bits
    }

    /// By the top bits of their first words into buckets of a few updates
    /// each, and then each bucket, by insertion. Those top bits are of values,
    /// which spread evenly. A bucket far larger than the rest (many copies of
    /// one k-mer with different weights) is sorted on its own.
    #[inline(always)]
    fn sort(updates: &[Self], sorted: &mut [Self], counts: &mut Vec<u32>) {
        debug_assert_eq!(updates.len(), sorted.len());
        if sorted.len() <= 32 {
            sorted.copy_from_slice(updates);
            insertion_sort(sorted);
            return;
        }
        let (buckets, largest) = divide(updates, sorted, counts);
        let mut begin = 0;
        for &end in &counts[..buckets] {
            let bucket = &mut sorted[begin as usize..end as usize];
            if largest > LARGE_BUCKET && bucket.len() > LARGE_BUCKET as usize {
                bucket.sort_unstable();
            } else {
                insertion_sort(bucket);
            }
            begin = end;
        }
    }

    #[inline(always)]
    fn kept(self, _: u64, _: u32) -> Self {
        self
    }

    /// The group bits come back at the top, and the weight leaves below.
    #[inline(always)]
    fn restore(kept: &mut [Self], group: u64, group_bits: u32, weight_bits: u32) {
        let base = group << (64 - group_bits);
        for key in kept {
            let mut update = *key;
            update[W - 1] &= u64::MAX << weight_bits;
            key[0] = base | (update[0] >> group_bits);
            for word in 1..W {
                key[word] = (update[word - 1] << (64 - group_bits)) | (update[word] >> group_bits);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::database::hash_whole;
    use crate::histogram::Tally;
    use crate::sortcount::{Merger, RECORD_SLACK};
    use crate::superkmer::{Cutter, Scratch, record_bytes, record_room};
    use crate::table_wide::mix_lo;
    use crate::CountFilter;

    fn reads(k: usize, seed: u64) -> Vec<Vec<u8>> {
        let mut state = seed;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            state >> 33
        };
        let genome: Vec<u8> = (0..3000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
        let mut reads = Vec::new();
        for index in 0..400 {
            let length = k + (next() % 200) as usize;
            let start = (next() as usize) % (genome.len() - length);
            let mut read = genome[start..start + length].to_vec();
            if index % 7 == 0 {
                read[(next() as usize) % length] = b'N';
            }
            if index % 5 == 0 {
                // A low-complexity read, of which every k-mer is the same.
                read = vec![b'A'; length];
            }
            reads.push(read);
        }
        reads
    }

    /// The records of cutting `reads`, followed by the slack.
    fn block(k: usize, canonical: bool, reads: &[Vec<u8>]) -> Vec<u8> {
        let cutter = Cutter::new(k, canonical);
        let mut scratch = Scratch::new();
        let mut block = Vec::new();
        for read in reads {
            cutter
                .cut(read, &mut scratch, |run| {
                    let mut record = vec![0; record_room(k)];
                    // SAFETY: there is room for a record.
                    unsafe { run.write_long(record.as_mut_ptr(), k) };
                    block.extend_from_slice(&record[..record_bytes(run.kmers, k)]);
                    Ok::<_, ()>(())
                })
                .unwrap();
        }
        block.extend_from_slice(&[0; RECORD_SLACK]);
        block
    }

    fn codes(kmer: &[u8]) -> Vec<u8> {
        kmer.iter()
            .map(|&base| crate::DNA_BASES[usize::from(base)])
            .collect()
    }

    fn naive(k: usize, canonical: bool, reads: &[Vec<u8>]) -> BTreeMap<Vec<u8>, u64> {
        let mut counts = BTreeMap::new();
        for read in reads {
            for kmer in read.windows(k).map(codes) {
                if kmer.contains(&u8::MAX) {
                    continue;
                }
                let reverse: Vec<u8> = kmer.iter().rev().map(|code| code ^ 3).collect();
                let kmer = if canonical && reverse < kmer {
                    reverse
                } else {
                    kmer
                };
                *counts.entry(kmer).or_insert(0) += 1;
            }
        }
        counts
    }

    fn words<const N: usize>(codes: &[u8]) -> [u64; N] {
        let mut words = [0; N];
        for &code in codes {
            for index in 0..N - 1 {
                words[index] = (words[index] << 2) | (words[index + 1] >> 62);
            }
            words[N - 1] = (words[N - 1] << 2) | u64::from(code);
        }
        words
    }

    fn bases<const N: usize>(k: usize, words: &[u64; N]) -> Vec<u8> {
        (0..k)
            .map(|at| {
                let bit = 2 * (k - 1 - at);
                (words[N - 1 - bit / 64] >> (bit % 64) & 3) as u8
            })
            .collect()
    }

    /// The value and extra bytes of a key in a database, as `crate::database`
    /// describes them.
    fn database_key<const N: usize>(k: usize, kmer: &[u64; N]) -> (u64, Vec<u8>) {
        let mut bytes = Vec::new();
        for word in kmer.iter().rev() {
            bytes.extend_from_slice(&word.to_le_bytes());
        }
        if k <= 128 {
            let mut high = [0; 3];
            for (to, word) in high.iter_mut().zip(kmer[..N - 1].iter().rev()) {
                *to = *word;
            }
            let extra = bytes[8..8 + (2 * k - 64).div_ceil(8)].to_vec();
            (mix_lo(high, kmer[N - 1]), extra)
        } else {
            bytes.truncate(k.div_ceil(4));
            (hash_whole(&bytes), bytes)
        }
    }

    fn check<const N: usize, const W: usize, const R: usize>(k: usize) {
        let shape = Shape::<N, W>::new(k);
        for canonical in [false, true] {
            let reads = reads(k, k as u64);
            let block = block(k, canonical, &reads);
            let expected = naive(k, canonical, &reads);
            // Updates directly, with little room and with plenty, and through
            // the merger; in one pass and in three.
            for (room, merge, passes) in [
                (16, false, 1),
                (100_000, false, 1),
                (1000, true, 1),
                (1000, true, 3),
            ] {
                let mut updates = Updates::<Shape<N, W>, R>::new(k, canonical);
                let mut found = BTreeMap::new();
                let mut tally = Tally::default();
                let mut last = None;
                for pass in 0..passes {
                    updates.reserve(room).unwrap();
                    updates.set_pass(pass, passes);
                    if merge {
                        let mut merger = Merger::new(1 << 20);
                        merger.reserve(50).unwrap();
                        updates.merge_block(&mut merger, &block).unwrap();
                        updates.finish_merging(&mut merger).unwrap();
                    } else {
                        updates.add_block(&block).unwrap();
                    }
                    let mut previous = None;
                    updates
                        .drain(CountFilter::default(), Some(&mut tally), |keys, counts| {
                            for (key, &count) in keys.iter().zip(counts) {
                                assert!(previous < Some(*key), "k={k}: keys out of order");
                                previous = Some(*key);
                                assert_eq!(key[0] % passes, pass);
                                let kmer = shape.kmer(key);
                                assert_eq!(shape.sort_key(&kmer), *key);
                                let (value, extra) = database_key(k, &kmer);
                                assert_eq!(key[0], value, "k={k}");
                                let mut pushed = Vec::new();
                                shape.push_extra(key, &mut pushed);
                                assert_eq!(pushed, extra, "k={k}");
                                assert!(found.insert(bases(k, &kmer), count).is_none());
                            }
                            Ok(())
                        })
                        .unwrap();
                    last = previous;
                }
                assert!(last.is_some());
                assert!(
                    found == expected,
                    "k={k} canonical={canonical} room={room} merge={merge}"
                );
                let mut histogram = Tally::default();
                expected.values().for_each(|&count| histogram.add(count, 1));
                assert_eq!(tally.finish(), histogram.finish());
            }
            // Filters, and the histogram of all.
            let mut updates = Updates::<Shape<N, W>, R>::new(k, canonical);
            updates.reserve(1000).unwrap();
            updates.add_block(&block).unwrap();
            let filter = CountFilter::between(2, 50);
            let mut kept = 0;
            let mut tally = Tally::default();
            updates
                .drain(filter, Some(&mut tally), |keys, counts| {
                    assert!(counts.iter().all(|&count| filter.matches(count)));
                    kept += keys.len();
                    Ok(())
                })
                .unwrap();
            let matching = expected
                .values()
                .filter(|&&count| filter.matches(count))
                .count();
            assert_eq!(kept, matching);
            let mut only = Tally::default();
            updates.reserve(1000).unwrap();
            updates.add_block(&block).unwrap();
            updates.tally(&mut only).unwrap();
            assert_eq!(only.finish(), tally.finish());
        }
        let kmer = words::<N>(&codes(&vec![b'T'; k]));
        assert_eq!(shape.kmer(&shape.sort_key(&kmer)), kmer);
    }

    #[test]
    fn counts_agree_with_counting_one_by_one() {
        check::<2, 2, 4>(33);
        check::<2, 2, 4>(64);
        check::<3, 3, 5>(65);
        check::<4, 4, 6>(97);
        check::<5, 6, 7>(129);
        check::<5, 6, 7>(160);
        check::<6, 7, 8>(161);
        check::<7, 8, 9>(200);
        check::<8, 9, 10>(256);
    }

    #[test]
    fn heavy_weights_are_added() {
        // Every read is the same, so their merged records have more copies
        // than the weights hold (k = 64 keeps only the group bits for them).
        let k = 64;
        let read: Vec<u8> = (0..300)
            .map(|index| b"ACGT"[(index * 7 + index / 5) % 4])
            .collect();
        let reads = vec![read; 3000];
        let block = block(k, true, &reads);
        let expected = naive(k, true, &reads);
        let mut updates = Updates::<Shape<2, 2>, 4>::new(k, true);
        updates.reserve(100).unwrap();
        let mut merger = Merger::new(1 << 20);
        merger.reserve(10).unwrap();
        updates.merge_block(&mut merger, &block).unwrap();
        updates.finish_merging(&mut merger).unwrap();
        assert!(!updates.heavy.is_empty());
        let shape = updates.keys();
        let mut found = BTreeMap::new();
        updates
            .drain(CountFilter::default(), None, |keys, counts| {
                for (key, &count) in keys.iter().zip(counts) {
                    found.insert(bases(k, &shape.kmer(key)), count);
                }
                Ok(())
            })
            .unwrap();
        assert!(found == expected);
    }
}
