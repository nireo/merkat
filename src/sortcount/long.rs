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

use std::io;

use super::{
    BinCounter, COPY, GROUP_UPDATES, LARGE_BUCKET, MAX_GROUPS, MAX_PARTS, MIN_GROUPS, MIN_PART, ODD_BITS,
    PART_RECORDS, RECORD_SLACK, UPDATES_PER_BUCKET, grow,
};
use crate::histogram::Tally;
use crate::superkmer::{MAX_RUN, record_bytes};
use crate::table::{Buckets, C1, C2, Mixer, SEED};
use crate::table_wide::{M3, mix_folded, unmix_folded};
use crate::{CountFilter, Error};

/// Words of a k-mer of `k` bases.
#[inline(always)]
pub(crate) const fn words_of(k: usize) -> usize {
    k.div_ceil(32)
}

/// How k-mers of `N` words are made sort keys of `W` words, and back.
///
/// A k-mer is a number of 2k bits, two a base (A, C, G and T are 0 to 3), the
/// first base highest: in `N` words, the most significant first, which holds
/// what is left over, lowest.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Shape<const N: usize, const W: usize> {
    k: usize,
    /// Bits of the first word of a k-mer, 2 to 64.
    top: u32,
    /// Low bits of a sort key that are zero.
    free: u32,
    /// Bytes that a key has beside its value in a database.
    extra: usize,
    /// The permutation that makes the values of whole keys of their hash.
    mixer: Mixer,
}

impl<const N: usize, const W: usize> Shape<N, W> {
    /// Whether keys have the k-mer's high bits beside the value (k <= 128),
    /// rather than all of it.
    const WIDE: bool = N <= 4;

    pub(crate) fn new(k: usize) -> Self {
        let words = if Self::WIDE { N } else { N + 1 };
        assert!(
            N >= 2 && words_of(k) == N && W == words,
            "k = {k} has other words"
        );
        let top = (2 * k - 64 * (N - 1)) as u32;
        let (free, extra) = match Self::WIDE {
            true => (64 - top, (2 * k - 64).div_ceil(8)),
            false => (64 - 8 * top.div_ceil(8), k.div_ceil(4)),
        };
        Self {
            k,
            top,
            free,
            extra,
            mixer: Mixer::new(64, SEED),
        }
    }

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
        if Self::WIDE {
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

    /// The k-mer of a sort key.
    #[inline(always)]
    pub(crate) fn kmer(&self, key: &[u64; W]) -> [u64; N] {
        let mut kmer = [0; N];
        if Self::WIDE {
            let shift = self.free;
            for index in 0..N - 1 {
                let before = if index > 0 { key[index] } else { 0 };
                kmer[index] = (key[1 + index] >> shift) | ((before << 1) << (63 - shift));
            }
            kmer[N - 1] = unmix_folded(Self::fold(&kmer), key[0]);
        } else {
            for index in 0..N {
                kmer[N - 1 - index] = key[1 + index].swap_bytes();
            }
        }
        kmer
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

/// Complement every base of a word and reverse their order.
#[inline(always)]
fn reverse_bases(word: u64) -> u64 {
    let reversed = word.reverse_bits();
    ((reversed >> 1) & ODD_BITS) | ((reversed & ODD_BITS) << 1)
}

/// Visit the records of `block` (see [`RECORD_SLACK`]) of k-mers of `k` bases:
/// the number of k-mers of each and the first `R` words of its bases, of which
/// the bits past them are arbitrary.
#[inline(always)]
fn for_each_record<const R: usize>(
    block: &[u8],
    k: usize,
    mut visit: impl FnMut(usize, &[u64; R]) -> Result<(), Error>,
) -> io::Result<()> {
    debug_assert!(R >= (MAX_RUN + k - 1).div_ceil(32));
    let end = block.len() - RECORD_SLACK;
    let mut at = 0;
    while at < end {
        // SAFETY: `at` is in bounds.
        let kmers = usize::from(unsafe { *block.get_unchecked(at) } & (MAX_RUN - 1) as u8) + 1;
        let next = at + record_bytes(kmers, k);
        if next > end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated record in the temporary bin file",
            ));
        }
        // SAFETY: a record starts before `end`. Its bases take at least
        // `8 (R - 3) + 1` bytes, as `R` words hold the longest record of k
        // bases, so the words end within the slack after it.
        let words = std::array::from_fn(|index| unsafe {
            let bases = block.as_ptr().add(at + 1 + 8 * index);
            u64::from_be(bases.cast::<u64>().read_unaligned())
        });
        visit(kmers, &words).map_err(io::Error::other)?;
        at = next;
    }
    Ok(())
}

/// Where a group's updates are in the arena: the next is stored at `next`.
#[derive(Clone, Copy, Default)]
struct Group {
    next: usize,
    end: usize,
}

/// The k-mers of one bin as updates of `W` words, which are counted by sorting
/// them; records have up to `R` words of bases.
pub(crate) struct LongUpdates<const N: usize, const W: usize, const R: usize> {
    shape: Shape<N, W>,
    canonical: bool,
    /// Updates by group. Group `g` starts at `g * room` and has room for that
    /// many; any more go to `overflow[g]`.
    arena: Buckets<[u64; W]>,
    room: usize,
    groups: Vec<Group>,
    overflow: Vec<Vec<[u64; W]>>,
    overflowed: bool,
    /// Bits of a value that choose its group, and the low bits of an update
    /// that hold its weight.
    group_bits: u32,
    weight_bits: u32,
    /// Sort keys with the part of their weight that did not fit an update.
    heavy: Vec<([u64; W], u64)>,
    /// Which keys to count: those whose values are `pass` modulo `passes`.
    passes: u64,
    pass: u64,
    /// Updates added since the arena was sized.
    added: u64,
    scratch: GroupScratch<W>,
}

/// Arrays for counting one group.
struct GroupScratch<const W: usize> {
    joined: Vec<[u64; W]>,
    sorted: Vec<[u64; W]>,
    buckets: Vec<u32>,
    /// Its distinct sort keys, and their counts.
    keys: Vec<[u64; W]>,
    counts: Vec<u64>,
}

impl<const W: usize> Default for GroupScratch<W> {
    fn default() -> Self {
        Self {
            joined: Vec::new(),
            sorted: Vec::new(),
            buckets: Vec::new(),
            keys: Vec::new(),
            counts: Vec::new(),
        }
    }
}

impl<const N: usize, const W: usize, const R: usize> BinCounter for LongUpdates<N, W, R> {
    type Merger = LongMerger<N, W, R>;

    fn new(k: usize, canonical: bool) -> Self {
        assert!(R >= (MAX_RUN + k - 1).div_ceil(32));
        Self {
            shape: Shape::new(k),
            canonical,
            arena: Buckets::new(),
            room: 0,
            groups: Vec::new(),
            overflow: Vec::new(),
            overflowed: false,
            group_bits: 0,
            weight_bits: 0,
            heavy: Vec::new(),
            passes: 1,
            pass: 0,
            added: 0,
            scratch: GroupScratch::default(),
        }
    }

    /// Bytes to reserve for a bin of `updates` updates at most.
    fn needed(updates: u64) -> u64 {
        // The updates with room to spare, and the arrays for one group.
        let group = (updates / MAX_GROUPS as u64).max(GROUP_UPDATES as u64 / 4);
        let word = W as u64;
        updates.saturating_mul(9 * word) + group * (32 * word + 24) + (64 << 10)
    }

    /// Make room for about `updates` updates, spread evenly over as many
    /// groups as keep each in the cache. Drops any updates held.
    fn reserve(&mut self, updates: u64) -> Result<(), Error> {
        let updates = usize::try_from(updates).map_err(|_| Error::ReserveFailed)?;
        let groups = (updates / GROUP_UPDATES)
            .next_power_of_two()
            .clamp(MIN_GROUPS, MAX_GROUPS);
        self.group_bits = groups.trailing_zeros();
        self.weight_bits = (self.group_bits + self.shape.free).min(63);
        self.room = updates / groups * 9 / 8 + 64;
        if self.arena.len() < self.room * groups {
            self.arena = Buckets::new();
            self.arena = Buckets::zeroed(self.room * groups)?;
        }
        self.groups.resize(groups, Group::default());
        self.overflow.resize_with(groups, Vec::new);
        self.clear();
        Ok(())
    }

    /// Count only the keys whose values are `pass` modulo `passes`.
    fn set_pass(&mut self, pass: u64, passes: u64) {
        (self.pass, self.passes) = (pass, passes);
    }

    /// Add the k-mers of every record of `block` (see [`RECORD_SLACK`]), each
    /// once.
    #[inline]
    fn add_block(&mut self, block: &[u8]) -> io::Result<()> {
        let k = self.shape.k;
        for_each_record::<R>(block, k, |kmers, words| self.add(words, kmers, 1))
    }

    /// Updates added since the last [`Self::reserve`].
    fn added(&self) -> u64 {
        self.added
    }

    /// Bytes allocated for updates and scratch.
    fn bytes(&self) -> u64 {
        let scratch = &self.scratch;
        let overflow: usize = self.overflow.iter().map(Vec::capacity).sum();
        let updates = self.arena.len()
            + overflow
            + scratch.joined.capacity()
            + scratch.sorted.capacity()
            + scratch.keys.capacity();
        (8 * W * updates + 8 * scratch.counts.capacity() + 4 * scratch.buckets.capacity()) as u64
    }

    /// Drop all updates.
    fn clear(&mut self) {
        for (index, group) in self.groups.iter_mut().enumerate() {
            *group = Group {
                next: index * self.room,
                end: (index + 1) * self.room,
            };
        }
        if std::mem::take(&mut self.overflowed) {
            for overflow in &mut self.overflow {
                // Overflow is rare; do not keep its memory.
                *overflow = Vec::new();
            }
        }
        self.heavy = Vec::new();
        self.added = 0;
    }

    fn merger(bytes: u64, k: usize) -> Self::Merger {
        LongMerger::new(bytes, k)
    }

    fn merger_needed(records: u64) -> u64 {
        Self::Merger::needed(records)
    }

    fn reserve_merger(merger: &mut Self::Merger, records: u64) -> Result<(), Error> {
        merger.reserve(records)
    }

    #[inline]
    fn merge_block(&mut self, merger: &mut Self::Merger, block: &[u8]) -> io::Result<()> {
        merger.add_block(block, self)
    }

    fn finish_merging(&mut self, merger: &mut Self::Merger) -> Result<(), Error> {
        merger.finish(self)
    }

    fn merging_was_useful(merger: &Self::Merger) -> bool {
        merger.was_useful()
    }
}

impl<const N: usize, const W: usize, const R: usize> LongUpdates<N, W, R> {
    pub(crate) fn shape(&self) -> Shape<N, W> {
        self.shape
    }

    /// Which keys are counted: the pass, and how many there are.
    pub(crate) fn pass(&self) -> (u64, u64) {
        (self.pass, self.passes)
    }

    /// The bits of values that those drained one time may differ in, and
    /// those drained at other times do not.
    pub(crate) fn group_bits(&self) -> u32 {
        64 - self.group_bits
    }

    /// Add the `kmers` k-mers of a record, with `copies` occurrences each.
    #[inline(always)]
    fn add(&mut self, words: &[u64; R], kmers: usize, copies: u64) -> Result<(), Error> {
        if copies >> self.weight_bits != 0 || self.passes > 1 {
            self.add_rare(words, kmers, copies)
        } else if self.canonical {
            self.expand::<true, false>(words, kmers, copies)
        } else {
            self.expand::<false, false>(words, kmers, copies)
        }
    }

    #[cold]
    #[inline(never)]
    fn add_rare(&mut self, words: &[u64; R], kmers: usize, copies: u64) -> Result<(), Error> {
        if self.canonical {
            self.expand::<true, true>(words, kmers, copies)
        } else {
            self.expand::<false, true>(words, kmers, copies)
        }
    }

    #[inline(always)]
    fn expand<const CANONICAL: bool, const RARE: bool>(
        &mut self,
        words: &[u64; R],
        kmers: usize,
        copies: u64,
    ) -> Result<(), Error> {
        let (k, top) = (self.shape.k, self.shape.top);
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
                std::array::from_fn(|index| reverse_bases(!forward[N - 1 - index]));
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
        self.added += kmers as u64;
        let mut left = kmers;
        let mut chunk = 0;
        loop {
            let mut bases = after(chunk);
            for _ in 0..left.min(32) {
                self.emit::<CANONICAL, RARE>(&forward, &reverse, copies)?;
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
        let key = self.shape.sort_key(&kmer);
        let (group_bits, weight_bits) = (self.group_bits, self.weight_bits);
        let heaviest = u64::MAX >> (64 - weight_bits);
        if RARE {
            if self.passes > 1 && key[0] % self.passes != self.pass {
                return Ok(());
            }
            if copies > heaviest {
                self.heavy.push((key, copies - heaviest));
            }
        }
        let index = (key[0] >> (64 - group_bits)) as usize;
        // The group bits leave at the top, and the weight comes in below.
        let mut update = [0; W];
        for word in 0..W - 1 {
            update[word] = (key[word] << group_bits) | (key[word + 1] >> (64 - group_bits));
        }
        update[W - 1] = (key[W - 1] << group_bits) | copies.min(heaviest);
        // SAFETY: there are `1 << group_bits` groups, and the index has that
        // many bits. A group's `next` is below its `end`, which is in the
        // arena.
        unsafe {
            let group = self.groups.get_unchecked_mut(index);
            if group.next != group.end {
                *self.arena.get_unchecked_mut(group.next) = update;
                group.next += 1;
                return Ok(());
            }
        }
        self.overflow(index, update)
    }

    #[cold]
    #[inline(never)]
    fn overflow(&mut self, group: usize, update: [u64; W]) -> Result<(), Error> {
        let overflow = &mut self.overflow[group];
        overflow.try_reserve(1).map_err(|_| Error::ReserveFailed)?;
        overflow.push(update);
        self.overflowed = true;
        Ok(())
    }

    /// Visit every distinct k-mer whose count matches `filter`, as arrays of
    /// sort keys and of their counts, in ascending order of the keys, and
    /// drop all updates. The counts of all are added to `tally`, if there is
    /// one.
    pub(crate) fn drain(
        &mut self,
        filter: CountFilter,
        mut tally: Option<&mut Tally>,
        mut visit: impl FnMut(&[[u64; W]], &[u64]) -> io::Result<()>,
    ) -> io::Result<()> {
        self.heavy.sort_unstable();
        let mut heavy = &self.heavy[..];
        let (group_bits, weight_bits) = (self.group_bits, self.weight_bits);
        for (index, group) in self.groups.iter().enumerate() {
            let stored = &self.arena[index * self.room..group.next];
            let scratch = &mut self.scratch;
            let overflow = &self.overflow[index];
            let mut found =
                scratch.count::<true>(stored, overflow, index as u64, group_bits, weight_bits);
            if found == 0 {
                continue;
            }
            // Weights that did not fit belong to keys that are there.
            while let Some(&(key, weight)) = heavy.first()
                && key[0] >> (64 - group_bits) == index as u64
            {
                heavy = &heavy[1..];
                let at = scratch.keys[..found].binary_search(&key);
                let at = at.map_err(|_| io::Error::other("lost a key while counting"))?;
                scratch.counts[at] = scratch.counts[at]
                    .checked_add(weight)
                    .ok_or_else(|| io::Error::other(Error::CountOverflow))?;
            }
            if let Some(tally) = &mut tally {
                tally.add_all(&scratch.counts[..found]);
            }
            if !filter.is_all() {
                found = scratch.keep(found, filter);
            }
            visit(&scratch.keys[..found], &scratch.counts[..found])?;
        }
        self.clear();
        Ok(())
    }

    /// Add the counts of all distinct k-mers to `tally`, and drop all updates.
    pub(crate) fn tally(&mut self, tally: &mut Tally) -> io::Result<()> {
        if !self.heavy.is_empty() {
            // Which keys these belong to has to be known.
            return self.drain(CountFilter::default(), Some(tally), |_, _| Ok(()));
        }
        let (group_bits, weight_bits) = (self.group_bits, self.weight_bits);
        for (index, group) in self.groups.iter().enumerate() {
            let stored = &self.arena[index * self.room..group.next];
            let scratch = &mut self.scratch;
            let overflow = &self.overflow[index];
            let found =
                scratch.count::<false>(stored, overflow, index as u64, group_bits, weight_bits);
            tally.add_all(&scratch.counts[..found]);
        }
        self.clear();
        Ok(())
    }
}

impl<const W: usize> GroupScratch<W> {
    /// Sort the updates of `stored` and `overflow`, of group `group`, and sum
    /// those of equal keys. Leaves the distinct sort keys (if `KEYS`) in
    /// `keys` and their counts in `counts`, and returns their number.
    fn count<const KEYS: bool>(
        &mut self,
        stored: &[[u64; W]],
        overflow: &[[u64; W]],
        group: u64,
        group_bits: u32,
        weight_bits: u32,
    ) -> usize {
        let updates = if overflow.is_empty() {
            stored
        } else {
            self.joined.clear();
            self.joined.extend_from_slice(stored);
            self.joined.extend_from_slice(overflow);
            &self.joined
        };
        let length = updates.len();
        if length == 0 {
            return 0;
        }
        grow(&mut self.sorted, length + 1, [0; W]);
        if KEYS {
            grow(&mut self.keys, length, [0; W]);
        }
        grow(&mut self.counts, length, 0);
        sort_long(updates, &mut self.sorted[..length], &mut self.buckets);
        // A key that differs from the last one ends it.
        self.sorted[length] = self.sorted[length - 1];
        self.sorted[length][0] = !self.sorted[length][0];
        let weight_mask = u64::MAX >> (64 - weight_bits);
        let sorted = &self.sorted[..length + 1];
        let (keys, counts) = (&mut self.keys[..], &mut self.counts[..length]);
        // Every update is stored with the weight up to it, and kept if the
        // next has another key: whether it does is data, not a branch.
        let (mut found, mut total) = (0_usize, 0_u64);
        let mut update = sorted[0];
        for &next in &sorted[1..] {
            total = total.wrapping_add(update[W - 1] & weight_mask);
            debug_assert!(found < length);
            // SAFETY: at most one entry has been kept for each of the updates
            // before this one, so `found` is below their number.
            unsafe {
                if KEYS {
                    *keys.get_unchecked_mut(found) = update;
                }
                *counts.get_unchecked_mut(found) = total;
            }
            let mut differ = (update[W - 1] ^ next[W - 1]) >> weight_bits;
            for word in 0..W - 1 {
                differ |= update[word] ^ next[word];
            }
            found += usize::from(differ != 0);
            update = next;
        }
        // Counts are the differences between the totals.
        let mut previous = 0;
        for count in &mut counts[..found] {
            let total = *count;
            *count = total.wrapping_sub(previous);
            previous = total;
        }
        if KEYS {
            // The sort keys: the group bits come back at the top.
            let base = group << (64 - group_bits);
            for key in &mut keys[..found] {
                let update = *key;
                let low = |word: usize| match word {
                    _ if word == W - 1 => update[word] & !weight_mask,
                    _ => update[word],
                };
                key[0] = base | (low(0) >> group_bits);
                for (word, slot) in key.iter_mut().enumerate().skip(1) {
                    *slot = (low(word - 1) << (64 - group_bits)) | (low(word) >> group_bits);
                }
            }
        }
        found
    }

    /// Keep only those of the first `found` keys whose counts match `filter`.
    /// Returns how many there are.
    fn keep(&mut self, found: usize, filter: CountFilter) -> usize {
        let (least, most) = (filter.min_count, filter.max_count.unwrap_or(u64::MAX));
        let mut kept = 0;
        let (keys, counts) = (&mut self.keys[..found], &mut self.counts[..found]);
        for index in 0..found {
            let (key, count) = (keys[index], counts[index]);
            keys[kept] = key;
            counts[kept] = count;
            kept += usize::from(count >= least && count <= most);
        }
        kept
    }
}

/// Sort updates of `W` words into `sorted`, as long: first by the top bits of
/// their first words into buckets of a few updates each, and then each
/// bucket, by insertion. Those top bits are of values, which spread evenly. A
/// bucket far larger than the rest (many copies of one k-mer with different
/// weights) is sorted on its own.
fn sort_long<const W: usize>(updates: &[[u64; W]], sorted: &mut [[u64; W]], counts: &mut Vec<u32>) {
    debug_assert_eq!(updates.len(), sorted.len());
    let length = sorted.len();
    if length <= 32 {
        sorted.copy_from_slice(updates);
        insertion_sort(sorted);
        return;
    }
    let bits = (length / UPDATES_PER_BUCKET)
        .next_power_of_two()
        .trailing_zeros()
        .min(20);
    let shift = 64 - bits;
    counts.clear();
    counts.resize((1 << bits) + 1, 0);
    for update in updates {
        // SAFETY: the top `bits` bits index `1 << bits` buckets.
        unsafe { *counts.get_unchecked_mut((update[0] >> shift) as usize + 1) += 1 };
    }
    let mut largest = 0;
    let mut total = 0;
    for count in counts.iter_mut() {
        largest = largest.max(*count);
        total += *count;
        *count = total;
    }
    for update in updates {
        // SAFETY: as above; a bucket's cursor starts at the number of updates
        // before the bucket and moves once for each of its own.
        unsafe {
            let cursor = counts.get_unchecked_mut((update[0] >> shift) as usize);
            *sorted.get_unchecked_mut(*cursor as usize) = *update;
            *cursor += 1;
        }
    }
    // `counts[bucket]` is now where the bucket ends.
    let mut begin = 0;
    for &end in &counts[..1 << bits] {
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
fn insertion_sort<const W: usize>(values: &mut [[u64; W]]) {
    for index in 1..values.len() {
        let value = values[index];
        let mut at = index;
        while at > 0 && values[at - 1] > value {
            values[at] = values[at - 1];
            at -= 1;
        }
        values[at] = value;
    }
}

/// A distinct record of a part, or one not yet merged with those before it.
#[derive(Clone, Copy)]
#[repr(C)]
struct Entry<const R: usize> {
    /// The bases, followed by zeros.
    words: [u64; R],
    /// The number of copies, above eight bits for the k-mers less one.
    copies: u64,
}

impl<const R: usize> Entry<R> {
    #[inline(always)]
    fn hash(&self) -> u64 {
        // Folded products of pairs of words, each mixed with a constant.
        let mut hash = (self.copies & (COPY - 1)) << 7;
        for pair in 0..R.div_ceil(2) {
            let second = if 2 * pair + 1 < R {
                self.words[2 * pair + 1]
            } else {
                0
            };
            let left = self.words[2 * pair] ^ 0x9e37_79b9_7f4a_7c15;
            let right = second ^ 0xd1b5_4a32_d192_ed03;
            let product = u128::from(left) * u128::from(right);
            hash = hash.rotate_left(23) ^ (product as u64) ^ (product >> 64) as u64;
        }
        hash
    }

    #[inline(always)]
    fn same_record(&self, other: &Self) -> bool {
        let mut differ = (self.copies ^ other.copies) & (COPY - 1);
        for index in 0..R {
            differ |= self.words[index] ^ other.words[index];
        }
        differ == 0
    }
}

/// Merges equal records before their k-mers are expanded, as
/// [`super::Merger`] does for k <= 32.
pub(crate) struct LongMerger<const N: usize, const W: usize, const R: usize> {
    k: usize,
    /// Parts of `room` entries each, of which `lengths` are in use.
    entries: Buckets<Entry<R>>,
    room: usize,
    lengths: Vec<u32>,
    part_shift: u32,
    /// Where a record's entry is in its part, plus one, by its hash.
    table: Vec<u16>,
    /// Entries that may be allocated.
    limit: usize,
    /// Records added, and those left after merging, since the last reset.
    added: u64,
    distinct: u64,
}

impl<const N: usize, const W: usize, const R: usize> LongMerger<N, W, R> {
    /// A merger of records of k-mers of `k` bases that takes about `bytes`
    /// bytes at most.
    pub(crate) fn new(bytes: u64, k: usize) -> Self {
        Self {
            k,
            entries: Buckets::new(),
            room: 0,
            lengths: Vec::new(),
            part_shift: 0,
            table: Vec::new(),
            limit: usize::try_from(bytes / std::mem::size_of::<Entry<R>>() as u64)
                .unwrap_or(usize::MAX),
            added: 0,
            distinct: 0,
        }
    }

    /// Bytes taken by a bin of `records` records, if there are that many.
    pub(crate) fn needed(records: u64) -> u64 {
        let entry = std::mem::size_of::<Entry<R>>() as u64;
        (records + records / 4 + 16 * MAX_PARTS as u64) * entry
    }

    /// Prepare for a bin of `records` records.
    pub(crate) fn reserve(&mut self, records: u64) -> Result<(), Error> {
        let records = usize::try_from(records).map_err(|_| Error::ReserveFailed)?;
        let records = records.min(self.limit / 5 * 4).max(1);
        let parts = (records / PART_RECORDS).next_power_of_two().min(MAX_PARTS);
        self.part_shift = 64 - parts.trailing_zeros();
        // A quarter more than an even share: parts are nearly even, except
        // that copies of a record are all in one.
        self.room = (records / parts * 5 / 4 + 16).clamp(MIN_PART, usize::from(u16::MAX) / 2);
        if self.entries.len() < parts * self.room {
            self.entries = Buckets::new();
            self.entries = Buckets::zeroed(parts * self.room)?;
        }
        self.lengths.clear();
        self.lengths.resize(parts, 0);
        self.table.clear();
        self.table.resize((2 * self.room).next_power_of_two(), 0);
        (self.added, self.distinct) = (0, 0);
        Ok(())
    }

    /// Add every record of `block` (see [`RECORD_SLACK`]), expanding what
    /// there is no more room for into `updates`.
    pub(crate) fn add_block(
        &mut self,
        block: &[u8],
        updates: &mut LongUpdates<N, W, R>,
    ) -> io::Result<()> {
        let k = self.k;
        for_each_record::<R>(block, k, |kmers, words| {
            // The bits of the bases, and none after them.
            let bits = 2 * (kmers + k - 1);
            let entry = Entry {
                words: std::array::from_fn(|index| {
                    let kept = bits.saturating_sub(64 * index).min(64) as u32;
                    // Two steps, for all bits and for none.
                    words[index] & !((u64::MAX >> (kept / 2)) >> (kept - kept / 2))
                }),
                copies: COPY | (kmers - 1) as u64,
            };
            // With one part the shift is by 64, and the product zero.
            let part = entry.hash().checked_shr(self.part_shift).unwrap_or(0) as usize;
            self.added += 1;
            // SAFETY: there are `2^(64 - part_shift)` parts, each of `room`
            // entries, and `lengths` holds no more than that.
            unsafe {
                let length = self.lengths.get_unchecked_mut(part);
                *self
                    .entries
                    .get_unchecked_mut(part * self.room + *length as usize) = entry;
                *length += 1;
                if (*length as usize) < self.room {
                    return Ok(());
                }
            }
            self.full(part, updates)
        })
    }

    /// Merge a part that is full, and expand it if that made little room.
    #[cold]
    #[inline(never)]
    fn full(&mut self, part: usize, updates: &mut LongUpdates<N, W, R>) -> Result<(), Error> {
        let distinct = self.merge(part);
        self.lengths[part] = distinct as u32;
        if distinct > self.room / 4 * 3 {
            self.expand(part, updates)?;
        }
        Ok(())
    }

    /// Merge the equal records of a part, and return how many are left.
    fn merge(&mut self, part: usize) -> usize {
        self.table.fill(0);
        let mask = self.table.len() - 1;
        let start = part * self.room;
        let length = self.lengths[part] as usize;
        let entries = &mut self.entries[start..start + self.room];
        let table = &mut self.table[..mask + 1];
        let mut distinct = 0;
        for index in 0..length {
            let entry = entries[index];
            let mut slot = entry.hash() as usize & mask;
            loop {
                let at = usize::from(table[slot]);
                if at == 0 {
                    entries[distinct] = entry;
                    distinct += 1;
                    table[slot] = distinct as u16;
                    break;
                }
                let other = &mut entries[at - 1];
                if other.same_record(&entry) {
                    other.copies += entry.copies & !(COPY - 1);
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        distinct
    }

    /// Expand the records of a part, merged, and empty it.
    fn expand(&mut self, part: usize, updates: &mut LongUpdates<N, W, R>) -> Result<(), Error> {
        let start = part * self.room;
        let length = std::mem::take(&mut self.lengths[part]) as usize;
        self.distinct += length as u64;
        for entry in &self.entries[start..start + length] {
            let kmers = (entry.copies & (COPY - 1)) as usize + 1;
            updates.add(&entry.words, kmers, entry.copies >> 8)?;
        }
        Ok(())
    }

    /// Expand all the records still held.
    pub(crate) fn finish(&mut self, updates: &mut LongUpdates<N, W, R>) -> Result<(), Error> {
        for part in 0..self.lengths.len() {
            self.lengths[part] = self.merge(part) as u32;
            self.expand(part, updates)?;
        }
        Ok(())
    }

    /// Whether merging the bin was worth the while: each copy merged saves
    /// several times what it takes to merge a record.
    pub(crate) fn was_useful(&self) -> bool {
        (self.added - self.distinct) * 5 >= self.added
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::database::hash_whole;
    use crate::superkmer::{Cutter, Scratch, record_room};
    use crate::table_wide::mix_lo;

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
                let mut updates = LongUpdates::<N, W, R>::new(k, canonical);
                let mut found = BTreeMap::new();
                let mut tally = Tally::default();
                let mut last = None;
                for pass in 0..passes {
                    updates.reserve(room).unwrap();
                    updates.set_pass(pass, passes);
                    if merge {
                        let mut merger = LongMerger::<N, W, R>::new(1 << 20, k);
                        merger.reserve(50).unwrap();
                        merger.add_block(&block, &mut updates).unwrap();
                        merger.finish(&mut updates).unwrap();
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
            let mut updates = LongUpdates::<N, W, R>::new(k, canonical);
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
        check::<2, 2, 4>(41);
        check::<2, 2, 4>(63);
        check::<2, 2, 4>(64);
        check::<3, 3, 5>(65);
        check::<3, 3, 5>(96);
        check::<4, 4, 6>(97);
        check::<4, 4, 6>(128);
        check::<5, 6, 7>(129);
        check::<5, 6, 7>(150);
        check::<5, 6, 7>(160);
        check::<6, 7, 8>(161);
        check::<7, 8, 9>(200);
        check::<8, 9, 10>(255);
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
        let mut updates = LongUpdates::<2, 2, 4>::new(k, true);
        updates.reserve(100).unwrap();
        let mut merger = LongMerger::<2, 2, 4>::new(1 << 20, k);
        merger.reserve(10).unwrap();
        merger.add_block(&block, &mut updates).unwrap();
        merger.finish(&mut updates).unwrap();
        assert!(!updates.heavy.is_empty());
        let shape = updates.shape();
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
