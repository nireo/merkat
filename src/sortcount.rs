//! Counting the k-mers of one bin by sorting.
//!
//! A bin is a list of super-k-mer records (see `crate::superkmer`). It is
//! counted in steps that each work on a part small enough for the cache, and
//! take as few branches that depend on the data as possible: sorting and
//! merging random keys mispredicts most of the branches it is written with.
//!
//! * [`Merger`] finds equal records, and counts copies. Reads overlap, so at
//!   any depth of coverage many super-k-mers occur many times over; a distinct
//!   one is expanded once, and its k-mers counted with the number of copies.
//!   Records are first divided by their hash into parts of a few thousand,
//!   each merged with a hash table that fits in the L1 cache.
//! * [`Updates`] expands records to k-mers. A k-mer's mixed key, with the
//!   number of occurrences to add below it, is appended to one of the groups
//!   its top bits choose, so that a group of some thousand updates fits in
//!   the cache too.
//! * A group is sorted by [`sort_updates`], equal keys are summed, and what is
//!   visited then are arrays of keys and of their counts, in ascending order,
//!   the order in which the output wants them.

mod long;

use std::io;

pub(crate) use long::{LongMerger, LongUpdates, Shape};

use crate::histogram::Tally;
use crate::superkmer::{MAX_RUN, record_bytes};
use crate::table::{Buckets, Mixer, key_bits};
use crate::{CountFilter, Error};

/// Bytes after the last record of a block that must be readable: a record's
/// bases are read as three words whatever its length.
pub(crate) const RECORD_SLACK: usize = 32;

/// Updates per group, on average.
const GROUP_UPDATES: usize = 8 * 1024;
/// Groups of a bin, at most: one stream each is written to while expanding.
const MAX_GROUPS: usize = if cfg!(target_arch = "aarch64") { 512 } else { 256 };
const MIN_GROUPS: usize = 16;
/// Updates per bucket when a group is sorted, on average, or fewer.
const UPDATES_PER_BUCKET: usize = 2;
/// Rounds of exchanges between neighbours before the insertion sort.
const EXCHANGES: usize = 4;
/// A bucket of more updates than this is sorted on its own.
const LARGE_BUCKET: u32 = 24;

/// Records in a part of the merger, on average.
const PART_RECORDS: usize = 4 * 1024;
/// Parts of the merger at most, and records a part has room for at least.
const MAX_PARTS: usize = 1024;
const MIN_PART: usize = if cfg!(test) { 8 } else { 256 };

/// The low bit of every two-bit base.
const ODD_BITS: u64 = 0x5555_5555_5555_5555;

/// The bases of a record, the first in the top bits of the first word.
type Words = [u64; 3];

/// For every number of bases, the bits they occupy in a record's words.
static BASES: [Words; MAX_RUN + 32] = {
    let mut masks = [[0; 3]; MAX_RUN + 32];
    let mut bases = 0;
    while bases < MAX_RUN + 32 {
        let mut bits = 2 * bases;
        let mut word = 0;
        while word < 3 {
            let kept = if bits > 64 { 64 } else { bits };
            masks[bases][word] = if kept == 0 { 0 } else { u64::MAX << (64 - kept) };
            bits -= kept;
            word += 1;
        }
        bases += 1;
    }
    masks
};

/// Visit the records of `block`: the number of k-mers and the bases of each,
/// the latter followed by arbitrary bits. The block's bytes end
/// [`RECORD_SLACK`] before the end of the slice.
#[inline(always)]
fn for_each_record(
    block: &[u8],
    k: usize,
    mut visit: impl FnMut(usize, Words) -> Result<(), Error>,
) -> io::Result<()> {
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
        // SAFETY: a record starts before `end`, and 25 bytes from there are
        // within the slack.
        let word = |index: usize| unsafe {
            let bases = block.as_ptr().add(at + 1 + 8 * index);
            u64::from_be(bases.cast::<u64>().read_unaligned())
        };
        visit(kmers, [word(0), word(1), word(2)]).map_err(io::Error::other)?;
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

/// The k-mers of one bin as updates, which are counted by sorting them.
pub(crate) struct Updates {
    k: usize,
    canonical: bool,
    mixer: Mixer,
    /// Updates by group: the key bits below the group index, then the
    /// weight. Group `g` starts at `g * room` and has room for that many;
    /// any more go to `overflow[g]`. The arena is mapped, so its memory
    /// returns to the OS as soon as it is dropped.
    arena: Buckets<u64>,
    room: usize,
    groups: Vec<Group>,
    overflow: Vec<Vec<u64>>,
    overflowed: bool,
    /// Key bits below the group index, and the bits left for the weight.
    low_bits: u32,
    weight_bits: u32,
    /// Mixed keys with the part of their weight that did not fit an update.
    heavy: Vec<(u64, u64)>,
    /// Which keys to count: those that are `pass` modulo `passes`.
    passes: u64,
    pass: u64,
    /// Updates added since the arena was sized.
    added: u64,
    scratch: GroupScratch,
}

/// Arrays for counting one group.
#[derive(Default)]
struct GroupScratch {
    /// Its updates where they are not already together, and once sorted.
    joined: Vec<u64>,
    sorted: Vec<u64>,
    buckets: Vec<u32>,
    /// Its distinct keys, and their counts.
    keys: Vec<u64>,
    counts: Vec<u64>,
}

impl Updates {
    pub(crate) fn new(k: usize, canonical: bool) -> Self {
        Self {
            k,
            canonical,
            mixer: Mixer::new(key_bits(k), crate::table::SEED),
            arena: Buckets::new(),
            room: 0,
            groups: Vec::new(),
            overflow: Vec::new(),
            overflowed: false,
            low_bits: 0,
            weight_bits: 0,
            heavy: Vec::new(),
            passes: 1,
            pass: 0,
            added: 0,
            scratch: GroupScratch::default(),
        }
    }

    pub(crate) fn mixer(&self) -> Mixer {
        self.mixer
    }

    /// Make room for about `updates` updates, spread evenly over as many
    /// groups as keep each in the cache. Drops any updates held.
    pub(crate) fn reserve(&mut self, updates: u64) -> Result<(), Error> {
        let bits = key_bits(self.k);
        let updates = usize::try_from(updates).map_err(|_| Error::ReserveFailed)?;
        let groups = (updates / GROUP_UPDATES)
            .next_power_of_two()
            .clamp(MIN_GROUPS, MAX_GROUPS);
        // Every key keeps at least one bit below its group, and the weight
        // at least one bit.
        let group_bits = groups.trailing_zeros().min(bits - 1);
        self.low_bits = bits - group_bits;
        self.weight_bits = 64 - self.low_bits;
        let groups = 1 << group_bits;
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

    /// Count only the keys that are `pass` modulo `passes`.
    pub(crate) fn set_pass(&mut self, pass: u64, passes: u64) {
        (self.pass, self.passes) = (pass, passes);
    }

    /// Which keys are counted: the pass, and how many there are.
    pub(crate) fn pass(&self) -> (u64, u64) {
        (self.pass, self.passes)
    }

    /// The bits of keys that those drained one time may differ in, and those
    /// drained at other times do not.
    pub(crate) fn group_bits(&self) -> u32 {
        self.low_bits
    }

    /// Updates added since the last [`Updates::reserve`].
    pub(crate) fn added(&self) -> u64 {
        self.added
    }

    /// Drop all updates.
    pub(crate) fn clear(&mut self) {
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

    /// Bytes allocated for updates and scratch.
    pub(crate) fn bytes(&self) -> u64 {
        let scratch = &self.scratch;
        let overflow: usize = self.overflow.iter().map(Vec::capacity).sum();
        let words = self.arena.len()
            + overflow
            + scratch.joined.capacity()
            + scratch.sorted.capacity()
            + scratch.keys.capacity()
            + scratch.counts.capacity();
        (8 * words + 4 * scratch.buckets.capacity()) as u64
    }

    /// Bytes to reserve for a bin of `updates` updates at most.
    pub(crate) fn needed(updates: u64) -> u64 {
        // The updates with room to spare, and the arrays for one group.
        let group = (updates / MAX_GROUPS as u64).max(GROUP_UPDATES as u64 / 4);
        updates.saturating_mul(9) + group * 40 + (64 << 10)
    }

    /// Add the k-mers of every record of `block` (see [`RECORD_SLACK`]), each
    /// once.
    pub(crate) fn add_block(&mut self, block: &[u8]) -> io::Result<()> {
        for_each_record(block, self.k, |kmers, words| self.add(words, kmers, 1))
    }

    /// Add the `kmers` k-mers of a record, with `copies` occurrences each.
    #[inline(always)]
    fn add(&mut self, words: Words, kmers: usize, copies: u64) -> Result<(), Error> {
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
    fn add_rare(&mut self, words: Words, kmers: usize, copies: u64) -> Result<(), Error> {
        if self.canonical {
            self.expand::<true, true>(words, kmers, copies)
        } else {
            self.expand::<false, true>(words, kmers, copies)
        }
    }

    #[inline(always)]
    fn expand<const CANONICAL: bool, const RARE: bool>(
        &mut self,
        words: Words,
        kmers: usize,
        copies: u64,
    ) -> Result<(), Error> {
        let k = self.k;
        let mask = u64::MAX >> (64 - 2 * k);
        let high = 2 * (k - 1);
        let mut forward = words[0] >> (64 - 2 * k);
        // Its reverse complement: complement every base, then reverse the
        // order of the two-bit bases.
        let flipped = (!forward).reverse_bits();
        let mut reverse =
            (((flipped >> 1) & ODD_BITS) | ((flipped & ODD_BITS) << 1)) >> (64 - 2 * k);
        // The bases after the first k-mer. The shift by up to 64 is done in
        // two steps.
        let after = |index: usize| {
            ((words[index] << (2 * k - 1)) << 1) | (words[index + 1] >> (64 - 2 * k))
        };
        let (mixer, low_bits, weight_bits) = (self.mixer, self.low_bits, self.weight_bits);
        let heaviest = u64::MAX >> low_bits;
        let weight = copies.min(heaviest);
        debug_assert!(kmers <= MAX_RUN && self.groups.len() >= 1 << (key_bits(k) - low_bits));
        self.added += kmers as u64;
        let mut left = kmers;
        let mut index = 0;
        loop {
            let mut bases = after(index);
            for _ in 0..left.min(32) {
                let key = if CANONICAL {
                    forward.min(reverse)
                } else {
                    forward
                };
                let base = bases >> 62;
                bases <<= 2;
                forward = ((forward << 2) | base) & mask;
                reverse = (reverse >> 2) | ((base ^ 3) << high);
                let mixed = mixer.mix(key);
                if RARE {
                    if self.passes > 1 && mixed % self.passes != self.pass {
                        continue;
                    }
                    if copies > heaviest {
                        self.heavy.push((mixed, copies - heaviest));
                    }
                }
                let index = (mixed >> low_bits) as usize;
                // The group bits leave at the top.
                let update = (mixed << weight_bits) | weight;
                // SAFETY: a mixed key has `key_bits(k)` bits, which leaves
                // `low_bits` fewer for the index: it is below the number of
                // groups. A group's `next` is below its `end`, which is in
                // the arena.
                unsafe {
                    let group = self.groups.get_unchecked_mut(index);
                    if group.next != group.end {
                        *self.arena.get_unchecked_mut(group.next) = update;
                        group.next += 1;
                        continue;
                    }
                }
                self.overflow(index, update)?;
            }
            if left <= 32 {
                return Ok(());
            }
            left -= 32;
            index += 1;
        }
    }

    #[cold]
    #[inline(never)]
    fn overflow(&mut self, group: usize, update: u64) -> Result<(), Error> {
        let overflow = &mut self.overflow[group];
        overflow.try_reserve(1).map_err(|_| Error::ReserveFailed)?;
        overflow.push(update);
        self.overflowed = true;
        Ok(())
    }

    /// Visit every distinct k-mer whose count matches `filter`, as arrays of
    /// mixed keys and of their counts, in ascending order of the keys, and
    /// drop all updates. The counts of all are added to `tally`, if there is
    /// one.
    pub(crate) fn drain(
        &mut self,
        filter: CountFilter,
        mut tally: Option<&mut Tally>,
        mut visit: impl FnMut(&[u64], &[u64]) -> io::Result<()>,
    ) -> io::Result<()> {
        self.heavy.sort_unstable();
        let mut heavy = &self.heavy[..];
        for (index, group) in self.groups.iter().enumerate() {
            let stored = &self.arena[index * self.room..group.next];
            let base = (index as u64) << self.low_bits;
            let scratch = &mut self.scratch;
            let overflow = &self.overflow[index];
            let mut found = scratch.count::<true>(stored, overflow, base, self.weight_bits);
            if found == 0 {
                continue;
            }
            // Weights that did not fit belong to keys that are there.
            while let Some(&(key, weight)) = heavy.first()
                && key >> self.low_bits == index as u64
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
        for (index, group) in self.groups.iter().enumerate() {
            let stored = &self.arena[index * self.room..group.next];
            let scratch = &mut self.scratch;
            let overflow = &self.overflow[index];
            let found = scratch.count::<false>(stored, overflow, 0, self.weight_bits);
            tally.add_all(&scratch.counts[..found]);
        }
        self.clear();
        Ok(())
    }
}

/// What counts the k-mers of a bin, a pass at a time: [`Updates`] for
/// k <= 32 and [`LongUpdates`] for longer k, each with its merger of records.
pub(crate) trait BinCounter: Send + Sized {
    type Merger: Send;

    fn new(k: usize, canonical: bool) -> Self;
    /// Bytes to reserve for a bin of `updates` updates at most.
    fn needed(updates: u64) -> u64;
    fn reserve(&mut self, updates: u64) -> Result<(), Error>;
    fn set_pass(&mut self, pass: u64, passes: u64);
    fn add_block(&mut self, block: &[u8]) -> io::Result<()>;
    fn added(&self) -> u64;
    fn bytes(&self) -> u64;
    fn clear(&mut self);

    /// A merger of records of k-mers of `k` bases within about `bytes`.
    fn merger(bytes: u64, k: usize) -> Self::Merger;
    /// Bytes a merger takes for a bin of `records` records.
    fn merger_needed(records: u64) -> u64;
    fn reserve_merger(merger: &mut Self::Merger, records: u64) -> Result<(), Error>;
    fn merge_block(&mut self, merger: &mut Self::Merger, block: &[u8]) -> io::Result<()>;
    fn finish_merging(&mut self, merger: &mut Self::Merger) -> Result<(), Error>;
    fn merging_was_useful(merger: &Self::Merger) -> bool;
}

impl BinCounter for Updates {
    type Merger = Merger;

    fn new(k: usize, canonical: bool) -> Self {
        Updates::new(k, canonical)
    }
    fn needed(updates: u64) -> u64 {
        Updates::needed(updates)
    }
    fn reserve(&mut self, updates: u64) -> Result<(), Error> {
        Updates::reserve(self, updates)
    }
    fn set_pass(&mut self, pass: u64, passes: u64) {
        Updates::set_pass(self, pass, passes);
    }
    #[inline]
    fn add_block(&mut self, block: &[u8]) -> io::Result<()> {
        Updates::add_block(self, block)
    }
    fn added(&self) -> u64 {
        Updates::added(self)
    }
    fn bytes(&self) -> u64 {
        Updates::bytes(self)
    }
    fn clear(&mut self) {
        Updates::clear(self);
    }
    fn merger(bytes: u64, _k: usize) -> Merger {
        Merger::new(bytes)
    }
    fn merger_needed(records: u64) -> u64 {
        Merger::needed(records)
    }
    fn reserve_merger(merger: &mut Merger, records: u64) -> Result<(), Error> {
        merger.reserve(records)
    }
    #[inline]
    fn merge_block(&mut self, merger: &mut Merger, block: &[u8]) -> io::Result<()> {
        merger.add_block(block, self)
    }
    fn finish_merging(&mut self, merger: &mut Merger) -> Result<(), Error> {
        merger.finish(self)
    }
    fn merging_was_useful(merger: &Merger) -> bool {
        merger.was_useful()
    }
}

impl<const N: usize, const W: usize, const R: usize> BinCounter for LongUpdates<N, W, R> {
    type Merger = LongMerger<N, W, R>;

    fn new(k: usize, canonical: bool) -> Self {
        LongUpdates::new(k, canonical)
    }
    fn needed(updates: u64) -> u64 {
        LongUpdates::<N, W, R>::needed(updates)
    }
    fn reserve(&mut self, updates: u64) -> Result<(), Error> {
        LongUpdates::reserve(self, updates)
    }
    fn set_pass(&mut self, pass: u64, passes: u64) {
        LongUpdates::set_pass(self, pass, passes);
    }
    #[inline]
    fn add_block(&mut self, block: &[u8]) -> io::Result<()> {
        LongUpdates::add_block(self, block)
    }
    fn added(&self) -> u64 {
        LongUpdates::added(self)
    }
    fn bytes(&self) -> u64 {
        LongUpdates::bytes(self)
    }
    fn clear(&mut self) {
        LongUpdates::clear(self);
    }
    fn merger(bytes: u64, k: usize) -> Self::Merger {
        LongMerger::new(bytes, k)
    }
    fn merger_needed(records: u64) -> u64 {
        LongMerger::<N, W, R>::needed(records)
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

fn grow<T: Copy>(values: &mut Vec<T>, length: usize, zero: T) {
    if values.len() < length {
        // Nothing in it is needed any more, so there is nothing to move.
        *values = Vec::new();
        values.resize(length + length / 4, zero);
    }
}

impl GroupScratch {
    /// Sort the updates of `stored` and `overflow` and sum those with equal
    /// keys. Leaves the distinct keys (if `KEYS`), with `base` added to each,
    /// in `keys` and their counts in `counts`, and returns their number.
    fn count<const KEYS: bool>(
        &mut self,
        stored: &[u64],
        overflow: &[u64],
        base: u64,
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
        grow(&mut self.sorted, length + 1, 0);
        grow(&mut self.keys, length, 0);
        grow(&mut self.counts, length, 0);
        sort_updates(updates, &mut self.sorted[..length], &mut self.buckets);
        // A key that differs from the last one ends it.
        self.sorted[length] = !self.sorted[length - 1];
        let weight_mask = (1 << weight_bits) - 1;
        let sorted = &self.sorted[..length + 1];
        let (keys, counts) = (&mut self.keys[..length], &mut self.counts[..length]);
        // Every update is stored with the weight up to it, and kept if the
        // next has another key: whether it does is data, not a branch.
        let (mut found, mut total) = (0_usize, 0_u64);
        let mut update = sorted[0];
        for &next in &sorted[1..] {
            total = total.wrapping_add(update & weight_mask);
            debug_assert!(found < length);
            // SAFETY: at most one entry has been kept for each of the
            // updates before this one, so `found` is below their number.
            unsafe {
                if KEYS {
                    *keys.get_unchecked_mut(found) = base | (update >> weight_bits);
                }
                *counts.get_unchecked_mut(found) = total;
            }
            found += usize::from((update ^ next) >> weight_bits != 0);
            update = next;
        }
        // Counts are the differences between the totals.
        let mut previous = 0;
        for count in &mut counts[..found] {
            let total = *count;
            *count = total.wrapping_sub(previous);
            previous = total;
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

/// Sort `updates` into `sorted`, as long: first by their top bits into
/// buckets of a few updates each, which are nearly all in order then. Rounds
/// of exchanges between neighbours, which take no branches, put most of the
/// rest in place, so that the insertion sort after them is rarely surprised.
/// A bucket far larger than the rest (many copies of one k-mer with different
/// weights) is sorted on its own.
pub(crate) fn sort_updates(updates: &[u64], sorted: &mut [u64], counts: &mut Vec<u32>) {
    debug_assert_eq!(updates.len(), sorted.len());
    let length = sorted.len();
    if length <= 32 {
        sorted.copy_from_slice(updates);
        insertion_sort(sorted);
        return;
    }
    // A power of two above a quarter of the updates per bucket wanted and up
    // to all of them.
    let bits = (length / UPDATES_PER_BUCKET)
        .next_power_of_two()
        .trailing_zeros()
        .min(20);
    let shift = 64 - bits;
    counts.clear();
    counts.resize((1 << bits) + 1, 0);
    for &update in updates {
        // SAFETY: the top `bits` bits index `1 << bits` buckets.
        unsafe { *counts.get_unchecked_mut((update >> shift) as usize + 1) += 1 };
    }
    let mut largest = 0;
    let mut total = 0;
    for count in counts.iter_mut() {
        largest = largest.max(*count);
        total += *count;
        *count = total;
    }
    for &update in updates {
        // SAFETY: as above; a bucket's cursor starts at the number of updates
        // before the bucket and moves once for each of its own.
        unsafe {
            let cursor = counts.get_unchecked_mut((update >> shift) as usize);
            *sorted.get_unchecked_mut(*cursor as usize) = update;
            *cursor += 1;
        }
    }
    if largest > LARGE_BUCKET {
        // `counts[bucket]` is now where the bucket ends.
        let mut begin = 0;
        for &end in &counts[..1 << bits] {
            if end - begin > LARGE_BUCKET {
                sorted[begin as usize..end as usize].sort_unstable();
            }
            begin = end;
        }
    }
    for round in 0..EXCHANGES {
        for pair in sorted[round % 2..].chunks_exact_mut(2) {
            (pair[0], pair[1]) = (pair[0].min(pair[1]), pair[0].max(pair[1]));
        }
    }
    insertion_sort(sorted);
}

#[inline(always)]
fn insertion_sort(values: &mut [u64]) {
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
#[repr(C, align(32))]
struct Entry {
    /// The bases, followed by zeros.
    words: Words,
    /// The number of copies, above eight bits for the k-mers less one.
    copies: u64,
}

const COPY: u64 = 1 << 8;

impl Entry {
    #[inline(always)]
    fn hash(&self) -> u64 {
        // Folded products of the words, each mixed with a constant.
        let [first, second, third] = self.words;
        let kmers = self.copies & (COPY - 1);
        let left = first ^ 0x9e37_79b9_7f4a_7c15;
        let right = second ^ third.rotate_left(23) ^ (kmers << 7) ^ 0xd1b5_4a32_d192_ed03;
        let product = u128::from(left) * u128::from(right);
        (product as u64) ^ (product >> 64) as u64
    }

    #[inline(always)]
    fn same_record(&self, other: &Self) -> bool {
        let words = (self.words[0] ^ other.words[0])
            | (self.words[1] ^ other.words[1])
            | (self.words[2] ^ other.words[2]);
        words | ((self.copies ^ other.copies) & (COPY - 1)) == 0
    }
}

/// Merges equal records before their k-mers are expanded.
///
/// The records of a bin are divided by their hash into parts. A part is
/// merged once it is full, and at the end of the bin: equal records become
/// one, with the number of copies. A part that stays nearly full is expanded
/// and starts again empty; copies on either side of that are merely counted
/// separately.
pub(crate) struct Merger {
    /// Parts of `room` entries each, of which `lengths` are in use.
    entries: Buckets<Entry>,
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

impl Merger {
    /// A merger that takes about `bytes` bytes at most.
    pub(crate) fn new(bytes: u64) -> Self {
        Self {
            entries: Buckets::new(),
            room: 0,
            lengths: Vec::new(),
            part_shift: 0,
            table: Vec::new(),
            limit: usize::try_from(bytes / std::mem::size_of::<Entry>() as u64)
                .unwrap_or(usize::MAX),
            added: 0,
            distinct: 0,
        }
    }

    /// Bytes taken by a bin of `records` records, if there are that many.
    pub(crate) fn needed(records: u64) -> u64 {
        let entry = std::mem::size_of::<Entry>() as u64;
        (records + records / 4 + 16 * MAX_PARTS as u64) * entry
    }

    /// Prepare for a bin of `records` records.
    pub(crate) fn reserve(&mut self, records: u64) -> Result<(), Error> {
        let records = usize::try_from(records).map_err(|_| Error::ReserveFailed)?;
        let records = records.min(self.limit / 5 * 4).max(1);
        let parts = (records / PART_RECORDS)
            .next_power_of_two()
            .min(MAX_PARTS);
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
    pub(crate) fn add_block(&mut self, block: &[u8], updates: &mut Updates) -> io::Result<()> {
        let k = updates.k;
        for_each_record(block, k, |kmers, words| {
            let mask = &BASES[kmers + k - 1];
            let entry = Entry {
                words: [words[0] & mask[0], words[1] & mask[1], words[2] & mask[2]],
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
    fn full(&mut self, part: usize, updates: &mut Updates) -> Result<(), Error> {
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
    fn expand(&mut self, part: usize, updates: &mut Updates) -> Result<(), Error> {
        let start = part * self.room;
        let length = std::mem::take(&mut self.lengths[part]) as usize;
        self.distinct += length as u64;
        for entry in &self.entries[start..start + length] {
            let kmers = (entry.copies & (COPY - 1)) as usize + 1;
            updates.add(entry.words, kmers, entry.copies >> 8)?;
        }
        Ok(())
    }

    /// Expand all the records still held.
    pub(crate) fn finish(&mut self, updates: &mut Updates) -> Result<(), Error> {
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
    use super::*;
    use crate::StrandMode;
    use crate::superkmer::{Cutter, RECORD_ROOM, Scratch};
    use std::collections::BTreeMap;

    fn random(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    #[test]
    fn sorting_matches_the_standard_sort() {
        let mut state = 7;
        for length in [0, 1, 2, 31, 32, 33, 100, 1000, 8192, 50_000] {
            for hot in [0, 2, 50] {
                let updates: Vec<u64> = (0..length)
                    .map(|_| {
                        let value = random(&mut state);
                        // Some keys occur again and again.
                        if hot != 0 && value.is_multiple_of(hot) {
                            (value % 3) << 60 | (value >> 40 & 0xfff)
                        } else {
                            value
                        }
                    })
                    .collect();
                let mut expected = updates.clone();
                expected.sort_unstable();
                let mut sorted = vec![0; length];
                sort_updates(&updates, &mut sorted, &mut Vec::new());
                assert!(sorted == expected, "length={length} hot={hot}");
            }
        }
    }

    /// The records of all bins of `reads` as one block.
    fn block(reads: &[Vec<u8>], k: usize, canonical: bool) -> (Vec<u8>, u64, u64) {
        let (mut block, mut records, mut kmers) = (Vec::new(), 0, 0);
        let cutter = Cutter::new(k, canonical);
        let mut scratch = Scratch::new();
        for read in reads {
            cutter
                .cut(read, &mut scratch, |run| {
                    let mut record = [0; RECORD_ROOM];
                    // SAFETY: there is room for a record.
                    unsafe { run.write(record.as_mut_ptr()) };
                    block.extend_from_slice(&record[..record_bytes(run.kmers, k)]);
                    records += 1;
                    kmers += run.kmers as u64;
                    Ok::<_, ()>(())
                })
                .unwrap();
        }
        block.resize(block.len() + RECORD_SLACK, 0xff);
        (block, records, kmers)
    }

    fn drained(updates: &mut Updates, filter: CountFilter, counts: &mut BTreeMap<u64, u64>) {
        let mixer = updates.mixer();
        let mut previous = None;
        updates
            .drain(filter, None, |keys, values| {
                for (&key, &count) in keys.iter().zip(values) {
                    assert!(previous.is_none_or(|previous| previous < key));
                    previous = Some(key);
                    assert!(counts.insert(mixer.unmix(key), count).is_none());
                }
                Ok(())
            })
            .unwrap();
    }

    #[test]
    fn bins_are_counted_exactly_with_and_without_merging() {
        let mut state = 99;
        let genome: Vec<u8> = (0..3000)
            .map(|_| b"ACGT"[(random(&mut state) >> 20 & 3) as usize])
            .collect();
        // Reads of a small genome, on both strands, and one read that occurs
        // far more often than any weight can hold.
        let mut reads: Vec<Vec<u8>> = (0..500)
            .map(|index| {
                let start = random(&mut state) as usize % (genome.len() - 150);
                let read = &genome[start..start + 150];
                if index % 2 == 0 {
                    read.to_vec()
                } else {
                    let flip = |&base: &u8| b"TGCA"[b"ACGT".iter().position(|&b| b == base).unwrap()];
                    read.iter().rev().map(flip).collect()
                }
            })
            .collect();
        reads.extend((0..20_000).map(|_| genome[100..140].to_vec()));
        reads.push(vec![b'A'; 2000]);
        for k in [1, 4, 9, 21, 31, 32] {
            for strand in [StrandMode::Canonical, StrandMode::Forward] {
                let canonical = strand == StrandMode::Canonical;
                let mut expected = BTreeMap::new();
                for read in &reads {
                    crate::visit_packed(read, k, strand, |key| {
                        *expected.entry(key).or_insert(0) += 1;
                        Ok(())
                    })
                    .unwrap();
                }
                let (block, records, kmers) = block(&reads, k, canonical);
                assert_eq!(kmers, expected.values().sum::<u64>());
                let mut updates = Updates::new(k, canonical);
                for (merge, passes, room) in [
                    (false, 1, kmers),
                    (true, 1, kmers),
                    (true, 1, 10),
                    (true, 3, kmers),
                    (false, 2, 0),
                ] {
                    // Room for all records, and for next to none.
                    for bytes in [1 << 20, 0] {
                        let mut merger = Merger::new(bytes);
                        let mut counts = BTreeMap::new();
                        for pass in 0..passes {
                            updates.reserve(room).unwrap();
                            updates.set_pass(pass, passes);
                            if merge {
                                merger.reserve(records).unwrap();
                                merger.add_block(&block, &mut updates).unwrap();
                                merger.finish(&mut updates).unwrap();
                                assert!(bytes == 0 || merger.was_useful());
                            } else {
                                updates.add_block(&block).unwrap();
                                assert_eq!(updates.added(), kmers);
                            }
                            drained(&mut updates, CountFilter::default(), &mut counts);
                        }
                        assert!(
                            counts == expected,
                            "k={k} {strand:?} merge={merge} passes={passes} bytes={bytes}"
                        );
                    }
                }
                updates.reserve(kmers).unwrap();
                updates.set_pass(0, 1);
                updates.add_block(&block).unwrap();
                let mut frequent = BTreeMap::new();
                drained(&mut updates, CountFilter::at_least(3), &mut frequent);
                expected.retain(|_, count| *count >= 3);
                assert!(frequent == expected, "k={k} {strand:?}");
            }
        }
    }

    #[test]
    fn a_truncated_block_is_an_error() {
        let (block, ..) = block(&[vec![b'C'; 300]], 31, true);
        let mut updates = Updates::new(31, true);
        updates.reserve(1000).unwrap();
        updates.add_block(&block).unwrap();
        assert!(updates.add_block(&block[..block.len() - 1]).is_err());
    }
}
