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
//! * A group is sorted by [`sort_u64_for_count`], equal keys are summed, and what is
//!   visited then are arrays of keys and of their counts, in ascending order,
//!   the order in which the output wants them.

mod long;
mod samples;

use std::io;

pub(crate) use long::Shape;
pub(crate) use samples::{Copies, SampleCount, SampleRecords};

use crate::histogram::Tally;
use crate::simd::vectorized;
use crate::sink::{Output, push_mixed_rows};
use crate::superkmer::{MARK_BYTES, MAX_K, MAX_RUN, WEIGHTED, read_mark, record_bytes};
use crate::table::{Buckets, Mixer, key_bits};
use crate::{CountFilter, Error, invalid};

/// Bytes after the last record of a block that must be readable: a record's
/// bases are read as whole words whatever its length.
pub(crate) const RECORD_SLACK: usize = 32;

/// Updates per group, on average.
const GROUP_UPDATES: usize = 8 * 1024;
/// Groups of a bin, at most: one stream each is written to while expanding.
/// 512 keeps group sizes under L1/L2 on Apple Silicon's 16 KiB pages, while
/// 128 avoids L1 dTLB thrashing on 4 KiB-page x86 targets.
const MAX_GROUPS: usize = if cfg!(all(target_arch = "aarch64", target_vendor = "apple")) {
    512
} else {
    128
};
const MIN_GROUPS: usize = 16;
/// Updates that a group has no room for, before those of equal keys are summed.
const LEAST_SUMMED: usize = if cfg!(test) { 32 } else { GROUP_UPDATES };
/// Group sizes above this are pre-split into L1d-resident tiles before
/// bucket-dividing and sorting (triggers on 32 KiB-L1d x86 targets and on
/// unusually large groups on Apple Silicon).
const TILE_THRESHOLD: usize = if cfg!(all(target_arch = "aarch64", target_vendor = "apple")) {
    32 * 1024
} else {
    4 * 1024
};
const TILE_TARGET: usize = if cfg!(all(target_arch = "aarch64", target_vendor = "apple")) {
    8 * 1024
} else {
    2 * 1024
};
/// Updates per bucket when a group is sorted, on average, or fewer.
const UPDATES_PER_BUCKET: usize = 2;
/// A bucket of more updates than this is sorted on its own.
const LARGE_BUCKET: u32 = 24;

/// Records in a part of the merger, on average.
const PART_RECORDS: usize = 4 * 1024;
/// Parts of the merger at most, and records a part has room for at least.
/// 1024 keeps each part's hash table + entries inside Apple Silicon's 128 KiB
/// L1d; 256 balances L1 dTLB pressure and L2 fit on 4 KiB-page x86 targets.
const MAX_PARTS: usize = if cfg!(all(target_arch = "aarch64", target_vendor = "apple")) {
    1024
} else {
    256
};
const MIN_PART: usize = if cfg!(test) { 8 } else { 256 };

/// The low bit of every two-bit base.
const ODD_BITS: u64 = 0x5555_5555_5555_5555;

/// Complement every base of a word and reverse their order.
#[inline(always)]
fn reverse_bases(word: u64) -> u64 {
    let reversed = (!word).reverse_bits();
    ((reversed >> 1) & ODD_BITS) | ((reversed & ODD_BITS) << 1)
}

/// Visit the records of `block` of k-mers of `k` bases: the number of k-mers
/// of each and the first `R` words of its bases, of which the bits past them
/// are arbitrary. The block's bytes end [`RECORD_SLACK`] before the end of the
/// slice.
#[inline(always)]
fn for_each_record<const R: usize>(
    block: &[u8],
    k: usize,
    mut visit: impl FnMut(usize, &[u64; R]) -> Result<(), Error>,
) -> io::Result<()> {
    for_each_kind::<R, false, false>(block, k, |_, kmers, words, _| visit(kmers, words))
}

/// The same, of a block with marks of samples: each is given to `visit` as the
/// sample, instead of a record.
#[inline(always)]
fn for_each_marked<const R: usize>(
    block: &[u8],
    k: usize,
    mut visit: impl FnMut(Option<u32>, usize, &[u64; R]) -> Result<(), Error>,
) -> io::Result<()> {
    for_each_kind::<R, true, false>(block, k, |sample, kmers, words, _| visit(sample, kmers, words))
}

/// The same, of a block that may have marks, if `MARKED`, and weighted records,
/// if `WEIGHTS`, of which `visit` is given the weights: others have none.
#[inline(always)]
fn for_each_kind<const R: usize, const MARKED: bool, const WEIGHTS: bool>(
    block: &[u8],
    k: usize,
    mut visit: impl FnMut(Option<u32>, usize, &[u64; R], &[u8]) -> Result<(), Error>,
) -> io::Result<()> {
    debug_assert!(R >= (MAX_RUN + k - 1).div_ceil(32));
    let end = block.len() - RECORD_SLACK;
    let mut at = 0;
    while at < end {
        if MARKED && let Some(sample) = read_mark(&block[at..]) {
            visit(Some(sample), 0, &[0; R], &[])?;
            at += MARK_BYTES;
            continue;
        }
        // SAFETY: `at` is in bounds.
        let first = unsafe { *block.get_unchecked(at) };
        let kmers = usize::from(first & (MAX_RUN - 1) as u8) + 1;
        let mut next = at + record_bytes(kmers, k);
        let mut weights = &[][..];
        if WEIGHTS && first & WEIGHTED != 0 {
            weights = weights_at(block, next, kmers)?;
            next += kmers;
        }
        if next > end {
            return Err(truncated());
        }
        // SAFETY: a record starts before `end`. Its bases take at least
        // `8 (R - 3) + 1` bytes, as `R` words hold the longest record of k
        // bases, so the words end within the slack after it.
        let words = std::array::from_fn(|index| unsafe {
            let bases = block.as_ptr().add(at + 1 + 8 * index);
            u64::from_be(bases.cast::<u64>().read_unaligned())
        });
        visit(None, kmers, &words, weights)?;
        at = next;
    }
    Ok(())
}

#[cold]
fn truncated() -> io::Error {
    invalid("truncated record in the temporary bin file")
}

/// The weights of the `kmers` k-mers of a record whose bases end at `at`.
#[inline(always)]
fn weights_at(block: &[u8], at: usize, kmers: usize) -> io::Result<&[u8]> {
    block.get(at..at + kmers).ok_or_else(truncated)
}

/// How often each k-mer of a record occurs, by its place there.
pub(crate) trait Times: Copy {
    fn of(self, kmer: usize) -> u64;
}

/// All as often.
impl Times for u64 {
    #[inline(always)]
    fn of(self, _: usize) -> u64 {
        self
    }
}

/// As the weights say.
impl Times for &[u8] {
    #[inline(always)]
    fn of(self, kmer: usize) -> u64 {
        u64::from(self[kmer])
    }
}

/// How the k-mers of records are made keys that updates are sorted by:
/// [`Mixed`] for k <= 32, and [`Shape`] for longer k.
pub(crate) trait Keys: Copy + Send + Sync {
    /// Whether updates have a label where others have a weight.
    const LABELLED: bool;
    type Update: Update;
    type Kmer: AsRef<[u64]>;

    fn new(k: usize) -> Self;
    fn k(&self) -> usize;
    /// Bits of an update that a key leaves for its weight, before those of
    /// its group are taken off.
    fn free(&self) -> u32;
    /// The k-mer of a key, as a number of two bits a base in as many words as
    /// that takes, the most significant first.
    fn kmer(&self, key: &Self::Update) -> Self::Kmer;
    /// The values that keys have in a database, perhaps put in `values`, and
    /// what they have there beside them added to `extra`.
    fn columns<'a>(
        &self,
        keys: &'a [Self::Update],
        values: &'a mut Vec<u64>,
        extra: &mut Vec<u8>,
    ) -> &'a [u64];
    /// Append the rows of keys and their counts.
    fn push_rows(
        &self,
        keys: &[Self::Update],
        counts: &[u64],
        output: &mut Output<'_>,
    ) -> io::Result<()>;
    /// Add each of the `kmers` k-mers of a record as many `times` as it occurs.
    /// If `RARE`, only those of the pass, and more times than an update's
    /// weight holds.
    fn expand<const R: usize, const CANONICAL: bool, const RARE: bool>(
        updates: &mut Updates<Self, R>,
        words: &[u64; R],
        kmers: usize,
        times: impl Times,
    ) -> Result<(), Error>;
}

/// Mutable scratch buffers used while sorting and summing one group.
pub(crate) struct CountScratch<'a, U> {
    sorted: &'a mut Vec<U>,
    tile: &'a mut Vec<U>,
    buckets: &'a mut Vec<u32>,
    keys: &'a mut Vec<U>,
    counts: &'a mut Vec<u64>,
}

/// A key without the bits that choose its group, at the top, and a weight in
/// the lowest `weight_bits`: a word for k <= 32, and several for longer k.
pub(crate) trait Update: Copy + Ord + Send {
    const ZERO: Self;

    /// The word of an update that sorts first, or of a key its value.
    fn first(&self) -> u64;
    /// The word of an update that ends in its weight.
    fn last(&self) -> u64;
    /// An update that differs in its first word.
    fn flipped(self) -> Self;
    /// An update of the same key, of another weight.
    fn weighing(self, weight: u64, weight_bits: u32) -> Self;
    fn same_key(&self, other: &Self, weight_bits: u32) -> bool;
    /// Bits of a key's value below those that choose its group.
    fn low_bits(group_bits: u32, weight_bits: u32) -> u32;
    /// Sort `updates` into `sorted`, as long.
    fn sort(updates: &[Self], sorted: &mut [Self], buckets: &mut Vec<u32>);
    /// Sort `updates` (of `group`) and sum equal keys into `scratch.keys`/`counts`.
    #[inline(always)]
    fn count_group<const KEYS: bool>(
        updates: &[Self],
        scratch: &mut CountScratch<'_, Self>,
        group: u64,
        group_bits: u32,
        weight_bits: u32,
    ) -> usize {
        let length = updates.len();
        grow(scratch.sorted, length + 1, Self::ZERO);
        Self::sort(updates, &mut scratch.sorted[..length], scratch.buckets);
        if KEYS {
            grow(scratch.keys, length, Self::ZERO);
        }
        grow(scratch.counts, length, 0);
        scratch.sorted[length] = scratch.sorted[length - 1].flipped();
        let weight_mask = u64::MAX >> (64 - weight_bits);
        let sorted = &scratch.sorted[..length + 1];
        let (keys, counts) = (&mut scratch.keys[..], &mut scratch.counts[..length]);
        let (mut found, mut run) = (0_usize, 0_u64);
        let mut update = sorted[0];
        for &next in &sorted[1..] {
            run = run.wrapping_add(update.last() & weight_mask);
            let ended = !update.same_key(&next, weight_bits);
            debug_assert!(found < length);
            // SAFETY: at most one entry has been kept for each update before this one.
            unsafe {
                if KEYS {
                    *keys.get_unchecked_mut(found) = update.kept(group, weight_bits);
                }
                *counts.get_unchecked_mut(found) = run;
            }
            found += usize::from(ended);
            run = std::hint::select_unpredictable(ended, 0, run);
            update = next;
        }
        if KEYS {
            Self::restore(&mut keys[..found], group, group_bits, weight_bits);
        }
        found
    }
    /// What to keep of an update until [`Update::restore`]: for a key that is
    /// one word, already the key.
    fn kept(self, group: u64, weight_bits: u32) -> Self;
    /// Make keys of what was kept of updates of `group`.
    fn restore(kept: &mut [Self], group: u64, group_bits: u32, weight_bits: u32);
}

impl Update for u64 {
    const ZERO: Self = 0;

    #[inline(always)]
    fn first(&self) -> u64 {
        *self
    }

    #[inline(always)]
    fn last(&self) -> u64 {
        *self
    }

    fn flipped(self) -> Self {
        !self
    }

    fn weighing(self, weight: u64, weight_bits: u32) -> Self {
        self >> weight_bits << weight_bits | weight
    }

    #[inline(always)]
    fn same_key(&self, other: &Self, weight_bits: u32) -> bool {
        (self ^ other) >> weight_bits == 0
    }

    #[inline(always)]
    fn low_bits(_: u32, weight_bits: u32) -> u32 {
        64 - weight_bits
    }

    #[inline(always)]
    fn sort(updates: &[Self], sorted: &mut [Self], buckets: &mut Vec<u32>) {
        sort_updates_with(updates, sorted, buckets);
    }

    #[inline(always)]
    fn count_group<const KEYS: bool>(
        updates: &[Self],
        scratch: &mut CountScratch<'_, Self>,
        group: u64,
        _group_bits: u32,
        weight_bits: u32,
    ) -> usize {
        count_u64_group::<KEYS>(updates, scratch, group, weight_bits)
    }

    #[inline(always)]
    fn kept(self, group: u64, weight_bits: u32) -> Self {
        (group << (64 - weight_bits)) | (self >> weight_bits)
    }

    #[inline(always)]
    fn restore(_: &mut [Self], _: u64, _: u32, _: u32) {}
}

/// The keys of k-mers of at most 32 bases: a k-mer's bits, mixed.
#[derive(Clone, Copy)]
pub(crate) struct Mixed {
    k: usize,
    mixer: Mixer,
}

impl Keys for Mixed {
    const LABELLED: bool = false;
    type Update = u64;
    type Kmer = [u64; 1];

    fn new(k: usize) -> Self {
        let mixer = Mixer::new(key_bits(k), crate::table::SEED);
        Self { k, mixer }
    }

    #[inline(always)]
    fn k(&self) -> usize {
        self.k
    }

    fn free(&self) -> u32 {
        64 - key_bits(self.k)
    }

    #[inline(always)]
    fn kmer(&self, key: &u64) -> [u64; 1] {
        [self.mixer.unmix(*key)]
    }

    fn columns<'a>(&self, keys: &'a [u64], _: &'a mut Vec<u64>, _: &mut Vec<u8>) -> &'a [u64] {
        keys
    }

    fn push_rows(&self, keys: &[u64], counts: &[u64], output: &mut Output<'_>) -> io::Result<()> {
        push_mixed_rows(keys, counts, self.k, self.mixer, output)
    }

    #[inline(always)]
    fn expand<const R: usize, const CANONICAL: bool, const RARE: bool>(
        updates: &mut Updates<Self, R>,
        words: &[u64; R],
        kmers: usize,
        times: impl Times,
    ) -> Result<(), Error> {
        let Self { k, mixer } = updates.keys;
        let mask = u64::MAX >> (64 - 2 * k);
        let high = 2 * (k - 1);
        let mut forward = words[0] >> (64 - 2 * k);
        let mut reverse = reverse_bases(forward) >> (64 - 2 * k);
        // The bases after the first k-mer. The shift by up to 64 is done in
        // two steps.
        let after = |index: usize| {
            ((words[index] << (2 * k - 1)) << 1) | (words[index + 1] >> (64 - 2 * k))
        };
        let weight_bits = updates.weight_bits;
        let low_bits = 64 - weight_bits;
        let heaviest = u64::MAX >> low_bits;
        debug_assert!(kmers <= MAX_RUN && updates.groups.len() >= 1 << (key_bits(k) - low_bits));
        let mut left = kmers;
        let mut index = 0;
        let mut groups_ptr = updates.groups.as_mut_ptr();
        let mut arena_ptr = updates.arena.as_mut_ptr();
        loop {
            let mut bases = after(index);
            for place in 0..left.min(32) {
                let copies = times.of(32 * index + place);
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
                    if updates.passes > 1 && mixed % updates.passes != updates.pass {
                        continue;
                    }
                    if copies > heaviest {
                        updates.heavy.push((mixed, copies - heaviest));
                    }
                }
                // The group bits leave at the top.
                let update = (mixed << weight_bits) | copies.min(heaviest);
                let g = (mixed >> low_bits) as usize;
                // SAFETY: `g < updates.groups.len()`, and hoisting `groups_ptr`
                // and `arena_ptr` avoids reloading both pointers and `group.next`
                // on every k-mer due to `&mut Updates` aliasing.
                unsafe {
                    let group = &mut *groups_ptr.add(g);
                    let next = group.next;
                    if next != group.end {
                        *arena_ptr.add(next) = update;
                        group.next = next + 1;
                    } else {
                        updates.overflow(g, update)?;
                        groups_ptr = updates.groups.as_mut_ptr();
                        arena_ptr = updates.arena.as_mut_ptr();
                    }
                }
            }
            if left <= 32 {
                return Ok(());
            }
            left -= 32;
            index += 1;
        }
    }
}

/// Where a group's updates are in the arena: the next is stored at `next`.
#[derive(Clone, Copy, Default)]
struct Group {
    next: usize,
    end: usize,
}

/// The k-mers of one bin as updates, which are counted by sorting them;
/// records have up to `R` words of bases.
pub(crate) struct Updates<K: Keys = Mixed, const R: usize = 3> {
    keys: K,
    canonical: bool,
    /// Updates by group. Group `g` starts at `g * room` and has room for that
    /// many; any more go to `overflow[g]`, where those of equal keys are summed
    /// before it grows large. The arena is mapped, so its memory returns to the
    /// OS as soon as it is dropped.
    arena: Buckets<K::Update>,
    room: usize,
    groups: Vec<Group>,
    overflow: Vec<Vec<K::Update>>,
    overflowed: bool,
    /// Whether blocks may have weighted records.
    weighted: bool,
    /// Bits of a value that choose its group, and the low bits of an update
    /// that hold its weight.
    group_bits: u32,
    weight_bits: u32,
    /// Keys with the part of their weight that did not fit an update.
    heavy: Vec<(K::Update, u64)>,
    /// Which keys to count: those whose values are `pass` modulo `passes`.
    passes: u64,
    pass: u64,
    /// Updates added since the arena was sized.
    added: u64,
    scratch: GroupScratch<K::Update>,
}

/// Arrays for counting one group.
struct GroupScratch<U> {
    /// Its updates where they are not already together, and once sorted.
    joined: Vec<U>,
    sorted: Vec<U>,
    /// L1-resident tile scratch when pre-splitting large groups.
    tile: Vec<U>,
    buckets: Vec<u32>,
    /// Its distinct keys, and their counts.
    keys: Vec<U>,
    counts: Vec<u64>,
}

impl<K: Keys, const R: usize> Updates<K, R> {
    pub(crate) fn new(k: usize, canonical: bool) -> Self {
        Self {
            keys: K::new(k),
            canonical,
            arena: Buckets::new(),
            room: 0,
            groups: Vec::new(),
            overflow: Vec::new(),
            overflowed: false,
            weighted: false,
            group_bits: 0,
            weight_bits: 0,
            heavy: Vec::new(),
            passes: 1,
            pass: 0,
            added: 0,
            scratch: GroupScratch {
                joined: Vec::new(),
                sorted: Vec::new(),
                tile: Vec::new(),
                buckets: Vec::new(),
                keys: Vec::new(),
                counts: Vec::new(),
            },
        }
    }

    /// Bytes to reserve for a bin of `updates` updates at most.
    pub(crate) fn needed(updates: u64) -> u64 {
        // The updates with room to spare, and the arrays for one group.
        let group = (updates / MAX_GROUPS as u64).max(GROUP_UPDATES as u64 / 4);
        let update = size_of::<K::Update>() as u64;
        updates.saturating_mul(update / 8 * 9) + group * (4 * update + 8) + (64 << 10)
    }

    /// Make room for about `updates` updates, spread evenly over as many
    /// groups as keep each in the cache. Drops any updates held.
    pub(crate) fn reserve(&mut self, updates: u64) -> Result<(), Error> {
        let updates = usize::try_from(updates).map_err(|_| Error::ReserveFailed)?;
        let groups = (updates / GROUP_UPDATES)
            .next_power_of_two()
            .clamp(MIN_GROUPS, MAX_GROUPS);
        // Every key keeps at least one bit below its group.
        let key_bits = 8 * size_of::<K::Update>() as u32 - self.keys.free();
        self.group_bits = groups.trailing_zeros().min(key_bits - 1);
        self.weight_bits = (self.group_bits + self.keys.free()).min(63);
        let groups = 1 << self.group_bits;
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

    pub(crate) fn keys(&self) -> K {
        self.keys
    }

    /// Count only the keys whose values are `pass` modulo `passes`.
    pub(crate) fn set_pass(&mut self, pass: u64, passes: u64) {
        (self.pass, self.passes) = (pass, passes);
    }

    /// Whether the blocks that are added may have weighted records.
    pub(crate) fn set_weighted(&mut self, weighted: bool) {
        self.weighted = weighted;
    }

    /// Which keys are counted: the pass, and how many there are.
    pub(crate) fn pass(&self) -> (u64, u64) {
        (self.pass, self.passes)
    }

    /// The bits of values that those drained one time may differ in, and
    /// those drained at other times do not.
    pub(crate) fn low_bits(&self) -> u32 {
        K::Update::low_bits(self.group_bits, self.weight_bits)
    }

    /// Updates added since the last [`Updates::reserve`].
    pub(crate) fn added(&self) -> u64 {
        self.added
    }

    /// Bytes allocated for updates and scratch.
    pub(crate) fn bytes(&self) -> u64 {
        let scratch = &self.scratch;
        let overflow: usize = self.overflow.iter().map(Vec::capacity).sum();
        let updates = self.arena.len()
            + overflow
            + scratch.joined.capacity()
            + scratch.sorted.capacity()
            + scratch.tile.capacity()
            + scratch.keys.capacity();
        let other = 8 * scratch.counts.capacity() + 4 * scratch.buckets.capacity();
        (size_of::<K::Update>() * updates + other) as u64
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
            // Overflow is rare; do not keep its memory.
            self.overflow.fill_with(Vec::new);
        }
        self.heavy = Vec::new();
        self.added = 0;
    }

    /// Add the k-mers of every record of `block` (see [`RECORD_SLACK`]), each
    /// once, or as often as its weight says.
    // Its loop over records is compiled once, with all it does of each.
    #[inline(never)]
    pub(crate) fn add_block(&mut self, block: &[u8]) -> io::Result<()> {
        if self.weighted {
            return self.add_weighted_block(block);
        }
        vectorized!(_simd => {
            for_each_record(block, self.keys.k(), |kmers, words| self.add(words, kmers, 1))
        })
    }

    #[inline(never)]
    fn add_weighted_block(&mut self, block: &[u8]) -> io::Result<()> {
        vectorized!(_simd => {
            for_each_kind::<R, false, true>(block, self.keys.k(), |_, kmers, words, weights| {
                match weights.is_empty() {
                    true => self.add(words, kmers, 1),
                    false => self.add_weighted(words, weights),
                }
            })
        })
    }

    /// Add every record of `block` (see [`RECORD_SLACK`]) to `merger`, and
    /// the k-mers of those that it has no more room for, and of weighted ones.
    pub(crate) fn merge_block(&mut self, merger: &mut Merger<R>, block: &[u8]) -> io::Result<()> {
        match self.weighted {
            true => self.merge_kind::<true>(merger, block),
            false => self.merge_kind::<false>(merger, block),
        }
    }

    // Its loop over records is compiled once, with all it does of each.
    #[inline(never)]
    fn merge_kind<const WEIGHTS: bool>(&mut self, merger: &mut Merger<R>, block: &[u8]) -> io::Result<()> {
        let k = self.keys.k();
        vectorized!(_simd => {
            if R == 3 {
                // Fast 2-word (24-byte) merger path for k <= 32: >99% of
                // super-k-mers fit in 64 bases (2 words). Rare longer records
                // expand directly without inflating every merger entry to 32B.
                let end = block.len() - RECORD_SLACK;
                let mut at = 0;
                while at < end {
                    // SAFETY: `at < end`, and `RECORD_SLACK == 32` follows `end`.
                    let first = unsafe { *block.get_unchecked(at) };
                    let kmers = usize::from(first & (MAX_RUN - 1) as u8) + 1;
                    let next = at + record_bytes(kmers, k);
                    if next > end {
                        return Err(truncated());
                    }
                    let bases_ptr = unsafe { block.as_ptr().add(at + 1) };
                    let w0 = unsafe { u64::from_be(bases_ptr.cast::<u64>().read_unaligned()) };
                    let w1 = unsafe { u64::from_be(bases_ptr.add(8).cast::<u64>().read_unaligned()) };
                    if WEIGHTS && first & WEIGHTED != 0 {
                        let weights = weights_at(block, next, kmers)?;
                        // SAFETY: the slack follows, as above.
                        let w2 = unsafe { u64::from_be(bases_ptr.add(16).cast::<u64>().read_unaligned()) };
                        let mut words = [0u64; R];
                        (words[0], words[1], words[2]) = (w0, w1, w2);
                        self.add_weighted(&words, weights)?;
                        at = next + kmers;
                        continue;
                    }
                    if kmers + k - 1 <= 64 {
                        let entry = Entry::<2>::new(&[w0, w1], kmers, k);
                        merger.add2(entry, |entry| self.add_merged2(entry))?;
                    } else {
                        let w2 =
                            unsafe { u64::from_be(bases_ptr.add(16).cast::<u64>().read_unaligned()) };
                        let mut words = [0u64; R];
                        words[0] = w0;
                        words[1] = w1;
                        words[2] = w2;
                        self.add(&words, kmers, 1)?;
                    }
                    at = next;
                }
                Ok(())
            } else {
                for_each_kind::<R, false, WEIGHTS>(block, k, |_, kmers, words, weights| {
                    if WEIGHTS && !weights.is_empty() {
                        return self.add_weighted(words, weights);
                    }
                    let entry = Entry::new(words, kmers, k);
                    merger.add(entry, |entry| self.add_merged(entry))
                })
            }
        })
    }

    /// Add the k-mers of all the records that `merger` still holds.
    #[inline(never)]
    pub(crate) fn finish_merging(&mut self, merger: &mut Merger<R>) -> Result<(), Error> {
        vectorized!(_simd => {
            if R == 3 {
                merger.finish2(|entry| self.add_merged2(entry))
            } else {
                merger.finish(|entry| self.add_merged(entry))
            }
        })
    }

    /// Add the `kmers` k-mers of a record, with `copies` occurrences each.
    #[inline(always)]
    fn add(&mut self, words: &[u64; R], kmers: usize, copies: u64) -> Result<(), Error> {
        self.added += kmers as u64;
        if copies >> self.weight_bits != 0 || self.passes > 1 {
            self.add_rare(words, kmers, copies)
        } else if self.canonical {
            K::expand::<R, true, false>(self, words, kmers, copies)
        } else {
            K::expand::<R, false, false>(self, words, kmers, copies)
        }
    }

    /// Add the k-mers of a weighted record, as often as its weights say.
    #[inline(always)]
    fn add_weighted(&mut self, words: &[u64; R], weights: &[u8]) -> Result<(), Error> {
        let kmers = weights.len();
        self.added += kmers as u64;
        let most = weights.iter().fold(0, |most, &weight| most.max(weight));
        debug_assert!(self.canonical, "only sequence of both strands is weighted");
        if u64::from(most) >> self.weight_bits != 0 || self.passes > 1 {
            K::expand::<R, true, true>(self, words, kmers, weights)
        } else {
            K::expand::<R, true, false>(self, words, kmers, weights)
        }
    }

    /// Add the k-mers of a merged record.
    #[inline(always)]
    fn add_merged(&mut self, entry: &Entry<R>) -> Result<(), Error> {
        self.add(&entry.words, entry.kmers(), entry.copy_count())
    }

    /// Add the k-mers of a compact 2-word merged record (`R == 3`).
    #[inline(always)]
    fn add_merged2(&mut self, entry: &Entry<2>) -> Result<(), Error> {
        let mut words = [0u64; R];
        words[0] = entry.words[0];
        words[1] = entry.words[1];
        self.add(&words, entry.kmers(), entry.copy_count())
    }

    #[cold]
    #[inline(never)]
    fn add_rare(&mut self, words: &[u64; R], kmers: usize, copies: u64) -> Result<(), Error> {
        match self.canonical {
            true => K::expand::<R, true, true>(self, words, kmers, copies),
            false => K::expand::<R, false, true>(self, words, kmers, copies),
        }
    }

    /// Add an update to a group.
    ///
    /// # Safety
    /// `group` is below the number of groups, `1 << group_bits`.
    #[inline(always)]
    unsafe fn push(&mut self, group: usize, update: K::Update) -> Result<(), Error> {
        // SAFETY: the caller's. A group's `next` is below its `end`, which is
        // in the arena.
        unsafe {
            let group = self.groups.get_unchecked_mut(group);
            if group.next != group.end {
                *self.arena.get_unchecked_mut(group.next) = update;
                group.next += 1;
                return Ok(());
            }
        }
        self.overflow(group, update)
    }

    #[cold]
    #[inline(never)]
    fn overflow(&mut self, group: usize, update: K::Update) -> Result<(), Error> {
        let room = self.overflow[group].capacity();
        if self.overflow[group].len() == room {
            // A k-mer that occurs far more often than others fills its group.
            if !K::LABELLED && room >= self.room.max(LEAST_SUMMED) {
                self.sum_overflow(group);
            }
            let overflow = &mut self.overflow[group];
            if overflow.len() >= room / 2 {
                overflow.try_reserve(room.max(1))?;
            }
        }
        self.overflow[group].push(update);
        self.overflowed = true;
        Ok(())
    }

    /// Make as few updates as can hold their weights of those of each key that
    /// a group had no room for.
    fn sum_overflow(&mut self, group: usize) {
        let (overflow, weight_bits) = (&mut self.overflow[group], self.weight_bits);
        let length = self.scratch.sort(overflow, &[]);
        let heaviest = u64::MAX >> (64 - weight_bits);
        overflow.clear();
        for same in self.scratch.sorted[..length].chunk_by(|a, b| a.same_key(b, weight_bits)) {
            let mut sum = 0;
            for update in same {
                sum += update.last() & heaviest;
                if sum > heaviest {
                    overflow.push(update.weighing(heaviest, weight_bits));
                    sum -= heaviest;
                }
            }
            overflow.push(same[0].weighing(sum, weight_bits));
        }
    }

    /// Visit every distinct k-mer whose count matches `filter`, as arrays of
    /// keys and of their counts, in ascending order of the keys, and drop all
    /// updates. The counts of all are added to `tally`, if there is one.
    pub(crate) fn drain(
        &mut self,
        filter: CountFilter,
        mut tally: Option<&mut Tally>,
        mut visit: impl FnMut(&[K::Update], &[u64]) -> io::Result<()>,
    ) -> io::Result<()> {
        self.heavy.sort_unstable();
        let low_bits = self.low_bits();
        let mut heavy = &self.heavy[..];
        for group in 0..self.groups.len() {
            let mut found = self.scratch.count::<true>(
                &self.arena[group * self.room..self.groups[group].next],
                &self.overflow[group],
                group as u64,
                self.group_bits,
                self.weight_bits,
            );
            if found == 0 {
                continue;
            }
            let scratch = &mut self.scratch;
            // Weights that did not fit belong to keys that are there.
            while let Some(&(key, weight)) = heavy.first()
                && key.first() >> low_bits == group as u64
            {
                heavy = &heavy[1..];
                let at = scratch.keys[..found].binary_search(&key);
                let at = at.map_err(|_| io::Error::other("lost a key while counting"))?;
                scratch.counts[at] = scratch.counts[at]
                    .checked_add(weight)
                    .ok_or(Error::CountOverflow)?;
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

    /// Visit every distinct k-mer, in ascending order of the keys, with its
    /// updates, whose labels (see [`label`]) ascend too, and drop all updates.
    /// They must have a word for labels (see [`Shape`]).
    pub(crate) fn drain_labelled(
        &mut self,
        mut visit: impl FnMut(&K::Update, &[K::Update]) -> io::Result<()>,
    ) -> io::Result<()> {
        let (group_bits, weight_bits) = (self.group_bits, self.weight_bits);
        debug_assert!(self.heavy.is_empty() && weight_bits >= u32::BITS);
        for group in 0..self.groups.len() {
            let stored = &self.arena[group * self.room..self.groups[group].next];
            let length = self.scratch.sort(stored, &self.overflow[group]);
            let sorted = &self.scratch.sorted[..length];
            for same in sorted.chunk_by(|a, b| a.same_key(b, weight_bits)) {
                let mut key = same[0].kept(group as u64, weight_bits);
                K::Update::restore(std::slice::from_mut(&mut key), group as u64, group_bits, weight_bits);
                visit(&key, same)?;
            }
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
        for group in 0..self.groups.len() {
            let found = self.scratch.count::<false>(
                &self.arena[group * self.room..self.groups[group].next],
                &self.overflow[group],
                group as u64,
                self.group_bits,
                self.weight_bits,
            );
            tally.add_all(&self.scratch.counts[..found]);
        }
        self.clear();
        Ok(())
    }
}

fn grow<T: Copy>(values: &mut Vec<T>, length: usize, zero: T) {
    if values.len() < length {
        // Nothing in it is needed any more, so there is nothing to move.
        *values = Vec::new();
        values.resize(length + length / 4, zero);
    }
}

/// The label of an update that has one.
#[inline(always)]
pub(crate) fn label<U: Update>(update: &U) -> u32 {
    update.last() as u32
}

impl<U: Update> GroupScratch<U> {
    /// Sort the updates of `stored` and `overflow` into the first of `sorted`,
    /// which has room for one more. Returns their number.
    #[inline(never)]
    fn sort(&mut self, stored: &[U], overflow: &[U]) -> usize {
        vectorized!(_simd => self.sort_with(stored, overflow))
    }

    #[inline(always)]
    fn sort_with(&mut self, stored: &[U], overflow: &[U]) -> usize {
        let updates = if overflow.is_empty() {
            stored
        } else {
            self.joined.clear();
            self.joined.extend_from_slice(stored);
            self.joined.extend_from_slice(overflow);
            &self.joined
        };
        let length = updates.len();
        if length > 0 {
            grow(&mut self.sorted, length + 1, U::ZERO);
            U::sort(updates, &mut self.sorted[..length], &mut self.buckets);
        }
        length
    }

    /// Sort the updates of `stored` and `overflow`, of group `group`, and sum
    /// those of equal keys. Leaves the distinct keys (if `KEYS`) in `keys` and
    /// their counts in `counts`, and returns their number.
    #[inline(never)]
    fn count<const KEYS: bool>(
        &mut self,
        stored: &[U],
        overflow: &[U],
        group: u64,
        group_bits: u32,
        weight_bits: u32,
    ) -> usize {
        vectorized!(_simd => {
            self.count_with::<KEYS>(stored, overflow, group, group_bits, weight_bits)
        })
    }

    #[inline(always)]
    fn count_with<const KEYS: bool>(
        &mut self,
        stored: &[U],
        overflow: &[U],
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
        if updates.is_empty() {
            return 0;
        }
        let mut scratch = CountScratch {
            sorted: &mut self.sorted,
            tile: &mut self.tile,
            buckets: &mut self.buckets,
            keys: &mut self.keys,
            counts: &mut self.counts,
        };
        U::count_group::<KEYS>(updates, &mut scratch, group, group_bits, weight_bits)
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

/// Sort a `u64` group and sum equal keys using L1d-resident tiling for large
/// groups, O(n) 3-way repeat-bucket partitioning, and key-ordered fused `sort4`.
#[inline(always)]
fn count_u64_group<const KEYS: bool>(
    updates: &[u64],
    scratch: &mut CountScratch<'_, u64>,
    group: u64,
    weight_bits: u32,
) -> usize {
    let CountScratch {
        sorted,
        tile,
        buckets,
        keys,
        counts,
    } = scratch;
    let length = updates.len();
    if KEYS {
        grow(keys, length, 0);
    }
    grow(counts, length, 0);
    let key_bits = 64 - weight_bits;
    // Tile large groups into L1d-resident slices when at least 3 key bits exist
    // above the weight so equal keys never split across tiles.
    if length > TILE_THRESHOLD && key_bits >= 3 {
        let max_tiles = 1usize << key_bits.saturating_sub(1).min(5);
        let tiles = (length / TILE_TARGET)
            .next_power_of_two()
            .clamp(4, max_tiles);
        let tile_bits = tiles.trailing_zeros();
        let tile_shift = 64 - tile_bits;
        let mut starts = [0u32; 33];
        for &u in updates {
            // SAFETY: `u >> tile_shift < tiles <= 32`.
            unsafe { *starts.get_unchecked_mut((u >> tile_shift) as usize + 1) += 1 };
        }
        let mut total = 0u32;
        for slot in &mut starts[..=tiles] {
            total += *slot;
            *slot = total;
        }
        let ends = starts;
        grow(sorted, length, 0);
        for &u in updates {
            // SAFETY: `b < tiles` and `*cursor < length`.
            unsafe {
                let cursor = starts.get_unchecked_mut((u >> tile_shift) as usize);
                *sorted.get_unchecked_mut(*cursor as usize) = u;
                *cursor += 1;
            }
        }
        let mut found = 0;
        let mut begin = 0usize;
        for &end in &ends[1..=tiles] {
            let end = end as usize;
            let n = end - begin;
            if n == 0 {
                continue;
            }
            grow(tile, n + 1, 0);
            sort_u64_for_count(&sorted[begin..end], &mut tile[..n], buckets, tile_bits, weight_bits);
            found = emit_u64_runs::<KEYS>(tile, n, group, weight_bits, keys, counts, found);
            begin = end;
        }
        return found;
    }
    grow(sorted, length + 1, 0);
    sort_u64_for_count(updates, &mut sorted[..length], buckets, 0, weight_bits);
    emit_u64_runs::<KEYS>(sorted, length, group, weight_bits, keys, counts, 0)
}

/// Emit distinct keys and summed counts from a key-sorted slice `sorted[..n]`,
/// appending at `found` and returning the updated count.
#[inline(always)]
fn emit_u64_runs<const KEYS: bool>(
    sorted: &mut [u64],
    n: usize,
    group: u64,
    weight_bits: u32,
    keys: &mut [u64],
    counts: &mut [u64],
    mut found: usize,
) -> usize {
    sorted[n] = !sorted[n - 1];
    let weight_mask = u64::MAX >> (64 - weight_bits);
    let group_hi = group << (64 - weight_bits);
    let mut run = 0_u64;
    let mut update = sorted[0];
    for &next in &sorted[1..=n] {
        run = run.wrapping_add(update & weight_mask);
        let ended = (update ^ next) >> weight_bits != 0;
        // SAFETY: `found < total_updates <= keys.len(), counts.len()`.
        unsafe {
            if KEYS {
                *keys.get_unchecked_mut(found) = group_hi | (update >> weight_bits);
            }
            *counts.get_unchecked_mut(found) = run;
        }
        found += usize::from(ended);
        run = std::hint::select_unpredictable(ended, 0, run);
        update = next;
    }
    found
}

/// Partition a large bucket (> `LARGE_BUCKET`) by key (`x >> weight_bits`).
/// Equal keys (e.g. repetitive k-mers) are grouped in O(n) without sorting
/// them by their irrelevant weight bits.
#[cold]
#[inline(never)]
fn sort_large_bucket_by_key(bucket: &mut [u64], weight_bits: u32) {
    let pivot = bucket[bucket.len() / 2] >> weight_bits;
    let (mut lt, mut i, mut gt) = (0, 0, bucket.len());
    while i < gt {
        let key = bucket[i] >> weight_bits;
        if key < pivot {
            bucket.swap(lt, i);
            lt += 1;
            i += 1;
        } else if key > pivot {
            gt -= 1;
            bucket.swap(i, gt);
        } else {
            i += 1;
        }
    }
    if lt > 1 {
        bucket[..lt].sort_unstable();
    }
    if gt + 1 < bucket.len() {
        bucket[gt..].sort_unstable();
    }
}

/// Sort `updates` into `sorted` by key (`x >> weight_bits`), skipping top
/// `prefix_bits` already shared by every element in the tile.
#[inline(always)]
fn sort_u64_for_count(
    updates: &[u64],
    sorted: &mut [u64],
    counts: &mut Vec<u32>,
    prefix_bits: u32,
    weight_bits: u32,
) {
    debug_assert_eq!(updates.len(), sorted.len());
    let n = sorted.len();
    if n <= 32 {
        sorted.copy_from_slice(updates);
        insertion_sort(sorted);
        return;
    }
    let avail = (64 - weight_bits).saturating_sub(prefix_bits);
    let bits = (n / UPDATES_PER_BUCKET)
        .next_power_of_two()
        .trailing_zeros()
        .min(20)
        .min(avail.max(1));
    let shift = 64 - bits;
    let buckets = 1usize << bits;
    counts.clear();
    counts.resize(buckets + 1, 0);
    for &update in updates {
        let b = ((update << prefix_bits) >> shift) as usize;
        // SAFETY: `b < buckets`.
        unsafe { *counts.get_unchecked_mut(b + 1) += 1 };
    }
    let mut largest = 0u32;
    let mut total = 0u32;
    for count in counts.iter_mut() {
        largest = largest.max(*count);
        total += *count;
        *count = total;
    }
    for &update in updates {
        let b = ((update << prefix_bits) >> shift) as usize;
        // SAFETY: `b < buckets` and `*cursor < n`.
        unsafe {
            let cursor = counts.get_unchecked_mut(b);
            *sorted.get_unchecked_mut(*cursor as usize) = update;
            *cursor += 1;
        }
    }
    if largest > LARGE_BUCKET {
        let mut begin = 0u32;
        for &end in &counts[..buckets] {
            if end - begin > LARGE_BUCKET {
                sort_large_bucket_by_key(&mut sorted[begin as usize..end as usize], weight_bits);
            }
            begin = end;
        }
    }
    #[inline(always)]
    fn sort4(mut a: u64, mut b: u64, mut c: u64, mut d: u64) -> (u64, u64, u64, u64) {
        (a, b) = (a.min(b), a.max(b));
        (c, d) = (c.min(d), c.max(d));
        (a, c) = (a.min(c), a.max(c));
        (b, d) = (b.min(d), b.max(d));
        (b, c) = (b.min(c), b.max(c));
        (a, b, c, d)
    }
    #[cold]
    #[inline(never)]
    fn fix_quad_by_key(sorted: &mut [u64], start: usize, weight_bits: u32) -> u64 {
        for index in start..start + 4 {
            let value = sorted[index];
            let key = value >> weight_bits;
            let mut at = index;
            while at > 0 && (sorted[at - 1] >> weight_bits) > key {
                sorted[at] = sorted[at - 1];
                at -= 1;
            }
            sorted[at] = value;
        }
        sorted[start + 3] >> weight_bits
    }
    let (a0, b0, c0, d0) = sort4(sorted[0], sorted[1], sorted[2], sorted[3]);
    sorted[0] = a0;
    sorted[1] = b0;
    let mut prev_key = b0 >> weight_bits;
    let mut carry = (c0, d0);
    let mut pos = 4;
    while pos + 4 <= n {
        // SAFETY: `pos + 4 <= n` and `pos >= 4`.
        let (a, b, c, d) = unsafe {
            sort4(
                *sorted.get_unchecked(pos),
                *sorted.get_unchecked(pos + 1),
                *sorted.get_unchecked(pos + 2),
                *sorted.get_unchecked(pos + 3),
            )
        };
        let (x0, x1, x2, x3) = sort4(carry.0, carry.1, a, b);
        let dst = pos - 2;
        unsafe {
            *sorted.get_unchecked_mut(dst) = x0;
            *sorted.get_unchecked_mut(dst + 1) = x1;
            *sorted.get_unchecked_mut(dst + 2) = x2;
            *sorted.get_unchecked_mut(dst + 3) = x3;
        }
        if (x0 >> weight_bits) < prev_key {
            prev_key = fix_quad_by_key(sorted, dst, weight_bits);
        } else {
            prev_key = x3 >> weight_bits;
        }
        carry = (c, d);
        pos += 4;
    }
    let tail = pos - 2;
    sorted[tail] = carry.0;
    sorted[tail + 1] = carry.1;
    for index in tail..n {
        let value = sorted[index];
        let key = value >> weight_bits;
        let mut at = index;
        while at > 0 && (sorted[at - 1] >> weight_bits) > key {
            sorted[at] = sorted[at - 1];
            at -= 1;
        }
        sorted[at] = value;
    }
}

/// Sort `updates` into `sorted`, as long, by their top bits: into buckets of
/// a few updates each, on average. `counts[bucket]` is then where the bucket
/// ends. Returns the number of buckets and the size of the largest.
#[inline(always)]
fn divide<U: Update>(updates: &[U], sorted: &mut [U], counts: &mut Vec<u32>) -> (usize, u32) {
    // A power of two above a quarter of the updates per bucket wanted and up
    // to all of them.
    let bits = (sorted.len() / UPDATES_PER_BUCKET)
        .next_power_of_two()
        .trailing_zeros()
        .min(20);
    let shift = 64 - bits;
    counts.clear();
    counts.resize((1 << bits) + 1, 0);
    for update in updates {
        // SAFETY: the top `bits` bits index `1 << bits` buckets.
        unsafe { *counts.get_unchecked_mut((update.first() >> shift) as usize + 1) += 1 };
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
            let cursor = counts.get_unchecked_mut((update.first() >> shift) as usize);
            *sorted.get_unchecked_mut(*cursor as usize) = update;
            *cursor += 1;
        }
    }
    (1 << bits, largest)
}

/// Sort `updates` into `sorted`, as long: first by their top bits into
/// buckets of a few updates each, which are nearly all in order then. Rounds
/// of exchanges between neighbours, which take no branches, put most of the
/// rest in place, so that the insertion sort after them is rarely surprised.
/// A bucket far larger than the rest (many copies of one k-mer with different
/// weights) is sorted on its own.
pub(crate) fn sort_updates(updates: &[u64], sorted: &mut [u64], counts: &mut Vec<u32>) {
    vectorized!(_simd => sort_updates_with(updates, sorted, counts));
}

#[inline(always)]
fn sort_updates_with(updates: &[u64], sorted: &mut [u64], counts: &mut Vec<u32>) {
    debug_assert_eq!(updates.len(), sorted.len());
    if sorted.len() <= 32 {
        sorted.copy_from_slice(updates);
        insertion_sort(sorted);
        return;
    }
    let (buckets, largest) = divide(updates, sorted, counts);
    if largest > LARGE_BUCKET {
        let mut begin = 0;
        for &end in &counts[..buckets] {
            if end - begin > LARGE_BUCKET {
                sorted[begin as usize..end as usize].sort_unstable();
            }
            begin = end;
        }
    }
    #[inline(always)]
    fn sort4(mut a: u64, mut b: u64, mut c: u64, mut d: u64) -> (u64, u64, u64, u64) {
        (a, b) = (a.min(b), a.max(b));
        (c, d) = (c.min(d), c.max(d));
        (a, c) = (a.min(c), a.max(c));
        (b, d) = (b.min(d), b.max(d));
        (b, c) = (b.min(c), b.max(c));
        (a, b, c, d)
    }
    #[cold]
    #[inline(never)]
    fn fix_quad(sorted: &mut [u64], start: usize) -> u64 {
        for index in start..start + 4 {
            let value = sorted[index];
            let mut at = index;
            while at > 0 && sorted[at - 1] > value {
                sorted[at] = sorted[at - 1];
                at -= 1;
            }
            sorted[at] = value;
        }
        sorted[start + 3]
    }
    // Single-pass fused 4-element sorting network (offset 0 + offset 2 in
    // registers) with online boundary invariant check: maintains `sorted[..pos]`
    // completely sorted on the fly, eliminating both the second sort4 pass and
    // the full insertion_sort scan across the array.
    let n = sorted.len();
    let (a0, b0, c0, d0) = sort4(sorted[0], sorted[1], sorted[2], sorted[3]);
    sorted[0] = a0;
    sorted[1] = b0;
    let mut prev_max = b0;
    let mut carry = (c0, d0);
    let mut pos = 4;
    while pos + 4 <= n {
        // SAFETY: `pos + 4 <= n`, and `pos >= 4` so `pos - 2 .. pos + 2` is in bounds.
        let (a, b, c, d) = unsafe {
            sort4(
                *sorted.get_unchecked(pos),
                *sorted.get_unchecked(pos + 1),
                *sorted.get_unchecked(pos + 2),
                *sorted.get_unchecked(pos + 3),
            )
        };
        let (x0, x1, x2, x3) = sort4(carry.0, carry.1, a, b);
        let dst = pos - 2;
        unsafe {
            *sorted.get_unchecked_mut(dst) = x0;
            *sorted.get_unchecked_mut(dst + 1) = x1;
            *sorted.get_unchecked_mut(dst + 2) = x2;
            *sorted.get_unchecked_mut(dst + 3) = x3;
        }
        if x0 < prev_max {
            prev_max = fix_quad(sorted, dst);
        } else {
            prev_max = x3;
        }
        carry = (c, d);
        pos += 4;
    }
    let tail = pos - 2;
    sorted[tail] = carry.0;
    sorted[tail + 1] = carry.1;
    for index in tail..n {
        let value = sorted[index];
        let mut at = index;
        while at > 0 && sorted[at - 1] > value {
            sorted[at] = sorted[at - 1];
            at -= 1;
        }
        sorted[at] = value;
    }
}

#[inline(always)]
fn insertion_sort<U: Copy + Ord>(values: &mut [U]) {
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

/// A distinct record of a part of a [`Merger`], or one not yet merged with
/// those before it: up to `R` words of bases, the first in the top bits of the
/// first word, followed by zeros, and its number of copies above eight bits
/// for its k-mers less one.
#[derive(Clone, Copy)]
#[repr(C)]
struct Entry<const R: usize> {
    words: [u64; R],
    copies: u64,
}

const COPY: u64 = 1 << 8;
/// Bits of `Entry::copies` holding the copy count (40 bits; up to 2^40 - 1
/// copies per bin). Bits 48..64 cache the low 16 bits of the record's hash so
/// `Merger::merge_with` does not hash every record a second time.
const COPIES_MASK: u64 = 0x0000_ffff_ffff_ff00;

impl<const R: usize> Entry<R> {
    /// For every number of bases, the bits they occupy in a record's words.
    const BASES: &[[u64; R]; MAX_RUN + MAX_K] = &{
        let mut masks = [[0; R]; MAX_RUN + MAX_K];
        let mut bases = 0;
        while bases < MAX_RUN + MAX_K {
            let mut word = 0;
            while word < R && 32 * word < bases {
                let kept = 2 * (bases - 32 * word);
                masks[bases][word] = if kept < 64 { !(u64::MAX >> kept) } else { u64::MAX };
                word += 1;
            }
            bases += 1;
        }
        masks
    };

    /// One copy of a record read from a block.
    #[inline(always)]
    fn new(words: &[u64; R], kmers: usize, k: usize) -> Self {
        let mask = &Self::BASES[kmers + k - 1];
        Self {
            words: std::array::from_fn(|index| words[index] & mask[index]),
            copies: COPY | (kmers - 1) as u64,
        }
    }

    /// How many k-mers the record has.
    #[inline(always)]
    fn kmers(&self) -> usize {
        (self.copies & (COPY - 1)) as usize + 1
    }

    /// How many copies of the record have been merged.
    #[inline(always)]
    fn copy_count(&self) -> u64 {
        (self.copies & COPIES_MASK) >> 8
    }

    /// Cache the low 16 bits of `hash` in the top 16 bits of `copies`.
    #[inline(always)]
    fn with_cached_hash(mut self, hash: u64) -> Self {
        self.copies = (self.copies & !0xffff_0000_0000_0000) | (hash << 48);
        self
    }

    /// The cached low 16 bits of the hash.
    #[inline(always)]
    fn cached_hash(&self) -> usize {
        (self.copies >> 48) as usize
    }

    /// A hash of folded products of pairs of words, each mixed with a
    /// constant.
    #[inline(always)]
    fn hash(&self) -> u64 {
        let fold = |left: u64, right: u64| {
            let left = left ^ 0x9e37_79b9_7f4a_7c15;
            let product = u128::from(left) * u128::from(right ^ 0xd1b5_4a32_d192_ed03);
            (product as u64) ^ (product >> 64) as u64
        };
        let (words, kmers) = (&self.words, (self.copies & (COPY - 1)) << 7);
        if R == 2 {
            return fold(words[0], words[1] ^ kmers);
        }
        if R == 3 {
            return fold(words[0], words[1] ^ words[2].rotate_left(23) ^ kmers);
        }
        words.chunks(2).fold(kmers, |hash, pair| {
            hash.rotate_left(23) ^ fold(pair[0], pair.get(1).copied().unwrap_or(0))
        })
    }

    /// Whether these are the same record, of however many copies.
    #[inline(always)]
    fn same_record(&self, other: &Self) -> bool {
        let mut differ = (self.copies ^ other.copies) & (COPY - 1);
        for index in 0..R {
            differ |= self.words[index] ^ other.words[index];
        }
        differ == 0
    }

    /// Add the copies of `other`, the same record.
    #[inline(always)]
    fn add_copies(&mut self, other: &Self) {
        self.copies += other.copies & COPIES_MASK;
    }
}

/// Merges equal records before their k-mers are expanded.
///
/// The records of a bin are divided by their hash into parts. A part is
/// merged once it is full, and at the end of the bin: equal records become
/// one, with the number of copies. A part that stays nearly full is expanded
/// and starts again empty; copies on either side of that are merely counted
/// separately.
pub(crate) struct Merger<const R: usize = 3> {
    /// Parts of `room` entries each, of which `lengths` are in use.
    /// When `R == 3`, `entries2` (24-byte `Entry<2>`) is used instead of
    /// `entries` (32-byte `Entry<3>`) to shrink the working set by 25%.
    entries: Buckets<Entry<R>>,
    entries2: Buckets<Entry<2>>,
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

impl<const R: usize> Merger<R> {
    const ENTRY_BYTES: usize = if R == 3 {
        size_of::<Entry<2>>()
    } else {
        size_of::<Entry<R>>()
    };

    /// A merger that takes about `bytes` bytes at most.
    pub(crate) fn new(bytes: u64) -> Self {
        Self {
            entries: Buckets::new(),
            entries2: Buckets::new(),
            room: 0,
            lengths: Vec::new(),
            part_shift: 0,
            table: Vec::new(),
            limit: usize::try_from(bytes / Self::ENTRY_BYTES as u64).unwrap_or(usize::MAX),
            added: 0,
            distinct: 0,
        }
    }

    /// Bytes taken by a bin of `records` records, if there are that many.
    pub(crate) fn needed(records: u64) -> u64 {
        (records + records / 4 + 16 * MAX_PARTS as u64) * Self::ENTRY_BYTES as u64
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
        if R == 3 {
            if self.entries2.len() < parts * self.room {
                self.entries2 = Buckets::new();
                self.entries2 = Buckets::zeroed(parts * self.room)?;
            }
        } else if self.entries.len() < parts * self.room {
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

    /// Add a compact 2-word record (`R == 3`).
    #[inline(always)]
    fn add2(
        &mut self,
        entry: Entry<2>,
        expand: impl FnMut(&Entry<2>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let hash = entry.hash();
        let entry = entry.with_cached_hash(hash);
        let part = hash.checked_shr(self.part_shift).unwrap_or(0) as usize;
        self.added += 1;
        // SAFETY: `part < parts` and `*length < room`.
        unsafe {
            let length = self.lengths.get_unchecked_mut(part);
            *self
                .entries2
                .get_unchecked_mut(part * self.room + *length as usize) = entry;
            *length += 1;
            if (*length as usize) < self.room {
                return Ok(());
            }
        }
        self.full2(part, expand)
    }

    #[cold]
    #[inline(never)]
    fn full2(
        &mut self,
        part: usize,
        expand: impl FnMut(&Entry<2>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let distinct = self.merge2(part);
        self.lengths[part] = distinct as u32;
        if distinct > self.room / 4 * 3 {
            vectorized!(_simd => self.expand2(part, expand))?;
        }
        Ok(())
    }

    #[inline(never)]
    fn merge2(&mut self, part: usize) -> usize {
        vectorized!(_simd => self.merge_with2(part))
    }

    #[inline(always)]
    fn merge_with2(&mut self, part: usize) -> usize {
        self.table.fill(0);
        let mask = self.table.len() - 1;
        let start = part * self.room;
        let length = self.lengths[part] as usize;
        let entries = &mut self.entries2[start..start + self.room];
        let table = &mut self.table[..mask + 1];
        let mut distinct = 0;
        for index in 0..length {
            let entry = entries[index];
            let mut slot = entry.cached_hash() & mask;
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
                    other.add_copies(&entry);
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        distinct
    }

    #[inline(always)]
    fn expand2(
        &mut self,
        part: usize,
        expand: impl FnMut(&Entry<2>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let start = part * self.room;
        let length = std::mem::take(&mut self.lengths[part]) as usize;
        self.distinct += length as u64;
        self.entries2[start..start + length].iter().try_for_each(expand)
    }

    #[inline(always)]
    fn finish2(
        &mut self,
        mut expand: impl FnMut(&Entry<2>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        for part in 0..self.lengths.len() {
            self.lengths[part] = self.merge2(part) as u32;
            self.expand2(part, &mut expand)?;
        }
        Ok(())
    }

    /// Add a record, and give `expand` those that there is no more room for.
    #[inline(always)]
    fn add(
        &mut self,
        entry: Entry<R>,
        expand: impl FnMut(&Entry<R>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let hash = entry.hash();
        let entry = entry.with_cached_hash(hash);
        // With one part the shift is by 64, and the product zero.
        let part = hash.checked_shr(self.part_shift).unwrap_or(0) as usize;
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
        self.full(part, expand)
    }

    /// Merge a part that is full, and expand it if that made little room.
    #[cold]
    #[inline(never)]
    fn full(
        &mut self,
        part: usize,
        expand: impl FnMut(&Entry<R>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let distinct = self.merge(part);
        self.lengths[part] = distinct as u32;
        if distinct > self.room / 4 * 3 {
            vectorized!(_simd => self.expand(part, expand))?;
        }
        Ok(())
    }

    /// Merge the equal records of a part, and return how many are left.
    #[inline(never)]
    fn merge(&mut self, part: usize) -> usize {
        vectorized!(_simd => self.merge_with(part))
    }

    #[inline(always)]
    fn merge_with(&mut self, part: usize) -> usize {
        self.table.fill(0);
        let mask = self.table.len() - 1;
        let start = part * self.room;
        let length = self.lengths[part] as usize;
        let entries = &mut self.entries[start..start + self.room];
        let table = &mut self.table[..mask + 1];
        let mut distinct = 0;
        for index in 0..length {
            let entry = entries[index];
            let mut slot = entry.cached_hash() & mask;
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
                    other.add_copies(&entry);
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        distinct
    }

    /// Give `expand` the records of a part, merged, and empty it.
    #[inline(always)]
    fn expand(
        &mut self,
        part: usize,
        expand: impl FnMut(&Entry<R>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let start = part * self.room;
        let length = std::mem::take(&mut self.lengths[part]) as usize;
        self.distinct += length as u64;
        self.entries[start..start + length].iter().try_for_each(expand)
    }

    /// Give `expand` all the records still held.
    #[inline(always)]
    fn finish(
        &mut self,
        mut expand: impl FnMut(&Entry<R>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        for part in 0..self.lengths.len() {
            self.lengths[part] = self.merge(part) as u32;
            self.expand(part, &mut expand)?;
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
    use crate::testing::random;
    use crate::StrandMode;
    use crate::superkmer::{Cutter, RECORD_ROOM, Scratch};
    use std::collections::BTreeMap;

    #[test]
    fn sorting_matches_the_standard_sort() {
        let mut state = 7;
        for length in [0, 1, 33, 1000, 50_000] {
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
        let mixer = updates.keys().mixer;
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

    /// All go to one group, which has no room for them.
    #[test]
    fn many_copies_of_a_kmer_take_little_memory() {
        let mut state = 5;
        let genome: Vec<u8> = (0..2000).map(|_| b"ACGT"[(random(&mut state) >> 20 & 3) as usize]).collect();
        let mut reads = vec![genome];
        for _ in 0..400 {
            let mut read = vec![b'G'; 150];
            read[random(&mut state) as usize % 150] = b'T';
            reads.push(read);
        }
        for (k, canonical) in [(21, false), (31, true)] {
            let mut expected = BTreeMap::new();
            for read in &reads {
                let add = |key| {
                    *expected.entry(key).or_insert(0) += 1;
                    Ok(())
                };
                crate::visit_packed(read, k, StrandMode::of(canonical), add).unwrap();
            }
            let (block, _, kmers) = block(&reads, k, canonical);
            let mut updates = <Updates>::new(k, canonical);
            updates.reserve(2000).unwrap();
            updates.add_block(&block).unwrap();
            assert_eq!(updates.added(), kmers);
            let most = expected.values().max().unwrap();
            let overflow: usize = updates.overflow.iter().map(Vec::capacity).sum();
            assert!(updates.overflowed && 4 * overflow < *most as usize, "{overflow} for {most}");
            let mut counts = BTreeMap::new();
            drained(&mut updates, CountFilter::default(), &mut counts);
            assert!(counts == expected);
        }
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
        let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
        for (k, strand) in [(1, forward), (9, canonical), (21, forward), (32, canonical)] {
            let canonical = strand.is_canonical();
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
            let mut updates = <Updates>::new(k, canonical);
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
                            updates.merge_block(&mut merger, &block).unwrap();
                            updates.finish_merging(&mut merger).unwrap();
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

    #[test]
    fn a_truncated_block_is_an_error() {
        let (block, ..) = block(&[vec![b'C'; 300]], 31, true);
        let mut updates = <Updates>::new(31, true);
        updates.reserve(1000).unwrap();
        updates.add_block(&block).unwrap();
        assert!(updates.add_block(&block[..block.len() - 1]).is_err());
    }
}
