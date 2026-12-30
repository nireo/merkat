//! Lookups along sequences, a bin of the database at a time.
//!
//! One k-mer after the other, each is somewhere else in the database: two or
//! three times it is waited for memory, or for the disk. But consecutive
//! k-mers mostly have the same minimizer, and so are in the same bin. So the
//! sequences are first cut into runs of those (see [`crate::superkmer`]), and
//! the runs divided by their bins; then each bin is seen to at once, by one
//! thread, with all that is looked up in it:
//!
//! - The values of its k-mers are divided into parts, each of the values of as
//!   many records as there is room for in the cache.
//! - If there is much to look up in a part, its records are decoded, which is
//!   reading memory in order, and put in a table of the cache's size, which
//!   answers in a few cycles.
//! - Otherwise the blocks are looked at as they are, which are at least near
//!   each other.
//!
//! What is not in memory is read a part at a time, so a database is read from
//! its start to its end, whatever is looked up in it and in whatever order.

use std::convert::Infallible;
use std::io;
use std::mem::MaybeUninit;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{
    Batch, Database, Entry, Group, PackedKeys, Segment, Sought, Wanted, cold, damaged, segments,
};
use crate::block::{Block, LOOKUP_SLACK};
use crate::database::{Binning, Keys};
use crate::query::revcomp64;
use crate::routes::on_workers;
use crate::simd::vectorized;
use crate::sortcount::{Keys as _, Shape};
use crate::superkmer::{BINS, Cutter, Scratch};
use crate::{StrandMode, invalid};

/// The fewest k-mers that it is done for. Tests do it for few.
const LEAST: usize = if cfg!(test) { 256 } else { 256 << 10 };
/// K-mers that a thread cuts into runs at a time.
const PIECE: usize = if cfg!(test) { 512 } else { 256 << 10 };
/// Records of a part, at most, on average.
const PART: u64 = if cfg!(test) { 64 } else { 128 << 10 };
/// The records of a part are decoded if there are no more of them than this
/// for every k-mer that is looked up in it.
const DECODED: usize = 12;
/// Bytes of a database that is not in memory for every k-mer, at most: with
/// fewer k-mers than that, most of what would be read is not needed.
const READ: u64 = 32 << 10;
/// Slots after the last that a value may be the first choice of.
const TAIL: usize = 1024;
/// Slots from its first choice on that a value may be in. Less than one in a
/// million is as far as a fourth of that, in a table that is half full.
const FAR: usize = 128;
const _: () = assert!(FAR.is_power_of_two() && FAR < TAIL);
/// The slots of a table, at least, as a power of two.
const LEAST_SLOTS: u32 = 10;
const _: () = assert!(1 << LEAST_SLOTS > FAR);

/// Consecutive k-mers of a sequence with the same bin.
#[derive(Clone, Copy)]
struct Run {
    /// Their bases, the first in the top bits, or of k > 32, which sequence they
    /// are of, and at which base of it the first one starts.
    bases: [u64; 2],
    /// The first one's place among all k-mers of the batch.
    at: u32,
    kmers: u32,
}

/// Runs of a chunk: as many as take a few lines of memory.
const CHUNK: usize = 42;
/// The number of no chunk.
const NONE: u32 = u32::MAX;

/// Some runs of a bin, and the chunk with those before them.
#[derive(Clone, Copy)]
struct Chunk {
    runs: [Run; CHUNK],
    before: u32,
}

/// The runs that a thread cut, of every bin.
pub(super) struct Runs {
    chunks: Vec<MaybeUninit<Chunk>>,
    /// The last chunk of every bin, how many runs that has, and how many k-mers
    /// all have.
    bins: Vec<(u32, u32, usize)>,
    scratch: Box<Scratch>,
}

impl Default for Runs {
    fn default() -> Self {
        Self {
            chunks: Vec::new(),
            bins: vec![(NONE, 0, 0); BINS],
            scratch: Scratch::new(),
        }
    }
}

impl Runs {
    fn clear(&mut self) {
        self.chunks.clear();
        self.bins.fill((NONE, 0, 0));
    }

    #[inline(always)]
    fn push(
        chunks: &mut Vec<MaybeUninit<Chunk>>,
        (last, runs, kmers): &mut (u32, u32, usize),
        run: Run,
    ) {
        if *last == NONE || *runs as usize == CHUNK {
            let mut chunk = MaybeUninit::<Chunk>::uninit();
            // SAFETY: the field is in the chunk.
            unsafe { (&raw mut (*chunk.as_mut_ptr()).before).write(*last) };
            *last = chunks.len() as u32;
            *runs = 0;
            chunks.push(chunk);
        }
        // SAFETY: the chunk is there and has room.
        unsafe {
            let chunk = chunks[*last as usize].as_mut_ptr();
            (&raw mut (*chunk).runs).cast::<Run>().add(*runs as usize).write(run);
        }
        *runs += 1;
        *kmers += run.kmers as usize;
    }

    /// The runs of a bin, in some order.
    fn of(&self, bin: usize) -> impl Iterator<Item = &Run> + '_ {
        let (last, runs, _) = self.bins[bin];
        let mut next = (last != NONE).then_some((last, runs as usize));
        let chunks = std::iter::from_fn(move || {
            let (chunk, runs) = next?;
            // SAFETY: a chunk that is in a bin has that many runs, and which is
            // before it has been written.
            unsafe {
                let chunk = self.chunks[chunk as usize].as_ptr();
                let before = (*chunk).before;
                next = (before != NONE).then_some((before, CHUNK));
                Some(std::slice::from_raw_parts((&raw const (*chunk).runs).cast::<Run>(), runs))
            }
        });
        chunks.flatten()
    }
}

/// The counts of the k-mers along sequences, each in four bytes.
#[derive(Default)]
pub(super) struct SmallCounts {
    counts: Vec<u32>,
    /// Those that have no room there, and are the most there is room for
    /// instead, by their places.
    large: Vec<(u32, u64)>,
}

impl SmallCounts {
    pub(super) fn clear(&mut self) {
        self.counts.clear();
        self.large.clear();
    }

    pub(super) fn len(&self) -> usize {
        self.counts.len()
    }

    /// Those of a range of k-mers, in `counts`, which has as many.
    #[inline]
    pub(super) fn copy(&self, kmers: std::ops::Range<usize>, counts: &mut [u64]) {
        let mut large = false;
        for (count, &small) in counts.iter_mut().zip(&self.counts[kmers.clone()]) {
            *count = small.into();
            large |= small == u32::MAX;
        }
        if large {
            let first = self.large.partition_point(|&(at, _)| (at as usize) < kmers.start);
            let large = self.large[first..].iter();
            for &(at, count) in large.take_while(|&&(at, _)| (at as usize) < kmers.end) {
                counts[at as usize - kmers.start] = count;
            }
        }
    }
}

/// Where threads write the counts of k-mers, each its own.
struct Target(*mut u32, usize);

// SAFETY: no two threads write to the same place.
unsafe impl Sync for Target {}

/// The values of a part and their counts, to look values up in. Each is in the
/// first slot that was empty from its first choice on, which its top bits say.
///
/// A slot has the low bits of a value, as many as there is room for, and below
/// them its count, or if it is no less, the most there is room for. Values
/// with the same low bits have first choices at least [`FAR`] slots apart, and
/// none is as far from its own, so that is enough to tell them apart. A slot
/// without a value is zero, as counts are not. Keys that have more to them, in
/// `B` bytes, may have the same value.
struct Table<const B: usize> {
    slots: Vec<u64>,
    /// The counts that slots have no room for.
    large: Vec<u64>,
    /// What keys have beside the values in slots.
    beside: Vec<[u8; B]>,
    /// How far to shift a value for its first choice.
    shift: u32,
    /// The bits of a count in a slot.
    free: u32,
}

/// What a thread needs to see to a bin of a database whose keys have up to `B`
/// bytes beside their values.
struct Seeing<const B: usize> {
    /// The values of the k-mers that are looked up, those of a part one after
    /// the other, and the place of each among those of the bin.
    values: Vec<u64>,
    places: Vec<u32>,
    parted: Vec<u64>,
    /// What the k-mers have beside those values, in the same order.
    beside: Vec<[u8; B]>,
    parted_beside: Vec<[u8; B]>,
    ends: Vec<usize>,
    /// What was found, in the order of the parts and of the runs.
    found: Vec<u64>,
    counts: Vec<u64>,
    table: Table<B>,
    read: Read,
    large: Vec<(u32, u64)>,
}

/// Where blocks are in a [`Read`] that were not read, as they are in memory.
const IN_PLACE: usize = usize::MAX;

/// The blocks of a part that have been read.
#[derive(Default)]
struct Read {
    bytes: Vec<u8>,
    /// Of every pass, where its blocks start in `bytes` and in the file.
    groups: Vec<(usize, u64)>,
}

impl Read {
    /// Where the file would start, for the blocks of a group to be where they
    /// are in the memory that they were read to.
    #[inline(always)]
    fn file(&self, database: &Database, (at, start): (usize, u64)) -> *const u8 {
        if at == IN_PLACE {
            return database.map.as_ptr();
        }
        self.bytes.as_ptr().wrapping_add(at).wrapping_sub(start as usize)
    }
}

/// Values of one bin, and what is beside them: `extra` bytes.
struct InBin<'a, const B: usize> {
    values: &'a [u64],
    beside: &'a [[u8; B]],
    extra: usize,
    bin: u32,
}

impl<const B: usize> Wanted for InBin<'_, B> {
    #[inline(always)]
    fn extra(&self, index: usize) -> &[u8] {
        &self.beside[index][..self.extra]
    }

    #[inline(always)]
    fn sought(&self, index: usize) -> Option<Sought> {
        let value = self.values[index];
        Some(Sought { value, bin: self.bin })
    }
}

/// How the k-mers of runs are made the values of their keys, and what those
/// have beside them, `B` bytes and zeros.
trait Expand<const B: usize>: Sync {
    fn expand(&self, run: &Run, values: &mut [u64], beside: &mut [[u8; B]]);
}

/// Keys of k <= 32: nothing is beside their values.
struct Short<'a>(&'a Database);

impl Expand<0> for Short<'_> {
    #[inline(always)]
    fn expand(&self, run: &Run, values: &mut [u64], _: &mut [[u8; 0]]) {
        let Self(database) = self;
        let k = database.header.k;
        let canonical = database.header.strand == StrandMode::Canonical;
        let (mask, high) = (u64::MAX >> (64 - 2 * k), 2 * (k - 1));
        let bases = u128::from(run.bases[0]) << 64 | u128::from(run.bases[1]);
        let mut forward = run.bases[0] >> (64 - 2 * k);
        let mut reverse = revcomp64(forward, k);
        // The bases after the first k-mer, of which there are at most 63.
        let mut rest = bases << (2 * k - 1) << 1;
        for value in values {
            let key = if canonical { forward.min(reverse) } else { forward };
            *value = database.mixer.mix(key);
            let base = (rest >> 126) as u64;
            rest <<= 2;
            forward = ((forward << 2) | base) & mask;
            reverse = (reverse >> 2) | ((base ^ 3) << high);
        }
    }
}

/// Keys of k from 33 to 128, of `N` words, of which all but the lowest are
/// beside their values. `R` words hold the bases of any run.
struct Long<'a, const N: usize, const R: usize> {
    shape: Shape<N, N>,
    canonical: bool,
    sequences: &'a [&'a [u8]],
}

impl<const N: usize, const R: usize, const B: usize> Expand<B> for Long<'_, N, R> {
    #[inline(always)]
    fn expand(&self, run: &Run, values: &mut [u64], beside: &mut [[u8; B]]) {
        const { assert!(B == 8 * (N - 1)) };
        let [sequence, start] = run.bases.map(|at| at as usize);
        let bases = &self.sequences[sequence][start..][..run.kmers as usize + self.shape.k() - 1];
        let words = pack_valid::<R>(bases);
        let mut visit = |place: usize, kmer: &[u64; N]| {
            values[place] = self.shape.sort_key(kmer)[0];
            // The words above the lowest, as a little-endian number.
            for (bytes, word) in beside[place].as_chunks_mut::<8>().0.iter_mut().zip(kmer.iter().rev().skip(1)) {
                *bytes = word.to_le_bytes();
            }
            Ok::<_, Infallible>(())
        };
        let kmers = run.kmers as usize;
        let _ = match self.canonical {
            true => self.shape.each_kmer::<R, true, _>(&words, kmers, &mut visit),
            false => self.shape.each_kmer::<R, false, _>(&words, kmers, &mut visit),
        };
    }
}

/// Pack bases that are all A, C, G or T, in either case, the first in the top
/// bits of the first word, followed by zeros.
#[inline(always)]
fn pack_valid<const R: usize>(bases: &[u8]) -> [u64; R] {
    /// Eight of them, the first in the top bits of the result's low 16.
    #[inline(always)]
    fn eight(bases: [u8; 8]) -> u64 {
        // Bits 1 and 2 of the letters are 0, 1, 3 and 2.
        let mut x = u64::from_be_bytes(bases) >> 1 & 0x0303_0303_0303_0303;
        x ^= x >> 1 & 0x0101_0101_0101_0101;
        x = (x | x >> 6) & 0x000f_000f_000f_000f;
        x = (x | x >> 12) & 0x0000_00ff_0000_00ff;
        (x | x >> 24) & 0xffff
    }
    let mut words = [0; R];
    let (chunks, rest) = bases.as_chunks::<8>();
    for (index, &chunk) in chunks.iter().enumerate() {
        words[index / 4] |= eight(chunk) << (48 - 16 * (index % 4));
    }
    if !rest.is_empty() {
        let mut chunk = [b'A'; 8];
        chunk[..rest.len()].copy_from_slice(rest);
        let index = chunks.len();
        words[index / 4] |= eight(chunk) << (48 - 16 * (index % 4));
    }
    words
}

/// Make `values` at least `length` long, whatever is in them.
fn sized<T: Copy>(values: &mut Vec<T>, length: usize, any: T) -> &mut [T] {
    if values.len() < length {
        values.resize(length, any);
    }
    &mut values[..length]
}

/// Write a few counts at `target`, those that are larger as the largest there
/// may be, and return the largest that was written.
///
/// # Safety
/// There must be room for them there.
#[inline(always)]
unsafe fn copy(counts: &[u64], target: *mut u32) -> u32 {
    /// Copied at once.
    const AT_ONCE: usize = 4;
    let small = |count: u64| count.min(u32::MAX.into()) as u32;
    let (chunks, rest) = counts.as_chunks::<AT_ONCE>();
    let mut most = [0; AT_ONCE];
    // SAFETY: there is room for as many.
    unsafe {
        for (index, chunk) in chunks.iter().enumerate() {
            let chunk = chunk.map(small);
            target.add(AT_ONCE * index).cast::<[u32; AT_ONCE]>().write_unaligned(chunk);
            for (most, count) in most.iter_mut().zip(chunk) {
                *most = count.max(*most);
            }
        }
        for (index, &count) in rest.iter().enumerate() {
            target.add(AT_ONCE * chunks.len() + index).write(small(count));
            most[index] = small(count).max(most[index]);
        }
    }
    most.into_iter().fold(0, u32::max)
}

impl Database {
    /// Whether it has bins that many k-mers can be looked up in one at a time.
    pub(crate) fn has_bins(&self) -> bool {
        let header = &self.header;
        header.binning == Binning::Minimizer
            && header.bins as usize == BINS
            && matches!(header.keys(), Keys::Packed | Keys::Wide)
    }

    /// Whether the k-mers along `sequences`, of which there are `kmers`, are
    /// better looked up a bin at a time.
    pub(super) fn joins(&self, sequences: &[&[u8]], ends: &[usize], kmers: usize) -> bool {
        if !self.has_bins() || kmers < LEAST || kmers >= u32::MAX as usize {
            return false;
        }
        if kmers as u64 >= self.map.len() as u64 / READ {
            return true;
        }
        // It is not worth reading all of it, if that is needed.
        let mut batch = Batch::new(self);
        for sample in 0..cold::SAMPLES {
            let index = sample * (kmers / cold::SAMPLES);
            let segment = segments(sequences, ends, self.k(), index, 1).next();
            segment.into_iter().for_each(|segment| batch.push(segment.bases));
        }
        !match self.header.keys() {
            Keys::Packed => {
                let keys = PackedKeys { database: self, keys: &batch.keys };
                self.is_cold_at(&keys, batch.keys.len(), 1)
            }
            _ => self.is_cold_at(&batch.long, batch.long.sought.len(), 1),
        }
    }

    /// Look up every k-mer along `sequences`, whose ends `along` has.
    pub(super) fn join(
        &self,
        sequences: &[&[u8]],
        threads: usize,
        along: &mut super::Along,
    ) -> io::Result<()> {
        let kmers = along.ends.last().copied().unwrap_or(0);
        along.small.clear();
        along.small.counts.reserve(kmers);
        let counts = &mut along.small.counts.spare_capacity_mut()[..kmers];
        let threads = threads.min(kmers.div_ceil(super::THREAD_KMERS)).max(1);
        if along.runs.len() < threads {
            along.runs.resize_with(threads, Runs::default);
        }
        let pieces = Mutex::new(counts.chunks_mut(PIECE).enumerate());
        let cutting = Mutex::new(along.runs.iter_mut());
        let ends = &along.ends;
        on_workers(threads, || {
            let taken = cutting.lock().map_err(|_| damaged())?.next();
            let runs = taken.ok_or_else(damaged)?;
            loop {
                let piece = pieces.lock().map_err(|_| damaged())?.next();
                let Some((index, counts)) = piece else {
                    return Ok(());
                };
                // Those with other bases stay so.
                counts.fill(MaybeUninit::new(0));
                self.cut_piece(segments(sequences, ends, self.k(), index * PIECE, counts.len()), index * PIECE, runs);
            }
        })?;
        // SAFETY: every count has just been written.
        unsafe { along.small.counts.set_len(kmers) };
        let target = Target(along.small.counts.as_mut_ptr(), kmers);
        let runs = &along.runs;
        let canonical = self.header.strand.is_canonical();
        /// The keys of k-mers of so many words, in runs of up to as many.
        macro_rules! long {
            ($n:literal, $r:literal) => {
                self.see_to_all::<{ 8 * ($n - 1) }>(
                    threads,
                    runs,
                    &target,
                    &Long::<$n, $r> { shape: Shape::new(self.k()), canonical, sequences },
                )
            };
        }
        let mut large = match self.k() {
            ..=32 => self.see_to_all(threads, runs, &target, &Short(self)),
            33..=64 => long!(2, 4),
            65..=96 => long!(3, 5),
            _ => long!(4, 6),
        }?;
        large.sort_unstable();
        along.small.large = large;
        along.runs.iter_mut().for_each(Runs::clear);
        Ok(())
    }

    /// Look up the k-mers of the runs of every bin, and return the counts that
    /// have no room in `target`.
    fn see_to_all<const B: usize>(
        &self,
        threads: usize,
        runs: &[Runs],
        target: &Target,
        keys: &impl Expand<B>,
    ) -> io::Result<Vec<(u32, u64)>> {
        let next = AtomicUsize::new(0);
        let large = on_workers(threads, || {
            let mut seeing = Seeing::new();
            loop {
                let bin = next.fetch_add(1, Ordering::Relaxed);
                if bin >= BINS {
                    return Ok(seeing.large);
                }
                self.see_to(bin, runs, target, keys, &mut seeing)?;
            }
        })?;
        Ok(large.concat())
    }

    /// Add the runs of some sequences, whose first k-mer has the place `at`.
    fn cut_piece<'s>(&self, sequences: impl Iterator<Item = Segment<'s>>, mut at: usize, runs: &mut Runs) {
        let k = self.k();
        let cutter = Cutter::new(k, false);
        // As many as there is room for the bases of.
        let most = 65_usize.saturating_sub(k);
        for Segment { sequence, from: first, bases } in sequences {
            let Runs { chunks, bins, scratch } = runs;
            let _ = cutter.cut_placed(bases, scratch, |start, run| {
                let mut add = |bases, from: usize, kmers: usize| {
                    let run_of = Run {
                        bases,
                        at: (at + start + from) as u32,
                        kmers: kmers as u32,
                    };
                    Runs::push(chunks, &mut bins[run.bin], run_of);
                };
                if k > 32 {
                    add([sequence as u64, (first + start) as u64], 0, run.kmers);
                } else if run.kmers <= most {
                    add(run.words(), 0, run.kmers);
                } else {
                    for from in (0..run.kmers).step_by(most) {
                        let part = run.from(from);
                        add(part.words(), from, (run.kmers - from).min(most));
                    }
                }
                Ok::<_, Infallible>(())
            });
            at += bases.len() + 1 - k;
        }
    }

    /// Look up the k-mers of the runs of a bin.
    fn see_to<const B: usize>(
        &self,
        bin: usize,
        runs: &[Runs],
        target: &Target,
        keys: &impl Expand<B>,
        seeing: &mut Seeing<B>,
    ) -> io::Result<()> {
        let of_bin = || runs.iter().flat_map(|runs| runs.of(bin));
        let kmers: usize = runs.iter().map(|runs| runs.bins[bin].2).sum();
        let passes = self.passes(bin as u32);
        if kmers == 0 || passes == 0 {
            return Ok(());
        }
        let bits = self.header.bin_bits();
        // Parts are of whole blocks.
        let groups = || (0..passes).filter_map(|pass| self.group(bin as u32, pass));
        let least = groups().map(|group| group.shift).max().unwrap_or(bits);
        let blocks: u64 = groups().map(|group| 1 << (bits - group.shift)).sum();
        let records = blocks * crate::block::TARGET_RECORDS * 3 / 4;
        let part_bits = records.div_ceil(PART * 8 / (8 + B as u64)).next_power_of_two().trailing_zeros();
        let part_bits = part_bits.min(bits - least);
        let shift = bits - part_bits;

        // The values, in the order of the runs.
        let values = sized(&mut seeing.values, kmers, 0);
        let beside = sized(&mut seeing.beside, kmers, [0; B]);
        vectorized!(_simd => {
            let mut rest = (&mut values[..], &mut beside[..]);
            for run in of_bin() {
                let (values, other_values) = rest.0.split_at_mut(run.kmers as usize);
                let (beside, others_beside) = rest.1.split_at_mut(run.kmers as usize);
                keys.expand(run, values, beside);
                rest = (other_values, others_beside);
            }
        });
        // Then in that of their parts.
        let parts = 1 << part_bits;
        let part_of = |value: u64| (value >> (shift / 2) >> (shift - shift / 2)) as usize;
        seeing.ends.clear();
        seeing.ends.resize(parts, 0);
        let found = sized(&mut seeing.found, kmers, 0);
        let mut sought = (&values[..], &beside[..]);
        if parts > 1 {
            let places = sized(&mut seeing.places, kmers, 0);
            let parted = sized(&mut seeing.parted, kmers, 0);
            let parted_beside = sized(&mut seeing.parted_beside, kmers, [0; B]);
            values.iter().for_each(|&value| seeing.ends[part_of(value)] += 1);
            let mut start = 0;
            for end in &mut seeing.ends {
                start += std::mem::replace(end, start);
            }
            for (place, &value) in values.iter().enumerate() {
                let at = &mut seeing.ends[part_of(value)];
                parted[*at] = value;
                parted_beside[*at] = beside[place];
                places[*at] = place as u32;
                *at += 1;
            }
            sought = (parted, parted_beside);
        } else {
            seeing.ends[0] = kmers;
        }
        let mut start = 0;
        for (part, &end) in seeing.ends.iter().enumerate() {
            let part = Part {
                database: self,
                bin: bin as u32,
                passes,
                least: (part as u64) << (shift / 2) << (shift - shift / 2),
                bits: shift,
            };
            if start < end {
                let keys = InBin {
                    values: &sought.0[start..end],
                    beside: &sought.1[start..end],
                    extra: self.extra,
                    bin: bin as u32,
                };
                part.look_up(&keys, &mut found[start..end], &mut seeing.table, &mut seeing.read)?;
            }
            start = end;
        }
        let mut counts = &found[..];
        if parts > 1 {
            let ordered = sized(&mut seeing.counts, kmers, 0);
            for (&place, &count) in seeing.places.iter().zip(counts) {
                ordered[place as usize] = count;
            }
            counts = ordered;
        }
        for run in of_bin() {
            let (own, others) = counts.split_at(run.kmers as usize);
            assert!(run.at as usize + own.len() <= target.1);
            // SAFETY: there is room, and no other run has these k-mers.
            let largest = unsafe { copy(own, target.0.add(run.at as usize)) };
            if largest == u32::MAX {
                let own = own.iter().enumerate().filter(|&(_, &count)| count >= u32::MAX.into());
                seeing.large.extend(own.map(|(index, &count)| (run.at + index as u32, count)));
            }
            counts = others;
        }
        Ok(())
    }
}

/// The records of a bin whose values are the `2^bits` from `least` on.
struct Part<'a> {
    database: &'a Database,
    bin: u32,
    passes: u32,
    least: u64,
    bits: u32,
}

impl Part<'_> {
    /// Look up `keys`, all of the part.
    fn look_up<const B: usize>(
        &self,
        keys: &InBin<'_, B>,
        found: &mut [u64],
        table: &mut Table<B>,
        read: &mut Read,
    ) -> io::Result<()> {
        let records = self.read(read)?;
        if records <= DECODED * keys.values.len() {
            self.fill(read, records, table)?;
            vectorized!(_simd => table.look_up(keys, self.least, found));
            return Ok(());
        }
        let look_up = |file, keys: &InBin<'_, B>, found: &mut [u64]| {
            // SAFETY: the blocks of the part have been read.
            vectorized!(_simd => unsafe {
                self.database.look_up_in::<true>(read.file(self.database, file), 0, keys, found)
            })
        };
        if let [file] = read.groups[..] {
            return look_up(file, keys, found);
        }
        // Those of each pass are in a group of their own.
        for (pass, &file) in read.groups.iter().enumerate() {
            let of_pass = |&place: &usize| keys.values[place] % u64::from(self.passes) == pass as u64;
            let places: Vec<usize> = (0..found.len()).filter(of_pass).collect();
            let values: Vec<u64> = places.iter().map(|&place| keys.values[place]).collect();
            let beside: Vec<[u8; B]> = places.iter().map(|&place| keys.beside[place]).collect();
            let mut counts = vec![0; places.len()];
            let own = InBin { values: &values, beside: &beside, ..*keys };
            look_up(file, &own, &mut counts)?;
            places.iter().zip(counts).for_each(|(&place, count)| found[place] = count);
        }
        Ok(())
    }

    /// Read the blocks of the part, and return how many records they have.
    fn read(&self, read: &mut Read) -> io::Result<usize> {
        let mut records = 0;
        let mut length = 0;
        read.groups.clear();
        for pass in 0..self.passes {
            let (mut start, mut end, mut bytes) = (u64::MAX, 0, 0);
            if let Some(group) = self.database.group(self.bin, pass) {
                for number in self.blocks(&group) {
                    match self.database.block(&self.entry(&group, number)) {
                        (Some(block), _) => {
                            records += block.records as usize;
                            bytes += u64::from(block.bytes);
                            start = start.min(block.at);
                            end = end.max(block.at + u64::from(block.bytes));
                        }
                        (None, false) => {}
                        (None, true) => return Err(damaged()),
                    }
                }
            }
            if end == 0 {
                read.groups.push((length, 0));
                continue;
            }
            // Sections follow one another, but for their headers, or something
            // is damaged, and reading all that is between them takes too much.
            let together = end - start <= 2 * bytes + (64 << 10);
            let mapped = self.database.map.as_ptr().wrapping_add(start as usize);
            if !together || self.database.is_small && cold::is_resident(mapped) {
                read.groups.push((IN_PLACE, start));
                continue;
            }
            let wanted = (end - start) as usize + LOOKUP_SLACK;
            read.groups.push((length, start));
            let target = sized(&mut read.bytes, length + wanted, 0);
            self.database.source.read(&mut target[length..], start)?;
            length += wanted;
        }
        Ok(records)
    }

    /// Put the records of the part, of which there are `records`, in a table.
    fn fill<const B: usize>(&self, read: &Read, records: usize, table: &mut Table<B>) -> io::Result<()> {
        table.clear(records, self.bits);
        let filling = table.filling();
        if !vectorized!(_simd => self.fill_with(read, filling))?.fits {
            return Err(invalid("values of database are not spread evenly"));
        }
        Ok(())
    }

    #[inline(always)]
    fn fill_with<'t, const B: usize>(
        &self,
        read: &Read,
        mut filling: Filling<'t, B>,
    ) -> io::Result<Filling<'t, B>> {
        let extra = self.database.extra;
        for pass in 0..self.passes {
            let Some(group) = self.database.group(self.bin, pass) else { continue };
            let file = read.file(self.database, read.groups[pass as usize]);
            filling.next = 0;
            for number in self.blocks(&group) {
                let (Some(at), _) = self.database.block(&self.entry(&group, number)) else {
                    continue;
                };
                // SAFETY: the block has been read, and more than that after it.
                let bytes = unsafe {
                    let start = file.wrapping_add(at.at as usize);
                    std::slice::from_raw_parts(start, at.bytes as usize + LOOKUP_SLACK)
                };
                let block = Block::new(bytes, at.shift, extra).ok_or_else(damaged)?;
                let least = (number << (at.shift / 2) << (at.shift - at.shift / 2)) - self.least;
                let beside = |rank: usize| {
                    let mut bytes = [0; B];
                    if B > 0 {
                        bytes[..extra].copy_from_slice(&block.extra()[rank * extra..][..extra]);
                    }
                    bytes
                };
                let only = self.passes == 1;
                let visited = block.visit((filling, 0), |(to, rank), value, count| {
                    let (value, beside) = (least.wrapping_add(value), beside(rank));
                    let to = match only {
                        true => to.insert::<true>(value, beside, count),
                        false => to.insert::<false>(value, beside, count),
                    };
                    (to, rank + 1)
                });
                (filling, _) = visited.ok_or_else(damaged)?;
            }
        }
        Ok(filling)
    }

    /// The blocks that a group has for the part.
    fn blocks(&self, group: &Group) -> std::ops::Range<u64> {
        let first = self.least >> (group.shift / 2) >> (group.shift - group.shift / 2);
        first..first + (1 << (self.bits - group.shift))
    }

    /// Where the directory of a group has a block.
    #[inline(always)]
    fn entry(&self, group: &Group, number: u64) -> Entry {
        let bits = self.database.section_bits;
        Entry {
            at: self.database.map.as_ptr().wrapping_add(group.directory + 4 * number as usize),
            number: number as u32 & ((1 << bits) - 1),
            shift: group.shift,
            section: group.first_section + (number >> bits) as usize,
            offset: 0,
        }
    }
}

/// A [`Table`] that values are put in.
struct Filling<'a, const B: usize> {
    slots: &'a mut [u64],
    large: &'a mut [u64],
    beside: &'a mut [[u8; B]],
    shift: u32,
    free: u32,
    /// Slots before it are taken.
    next: usize,
    /// Whether there was room for all.
    fits: bool,
}

impl<const B: usize> Filling<'_, B> {
    /// Add a value, less the least there may be, what its key has beside it and
    /// its count, after those of
    /// the pass that are less. After `next` slots may be taken too, unless it
    /// is the `ONLY` pass.
    #[inline(always)]
    fn insert<const ONLY: bool>(mut self, value: u64, beside: [u8; B], count: u64) -> Self {
        let most = (1 << self.free) - 1;
        let first = (value >> self.shift) as usize;
        let mut at = first.max(self.next);
        while !ONLY && self.slots.get(at).is_some_and(|&slot| slot != 0) {
            at += 1;
        }
        self.next = at + 1;
        match self.slots.get_mut(at) {
            Some(slot) if at - first < FAR => *slot = value << self.free | count.min(most),
            _ => self.fits = false,
        }
        if B > 0 && self.fits {
            self.beside[at] = beside;
        }
        if count >= most && self.fits {
            self.large[at] = count;
        }
        self
    }
}

impl<const B: usize> Seeing<B> {
    fn new() -> Self {
        Self {
            values: Vec::new(),
            places: Vec::new(),
            parted: Vec::new(),
            beside: Vec::new(),
            parted_beside: Vec::new(),
            ends: Vec::new(),
            found: Vec::new(),
            counts: Vec::new(),
            table: Table::new(),
            read: Read::default(),
            large: Vec::new(),
        }
    }
}

impl<const B: usize> Table<B> {
    fn new() -> Self {
        Self {
            slots: Vec::new(),
            large: Vec::new(),
            beside: Vec::new(),
            shift: 0,
            free: 0,
        }
    }

    fn filling(&mut self) -> Filling<'_, B> {
        Filling {
            slots: &mut self.slots,
            large: &mut self.large,
            beside: &mut self.beside,
            shift: self.shift,
            free: self.free,
            next: 0,
            fits: true,
        }
    }

    /// Have none, and room for `records` values of `bits` bits.
    fn clear(&mut self, records: usize, bits: u32) {
        // (No more than there are values, of which each has its own then, and
        // else enough for a slot to have some bits of a count, and not to be
        // zero for that.)
        let log = (2 * records).next_power_of_two().trailing_zeros();
        let log = log.max(LEAST_SLOTS).min(bits);
        let slots = (1 << log) + TAIL;
        self.shift = bits.saturating_sub(log);
        self.free = (64 - bits + log.saturating_sub(FAR.trailing_zeros())).min(32);
        self.slots.clear();
        self.slots.resize(slots, 0);
        if self.large.len() < slots {
            self.large.resize(slots, 0);
            self.beside.resize(slots, [0; B]);
        }
    }

    /// The counts of keys, whose values are the `least` there may be or more.
    #[inline(always)]
    fn look_up(&self, keys: &InBin<'_, B>, least: u64, found: &mut [u64]) {
        let (shift, free) = (self.shift, self.free);
        let most = (1_u64 << free) - 1;
        for ((value, beside), found) in keys.values.iter().zip(keys.beside).zip(found) {
            let value = value - least;
            let first = (value >> shift) as usize;
            let wanted = value << free;
            // What differs from a slot with the value is its count, and from
            // one that has none as well if nothing is wanted: zero.
            let mut at = first;
            *found = loop {
                let Some(&slot) = self.slots.get(at) else { break 0 };
                let differs = slot ^ wanted;
                let same = B == 0 || slot == 0 || self.beside.get(at) == Some(beside);
                if differs <= most && same {
                    break if differs == most { self.large[at] } else { differs };
                }
                if slot == 0 || at - first >= FAR {
                    break 0;
                }
                at += 1;
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_of_any_size_are_kept() {
        let most = u64::from(u32::MAX);
        for length in 0..20 {
            let counts: Vec<u64> = (0..length as u64)
                .map(|index| [1, most - 1, 0, most, u64::MAX, most + 1][index as usize % 6])
                .collect();
            let mut small = SmallCounts {
                counts: vec![7; length + 1],
                large: Vec::new(),
            };
            // SAFETY: there is room for as many.
            let largest = unsafe { copy(&counts, small.counts.as_mut_ptr()) };
            assert_eq!(u64::from(largest), counts.iter().max().map_or(0, |&count| count.min(most)));
            assert_eq!(small.counts[length], 7);
            let large = counts.iter().enumerate().filter(|&(_, &count)| count >= most);
            small.large = large.map(|(at, &count)| (at as u32, count)).collect();
            for start in 0..=length {
                let mut copied = vec![9; length - start];
                small.copy(start..length, &mut copied);
                assert_eq!(copied, counts[start..]);
            }
        }
    }

    #[test]
    fn tables_tell_values_apart_and_have_any_count() {
        let mut table = Table::<0>::new();
        for bits in [9, 20, 45, 62, 64] {
            // In a few passes, each ascending.
            let mut state = 5;
            let mut values: Vec<u64> =
                (0..200).map(|_| crate::testing::random(&mut state) >> (64 - bits)).collect();
            values.sort_unstable();
            values.dedup();
            let count = |index: usize| [1, 2, 63, 1 << 12, u32::MAX.into(), u64::MAX][index % 6];
            table.clear(values.len(), bits);
            let mut filling = table.filling();
            for pass in 0..3 {
                filling.next = 0;
                for (index, &value) in values.iter().enumerate().skip(pass).step_by(3) {
                    filling = filling.insert::<false>(value, [], count(index));
                }
            }
            assert!(filling.fits);
            let look_up = |values: &[u64]| {
                let beside = &vec![[]; values.len()];
                let mut found = vec![7; values.len()];
                table.look_up(&InBin { values, beside, extra: 0, bin: 0 }, 0, &mut found);
                found
            };
            let found = look_up(&values);
            assert!(found.iter().enumerate().all(|(index, &found)| found == count(index)));
            // Those next to them, and those with the same low bits.
            let others: Vec<u64> = values
                .iter()
                .flat_map(|&value| [value ^ 1, value ^ 1 << (bits - 1), value ^ 1 << (bits - 3)])
                .filter(|other| values.binary_search(other).is_err())
                .collect();
            assert!(look_up(&others).iter().all(|&count| count == 0), "{bits}");
        }
    }

    #[test]
    fn keys_of_one_value_are_told_apart() {
        let mut table = Table::<8>::new();
        table.clear(6, 64);
        let key = |byte| [byte, 0, 0, 0, 0, 0, 0, 1];
        let mut filling = table.filling();
        for (value, byte) in [(0, 3), (0, 4), (9 << 50, 1), (9 << 50, 2), (9 << 50, 3), (u64::MAX, 1)] {
            filling = filling.insert::<true>(value, key(byte), byte.into());
        }
        assert!(filling.fits);
        let sought = [(9 << 50, 2), (9 << 50, 3), (9 << 50, 7), (0, 4), (0, 0), (u64::MAX, 1), (5, 1)];
        let (values, beside): (Vec<u64>, Vec<_>) =
            sought.iter().map(|&(value, byte)| (value, key(byte))).unzip();
        let keys = InBin { values: &values, beside: &beside, extra: 8, bin: 0 };
        let mut found = vec![7; values.len()];
        table.look_up(&keys, 0, &mut found);
        assert_eq!(found, [2, 3, 0, 4, 0, 1, 0]);
    }

    #[test]
    fn valid_bases_are_packed() {
        let bases = b"ACGTTGCAacgttgcaGATTACAgattacaCCCCGGGGTTTTAAAAC";
        for length in 0..=bases.len() {
            let words = pack_valid::<3>(&bases[..length]);
            for (at, base) in bases.iter().enumerate() {
                let packed = words[at / 32] >> (62 - 2 * (at % 32)) & 3;
                let expected = if at < length { crate::DNA_BASES[usize::from(*base)] } else { 0 };
                assert_eq!(packed, expected.into());
            }
        }
    }
}
