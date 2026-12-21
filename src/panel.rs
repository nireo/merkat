//! Counting only the k-mers of a panel in reads.
//!
//! A genotyper of a pangenome wants the counts of the k-mers of its graph,
//! some tens of millions, in the reads of a sample, which have billions of
//! others. Counting them all and keeping those of the panel takes the memory
//! and the time of the others; here they are told apart as they are read,
//! nothing is written, and the memory is that of the panel.
//!
//! The panel is a database ([`crate::database`]) of k-mers of up to
//! [`MAX_K`] bases. A read is cut
//! into runs of k-mers that have the same minimizer ([`LookupCutter`]),
//! and the k-mers of the panel are kept by theirs, so that what is known of
//! a minimizer is known of every k-mer of a run:
//!
//! - A bit for the hash of every minimizer of the panel. Most k-mers of the
//!   reads are not of the panel, and most of their runs have a minimizer
//!   that no k-mer of the panel has: those are passed over whole.
//! - The k-mers themselves, those of a group of minimizers next to each
//!   other and in order: the k-mers of a run are looked for in a few lines of
//!   memory, one after the other, rather than each in a line of its own, and
//!   each near where it would be if those of the group were spread evenly.
//! - A minimizer of a repeat may be that of thousands of k-mers. The k-mers
//!   of such groups are the keys of tables as a [`crate::Counter`] has them
//!   instead, which are only read here.
//!
//! A k-mer of more than 32 bases is kept as 64 bits that are mixed of all of
//! it, which is what is looked for, and the words above its lowest apart from
//! them, which tell it from the few others that the same bits are mixed of.
//! All of their groups are kept together: where a k-mer of a large one would
//! be is looked for again from what is found there.
//!
//! The counts are apart from the k-mers, 16 bits for each, with what does
//! not fit in a map: threads share what they only read, and write to a line
//! of counts for a short while, the counts of many k-mers that were found at
//! a time.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU8, AtomicU16, AtomicU32, AtomicU64, Ordering};

use crate::convert::LongKeys;
use crate::database::{Keys, Positioned, Summary, Tail};
use crate::disk::TemporaryFile;
use crate::dump::{Dump, Records};
use crate::histogram::Tally;
use crate::parallel::{Backend, ParallelInput, Workers, add_files};
use crate::query::{CountFilter, revcomp64};
use crate::reads::parse::{Block, Reader};
use crate::routes::{Routes, WideRoutes, on_threads};
use crate::sink::{push_mixed_rows, push_word_rows, write_ordered};
use crate::simd::{Built, Simd, vectorized};
use crate::superkmer::{LONG_BLOCK, LookupCutter, Lookups, MAX_K, Minimizers, Scratches};
use crate::table::{
    Buckets, CompactTable, MASK_BITS, PackedCounts, bucket_masks_8, prefetch, prefetch_read,
};
use crate::table_wide::{HighKey, M3, PackedCountsWide, mix_folded, unmix_folded};
use crate::{
    Counter, Counts, Error, PACKED_PARTITION_BITS, ParallelCounter, StrandMode, WideCounts, invalid,
    refused, wide_of,
};

/// K-mers that wait to be looked up before they are, all at once: enough for
/// what they are compared with to have been fetched by then.
const WANTED: usize = 256;
/// K-mers that were found before their counts are added to.
const FOUND: usize = 4096;
/// How many counts ahead of the one added to are fetched.
const AHEAD: usize = 16;
/// Bits of the set of minimizers for every k-mer of the panel, at least. Few
/// k-mers have a minimizer of their own, so few of the bits are set.
const MINIMIZER_BITS: u64 = 4;
/// K-mers of the panel for every group of minimizers, at least. Tests have
/// few k-mers, and groups of many.
const GROUP_KMERS: u64 = if cfg!(test) { 32 } else { 16 };
/// A group of this many k-mers of up to 32 bases or more is not kept
/// together: its k-mers are looked up in tables. Tests have groups of both
/// kinds.
const LARGE_GROUP: u32 = if cfg!(test) { 48 } else { 1024 };
/// K-mers that are compared at once, and that are read past the end of a
/// group.
const WINDOW: usize = 8;
/// Set in the end of a group whose k-mers are in tables.
const IN_TABLES: u32 = 1 << 31;
/// Runs of k-mers that a block of a read is cut into, at most: as many as a
/// block of long k-mers has bases.
const RUNS: usize = LONG_BLOCK;
/// Words of the longest k-mers.
const MAX_WORDS: usize = MAX_K.div_ceil(32);
/// Bases that a minimizer of a long k-mer is looked for in at once, and how
/// many m-mers further those start that have every m-mer between them.
const HASHED: usize = 32;
const HASHED_STEP: usize = HASHED - 16 + 1;
/// Parts that the k-mers are added to tables in at the end, each let go of
/// once it has been.
const ROUTED_PARTS: usize = 16;

/// A hash spread over 32 bits. The hash of a minimizer is small, as the
/// least of some: its low bits say the most.
#[inline(always)]
fn spread(hash: u32) -> u32 {
    hash.wrapping_mul(0x9e37_79b1)
}

/// What the words that a long k-mer has above its lowest are folded to, to
/// mix the lowest with.
#[inline(always)]
fn fold(above: impl Iterator<Item = u64>) -> u64 {
    above.fold(0, |folded, word| (folded ^ word).wrapping_mul(M3))
}

/// The bits that a k-mer of more than 32 bases is kept and looked for as,
/// given its words: the lowest, mixed with the others. K-mers that have the
/// same above the lowest have different ones, and few of the others do not.
#[inline(always)]
fn value_of(kmer: &[u64]) -> u64 {
    let (lowest, above) = kmer.split_last().expect("a k-mer has words");
    mix_folded(fold(above.iter().copied()), *lowest)
}

/// The hash of the minimizer of a k-mer of `k` bases, more than 32, given
/// its words: what [`Lookups::hash`] is of it in a sequence. It is the least
/// of those of [`HASHED`] bases at a time, `of_bases` being for so many.
#[inline(always)]
fn long_hash(of_bases: &Minimizers, kmer: &[u64], k: usize) -> u32 {
    let lead = 64 * kmer.len() - 2 * k;
    let last = k - HASHED;
    let (mut least, mut at) = (u32::MAX, 0);
    loop {
        let bit = lead + 2 * at.min(last);
        let (word, shift) = (bit / 64, bit % 64);
        let bases = match shift {
            0 => kmer[word],
            _ => kmer[word] << shift | kmer[word + 1] >> (64 - shift),
        };
        least = least.min(of_bases.hash(bases, revcomp64(bases, HASHED)));
        if at >= last {
            return least;
        }
        at += HASHED_STEP;
    }
}

/// How often the counts of slots, which hold 16 bits, have wrapped around.
type Wrapped = HashMap<u32, u64, foldhash::fast::RandomState>;

/// How many times the k-mer of a slot was seen.
#[inline(always)]
fn seen(counts: &[AtomicU16], wrapped: &Wrapped, at: usize) -> u64 {
    let count = u64::from(counts[at].load(Ordering::Relaxed));
    count + (wrapped.get(&(at as u32)).copied().unwrap_or(0) << 16)
}

/// The k-mers of a panel, and how many times each has been seen in reads.
pub(crate) struct Panel {
    k: usize,
    strand: StrandMode,
    cutter: LookupCutter,
    /// A bit for the hash of every minimizer that a k-mer of the panel has,
    /// and for no more than a few others.
    minimizers: Buckets<AtomicU64>,
    /// How far right a hash that was spread is shifted to be the place of
    /// its bit, and to be its group.
    minimizer_shift: u32,
    group_shift: u32,
    /// The bits of a word that a k-mer does not take.
    spare_bits: u32,
    /// Where the k-mers of every group end among `kmers`, which is where
    /// those of the next start, after a zero. With [`IN_TABLES`], the group
    /// has none there.
    ends: Buckets<AtomicU32>,
    /// The k-mers of groups that are not large, as tables have their keys,
    /// those of a group in order; and then [`WINDOW`] that are not of the
    /// panel. Of k-mers of more than 32 bases, [`value_of`] each, of every
    /// group.
    kmers: Buckets<AtomicU64>,
    /// How many words a k-mer has above its lowest, none if it is of up to
    /// 32 bases; and those of every one of `kmers`, the most significant
    /// first.
    high: usize,
    highs: Buckets<AtomicU64>,
    /// The k-mers of large groups, each with a count of one.
    tables: PackedCounts,
    /// Of every table, the number of its first slot after the `kmers`.
    first: Vec<u32>,
    /// How many times every one of `kmers`, and then the k-mer in every slot
    /// of the tables, has been seen, modulo 2^16.
    counts: Buckets<AtomicU16>,
    /// How many times a count has reached 2^16.
    wrapped: Mutex<Wrapped>,
}

/// A run of k-mers that wait to be looked up.
struct Waiting {
    /// The group of their minimizer; then where its k-mers start.
    start: u32,
    /// Where they end, or [`IN_TABLES`].
    end: u32,
    kmers: u32,
}

/// A long k-mer that waits to be told from the others that the same bits are
/// mixed of.
struct Maybe {
    /// Which of `kmers` has its bits, and which of those wanted it is.
    at: u32,
    wanted: u32,
    /// Where the k-mers of its group start and end.
    start: u32,
    end: u32,
}

/// What a thread counts reads with.
pub(crate) struct PanelBuffers {
    scratches: Scratches,
    /// The runs of a block that may have k-mers of the panel: the first k-mer
    /// of each, and the one after its last.
    runs: Box<[(u16, u16); RUNS]>,
    /// Runs to look up, and their k-mers one after the other; of long ones,
    /// what `kmers` has and what `highs` has.
    waiting: Vec<Waiting>,
    wanted: Vec<u64>,
    above: Vec<u64>,
    /// Long k-mers that were found by what `kmers` has of them.
    maybe: Vec<Maybe>,
    /// Which counts to add to: those of the k-mers that were found, each as
    /// many times as it was.
    found: Vec<u32>,
    /// Of k-mers that have a weight, that of each of `wanted`, and of each of
    /// `found`: only some of either have none, as there are never k-mers with a
    /// weight and others at once.
    weights: Vec<u32>,
    times: Vec<u32>,
}

impl Panel {
    /// Read the panel that the database in `file` is, on `threads` threads.
    pub(crate) fn read(file: &File, threads: usize) -> io::Result<Self> {
        let tail = Tail::read(&mut Positioned::new(file), false)?;
        let header = tail.info.header;
        if header.k > MAX_K {
            let message = format!(
                "the panel has k-mers of {} bases: only those of a panel of up to {MAX_K} are counted",
                header.k
            );
            return Err(refused(message));
        }
        let kmers = tail.info.summary.entries;
        let mut panel = Self::sized(header.k, header.strand, kmers)?;
        match header.keys() {
            Keys::Packed => panel.place(file, &tail, threads)?,
            Keys::Wide | Keys::Whole => panel.place_long(file, &tail, threads)?,
        }
        Ok(panel)
    }

    /// Read the k-mers of the database in `file`, of up to 32 bases, and put
    /// them where they are looked for.
    fn place(&mut self, file: &File, tail: &Tail, threads: usize) -> io::Result<()> {
        let k = self.k;
        let mixer = self.tables.mixer();
        let of_kmers = Minimizers::of_lookups(k);
        let hash = |key: u64| of_kmers.hash(key, revcomp64(key, k));
        let dump = Dump::new(threads);
        // How many k-mers every group has, where its end will be, and the
        // bits of the minimizers.
        dump.read_file(
            file,
            tail,
            Vec::new,
            |places: &mut Vec<(usize, u64, usize)>, records| {
                self.fetch(places, records.values.iter().map(|&value| hash(mixer.unmix(value))));
                self.note(places)
            },
            |_| Ok(()),
        )?;
        let together = self.place_groups()?;
        self.kmers = Buckets::zeroed(together + WINDOW)?;
        // Every k-mer to where those of its group are, or to the tables.
        let (_, layout, partitions) = PackedCounts::shape(k, PACKED_PARTITION_BITS);
        let routes = Routes::new(layout, partitions);
        dump.read_file(
            file,
            tail,
            || (Vec::new(), routes.routed()),
            |(places, routed), records| {
                self.fetch(places, records.values.iter().map(|&value| hash(mixer.unmix(value))));
                for (&(_, _, group), &value) in places.iter().zip(records.values) {
                    let end = &self.ends[group + 1];
                    if end.load(Ordering::Relaxed) & IN_TABLES != 0 {
                        routed.push(value, 1)?;
                        continue;
                    }
                    let at = end.fetch_add(1, Ordering::Relaxed) as usize;
                    let Some(kmer) = self.kmers.get(at).filter(|_| at < together) else {
                        return Err(invalid("the panel changed as it was read"));
                    };
                    kmer.store(value, Ordering::Relaxed);
                }
                Ok(())
            },
            |(_, routed)| routed.finish().map_err(io::Error::other),
        )?;
        let tables = routes.build(threads)?;
        self.sort_groups(threads);
        self.finish(together, tables).map_err(io::Error::other)
    }

    /// [`Self::place`] k-mers of more than 32 bases.
    fn place_long(&mut self, file: &File, tail: &Tail, threads: usize) -> io::Result<()> {
        let header = tail.info.header;
        let (k, high, size) = (self.k, self.high, header.extra());
        let keys = LongKeys::new(k, header.keys(), size);
        let of_bases = Minimizers::of_lookups(HASHED);
        // The words of the k-mers of a block, and the places of their
        // minimizers.
        type Read = (Vec<(usize, u64, usize)>, Vec<u64>);
        let fetch = |panel: &Self, (places, kmers): &mut Read, records: &Records<'_>| {
            kmers.clear();
            for (&value, extra) in records.values.iter().zip(records.extra.chunks_exact(size)) {
                keys.push_words(value, extra, kmers);
            }
            let hashes = kmers.chunks_exact(high + 1).map(|kmer| long_hash(&of_bases, kmer, k));
            panel.fetch(places, hashes);
        };
        let dump = Dump::new(threads);
        dump.read_file(
            file,
            tail,
            Read::default,
            |read, records| {
                fetch(self, read, &records);
                self.note(&read.0)
            },
            |_| Ok(()),
        )?;
        let together = self.place_groups()?;
        self.kmers = Buckets::zeroed(together + WINDOW)?;
        self.highs = Buckets::zeroed(together * high)?;
        dump.read_file(
            file,
            tail,
            Read::default,
            |read, records| {
                fetch(self, read, &records);
                let (places, kmers) = read;
                for (&(_, _, group), kmer) in places.iter().zip(kmers.chunks_exact(high + 1)) {
                    let at = self.ends[group + 1].fetch_add(1, Ordering::Relaxed) as usize;
                    let Some(value) = self.kmers.get(at).filter(|_| at < together) else {
                        return Err(invalid("the panel changed as it was read"));
                    };
                    value.store(value_of(kmer), Ordering::Relaxed);
                    for (above, &word) in self.highs[at * high..][..high].iter().zip(kmer) {
                        above.store(word, Ordering::Relaxed);
                    }
                }
                Ok(())
            },
            |_| Ok(()),
        )?;
        self.sort_groups(threads);
        self.finish(together, Vec::new()).map_err(io::Error::other)
    }

    /// Set the bits of minimizers, and add a k-mer to the group of each.
    fn note(&self, places: &[(usize, u64, usize)]) -> io::Result<()> {
        for &(word, bit, group) in places {
            self.minimizers[word].fetch_or(bit, Ordering::Relaxed);
            let before = self.ends[group + 1].fetch_add(1, Ordering::Relaxed);
            if before == u32::MAX {
                return Err(invalid("too many k-mers in the panel"));
            }
        }
        Ok(())
    }

    /// A panel of about so many k-mers, without them.
    fn sized(k: usize, strand: StrandMode, kmers: u64) -> Result<Self, Error> {
        // Long k-mers are looked for as 64 bits, and none is in tables.
        let short = k.min(32);
        let (mixer, layout, _) = PackedCounts::shape(short, PACKED_PARTITION_BITS);
        let bits = |each: u64, least: u32, most: u32| {
            let wanted = kmers.saturating_mul(each).next_power_of_two().trailing_zeros();
            wanted.clamp(least, most)
        };
        let minimizer_bits = bits(MINIMIZER_BITS, 10, 32);
        let group_bits = bits(1, 4, 30).saturating_sub(GROUP_KMERS.trailing_zeros()).max(4);
        Ok(Self {
            k,
            strand,
            cutter: LookupCutter::new(k),
            minimizers: Buckets::zeroed(1 << (minimizer_bits - 6))?,
            minimizer_shift: 32 - minimizer_bits,
            group_shift: 32 - group_bits,
            spare_bits: 64 - crate::table::key_bits(short),
            ends: Buckets::zeroed((1 << group_bits) + 1)?,
            kmers: Buckets::new(),
            high: k.div_ceil(32).max(1) - 1,
            highs: Buckets::new(),
            tables: PackedCounts::from_tables(mixer, layout, Vec::new()),
            first: Vec::new(),
            counts: Buckets::new(),
            wrapped: Mutex::default(),
        })
    }

    /// The word that has the bit of a minimizer's hash, and the bit in it.
    #[inline(always)]
    fn bit(&self, hash: u32) -> (usize, u64) {
        let bit = if self.minimizer_shift == 0 {
            spread(hash)
        } else {
            spread(hash) >> self.minimizer_shift
        };
        ((bit >> 6) as usize, 1 << (bit & 63))
    }

    /// Of the hash of every minimizer, the word and the bit of its bit, and
    /// its group: the word and the end of the group are fetched, to be
    /// written.
    fn fetch(&self, places: &mut Vec<(usize, u64, usize)>, hashes: impl Iterator<Item = u32>) {
        places.clear();
        for hash in hashes {
            let (word, bit) = self.bit(hash);
            let group = self.group(hash);
            prefetch(Built, self.minimizers.as_ptr().wrapping_add(word));
            prefetch(Built, self.ends.as_ptr().wrapping_add(group + 1));
            places.push((word, bit, group));
        }
    }

    /// The group of a minimizer's hash.
    #[inline(always)]
    fn group(&self, hash: u32) -> usize {
        (spread(hash) >> self.group_shift) as usize
    }

    /// Given how many k-mers every group has, where its end is: where its
    /// k-mers start, to which those that are placed are added. A large group
    /// of k-mers of up to 32 bases has none. Returns how many there are to
    /// place.
    fn place_groups(&mut self) -> Result<usize, Error> {
        let mut end = 0_u32;
        let tables = self.high == 0;
        for group in &mut self.ends[1..] {
            let kmers = *group.get_mut();
            if kmers >= LARGE_GROUP && tables {
                *group.get_mut() = end | IN_TABLES;
            } else {
                *group.get_mut() = end;
                end += kmers;
                if end >= IN_TABLES {
                    return Err(Error::ReserveFailed);
                }
            }
        }
        Ok(end as usize)
    }

    /// Put the k-mers of every group in order, on `threads` threads.
    fn sort_groups(&mut self, threads: usize) {
        let groups = self.ends.len() - 1;
        let each = groups.div_ceil(threads.max(1) * 8).max(1 << 10);
        let shares: Vec<Range<usize>> = (0..groups)
            .step_by(each)
            .map(|start| start..(start + each).min(groups))
            .collect();
        let (ends, kmers, highs, high) = (&self.ends, &self.kmers, &self.highs, self.high);
        on_threads(threads, shares, |_, share| {
            let (mut order, mut moved) = (Vec::new(), Vec::new());
            for group in share {
                let start = ends[group].load(Ordering::Relaxed) & !IN_TABLES;
                let end = ends[group + 1].load(Ordering::Relaxed) & !IN_TABLES;
                let (start, end) = (start as usize, end as usize);
                if end - start <= 1 {
                    continue;
                }
                // SAFETY: the k-mers of a group are those of no other, and a
                // group is of one thread's share; nothing else reads or
                // writes them now, nor what they have above their lowest.
                let (group, above) = unsafe {
                    let group = kmers.as_ptr().add(start).cast_mut().cast::<u64>();
                    let above = highs.as_ptr().add(start * high).cast_mut().cast::<u64>();
                    let above = std::slice::from_raw_parts_mut(above, (end - start) * high);
                    (std::slice::from_raw_parts_mut(group, end - start), above)
                };
                if high == 0 {
                    group.sort_unstable();
                    continue;
                }
                // What each has above its lowest goes where it does.
                order.clear();
                order.extend(group.iter().copied().zip(0_usize..));
                order.sort_unstable();
                moved.clear();
                for (kmer, &(value, from)) in group.iter_mut().zip(&order) {
                    *kmer = value;
                    moved.extend_from_slice(&above[from * high..][..high]);
                }
                above.copy_from_slice(&moved);
            }
        });
    }

    /// With its k-mers placed: `together` of them, and the rest in `tables`.
    fn finish(&mut self, together: usize, tables: Vec<CompactTable>) -> Result<(), Error> {
        // What is read past the end of the last group is one of its k-mers,
        // which no k-mer of another group is equal to.
        if together > 0 {
            let last = self.kmers[together - 1].load(Ordering::Relaxed);
            for kmer in &mut self.kmers[together..] {
                *kmer.get_mut() = last;
            }
        }
        let mut slots = u32::try_from(self.kmers.len()).map_err(|_| Error::ReserveFailed)?;
        self.first.clear();
        for table in &tables {
            self.first.push(slots);
            let more = u32::try_from(table.slots()).map_err(|_| Error::ReserveFailed)?;
            slots = slots.checked_add(more).ok_or(Error::ReserveFailed)?;
        }
        let (mixer, layout) = (self.tables.mixer(), self.tables.layout());
        self.tables = PackedCounts::from_tables(mixer, layout, tables);
        self.counts = Buckets::zeroed(slots as usize)?;
        Ok(())
    }

    /// Have the k-mers of a block that may be of the panel wait to be looked
    /// up: those of the runs whose minimizer has its bit set. Returns how many
    /// runs those are, which are the first of `runs`.
    #[inline(always)]
    fn want(
        &self,
        lookups: Lookups<'_>,
        runs: &mut [(u16, u16); RUNS],
        waiting: &mut Vec<Waiting>,
        wanted: &mut Vec<u64>,
        above: &mut Vec<u64>,
    ) -> usize {
        let canonical = self.strand.is_canonical();
        // Every run is stored, and kept if the bit is set: which are is not
        // to be guessed.
        let (mut start, mut kept) = (0, 0);
        for run in 0..lookups.runs() {
            let end = lookups.end(run);
            let (word, bit) = self.bit(lookups.hash(start));
            // SAFETY: there are as many words as a bit can be in.
            let word = unsafe { self.minimizers.get_unchecked(word) };
            runs[kept % RUNS] = (start as u16, end as u16);
            kept += usize::from(word.load(Ordering::Relaxed) & bit != 0);
            start = end;
        }
        for &(start, end) in &runs[..kept] {
            let (start, end) = (usize::from(start), usize::from(end));
            let group = self.group(lookups.hash(start));
            prefetch_read(self.ends.as_ptr().wrapping_add(group));
            waiting.push(Waiting {
                start: group as u32,
                end: 0,
                kmers: (end - start) as u32,
            });
            if self.high > 0 {
                self.want_long(&lookups, start..end, wanted, above);
                continue;
            }
            for kmer in start..end {
                let (forward, reverse) = lookups.kmer(kmer);
                wanted.push(if canonical { forward.min(reverse) } else { forward });
            }
        }
        kept
    }

    /// Have the k-mers of a run wait to be looked up, of more than 32 bases:
    /// what `kmers` would have of each, and what `highs` would.
    #[inline(always)]
    fn want_long(
        &self,
        lookups: &Lookups<'_>,
        kmers: Range<usize>,
        wanted: &mut Vec<u64>,
        above: &mut Vec<u64>,
    ) {
        let canonical = self.strand.is_canonical();
        let (mut forward, mut reverse) = ([0; MAX_WORDS], [0; MAX_WORDS]);
        let (forward, reverse) = (&mut forward[..=self.high], &mut reverse[..=self.high]);
        for kmer in kmers {
            lookups.words(kmer, forward, reverse);
            let kmer = if canonical && *reverse < *forward { &*reverse } else { &*forward };
            wanted.push(value_of(kmer));
            above.extend_from_slice(&kmer[..self.high]);
        }
    }

    /// Look up the k-mers that are wanted, and add those of the panel to the
    /// ones that were found.
    #[inline(never)]
    fn look_up(&self, buffers: &mut PanelBuffers) {
        vectorized!(simd => self.look_up_with::<false>(simd, buffers));
    }

    /// [`Self::look_up`] k-mers that have a weight, which those that are found
    /// keep.
    #[inline(never)]
    fn look_up_weighted(&self, buffers: &mut PanelBuffers) {
        debug_assert_eq!(buffers.wanted.len(), buffers.weights.len());
        vectorized!(simd => self.look_up_with::<true>(simd, buffers));
        buffers.weights.clear();
    }

    #[inline(always)]
    fn look_up_with<const WEIGHTED: bool>(&self, simd: impl Simd, buffers: &mut PanelBuffers) {
        let PanelBuffers {
            waiting,
            wanted,
            above,
            maybe,
            found,
            weights,
            times,
            ..
        } = buffers;
        let long = self.high > 0;
        let mixer = self.tables.mixer();
        let layout = self.tables.layout();
        let tables = self.tables.tables();
        // Where the k-mers of every run are to be looked for, fetched.
        let mut rest = &mut wanted[..];
        for run in waiting.iter_mut() {
            let (kmers, after) = rest.split_at_mut(run.kmers as usize);
            rest = after;
            let group = run.start as usize;
            // SAFETY: a group has an end, and the one before it has one.
            let (start, end) = unsafe {
                let start = self.ends.get_unchecked(group).load(Ordering::Relaxed);
                let end = self.ends.get_unchecked(group + 1).load(Ordering::Relaxed);
                (start & !IN_TABLES, end)
            };
            (run.start, run.end) = (start, end);
            if end & IN_TABLES != 0 {
                for kmer in kmers {
                    let mixed = mixer.mix(*kmer);
                    let table = (mixed >> layout.remainder_bits) as usize;
                    tables[table].prefetch_read(mixed & layout.remainder_mask());
                    *kmer = mixed;
                }
            } else {
                // Around where each would be if those of the group were
                // spread evenly, which they nearly are.
                for kmer in kmers {
                    let mixed = if long { *kmer } else { mixer.mix(*kmer) };
                    let near = self.near(start, end, mixed);
                    prefetch_read(self.kmers.as_ptr().wrapping_add(near));
                    prefetch_read(self.kmers.as_ptr().wrapping_add(near + WINDOW - 1));
                    *kmer = mixed;
                }
            }
        }
        found.reserve(wanted.len());
        let mut length = found.len();
        if WEIGHTED {
            times.resize(length + wanted.len(), 0);
        }
        let mut rest = &wanted[..];
        for run in waiting.iter() {
            let (kmers, after) = rest.split_at(run.kmers as usize);
            rest = after;
            let first = wanted.len() - after.len() - kmers.len();
            if long {
                for (index, &value) in kmers.iter().enumerate() {
                    // One past the end of the group is of another.
                    let at = match run.start == run.end {
                        true => None,
                        false => self.find(simd, run.start, run.end, value),
                    };
                    if let Some(at) = at.filter(|&at| at < run.end as usize) {
                        prefetch_read(self.highs.as_ptr().wrapping_add(at * self.high));
                        maybe.push(Maybe {
                            at: at as u32,
                            wanted: (first + index) as u32,
                            start: run.start,
                            end: run.end,
                        });
                    }
                }
                continue;
            }
            if run.end & IN_TABLES != 0 {
                for (index, &mixed) in kmers.iter().enumerate() {
                    if WEIGHTED {
                        times[length] = weights[first + index];
                    }
                    let table = (mixed >> layout.remainder_bits) as usize;
                    let slot = tables[table].slot_of(simd, mixed & layout.remainder_mask());
                    // SAFETY: there is room for one of each that is wanted.
                    // One is written whether the k-mer was found or not, and
                    // kept if it was.
                    unsafe {
                        let count = self.first[table].wrapping_add(slot.unwrap_or(0) as u32);
                        found.as_mut_ptr().add(length).write(count);
                    }
                    length += usize::from(slot.is_some());
                }
                continue;
            }
            if run.start == run.end {
                continue;
            }
            for (index, &mixed) in kmers.iter().enumerate() {
                if WEIGHTED {
                    times[length] = weights[first + index];
                }
                let at = self.find(simd, run.start, run.end, mixed);
                // SAFETY: there is room, as above.
                unsafe { found.as_mut_ptr().add(length).write(at.unwrap_or(0) as u32) };
                length += usize::from(at.is_some());
            }
        }
        // SAFETY: so many have been written.
        unsafe { found.set_len(length) };
        if WEIGHTED {
            times.truncate(length);
        }
        // A long k-mer is the one that was found if the rest of it is the
        // same, which has been fetched; else another with its bits may be.
        for maybe in maybe.drain(..) {
            let above = &above[maybe.wanted as usize * self.high..][..self.high];
            let at = maybe.at as usize;
            if self.is(at, above) {
                found.push(maybe.at);
            } else {
                let value = wanted[maybe.wanted as usize];
                found.extend(self.find_among(maybe.start, maybe.end, value, above));
            }
            if WEIGHTED {
                times.resize(found.len(), weights[maybe.wanted as usize]);
            }
        }
        waiting.clear();
        wanted.clear();
        above.clear();
    }

    /// Whether a long k-mer of `kmers` has these words above its lowest.
    #[inline(always)]
    fn is(&self, at: usize, above: &[u64]) -> bool {
        let have = &self.highs[at * self.high..][..self.high];
        have.iter().zip(above).all(|(have, &above)| have.load(Ordering::Relaxed) == above)
    }

    /// Which of the long k-mers of a group that are kept as `value` has
    /// these words above its lowest, if any: for when the first that was
    /// found is another.
    #[cold]
    fn find_among(&self, start: u32, end: u32, value: u64, above: &[u64]) -> Option<u32> {
        let (start, end) = (start as usize, end as usize);
        let before = |kmer: &AtomicU64| kmer.load(Ordering::Relaxed) < value;
        let first = start + self.kmers[start..end].partition_point(before);
        (first..end)
            .take_while(|&at| self.kmers[at].load(Ordering::Relaxed) == value)
            .find(|&at| self.is(at, above))
            .map(|at| at as u32)
    }

    /// Where to start looking for a k-mer among those of a group, from
    /// `start` to `end`, that are in order: a little before where it would
    /// be if they were spread evenly.
    #[inline(always)]
    fn near(&self, start: u32, end: u32, mixed: u64) -> usize {
        let kmers = u128::from(end - start);
        let rank = ((u128::from(mixed << self.spare_bits) * kmers) >> 64) as usize;
        start as usize + rank.saturating_sub(WINDOW / 2 - 1)
    }

    /// Which of the k-mers of a group that has some, from `start` to `end`,
    /// is `mixed`, if any is.
    #[inline(always)]
    fn find(&self, simd: impl Simd, start: u32, end: u32, mixed: u64) -> Option<usize> {
        let (first, end) = (start as usize, end as usize);
        let mut at = self.near(start, end as u32, mixed);
        // SAFETY: there are `WINDOW` k-mers from any of a group, the last of
        // them after those of the panel, and none is written to while reads
        // are counted.
        let window = |at: usize| unsafe { &*self.kmers.as_ptr().add(at).cast::<[u64; WINDOW]>() };
        let equal = |at: usize| {
            let (equal, _) = bucket_masks_8(simd, window(at), mixed, u64::MAX);
            (equal != 0).then(|| at + (equal.trailing_zeros() / MASK_BITS) as usize)
        };
        if let Some(found) = equal(at) {
            return Some(found);
        }
        // In a large group it may be far from there: where it would be is
        // worked out again from what is there instead, twice at most, among
        // k-mers that are all of the group.
        if end - first >= LARGE_GROUP as usize {
            let (kmers, last) = ((end - first) as u128, end - WINDOW);
            let far = |from: u64, to: u64| {
                ((u128::from((to - from) << self.spare_bits) * kmers) >> 64) as usize
            };
            if at > last {
                at = last;
                if let Some(found) = equal(at) {
                    return Some(found);
                }
            }
            for _ in 0..2 {
                let there = window(at);
                let next = if there[0] > mixed {
                    at.saturating_sub(far(mixed, there[0]) + WINDOW / 2).max(first)
                } else if there[WINDOW - 1] < mixed {
                    (at + WINDOW / 2 + far(there[WINDOW - 1], mixed)).min(last)
                } else {
                    return None;
                };
                // The first of the group is after it, or the last before.
                if next == at {
                    return None;
                }
                at = next;
                if let Some(found) = equal(at) {
                    return Some(found);
                }
            }
        }
        // They are in order: it is before these, after them, or not there.
        // What is past the end of the group is not looked at.
        if window(at)[0] > mixed {
            while at > first {
                at = at.saturating_sub(WINDOW).max(first);
                if let Some(found) = equal(at) {
                    return Some(found);
                }
                if window(at)[0] < mixed {
                    break;
                }
            }
            return None;
        }
        while at + WINDOW < end && window(at)[WINDOW - 1] < mixed {
            at += WINDOW;
            if let Some(found) = equal(at) {
                return Some(found);
            }
        }
        None
    }

    /// Add one to each of the counts of what was `found`.
    #[inline(never)]
    fn add(&self, found: &mut Vec<u32>) -> Result<(), Error> {
        let counts = &*self.counts;
        vectorized!(simd => {
            for (index, &count) in found.iter().enumerate() {
                if let Some(&ahead) = found.get(index + AHEAD) {
                    prefetch(simd, counts.as_ptr().wrapping_add(ahead as usize));
                }
                let before = counts[count as usize].fetch_add(1, Ordering::Relaxed);
                if before == u16::MAX {
                    let mut wrapped = self.wrapped.lock().map_err(|_| Error::WorkerFailed)?;
                    *wrapped.entry(count).or_default() += 1;
                }
            }
            found.clear();
            Ok(())
        })
    }

    /// Add to each of the counts of what was `found` as many as `times` says.
    fn add_weighted(&self, found: &mut Vec<u32>, times: &mut Vec<u32>) -> Result<(), Error> {
        for (&count, &times) in found.iter().zip(&*times) {
            let before = self.counts[count as usize].fetch_add(times as u16, Ordering::Relaxed);
            let wraps = (u64::from(before) + u64::from(times)) >> u16::BITS;
            if wraps > 0 {
                let mut wrapped = self.wrapped.lock().map_err(|_| Error::WorkerFailed)?;
                *wrapped.entry(count).or_default() += wraps;
            }
        }
        found.clear();
        times.clear();
        Ok(())
    }

    /// The k-mers that were seen, with their counts, in tables made on
    /// `threads` threads; and, if `unseen` are wanted, those that were not,
    /// as the tables have their keys.
    pub(crate) fn into_counts(
        mut self,
        threads: usize,
        unseen: bool,
    ) -> Result<(PackedCounts, Vec<u64>), Error> {
        // What only reads are looked up with is let go of first, and the
        // rest before there are tables of the k-mers once more.
        self.minimizers = Buckets::new();
        self.ends = Buckets::new();
        let (mixer, layout) = (self.tables.mixer(), self.tables.layout());
        let routes = Routes::new(layout, self.tables.tables().len());
        let missed = self.route(&routes, threads, unseen)?;
        drop(self);
        let tables = routes.build(threads)?;
        Ok((PackedCounts::from_tables(mixer, layout, tables), missed))
    }

    /// Add the k-mers that were seen to `routes`, with their counts, and
    /// return those that were not if they are wanted.
    fn route(&mut self, routes: &Routes, threads: usize, unseen: bool) -> Result<Vec<u64>, Error> {
        let (mixer, layout) = (self.tables.mixer(), self.tables.layout());
        let wrapped = self.wrapped.get_mut().map_err(|_| Error::WorkerFailed)?;
        let wrapped = std::mem::take(wrapped);
        // The k-mers of the tables, whose counts are the last.
        let tables: Vec<&CompactTable> = self.tables.tables().iter().collect();
        let (first, counts) = (&self.first, &self.counts);
        let missed = on_threads(threads, tables, |index, table| {
            let (mut remainders, mut found, mut missed) = (Vec::new(), Vec::new(), Vec::new());
            for (slot, remainder) in table.remainders() {
                match seen(counts, &wrapped, first[index] as usize + slot) {
                    0 if unseen => missed.push(((index as u64) << layout.remainder_bits) | remainder),
                    0 => {}
                    count => {
                        remainders.push(remainder);
                        found.push(count);
                    }
                }
            }
            routes.extend(index, &remainders, &found)?;
            Ok(missed)
        });
        let missed: Result<Vec<Vec<u64>>, Error> = missed.into_iter().collect();
        let mut missed = missed?.concat();
        self.tables = PackedCounts::from_tables(mixer, layout, Vec::new());
        // Then those that are together.
        missed.extend(self.drain(threads, |panel, share| {
            let mut routed = routes.routed();
            let mut missed = Vec::new();
            for at in share {
                let mixed = panel.kmers[at].load(Ordering::Relaxed);
                match seen(&panel.counts, &wrapped, at) {
                    0 if unseen => missed.push(mixed),
                    0 => {}
                    count => routed.push(mixed, count)?,
                }
            }
            routed.finish()?;
            Ok(missed)
        })?);
        Ok(missed)
    }

    /// Give `route` the k-mers that are together, some to each of `threads`
    /// threads, and return what it does of all of them. It is given a part
    /// of them at a time, from the last, and each part is let go of once it
    /// has been: what they are routed to takes their place rather than
    /// adding to them.
    fn drain(
        &mut self,
        threads: usize,
        route: impl Fn(&Self, Range<usize>) -> Result<Vec<u64>, Error> + Sync,
    ) -> Result<Vec<u64>, Error> {
        let mut missed = Vec::new();
        let mut end = self.kmers.len().saturating_sub(WINDOW);
        let part = end.div_ceil(ROUTED_PARTS).max(1 << 16);
        while end > 0 {
            let start = end.saturating_sub(part);
            let each = (end - start).div_ceil(threads.max(1)).max(1 << 12);
            let shares: Vec<Range<usize>> = (start..end)
                .step_by(each)
                .map(|from| from..(from + each).min(end))
                .collect();
            let panel = &*self;
            missed.extend(on_threads(threads, shares, |_, share| route(panel, share)));
            self.kmers.truncate(start);
            self.counts.truncate(start);
            self.highs.truncate(start * self.high);
            end = start;
        }
        let missed: Result<Vec<Vec<u64>>, Error> = missed.into_iter().collect();
        Ok(missed?.concat())
    }

    /// [`Self::into_counts`] of k-mers of more than 32 bases, whose tables
    /// are wide: those that were not seen are the words of each, the most
    /// significant first, and a zero.
    pub(crate) fn into_wide(
        mut self,
        threads: usize,
        unseen: bool,
    ) -> Result<(WideCounts, Vec<u64>), Error> {
        self.minimizers = Buckets::new();
        self.ends = Buckets::new();
        let mut missed = Vec::new();
        let counts = wide_of!(self.k, self.route_wide(threads, unseen, &mut missed)?);
        Ok((counts, missed))
    }

    /// The wide tables, of high parts `H`, of the k-mers that were seen.
    /// Those that were not are added to `missed` if they are wanted.
    fn route_wide<H: HighKey>(
        &mut self,
        threads: usize,
        unseen: bool,
        missed: &mut Vec<u64>,
    ) -> Result<PackedCountsWide<H>, Error> {
        let routes = WideRoutes::new();
        let wrapped = self.wrapped.get_mut().map_err(|_| Error::WorkerFailed)?;
        let wrapped = std::mem::take(wrapped);
        let high = self.high;
        *missed = self.drain(threads, |panel, share| {
            let mut routed = routes.routed();
            let mut missed = Vec::new();
            for at in share {
                let count = seen(&panel.counts, &wrapped, at);
                if count == 0 && !unseen {
                    continue;
                }
                // The words of the k-mer, the lowest first.
                let mut words = [0; MAX_WORDS];
                let above = panel.highs[at * high..][..high].iter().rev();
                for (word, above) in words[1..].iter_mut().zip(above) {
                    *word = above.load(Ordering::Relaxed);
                }
                let folded = fold(words[1..=high].iter().rev().copied());
                words[0] = unmix_folded(folded, panel.kmers[at].load(Ordering::Relaxed));
                if count == 0 {
                    missed.extend(words[..=high].iter().rev());
                    missed.push(0);
                    continue;
                }
                routed.push(&words, count)?;
            }
            routed.finish();
            Ok(missed)
        })?;
        routes.build(threads)
    }
}

impl Backend for Panel {
    type Buffers = PanelBuffers;

    fn buffers(&self) -> Result<PanelBuffers, Error> {
        Ok(PanelBuffers {
            scratches: Scratches::new(),
            runs: Box::new([(0, 0); RUNS]),
            waiting: Vec::with_capacity(WANTED),
            wanted: Vec::with_capacity(2 * WANTED),
            above: Vec::new(),
            maybe: Vec::new(),
            found: Vec::with_capacity(FOUND + 2 * WANTED),
            weights: Vec::new(),
            times: Vec::new(),
        })
    }

    /// Count the k-mers of the panel in each of `records`. Some may not have
    /// been counted until [`Backend::flush`].
    fn count<'r>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        _sample: u32,
        buffers: &mut PanelBuffers,
        _turn: usize,
    ) -> Result<(), Error> {
        for record in records {
            self.cut(record, buffers);
            if buffers.found.len() >= FOUND {
                self.add(&mut buffers.found)?;
            }
        }
        Ok(())
    }

    /// The weights of a stretch are of both strands.
    fn takes_weights(&self) -> bool {
        self.strand.is_canonical()
    }

    fn count_weighted<'r>(
        &self,
        stretches: impl Iterator<Item = (&'r [u8], &'r [u32])>,
        buffers: &mut PanelBuffers,
    ) -> Result<(), Error> {
        // First what waits of reads, which has no weights.
        self.cut_last(buffers);
        self.add(&mut buffers.found)?;
        for (bases, weights) in stretches {
            self.cut_weighted(bases, weights, buffers);
            if buffers.found.len() >= FOUND {
                self.add_weighted(&mut buffers.found, &mut buffers.times)?;
            }
        }
        self.look_up_weighted(buffers);
        self.add_weighted(&mut buffers.found, &mut buffers.times)
    }

    fn flush(&self, buffers: &mut PanelBuffers) -> Result<(), Error> {
        self.cut_last(buffers);
        self.add(&mut buffers.found)
    }
}

impl Panel {
    /// Cut a record into runs, and have the k-mers of those that may be of
    /// the panel wait to be looked up, or looked up if enough do: the counts
    /// of those that are found are added to `found`. Those of its last block
    /// wait for the next record, or for [`Self::cut_last`].
    #[inline(always)]
    fn cut(&self, record: &[u8], buffers: &mut PanelBuffers) {
        let PanelBuffers {
            scratches,
            runs,
            waiting,
            wanted,
            above,
            ..
        } = buffers;
        self.cutter.lookups(record, scratches, |this, before| {
            // The bits of the minimizers of a block are fetched, and
            // looked at once the next block has been cut.
            self.fetch_bits(&this);
            if let Some(before) = before {
                self.want(before, runs, waiting, wanted, above);
            }
        });
        if buffers.wanted.len() >= WANTED {
            self.look_up(buffers);
        }
    }

    #[inline(always)]
    fn fetch_bits(&self, lookups: &Lookups<'_>) {
        let mut start = 0;
        for run in 0..lookups.runs() {
            let (word, _) = self.bit(lookups.hash(start));
            prefetch_read(self.minimizers.as_ptr().wrapping_add(word));
            start = lookups.end(run);
        }
    }

    /// [`Self::cut`] a stretch of only A, C, G and T whose k-mers have
    /// `weights`, all of it. No k-mer without a weight may wait.
    fn cut_weighted(&self, bases: &[u8], weights: &[u32], buffers: &mut PanelBuffers) {
        let PanelBuffers {
            scratches,
            runs,
            waiting,
            wanted,
            above,
            weights: of_wanted,
            ..
        } = buffers;
        // Blocks come in order, and every k-mer is in one.
        let mut rest = weights;
        let mut want = |lookups: Lookups<'_>| {
            let (of_block, after) = rest.split_at(lookups.end(lookups.runs() - 1));
            rest = after;
            let kept = self.want(lookups, runs, waiting, wanted, above);
            for &(start, end) in &runs[..kept] {
                of_wanted.extend_from_slice(&of_block[usize::from(start)..usize::from(end)]);
            }
        };
        self.cutter.lookups(bases, scratches, |this, before| {
            self.fetch_bits(&this);
            if let Some(before) = before {
                want(before);
            }
        });
        if let Some(last) = self.cutter.last(scratches) {
            want(last);
        }
        debug_assert!(rest.is_empty());
        scratches.clear();
        if buffers.wanted.len() >= WANTED {
            self.look_up_weighted(buffers);
        }
    }

    /// Look up every k-mer that waits to be, those of the last block too.
    fn cut_last(&self, buffers: &mut PanelBuffers) {
        let PanelBuffers {
            scratches,
            runs,
            waiting,
            wanted,
            above,
            ..
        } = buffers;
        if let Some(last) = self.cutter.last(scratches) {
            self.want(last, runs, waiting, wanted, above);
        }
        scratches.clear();
        self.look_up(buffers);
    }

    /// The counts of the k-mers of `sequence`, one for each that the panel
    /// has, in no order.
    fn slots<'b>(&self, sequence: &[u8], buffers: &'b mut PanelBuffers) -> &'b [u32] {
        buffers.found.clear();
        self.cut(sequence, buffers);
        self.cut_last(buffers);
        &buffers.found
    }
}

/// Counts only the k-mers of a panel, those of a database of k-mers of up
/// to 256 bases, in reads: in the memory that the panel takes, without
/// temporary files.
///
/// Input is submitted as to a [`crate::ParallelCounter`].
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::PanelCounter;
/// let panel = std::fs::File::open("panel.merkat")?;
/// let counter = PanelCounter::new(&panel, 8)?;
/// counter.add_files(&["reads_1.fastq.gz", "reads_2.fastq.gz"], 2)?;
/// let counts = counter.finish()?;
/// counts.write_tsv(std::io::stdout().lock())?;
/// # Ok(())
/// # }
/// ```
pub struct PanelCounter {
    workers: Workers<Panel>,
    strand: StrandMode,
    /// The sequences that the panel is the k-mers of, if it was made of them.
    sequences: Option<Block>,
}

impl PanelCounter {
    /// Read the panel in `file`, a database of k-mers of up to 256 bases, and
    /// start `threads` workers. Its counts do not matter.
    pub fn new(file: &File, threads: usize) -> io::Result<Self> {
        if threads == 0 {
            return Err(io::Error::other(Error::InvalidThreads));
        }
        let panel = Panel::read(file, threads)?;
        let (k, strand) = (panel.k, panel.strand);
        let workers = Workers::start(k, threads, panel)?;
        Ok(Self {
            workers,
            strand,
            sequences: None,
        })
    }

    /// Read the sequences of a FASTA or FASTQ file, optionally gzip-compressed,
    /// whose k-mers of `k` bases are the panel, and start `threads` workers.
    /// [`Self::write_per_sequence`] writes a row for each sequence.
    pub fn of_sequences(
        path: impl AsRef<Path>,
        k: usize,
        strand: StrandMode,
        threads: usize,
    ) -> io::Result<Self> {
        Self::of_sequences_in(path, k, strand, threads, &std::env::temp_dir())
    }

    /// [`Self::of_sequences`], with the temporary files that making the panel
    /// takes in `directory`.
    pub fn of_sequences_in(
        path: impl AsRef<Path>,
        k: usize,
        strand: StrandMode,
        threads: usize,
        directory: &Path,
    ) -> io::Result<Self> {
        if threads == 0 {
            return Err(io::Error::other(Error::InvalidThreads));
        }
        let mut sequences = Block::default();
        let mut reader = Reader::open(path.as_ref(), threads)?;
        while !reader.is_done() {
            reader.fill(&mut sequences, 64 << 20, None)?;
        }
        // The panel is read from a database of their k-mers.
        let counter = ParallelCounter::start(k, strand, threads, 0, directory)?;
        let mut input = counter.input();
        for record in &sequences.records {
            input.add_record(sequences.sequence(record))?;
        }
        input.finish()?;
        let file = TemporaryFile::create(directory)?;
        let mut writer = BufWriter::new(&*file);
        counter.finish()?.write_binary(&mut writer)?;
        writer.flush()?;
        drop(writer);
        let panel = Panel::read(&file, threads)?;
        let workers = Workers::start(k, threads, panel)?;
        Ok(Self {
            workers,
            strand,
            sequences: Some(sequences),
        })
    }

    /// The length of the k-mers of the panel.
    pub fn k(&self) -> usize {
        self.workers.k
    }

    /// Whether the k-mers of the panel are canonical. Those of the reads are
    /// counted as they are.
    pub fn strand(&self) -> StrandMode {
        self.strand
    }

    /// Create an independent input producer; see [`crate::ParallelCounter::input`].
    pub fn input(&self) -> ParallelInput<'_> {
        self.workers.input()
    }

    add_files!();

    /// Wait for all submitted input to be counted. The counter has the k-mers
    /// of the panel that were seen, and how many times.
    pub fn finish(self) -> io::Result<Counter> {
        Ok(self.finished(false)?.seen)
    }

    /// Wait for all submitted input to be counted, and keep the k-mers of the
    /// panel that were not seen too, to write them with a count of zero.
    pub fn finish_with_unseen(self) -> io::Result<PanelCounts> {
        self.finished(true)
    }

    /// Wait for all submitted input to be counted, and write a TSV row for
    /// every sequence of the panel ([`Self::of_sequences`]), in their order,
    /// after a header: its name; how many k-mers it has, one for each place;
    /// how many of those were found in the reads; and the least, median and
    /// mean of their counts. Then the same of its unique k-mers, those that
    /// are in one place of all the sequences. Of a sequence without k-mers,
    /// the least, median and mean are `NA`. The summary is of the k-mers of
    /// the panel that were seen.
    pub fn write_per_sequence(self, mut writer: impl Write) -> io::Result<Summary> {
        let Some(sequences) = self.sequences else {
            return Err(io::Error::other("rows per sequence need a panel made of sequences"));
        };
        let threads = self.workers.threads;
        let mut panel = self.workers.join()?;
        let wrapped = panel.wrapped.get_mut().map_err(|_| Error::WorkerFailed)?;
        let wrapped = std::mem::take(wrapped);
        let (panel, records) = (&panel, &sequences.records);
        // Of every count, 1 if one place of the sequences has its k-mer, and
        // 3 if more do.
        let places: Buckets<AtomicU8> = Buckets::zeroed(panel.counts.len())?;
        let shares = by_bases(&sequences, threads);
        let placed = on_threads(threads, shares.clone(), |_, share| {
            let mut buffers = panel.buffers()?;
            for record in &records[share] {
                for &at in panel.slots(sequences.sequence(record), &mut buffers) {
                    let place = &places[at as usize];
                    if place.fetch_or(1, Ordering::Relaxed) != 0 {
                        place.fetch_or(2, Ordering::Relaxed);
                    }
                }
            }
            Ok(())
        });
        placed.into_iter().collect::<Result<(), Error>>()?;
        let rows = on_threads(threads, shares, |_, share| -> io::Result<Vec<u8>> {
            let mut buffers = panel.buffers()?;
            let (mut all, mut unique, mut rows) = (Vec::new(), Vec::new(), Vec::new());
            for record in &records[share] {
                all.clear();
                unique.clear();
                for &at in panel.slots(sequences.sequence(record), &mut buffers) {
                    let count = seen(&panel.counts, &wrapped, at as usize);
                    all.push(count);
                    if places[at as usize].load(Ordering::Relaxed) == 1 {
                        unique.push(count);
                    }
                }
                rows.extend_from_slice(sequences.name(record));
                push_counts(&mut rows, &mut all)?;
                push_counts(&mut rows, &mut unique)?;
                rows.push(b'\n');
            }
            Ok(rows)
        });
        writer.write_all(
            b"sequence\tkmers\tfound\tmin\tmedian\tmean\
              \tunique\tunique_found\tunique_min\tunique_median\tunique_mean\n",
        )?;
        for rows in rows {
            writer.write_all(&rows?)?;
        }
        // The histogram of the k-mers that were seen.
        let slots = panel.counts.len();
        let each = slots.div_ceil(threads).max(1 << 16);
        let tallies = on_threads(threads, (0..slots).step_by(each).collect(), |_, start| {
            let mut tally = Tally::default();
            for at in start..(start + each).min(slots) {
                match seen(&panel.counts, &wrapped, at) {
                    0 => {}
                    count => tally.add(count, 1),
                }
            }
            tally
        });
        let mut tally = Tally::default();
        tallies.into_iter().for_each(|each| tally.merge(each));
        Ok(Summary::of(tally.finish(), CountFilter::default()))
    }

    fn finished(self, unseen: bool) -> io::Result<PanelCounts> {
        let (k, strand, threads) = (self.workers.k, self.strand, self.workers.threads);
        let panel = self.workers.join()?;
        let counted = match k {
            ..=32 => panel
                .into_counts(threads, unseen)
                .map(|(counts, unseen)| (Counts::Packed(counts), unseen)),
            _ => panel
                .into_wide(threads, unseen)
                .map(|(counts, unseen)| (Counts::Wide(counts), unseen)),
        };
        let (counts, unseen) = counted?;
        Ok(PanelCounts {
            seen: Counter::from_counts(k, strand, counts, threads),
            unseen,
        })
    }
}

/// The records of `block` in up to `parts` runs of about as many bases.
fn by_bases(block: &Block, parts: usize) -> Vec<Range<usize>> {
    let bases: usize = block.records.iter().map(|record| record.sequence.len()).sum();
    let each = bases.div_ceil(parts.max(1)).max(1);
    let (mut runs, mut start, mut taken) = (Vec::new(), 0, 0);
    for (index, record) in block.records.iter().enumerate() {
        taken += record.sequence.len();
        if taken >= each {
            runs.push(start..index + 1);
            (start, taken) = (index + 1, 0);
        }
    }
    if start < block.records.len() {
        runs.push(start..block.records.len());
    }
    runs
}

/// Add to a row how many `counts` there are, how many are not zero, and
/// their least, median and mean, each after a tab.
fn push_counts(row: &mut Vec<u8>, counts: &mut [u64]) -> io::Result<()> {
    let found = counts.iter().filter(|&&count| count > 0).count();
    write!(row, "\t{}\t{found}", counts.len())?;
    let Some(&least) = counts.iter().min() else {
        row.extend_from_slice(b"\tNA\tNA\tNA");
        return Ok(());
    };
    let (length, sum) = (counts.len(), counts.iter().map(|&count| u128::from(count)).sum::<u128>());
    let (below, &mut middle, _) = counts.select_nth_unstable(length / 2);
    let median = match below.iter().max() {
        Some(&lower) if length % 2 == 0 => (lower as f64 + middle as f64) / 2.0,
        _ => middle as f64,
    };
    write!(row, "\t{least}\t{median}\t{:.2}", sum as f64 / length as f64)
}

/// The k-mers of a panel that were seen in reads, with their counts, and
/// those that were not.
pub struct PanelCounts {
    seen: Counter,
    /// The k-mers that were not seen, as the tables of the counter would
    /// have their keys; or, of more than 32 bases, the words of each and a
    /// zero.
    unseen: Vec<u64>,
}

impl PanelCounts {
    /// The k-mers that were seen, and how many times.
    pub fn seen(&self) -> &Counter {
        &self.seen
    }

    /// The k-mers that were seen, and how many times.
    pub fn into_seen(self) -> Counter {
        self.seen
    }

    /// How many k-mers of the panel were not seen.
    pub fn unseen(&self) -> usize {
        self.unseen.len() / self.record()
    }

    /// How many words each of `unseen` is.
    fn record(&self) -> usize {
        match self.seen.k {
            ..=32 => 1,
            k => k.div_ceil(32) + 1,
        }
    }

    /// Write headerless `KMER<TAB>COUNT` rows for the k-mers whose counts
    /// match `filter`, in no order: those that were not seen have a count of
    /// zero, which only a filter with a least count of zero matches. The
    /// summary is of the k-mers that were seen.
    pub fn write_tsv(&self, filter: CountFilter, mut writer: impl Write) -> io::Result<Summary> {
        let summary = self.seen.write_tsv_filtered(filter, &mut writer)?;
        if !filter.matches(0) {
            return Ok(summary);
        }
        let (k, threads) = (self.seen.k, self.seen.output_threads);
        if k > 32 {
            let pieces: Vec<&[u64]> = self.unseen.chunks(self.record() << 12).collect();
            write_ordered(threads, pieces.len(), &mut writer, |piece, output| {
                push_word_rows(pieces[piece], k, output)
            })?;
            return Ok(summary);
        }
        let (mixer, ..) = PackedCounts::shape(k, PACKED_PARTITION_BITS);
        let pieces: Vec<&[u64]> = self.unseen.chunks(1 << 16).collect();
        write_ordered(threads, pieces.len(), &mut writer, |piece, output| {
            let zeros = [0; 256];
            let rows = pieces[piece].chunks(zeros.len());
            rows.into_iter()
                .try_for_each(|keys| push_mixed_rows(keys, &zeros[..keys.len()], k, mixer, output))
        })?;
        Ok(summary)
    }

    /// Write the rows of [`Self::write_tsv`] in ascending order of the
    /// k-mers (A < C < G < T).
    pub fn write_tsv_sorted(self, filter: CountFilter, mut writer: impl Write) -> io::Result<Summary> {
        let unseen = if filter.matches(0) { &self.unseen[..] } else { &[] };
        self.seen.write_sorted(filter, unseen, &mut writer)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{
        Random, Table, TempDir, counted, database_of, file_of, kept, random_of, reverse_complement,
        rows, table, written,
    };

    /// Sequences of a panel, and reads: of the panel on either strand, with
    /// errors, unknown bases and lowercase; of nothing; and short ones. All
    /// are `longer` times as long, for long k-mers.
    fn panel_and_reads(seed: u64, longer: usize) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
        let mut random = Random(seed);
        let mut panel: Vec<Vec<u8>> = (0..12).map(|_| random_of(b"ACGT", 300 * longer, &mut random.0)).collect();
        // Repeats, whose k-mers have the minimizers of many others.
        let repeat = random_of(b"ACGT", 40 * longer, &mut random.0);
        for index in 0..60 {
            let mut copy = repeat.clone();
            copy[index % 40] = b"ACGT"[index % 4];
            let around = 20 * longer;
            panel.push([random_of(b"ACGT", around, &mut random.0), copy, random_of(b"ACGT", around, &mut random.0)].concat());
        }
        panel.push(b"ACGTNNACGTTTGACCA".to_vec());
        let mut reads = Vec::new();
        for index in 0..400 {
            let from = &panel[random.below(panel.len())];
            let length = 1 + random.below(120 * longer);
            let start = random.below(from.len());
            let mut read = from[start..(start + length).min(from.len())].to_vec();
            if index % 2 == 0 {
                read = reverse_complement(&read);
            }
            for base in &mut read {
                match random.below(50) {
                    0 => *base = b"ACGTN"[random.below(5)],
                    1 => *base = base.to_ascii_lowercase(),
                    _ => {}
                }
            }
            reads.push(read);
            if index % 5 == 0 {
                let length = random.below(90);
                reads.push(random_of(b"ACGT", length, &mut random.0));
            }
        }
        (panel, reads)
    }

    /// A file of a database of `records`.
    fn database(records: &[Vec<u8>], k: usize, strand: StrandMode) -> File {
        file_of(&database_of(records, k, strand, None)).unwrap()
    }

    fn fasta(records: &[Vec<u8>]) -> io::Cursor<Vec<u8>> {
        let mut text = Vec::new();
        for record in records {
            text.extend_from_slice(b">r\n");
            text.extend_from_slice(record);
            text.push(b'\n');
        }
        io::Cursor::new(text)
    }

    #[test]
    fn counts_what_counting_everything_and_keeping_the_panel_does() {
        let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
        let cases = [
            (1, canonical), (2, forward), (9, canonical), (15, forward), (16, canonical),
            (17, forward), (17, canonical), (21, canonical), (31, canonical), (31, forward),
            (32, canonical), (32, forward), (33, canonical), (40, forward), (48, canonical),
            (63, forward), (64, canonical), (65, forward), (96, canonical), (100, canonical),
            (128, forward), (129, canonical), (200, forward), (256, canonical),
        ];
        for (case, (k, strand)) in cases.into_iter().enumerate() {
            let (panel, reads) = panel_and_reads(7 + case as u64, usize::div_ceil(k, 32));
            let of_panel = table(&counted(&panel, k, strand));
            let of_reads = table(&counted(&reads, k, strand));
            // Every k-mer of the panel, with a count of zero if no read has it.
            let all: Table = of_panel
                .keys()
                .map(|kmer| (kmer.clone(), of_reads.get(kmer).copied().unwrap_or(0)))
                .collect();
            let seen = kept(&all, |count| count > 0);
            assert!(!seen.is_empty() && (k < 9 || seen.len() < all.len()), "k={k}");
            let file = database(&panel, k, strand);
            // K-mers that are together, and others in tables: of long
            // k-mers, many have the same minimizer. Those of more than 32
            // bases are all together, in groups of which some are large.
            let read = Panel::read(&file, 2).unwrap();
            assert!(k < 21 || read.kmers.len() > WINDOW, "k={k}");
            assert!(!(21..=32).contains(&k) || read.tables.len() > 0, "k={k}");
            let large = read.ends.windows(2).any(|ends| {
                let ends = [&ends[0], &ends[1]].map(|end| end.load(Ordering::Relaxed));
                ends[1] - ends[0] >= LARGE_GROUP
            });
            assert!(k <= 32 || (large && read.tables.len() == 0), "k={k}");
            for threads in [1, 3] {
                let counter = PanelCounter::new(&file, threads).unwrap();
                assert_eq!((counter.k(), counter.strand()), (k, strand));
                // In one input, and in several at once.
                if threads == 1 {
                    counter.add_reader(fasta(&reads)).unwrap();
                } else {
                    std::thread::scope(|scope| {
                        for part in reads.chunks(reads.len().div_ceil(3)) {
                            let counter = &counter;
                            scope.spawn(move || counter.add_reader(fasta(part)).unwrap());
                        }
                    });
                }
                let counts = counter.finish_with_unseen().unwrap();
                assert_eq!(table(counts.seen()), seen, "k={k} {strand:?}");
                assert_eq!(counts.unseen(), all.len() - seen.len());
                let rows_of = |filter| {
                    let mut text = Vec::new();
                    let summary = counts.write_tsv(filter, &mut text).unwrap();
                    assert_eq!(summary.histogram.distinct(), seen.len() as u64);
                    rows(&text)
                };
                // A count of zero is one that no least count of one allows.
                assert_eq!(rows_of(CountFilter::default()).into_iter().collect::<Table>(), seen);
                let unsorted = rows_of(CountFilter::at_least(0));
                assert_eq!(unsorted.len(), all.len());
                assert_eq!(unsorted.into_iter().collect::<Table>(), all);
                let few = kept(&all, |count| count <= 1);
                assert_eq!(rows_of(CountFilter::between(0, 1)).into_iter().collect::<Table>(), few);
                let text = written(|out| counts.write_tsv_sorted(CountFilter::at_least(0), out));
                assert!(rows(&text).into_iter().eq(all.clone()), "k={k} {strand:?}");
            }
            // The counter alone has the k-mers that were seen.
            let counter = PanelCounter::new(&file, 2).unwrap();
            counter.add_reader(fasta(&reads)).unwrap();
            assert_eq!(table(&counter.finish().unwrap()), seen);
        }
    }

    /// Stretches whose k-mers occur as often as their weights say, among reads.
    #[test]
    fn weighted_kmers_are_counted_as_often_as_they_weigh() {
        let canonical = StrandMode::Canonical;
        for (case, k) in [1, 9, 16, 21, 31, 32, 33, 64, 100, 256].into_iter().enumerate() {
            let (panel, reads) = panel_and_reads(70 + case as u64, usize::div_ceil(k, 32));
            let of_panel = table(&counted(&panel, k, canonical));
            let mut of_reads = table(&counted(&reads, k, canonical));
            let mut random = Random(90 + case as u64);
            // Of the panel, of nothing, and of both, some longer than a block.
            let mut stretches: Vec<(Vec<u8>, Vec<u32>)> = Vec::new();
            for index in 0..60 {
                let mut bases = panel[random.below(panel.len() - 1)].clone();
                if index % 3 == 0 {
                    bases = [random_of(b"ACGT", 50, &mut random.0), bases, panel[index % 12].clone()].concat();
                }
                if index % 10 == 0 {
                    bases = [&bases[..], &panel[..12].concat()].concat();
                }
                if bases.len() < k {
                    continue;
                }
                let weight = |_| match random.below(30) {
                    0 => 1 + random.below(300_000) as u32,
                    _ => 1 + random.below(50) as u32,
                };
                let weights: Vec<u32> = (0..=bases.len() - k).map(weight).collect();
                for (kmer, &weight) in bases.windows(k).zip(&weights) {
                    let kmer = reverse_complement(kmer).min(kmer.to_vec());
                    *of_reads.entry(kmer).or_default() += u64::from(weight);
                }
                stretches.push((bases, weights));
            }
            assert!(stretches.len() > 10);
            let all: Table = of_panel
                .keys()
                .map(|kmer| (kmer.clone(), of_reads.get(kmer).copied().unwrap_or(0)))
                .collect();
            let panel = Panel::read(&database(&panel, k, canonical), 2).unwrap();
            let mut buffers = panel.buffers().unwrap();
            for (reads, stretches) in reads.chunks(100).zip(stretches.chunks(13)) {
                panel.count(reads.iter().map(Vec::as_slice), 0, &mut buffers, 0).unwrap();
                let stretches = stretches.iter().map(|(bases, weights)| (&bases[..], &weights[..]));
                panel.count_weighted(stretches, &mut buffers).unwrap();
            }
            panel.flush(&mut buffers).unwrap();
            let workers = Workers::start(k, 2, panel).unwrap();
            let counter = PanelCounter { workers, strand: canonical, sequences: None };
            let counts = counter.finish_with_unseen().unwrap();
            let text = written(|out| counts.write_tsv_sorted(CountFilter::at_least(0), out));
            assert!(rows(&text).into_iter().eq(all), "k={k}");
        }
    }

    #[test]
    fn writes_a_row_for_every_sequence_of_a_panel() {
        let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
        let cases: [(usize, _); 5] =
            [(9, canonical), (21, forward), (31, canonical), (33, canonical), (129, forward)];
        let directory = TempDir::new();
        for (case, (k, strand)) in cases.into_iter().enumerate() {
            let (mut panel, reads) = panel_and_reads(40 + case as u64, k.div_ceil(32));
            panel.push(b"ACGTACGT".to_vec());
            let of_panel = table(&counted(&panel, k, strand));
            let of_reads = table(&counted(&reads, k, strand));
            // Each k-mer of a sequence as many times as it has it, and the
            // unique ones, of which no other place has the k-mer.
            let mut expected = b"sequence\tkmers\tfound\tmin\tmedian\tmean\tunique\t\
                unique_found\tunique_min\tunique_median\tunique_mean\n"
                .to_vec();
            for sequence in &panel {
                let (mut all, mut unique) = (Vec::new(), Vec::new());
                for (kmer, &times) in &table(&counted([sequence], k, strand)) {
                    let count = of_reads.get(kmer).copied().unwrap_or(0);
                    all.extend(std::iter::repeat_n(count, times as usize));
                    if of_panel[kmer] == 1 {
                        unique.push(count);
                    }
                }
                expected.push(b'r');
                push_counts(&mut expected, &mut all).unwrap();
                push_counts(&mut expected, &mut unique).unwrap();
                expected.push(b'\n');
            }
            let path = directory.file(&format!("panel{case}.fa"), fasta(&panel).get_ref());
            for threads in [1, 3] {
                let counter = PanelCounter::of_sequences(&path, k, strand, threads).unwrap();
                counter.add_reader(fasta(&reads)).unwrap();
                let mut text = Vec::new();
                let summary = counter.write_per_sequence(&mut text).unwrap();
                assert!(text == expected, "k={k} {strand:?} threads={threads}");
                let seen = of_reads.keys().filter(|kmer| of_panel.contains_key(*kmer)).count();
                assert_eq!(summary.histogram.distinct(), seen as u64);
            }
        }
        // The rows need the sequences.
        let file = database(&[b"ACGTTGCA".to_vec()], 5, canonical);
        let counter = PanelCounter::new(&file, 1).unwrap();
        assert!(counter.write_per_sequence(io::sink()).is_err());
    }

    #[test]
    fn counts_past_what_sixteen_bits_hold() {
        let panel = [b"ACGTAGGCTTAC".to_vec()];
        // Every k-mer of a period of the read, many times over, and some once
        // more.
        let period = b"ACGTAGG";
        let times = 70_000;
        let reads = [period.repeat(times), b"TTACGTAGGCTT".to_vec()];
        for (k, strand) in [(5, StrandMode::Canonical), (6, StrandMode::Forward)] {
            let of_panel = table(&counted(&panel, k, strand));
            let of_reads = table(&counted(&reads, k, strand));
            let seen: Table = of_reads.into_iter().filter(|(kmer, _)| of_panel.contains_key(kmer)).collect();
            assert!(seen.values().any(|&count| count > 1 << 16) && seen.values().any(|&count| count == 1));
            let file = database(&panel, k, strand);
            let counter = PanelCounter::new(&file, 4).unwrap();
            counter.add_reader(fasta(&reads)).unwrap();
            assert_eq!(table(&counter.finish().unwrap()), seen);
        }
    }

    #[test]
    fn long_kmers_that_are_kept_as_the_same_bits_are_told_apart() {
        let mut random = Random(5);
        for k in [64, 96, 130] {
            // Pairs of k-mers that differ in the top bit of their lowest
            // word and in that of the one above, which is folded to it.
            let mut panel = Vec::new();
            for _ in 0..200 {
                let one = random_of(b"ACGT", k, &mut random.0);
                let mut other = one.clone();
                for at in [k - 64, k - 32] {
                    other[at] = match other[at] {
                        b'A' => b'G',
                        b'C' => b'T',
                        b'G' => b'A',
                        _ => b'C',
                    };
                }
                panel.extend([one, other]);
            }
            let file = database(&panel, k, StrandMode::Forward);
            let read = Panel::read(&file, 2).unwrap();
            let same = (0..read.ends.len() - 1).map(|group| {
                let [start, end] = [group, group + 1].map(|end| read.ends[end].load(Ordering::Relaxed) as usize);
                let pairs = read.kmers[start..end].windows(2);
                pairs.filter(|kmers| kmers[0].load(Ordering::Relaxed) == kmers[1].load(Ordering::Relaxed)).count()
            });
            assert!(same.sum::<usize>() > 50, "k={k}");
            // Of some pairs one is read, of some the other, of some both.
            let mut reads = Vec::new();
            for (index, pair) in panel.chunks(2).enumerate() {
                match index % 4 {
                    0 => reads.extend([pair[0].clone(), pair[0].clone()]),
                    1 => reads.push(pair[1].clone()),
                    2 => reads.extend([pair[1].clone(), pair[0].clone(), pair[1].clone()]),
                    _ => {}
                }
            }
            let seen = table(&counted(&reads, k, StrandMode::Forward));
            assert_eq!(seen.len(), 200);
            let counter = PanelCounter::new(&file, 2).unwrap();
            counter.add_reader(fasta(&reads)).unwrap();
            let counts = counter.finish_with_unseen().unwrap();
            assert_eq!(table(counts.seen()), seen, "k={k}");
            assert_eq!(counts.unseen(), 200);
        }
    }

    #[test]
    fn empty_panels_and_reads_count_nothing_and_the_longest_kmers_are_refused() {
        let reads = [b"ACGTACGTTGCA".to_vec()];
        let empty = database(&[], 5, StrandMode::Canonical);
        let counter = PanelCounter::new(&empty, 2).unwrap();
        counter.add_reader(fasta(&reads)).unwrap();
        let counts = counter.finish_with_unseen().unwrap();
        assert_eq!((counts.seen().len(), counts.unseen()), (0, 0));
        let panel = database(&reads, 5, StrandMode::Canonical);
        let counter = PanelCounter::new(&panel, 2).unwrap();
        counter.add_reader(fasta(&[b"ACGT".to_vec(), b"NNNNNNNN".to_vec()])).unwrap();
        let counts = counter.finish_with_unseen().unwrap();
        let distinct = counted(&reads, 5, StrandMode::Canonical).len();
        assert_eq!((counts.seen().len(), counts.unseen()), (0, distinct));
        let long = database(&[b"ACGT".repeat(100)], 257, StrandMode::Canonical);
        let Err(error) = PanelCounter::new(&long, 2) else {
            panic!("a panel of k = 257 was read");
        };
        assert!(error.to_string().contains("up to 256"), "{error}");
        // A panel of long k-mers that no read has, and one of none.
        let unread = database(&[b"ACGTTGCAAG".repeat(8)], 40, StrandMode::Canonical);
        let counter = PanelCounter::new(&unread, 2).unwrap();
        counter.add_reader(fasta(&reads)).unwrap();
        let counts = counter.finish_with_unseen().unwrap();
        assert_eq!(counts.seen().len(), 0);
        let text = written(|out| counts.write_tsv_sorted(CountFilter::at_least(0), out));
        let distinct = table(&counted(&[b"ACGTTGCAAG".repeat(8)], 40, StrandMode::Canonical));
        assert!(rows(&text).into_iter().map(|row| row.0).eq(distinct.into_keys()));
        let empty = database(&[], 40, StrandMode::Canonical);
        let counter = PanelCounter::new(&empty, 2).unwrap();
        counter.add_reader(fasta(&reads)).unwrap();
        let counts = counter.finish_with_unseen().unwrap();
        assert_eq!((counts.seen().len(), counts.unseen()), (0, 0));
        let nothing = file_of(b"").unwrap();
        assert!(PanelCounter::new(&nothing, 2).is_err());
        assert!(PanelCounter::new(&panel, 0).is_err());
    }
}
