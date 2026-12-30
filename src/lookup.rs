//! Looking k-mers up in a database without reading it.
//!
//! A database is mapped into memory, of which the system reads the pages that
//! are touched. What is read when it is opened is the index, eight bytes for
//! some ten thousand k-mers. A k-mer's value says which block it is in, the
//! directory where that is and how many records it has, and with that what
//! parts of the block are needed: those are fetched at the same time. So a
//! lookup waits for memory twice at most, and while it does, others go on.
//!
//! What is not in memory is read in a way of its own; see [`cold`].

mod bins;
mod cold;
#[cfg(test)]
mod tests;
mod text;

use std::fs::File;
use std::io::{self, BufReader};
use std::mem::MaybeUninit;
use std::ops::Range;
use std::path::Path;

use memmap2::Mmap;

use crate::block::{LOOKUP_SLACK, Place, UNCERTAIN};
use crate::database::{
    Binning, DatabaseHeader, DatabaseReader, Keys, LENGTH_BITS, LONG, PART_HEADER, PartHeader,
    Positioned, Summary, Tail, damaged, hash_whole, pack_bases,
};
use crate::memory::total_memory;
use crate::query::{normalize_bytes, pack_words, revcomp64};
use crate::routes::{joined, on_each};
use crate::simd::vectorized;
use crate::superkmer::{Cutter, Minimizers, Scratch, bin_of};
use crate::table::{Mixer, prefetch_read};
use crate::table_wide::{HighKey, mix_lo};
use crate::{DNA_BASES, StrandMode};

/// Lookups of a batch that are under way at the same time.
const AHEAD: usize = 32;
/// What part of the memory a small database takes, at most.
const SMALL: u64 = 8;
/// Bytes read at a time where everything is.
const READ_BUFFER: usize = 1 << 20;
/// Lookups that a thread is worth starting for. Tests have fewer, here and
/// below, so that they need not look up as much to be on many threads.
const THREAD_LOOKUPS: usize = if cfg!(test) { 1024 } else { 16 * 1024 };
/// K-mers along sequences that a thread is worth starting for, to find their
/// keys.
const THREAD_KMERS: usize = if cfg!(test) { 4 * 1024 } else { 64 * 1024 };
/// The bin of a k-mer along a sequence that has other bases than A, C, G and
/// T: one that no database has.
const NO_BIN: u16 = u16::MAX;
const _: () = assert!(crate::superkmer::BINS < NO_BIN as usize);

/// A database file that k-mers are looked up in, of any size: what is not
/// needed stays on disk.
///
/// The file must not be changed while it is open. What is looked up is checked
/// to be where it should, but its checksums are not; [`Database::verify`]
/// does that.
pub struct Database {
    map: Mmap,
    header: DatabaseHeader,
    summary: Summary,
    mixer: Mixer,
    minimizers: Minimizers,
    /// Of every bin, where its records are if it has one group, and else which
    /// groups it has.
    bins: Vec<Bin>,
    groups: Vec<Group>,
    /// Of every section, where its contents are and their length.
    sections: Vec<(u64, u32)>,
    /// Bytes of a key beside its value.
    extra: usize,
    /// Blocks of a section, as a power of two.
    section_bits: u32,
    threads: usize,
    source: cold::Source,
    /// Whether it is so small that what is in memory of it will stay there.
    /// Mapping the pages of a file that has to make room for itself takes
    /// longer than reading it.
    is_small: bool,
}

/// Where the records of a group are.
#[derive(Clone, Copy, Default)]
pub(crate) struct Group {
    /// Where the contents of its directory are, zero if it has no records.
    pub(crate) directory: usize,
    pub(crate) first_section: usize,
    /// The bits of values in a block.
    pub(crate) shift: u32,
}

#[derive(Clone, Copy)]
struct Bin {
    only: Group,
    /// Its groups, if there are more than one.
    first: u32,
    passes: u32,
}

/// What is looked up: a value, and the bin it is in.
#[derive(Clone, Copy)]
struct Sought {
    value: u64,
    bin: u32,
}

/// Where the directory has what is sought.
#[derive(Clone, Copy)]
struct Entry {
    /// What it says, and the number of the block in its section.
    at: *const u8,
    number: u32,
    shift: u32,
    section: usize,
    /// The value less the least of the block.
    offset: u64,
}

/// Where a block is.
#[derive(Clone, Copy)]
struct BlockAt {
    at: u64,
    bytes: u32,
    records: u32,
    shift: u32,
}

impl BlockAt {
    /// The block, whose bytes are the first of `bytes`, if it is one.
    #[inline(always)]
    fn place(&self, bytes: &[u8], extra: usize) -> Option<Place> {
        if bytes.len() < self.bytes as usize + LOOKUP_SLACK {
            return None;
        }
        // SAFETY: as was just checked.
        unsafe {
            Place::new(
                bytes.as_ptr(),
                self.bytes as usize,
                self.records as usize,
                self.shift,
                extra,
            )
        }
    }
}

/// The length of a section that the index has no room for.
fn long_section(map: &[u8], at: u64) -> io::Result<u64> {
    let start = usize::try_from(at).map_err(|_| damaged())?.checked_sub(PART_HEADER);
    let header = start.and_then(|start| map.get(start..)?.first_chunk());
    let header = PartHeader::read(header.ok_or_else(damaged)?)?;
    Ok(header.bytes.into())
}

/// What a directory says, before and in its entry, of a block without records.
static NOTHING: [u32; 2] = [0; 2];

/// Where a directory's entry says its block ends in its section, in bytes.
#[inline(always)]
fn block_end(entry: u32) -> u32 {
    8 * (entry & 0xffff)
}

impl Database {
    /// Open a database, reading its index and what it says it holds.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::of_file(File::open(path)?)
    }

    /// Open a database in a file that is open already.
    pub fn of_file(file: File) -> io::Result<Self> {
        let tail = Tail::read(&mut Positioned::new(&file), true)?;
        // SAFETY: the file is not to be changed, as the documentation says.
        let map = unsafe { Mmap::map(&file)? };
        // What is next to what is looked up is not going to be wanted.
        #[cfg(unix)]
        let _ = map.advise(memmap2::Advice::Random);
        Self::new(map, tail, file)
    }

    fn new(map: Mmap, tail: Tail, file: File) -> io::Result<Self> {
        let header = tail.info.header;
        let mut words = tail
            .index
            .as_chunks::<8>()
            .0
            .iter()
            .map(|word| u64::from_le_bytes(*word));
        let mut word = || words.next().ok_or_else(damaged);
        let (groups, sections) = (word()? as usize, word()? as usize);
        let section_bits = header.section_bits();
        let expected = 2_usize
            .checked_add(header.bins as usize)
            .and_then(|words| words.checked_add(groups.checked_mul(2)?))
            .and_then(|words| words.checked_add(sections));
        if expected != Some(tail.index.len() / 8) {
            return Err(damaged());
        }
        let bins = (0..header.bins)
            .map(|_| {
                let word = word()?;
                let (first, passes) = (word as u32, (word >> 32) as u32);
                let end = u64::from(first) + u64::from(passes);
                (end <= groups as u64)
                    .then_some((first, passes))
                    .ok_or_else(damaged)
            })
            .collect::<io::Result<Vec<_>>>()?;
        let end = usize::try_from(tail.index_at).map_err(|_| damaged())?;
        let groups = (0..groups)
            .map(|_| {
                let (directory, first) = (word()?, word()?);
                let shift = (first >> 56) as u32;
                let first_section = (first & (u64::MAX >> 8)) as usize;
                if directory == 0 {
                    return Ok(Group::default());
                }
                // All of its entries, and those of its sections, are there.
                let blocks = header
                    .bin_bits()
                    .checked_sub(shift)
                    .filter(|&bits| bits < 48)
                    .map(|bits| 1_u64 << bits)
                    .ok_or_else(damaged)?;
                let directory_end = directory.checked_add(4 * blocks).ok_or_else(damaged)?;
                let last_section = first_section as u64 + blocks.div_ceil(1 << section_bits);
                if directory < 4 || directory_end > end as u64 || last_section > sections as u64 {
                    return Err(damaged());
                }
                Ok(Group {
                    directory: directory as usize,
                    first_section,
                    shift,
                })
            })
            .collect::<io::Result<Vec<_>>>()?;
        let sections = (0..sections)
            .map(|_| {
                let word = word()?;
                let at = word >> LENGTH_BITS << 3;
                let bytes = match word & LONG {
                    LONG => long_section(&map, at)?,
                    length => length << 3,
                };
                (at.checked_add(bytes).is_some_and(|last| last <= end as u64))
                    .then_some((at, bytes as u32))
                    .ok_or_else(damaged)
            })
            .collect::<io::Result<Vec<_>>>()?;
        let bins = bins
            .into_iter()
            .map(|(first, passes)| Bin {
                only: match passes {
                    1 => groups[first as usize],
                    _ => Group::default(),
                },
                first,
                passes,
            })
            .collect();
        // The index and the footer are more than may be read past a block, and
        // a block is longer than any of its keys.
        let long = tail.info.summary.entries > 0 && header.extra() > map.len();
        if map.len() < end + LOOKUP_SLACK || long {
            return Err(damaged());
        }
        Ok(Self {
            mixer: header.mixer(),
            minimizers: Minimizers::new(header.k.min(32)),
            header,
            summary: tail.info.summary,
            map,
            bins,
            groups,
            sections,
            extra: header.extra(),
            section_bits,
            threads: 1,
            is_small: end as u64 <= total_memory() / SMALL,
            source: cold::Source::new(file),
        })
    }

    /// Look up batches of many k-mers on up to `threads` threads.
    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    pub fn header(&self) -> DatabaseHeader {
        self.header
    }

    /// How many k-mers there are, with which counts.
    pub fn summary(&self) -> &Summary {
        &self.summary
    }

    /// The bytes of the file.
    pub(crate) fn bytes(&self) -> u64 {
        self.map.len() as u64
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.header.k
    }

    /// The number of k-mers.
    pub fn len(&self) -> u64 {
        self.summary.entries
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The file it is in, for [`crate::Dump`] for instance.
    pub fn file(&self) -> &File {
        self.source.file()
    }

    /// How many groups a bin has: one for every pass it was counted in, or
    /// none if it has no records.
    pub(crate) fn passes(&self, bin: u32) -> u32 {
        self.bins[bin as usize].passes
    }

    /// Where the records of a group of a bin are; `None` if it has none.
    pub(crate) fn group(&self, bin: u32, pass: u32) -> Option<Group> {
        let bin = self.bins[bin as usize];
        let group = match bin.passes {
            1 => bin.only,
            _ => self.groups[(bin.first + pass) as usize],
        };
        (group.directory != 0).then_some(group)
    }

    /// Where the contents of a section are, and their length: zero if it has
    /// no records.
    pub(crate) fn section(&self, index: usize) -> (u64, u32) {
        self.sections[index]
    }

    /// How many sections there are, of which some may have no records.
    pub(crate) fn sections(&self) -> usize {
        self.sections.len()
    }

    /// Where the directory of a group says a block of it ends in its section,
    /// in bytes.
    pub(crate) fn block_end(&self, group: &Group, block: u64) -> io::Result<u32> {
        // (Every entry was found to be in the file when it was opened.)
        let at = usize::try_from(block)
            .ok()
            .and_then(|block| group.directory.checked_add(block.checked_mul(4)?))
            .and_then(|at| self.map.get(at..at.checked_add(4)?))
            .ok_or_else(damaged)?;
        Ok(block_end(u32::from_le_bytes(at.try_into().unwrap())))
    }

    /// A reader of all its k-mers, in no particular order.
    pub fn reader(&self) -> io::Result<DatabaseReader<BufReader<Positioned<File>>>> {
        let file = Positioned::new(self.file().try_clone()?);
        DatabaseReader::new(BufReader::with_capacity(READ_BUFFER, file))
    }

    /// Verify the checksums of everything, which takes reading all of it.
    pub fn verify(&self) -> io::Result<()> {
        let file = Positioned::new(self.file());
        let reader = BufReader::with_capacity(READ_BUFFER, file);
        crate::database::DatabaseInfo::read_through(reader).map(drop)
    }

    /// The count of `kmer`, or zero if it is not there, is not of length k, or
    /// has other bases than A, C, G and T.
    pub fn get(&self, kmer: &[u8]) -> io::Result<u64> {
        if kmer.len() != self.header.k {
            return Ok(0);
        }
        if self.header.keys() == Keys::Packed {
            return pack(kmer).map_or(Ok(0), |key| self.get_packed(key));
        }
        let mut long = LongKeys::new(self);
        long.push(kmer);
        self.count(long.sought(0), long.extra(0))
    }

    /// Whether `kmer` is in the database.
    pub fn contains(&self, kmer: &[u8]) -> io::Result<bool> {
        Ok(self.get(kmer)? > 0)
    }

    /// The count of a key of k <= 32 bases, two bits each (`A=0, C=1, G=2,
    /// T=3`, first base most significant), or zero if it is not there. For
    /// longer k nothing is.
    #[inline]
    pub fn get_packed(&self, key: u64) -> io::Result<u64> {
        self.count(self.seek_packed(key), &[])
    }

    /// The counts of many k-mers, as [`Self::get`] has them, but much faster
    /// than one at a time: several times if the database is in memory, and
    /// many times if it is not.
    pub fn get_many<'a>(&self, kmers: impl IntoIterator<Item = &'a [u8]>) -> io::Result<Vec<u64>> {
        let mut batch = Batch::new(self);
        kmers.into_iter().for_each(|kmer| batch.push(kmer));
        batch.counts()
    }

    /// The counts of many keys, as [`Self::get_packed`] has them.
    pub fn get_packed_many(&self, keys: &[u64]) -> io::Result<Vec<u64>> {
        let mut counts = vec![0; keys.len()];
        self.look_up_all::<false>(
            &PackedKeys {
                database: self,
                keys,
            },
            &mut counts,
        )?;
        Ok(counts)
    }

    /// The counts of the k-mers of a sequence, from its first on. K-mers with
    /// other bases than A, C, G and T have none.
    pub fn counts_along(&self, sequence: &[u8]) -> io::Result<Vec<u64>> {
        let mut along = Along::default();
        self.look_up_along(&[sequence], self.threads, &mut along)?;
        along.into_counts(self.threads)
    }

    /// The counts of the k-mers of many sequences, as [`Self::counts_along`]
    /// has those of each, but much faster than one at a time: they are looked
    /// up together, on as many threads as the database has.
    pub fn counts_along_many<'a>(
        &self,
        sequences: impl IntoIterator<Item = &'a [u8]>,
    ) -> io::Result<CountsAlong> {
        let sequences: Vec<&[u8]> = sequences.into_iter().collect();
        let mut along = Along::default();
        self.look_up_along(&sequences, self.threads, &mut along)?;
        let ends = std::mem::take(&mut along.ends);
        Ok(CountsAlong {
            counts: along.into_counts(self.threads)?,
            ends,
        })
    }

    /// Look up every k-mer along `sequences` on up to `threads` threads: the
    /// counts of those of sequence `i` are those that `along` has of
    /// `along.ends[i - 1]..along.ends[i]`, from its first k-mer on.
    pub(crate) fn look_up_along(
        &self,
        sequences: &[&[u8]],
        threads: usize,
        along: &mut Along,
    ) -> io::Result<()> {
        let k = self.header.k;
        let mut kmers = 0;
        along.ends.clear();
        along.ends.extend(sequences.iter().map(|sequence| {
            kmers += (sequence.len() + 1).saturating_sub(k);
            kmers
        }));
        along.counts.clear();
        along.small.clear();
        if kmers == 0 {
            return Ok(());
        }
        if self.joins(sequences, &along.ends, kmers) {
            return self.join(sequences, threads, along);
        }
        self.look_up_each(sequences, threads, along)
    }

    /// Look up every k-mer along `sequences`, whose ends `along` has, wherever
    /// each is in the database.
    fn look_up_each(
        &self,
        sequences: &[&[u8]],
        threads: usize,
        along: &mut Along,
    ) -> io::Result<()> {
        let k = self.header.k;
        let kmers = along.ends.last().copied().unwrap_or(0);
        let pieces = kmers.div_ceil(THREAD_KMERS).clamp(1, threads.max(1));
        let each = kmers.div_ceil(pieces);
        let ends = &along.ends;
        if self.header.keys() == Keys::Packed {
            along.keys.clear();
            along.bins.clear();
            along.keys.reserve(kmers);
            along.bins.reserve(kmers);
            along.counts.reserve(kmers);
            let counts = &mut along.counts.spare_capacity_mut()[..kmers];
            let keys = &mut along.keys.spare_capacity_mut()[..kmers];
            let bins = &mut along.bins.spare_capacity_mut()[..kmers];
            let parts = keys.chunks_mut(each).zip(bins.chunks_mut(each));
            let parts = parts.zip(counts.chunks_mut(each)).enumerate();
            on_each(parts, |(index, ((keys, bins), counts))| {
                let mut scratch = Scratch::new();
                let cutter = Cutter::new(k, false);
                let mut at = 0;
                for Segment { bases, .. } in segments(sequences, ends, k, index * each, keys.len()) {
                    let end = at + bases.len() + 1 - k;
                    let (keys, bins) = (&mut keys[at..end], &mut bins[at..end]);
                    self.fill_packed(bases, keys, bins, &cutter, &mut scratch);
                    at = end;
                }
                debug_assert_eq!(at, keys.len());
                counts.iter_mut().for_each(|count| _ = count.write(0));
            })?;
            // SAFETY: every key, bin and count has just been written.
            unsafe {
                along.keys.set_len(kmers);
                along.bins.set_len(kmers);
                along.counts.set_len(kmers);
            }
            let (keys, bins) = (&along.keys[..], &along.bins[..]);
            let counts = &mut along.counts;
            return match self.header.binning {
                Binning::Minimizer => {
                    let wanted = AlongKeys::<true> {
                        database: self,
                        keys,
                        bins,
                    };
                    self.look_up_all_on::<true>(threads, &wanted, counts)
                }
                Binning::Value => {
                    let wanted = AlongKeys::<false> {
                        database: self,
                        keys,
                        bins,
                    };
                    self.look_up_all_on::<true>(threads, &wanted, counts)
                }
            };
        }
        along.sought.clear();
        along.extra.clear();
        along.sought.reserve(kmers);
        along.extra.reserve(kmers * self.extra);
        along.counts.reserve(kmers);
        let counts = &mut along.counts.spare_capacity_mut()[..kmers];
        let sought = &mut along.sought.spare_capacity_mut()[..kmers];
        let extra = &mut along.extra.spare_capacity_mut()[..kmers * self.extra];
        let parts = sought
            .chunks_mut(each)
            .zip(extra.chunks_mut(each * self.extra.max(1)));
        let parts = parts.zip(counts.chunks_mut(each)).enumerate();
        on_each(parts, |(index, ((sought, extra), counts))| {
            let mut scratch = Scratch::new();
            let minimizer = self.header.binning == Binning::Minimizer;
            let cutter = minimizer.then(|| Cutter::new(k, false));
            let mut long = LongScratch::default();
            let mut at = 0;
            for Segment { bases, .. } in segments(sequences, ends, k, index * each, sought.len()) {
                let end = at + bases.len() + 1 - k;
                let extra = &mut extra[at * self.extra..end * self.extra];
                let sought = &mut sought[at..end];
                self.fill_long(bases, sought, extra, cutter.as_ref(), &mut scratch, &mut long);
                at = end;
            }
            debug_assert_eq!(at, sought.len());
            counts.iter_mut().for_each(|count| _ = count.write(0));
        })?;
        // SAFETY: as above.
        unsafe {
            along.sought.set_len(kmers);
            along.extra.set_len(kmers * self.extra);
            along.counts.set_len(kmers);
        }
        let wanted = LongSlices {
            database: self,
            sought: &along.sought,
            extra: &along.extra,
        };
        self.look_up_all_on::<true>(threads, &wanted, &mut along.counts)
    }

    /// Write the key and bin of every k-mer of `bases`, of k <= 32: the key of
    /// the strand that is stored, and a bin of [`NO_BIN`] where it has other
    /// bases than A, C, G and T.
    #[inline]
    fn fill_packed(
        &self,
        bases: &[u8],
        keys: &mut [MaybeUninit<u64>],
        bins: &mut [MaybeUninit<u16>],
        cutter: &Cutter,
        scratch: &mut Scratch,
    ) {
        let k = self.header.k;
        debug_assert!(keys.len() == bases.len() + 1 - k && bins.len() == keys.len());
        let canonical = self.header.strand.is_canonical();
        let (mask, high) = (u64::MAX >> (64 - 2 * k), 2 * (k - 1));
        let (mut forward, mut reverse, mut valid) = (0, 0, 0);
        let mut step = |byte: u8| {
            let base = DNA_BASES[usize::from(byte)];
            valid = if base < 4 { valid + 1 } else { 0 };
            let base = u64::from(base & 3);
            forward = ((forward << 2) | base) & mask;
            reverse = (reverse >> 2) | ((base ^ 3) << high);
            let key = if canonical {
                forward.min(reverse)
            } else {
                forward
            };
            (key, valid >= k)
        };
        let (first, rest) = bases.split_at(k - 1);
        first.iter().for_each(|&byte| _ = step(byte));
        let mut all_valid = true;
        for (&byte, key) in rest.iter().zip(keys.iter_mut()) {
            let (own, valid) = step(byte);
            key.write(own);
            all_valid &= valid;
        }
        let minimizer = self.header.binning == Binning::Minimizer;
        let mut at = 0;
        if minimizer && all_valid {
            // The bins are found for all of those with the same minimizer at
            // once.
            let _ = cutter.cut(bases, scratch, |run| {
                let bin = MaybeUninit::new(run.bin as u16);
                bins[at..at + run.kmers].fill(bin);
                at += run.kmers;
                Ok::<_, ()>(())
            });
            debug_assert_eq!(at, bins.len());
            return;
        }
        let mut valid = 0;
        for (index, &byte) in bases.iter().enumerate() {
            valid = if DNA_BASES[usize::from(byte)] < 4 {
                valid + 1
            } else {
                0
            };
            if let Some(at) = index.checked_sub(k - 1) {
                bins[at].write(if valid >= k { 0 } else { NO_BIN });
            }
        }
        if !minimizer {
            return;
        }
        // SAFETY: every bin has just been written.
        let bins = unsafe { bins.assume_init_mut() };
        // Those of the k-mers without other bases, in order.
        let _ = cutter.cut(bases, scratch, |run| {
            for _ in 0..run.kmers {
                while bins[at] == NO_BIN {
                    at += 1;
                }
                bins[at] = run.bin as u16;
                at += 1;
            }
            Ok::<_, ()>(())
        });
    }

    /// Write what is sought of every k-mer of `bases`, of k > 32, and what
    /// has to be beside its value: nothing where it has other bases than A, C,
    /// G and T.
    fn fill_long(
        &self,
        bases: &[u8],
        sought: &mut [MaybeUninit<Option<Sought>>],
        extra: &mut [MaybeUninit<u8>],
        cutter: Option<&Cutter>,
        scratch: &mut Scratch,
        long: &mut LongScratch,
    ) {
        let (k, size) = (self.header.k, self.extra);
        debug_assert!(sought.len() == bases.len() + 1 - k && extra.len() == sought.len() * size);
        let windows = bases.windows(k).zip(sought.iter_mut());
        for (index, (kmer, sought)) in windows.enumerate() {
            long.extra.clear();
            let value = long_value(self, kmer, &mut long.normal, &mut long.extra);
            long.extra.resize(size, 0);
            let beside = extra[index * size..][..size].iter_mut();
            beside
                .zip(&long.extra)
                .for_each(|(at, &byte)| _ = at.write(byte));
            sought.write(value.map(|value| match cutter {
                Some(_) => Sought { value, bin: 0 },
                None => self.sought(value),
            }));
        }
        let Some(cutter) = cutter else { return };
        // SAFETY: what is sought of every k-mer has just been written.
        let sought = unsafe { sought.assume_init_mut() };
        let mut at = 0;
        let _ = cutter.cut(bases, scratch, |run| {
            for _ in 0..run.kmers {
                while sought[at].is_none() {
                    at += 1;
                }
                if let Some(sought) = &mut sought[at] {
                    sought.bin = run.bin as u32;
                }
                at += 1;
            }
            Ok::<_, ()>(())
        });
    }

    /// The value of a key, and its bin, if it may be in the database.
    #[inline(always)]
    fn seek_packed(&self, key: u64) -> Option<Sought> {
        let k = self.header.k;
        if k > 32 || key >> 1 >> (2 * k - 1) != 0 {
            return None;
        }
        let reverse = revcomp64(key, k);
        let kept = match self.header.strand {
            StrandMode::Canonical => key.min(reverse),
            StrandMode::Forward => key,
        };
        let value = self.mixer.mix(kept);
        Some(match self.header.binning {
            Binning::Minimizer => Sought {
                value,
                bin: self.minimizers.bin(key, reverse) as u32,
            },
            Binning::Value => self.sought(value),
        })
    }

    /// What is sought by a value that says its bin.
    #[inline(always)]
    fn sought(&self, value: u64) -> Sought {
        Sought { value, bin: self.header.bin_of(value) }
    }

    /// Where the directory has what is sought.
    #[inline(always)]
    fn entry(&self, sought: Option<Sought>) -> Entry {
        let nothing = Entry {
            at: (&raw const NOTHING[1]).cast(),
            number: 0,
            shift: 0,
            section: 0,
            offset: 0,
        };
        let Some((sought, bin)) =
            sought.and_then(|sought| Some((sought, self.bins.get(sought.bin as usize)?)))
        else {
            return nothing;
        };
        let group = match bin.passes {
            1 => bin.only,
            0 => return nothing,
            passes => self.groups[bin.first as usize + (sought.value % u64::from(passes)) as usize],
        };
        if group.directory == 0 {
            return nothing;
        }
        let value = sought.value - self.header.base(sought.bin);
        let shift = group.shift;
        let block = (value >> (shift / 2) >> (shift - shift / 2)) as usize;
        Entry {
            at: self.map.as_ptr().wrapping_add(group.directory + 4 * block),
            number: (block & ((1 << self.section_bits) - 1)) as u32,
            shift,
            section: group.first_section + (block >> self.section_bits),
            offset: value & !(u64::MAX << (shift / 2) << (shift - shift / 2)),
        }
    }

    /// The block that a directory's entry has, unless it has no records, and
    /// whether it is damaged.
    #[inline(always)]
    fn block(&self, entry: &Entry) -> (Option<BlockAt>, bool) {
        // SAFETY: every entry of a directory was found to be in the file when
        // it was opened, and something is before it.
        let (end, before) = unsafe {
            let at = entry.at.cast::<u32>();
            (
                u32::from_le(at.read_unaligned()),
                u32::from_le(at.sub(1).read_unaligned()),
            )
        };
        let records = end >> 16;
        if records == 0 {
            return (None, false);
        }
        let (start, bytes) = self.sections[entry.section];
        let from = if entry.number == 0 { 0 } else { block_end(before) };
        let to = if self.section_bits == 0 { bytes } else { block_end(end) };
        if from > to || to > bytes {
            return (None, true);
        }
        let block = BlockAt {
            at: start + u64::from(from),
            bytes: to - from,
            records,
            shift: entry.shift,
        };
        (Some(block), false)
    }

    /// The block of a directory's entry in the mapping, unless it has no
    /// records, and whether it is damaged.
    #[inline(always)]
    fn place(&self, entry: &Entry) -> (Option<Place>, bool) {
        // SAFETY: the whole file is there.
        unsafe { self.place_in(self.map.as_ptr(), entry) }
    }

    /// The same, of the file or a part of it that has been read: where it
    /// starts, or would if all of it had been, is `file`.
    ///
    /// # Safety
    /// The block, and [`LOOKUP_SLACK`] bytes after it, must be readable there.
    #[inline(always)]
    unsafe fn place_in(&self, file: *const u8, entry: &Entry) -> (Option<Place>, bool) {
        let (block, damaged) = self.block(entry);
        let Some(block) = block else {
            return (None, damaged);
        };
        // SAFETY: the section is in the file, as was found when it was opened,
        // with more than the slack after it, and the block is in the section;
        // the caller says that it is there.
        let place = unsafe {
            Place::new(
                file.wrapping_add(block.at as usize),
                block.bytes as usize,
                block.records as usize,
                block.shift,
                self.extra,
            )
        };
        (place, place.is_none())
    }

    /// The count of what is sought, which has to have `extra` beside it.
    #[inline(always)]
    fn count(&self, sought: Option<Sought>, extra: &[u8]) -> io::Result<u64> {
        let entry = self.entry(sought);
        match self.place(&entry) {
            (Some(place), _) => count_in::<true>(&place, entry.offset, extra),
            (None, false) => Ok(0),
            (None, true) => Err(damaged()),
        }
    }

    /// Look up as many keys as there is room for counts. `GUESS` is as for
    /// [`Place::count_of`].
    fn look_up_all<const GUESS: bool>(
        &self,
        keys: &impl Wanted,
        counts: &mut [u64],
    ) -> io::Result<()> {
        self.look_up_all_on::<GUESS>(self.threads, keys, counts)
    }

    /// Look up keys as [`Self::look_up_all`] does, on up to `threads` threads
    /// where the blocks are in memory.
    fn look_up_all_on<const GUESS: bool>(
        &self,
        threads: usize,
        keys: &impl Wanted,
        counts: &mut [u64],
    ) -> io::Result<()> {
        if counts.len() >= cold::LEAST && self.is_cold(keys, counts.len()) {
            return self.look_up_cold(keys, counts);
        }
        let threads = counts.len().div_ceil(THREAD_LOOKUPS).min(threads);
        if threads <= 1 {
            return self.look_up::<GUESS>(0, keys, counts);
        }
        let each = counts.len().div_ceil(threads).next_multiple_of(AHEAD);
        std::thread::scope(|scope| {
            let workers: Vec<_> = counts
                .chunks_mut(each)
                .enumerate()
                .map(|(index, counts)| {
                    scope.spawn(move || self.look_up::<GUESS>(index * each, keys, counts))
                })
                .collect();
            workers.into_iter().try_for_each(joined)
        })
    }

    /// Look up the keys from `first` on, [`AHEAD`] of them at a time: what
    /// each needs next is asked for, and then the others are seen to until it
    /// is there.
    fn look_up<const GUESS: bool>(
        &self,
        first: usize,
        keys: &impl Wanted,
        counts: &mut [u64],
    ) -> io::Result<()> {
        // SAFETY: the whole file is there.
        vectorized!(_simd => unsafe {
            self.look_up_in::<GUESS>(self.map.as_ptr(), first, keys, counts)
        })
    }

    /// The same, of the file or a part of it that has been read, as
    /// [`Self::place_in`] has it.
    ///
    /// # Safety
    /// The blocks that the keys may be in, and [`LOOKUP_SLACK`] bytes after
    /// each, must be readable there.
    #[inline(always)]
    unsafe fn look_up_in<const GUESS: bool>(
        &self,
        file: *const u8,
        first: usize,
        keys: &impl Wanted,
        counts: &mut [u64],
    ) -> io::Result<()> {
        let mut entries = [const { MaybeUninit::<Entry>::uninit() }; AHEAD];
        let mut places = [const { MaybeUninit::<Option<Place>>::uninit() }; AHEAD];
        for (group, counts) in counts.chunks_mut(AHEAD).enumerate() {
            let first = first + AHEAD * group;
            for (index, entry) in entries[..counts.len()].iter_mut().enumerate() {
                let entry = entry.write(self.entry(keys.sought(first + index)));
                prefetch_read(entry.at);
            }
            // SAFETY: as many have just been written as there are counts.
            let entries = unsafe { entries[..counts.len()].assume_init_ref() };
            let mut any_damaged = false;
            for (place, entry) in places.iter_mut().zip(entries) {
                // SAFETY: guaranteed by the caller.
                let (found, damaged) = unsafe { self.place_in(file, entry) };
                any_damaged |= damaged;
                if let Some(place) = found {
                    place
                        .needed(entry.offset)
                        .into_iter()
                        .for_each(prefetch_read);
                }
                place.write(found);
            }
            if any_damaged {
                return Err(damaged());
            }
            // SAFETY: as above.
            let places = unsafe { places[..counts.len()].assume_init_ref() };
            for (index, count) in counts.iter_mut().enumerate() {
                let extra = keys.extra(first + index);
                *count = match &places[index] {
                    Some(place) => count_in::<GUESS>(place, entries[index].offset, extra)?,
                    None => 0,
                };
            }
        }
        Ok(())
    }
}

/// The count of the record of a block with that value and `extra` beside it.
/// `GUESS` is as for [`Place::count_of`].
#[inline(always)]
fn count_in<const GUESS: bool>(place: &Place, value: u64, extra: &[u8]) -> io::Result<u64> {
    if extra.is_empty() {
        let count = place.count_of::<GUESS>(value);
        if count != UNCERTAIN {
            return Ok(count);
        }
    }
    careful_count_in(place, value, extra)
}

#[inline(never)]
fn careful_count_in(place: &Place, value: u64, extra: &[u8]) -> io::Result<u64> {
    // More than one key may have the value, if there is more to keys.
    let mut run = place.run(value);
    let rank = run.find(|&rank| {
        // SAFETY: the record is one of the block's.
        place.matches(rank, value) && unsafe { place.extra(rank, extra.len()) } == extra
    });
    match rank {
        Some(rank) => place.count(rank).ok_or_else(damaged),
        None => Ok(0),
    }
}

/// Pack a k-mer of k <= 32, unless it has other bases than A, C, G and T.
#[inline(always)]
fn pack(kmer: &[u8]) -> Option<u64> {
    let (mut key, mut unknown) = (0, 0);
    // The bases of one part do not wait for those of the part before.
    for bases in kmer.chunks(8) {
        let mut part = 0;
        for &byte in bases {
            let base = DNA_BASES[usize::from(byte)];
            unknown |= base;
            part = part << 2 | u64::from(base & 3);
        }
        key = key << (2 * bases.len()) | part;
    }
    (unknown < 4).then_some(key)
}

/// K-mers to look up.
struct Batch<'a> {
    database: &'a Database,
    /// Of k <= 32: their keys, or any for those that are none.
    keys: Vec<u64>,
    invalid: Vec<usize>,
    /// Of k > 32.
    long: LongKeys<'a>,
}

impl<'a> Batch<'a> {
    fn new(database: &'a Database) -> Self {
        Self {
            database,
            keys: Vec::new(),
            invalid: Vec::new(),
            long: LongKeys::new(database),
        }
    }

    fn reserve(&mut self, kmers: usize) {
        match self.database.header.keys() {
            Keys::Packed => self.keys.reserve(kmers),
            _ => self.long.reserve(kmers),
        }
    }

    #[inline]
    fn push(&mut self, kmer: &[u8]) {
        if self.database.header.keys() != Keys::Packed {
            return self.long.push(kmer);
        }
        let right_length = kmer.len() == self.database.header.k;
        let key = if right_length { pack(kmer) } else { None };
        if key.is_none() {
            self.invalid.push(self.keys.len());
        }
        self.keys.push(key.unwrap_or(0));
    }

    /// Add those of another batch.
    fn append(&mut self, mut other: Self) {
        let before = self.keys.len();
        self.invalid
            .extend(other.invalid.iter().map(|index| before + index));
        self.keys.append(&mut other.keys);
        self.long.append(other.long);
    }

    fn counts(&self) -> io::Result<Vec<u64>> {
        if self.database.header.keys() == Keys::Packed {
            let mut counts = self.database.get_packed_many(&self.keys)?;
            self.invalid.iter().for_each(|&index| counts[index] = 0);
            return Ok(counts);
        }
        let mut counts = vec![0; self.long.sought.len()];
        self.database
            .look_up_all::<false>(&self.long, &mut counts)?;
        Ok(counts)
    }
}

/// Keys to look up.
trait Wanted: Sync {
    /// The key with that index, if it may be in the database.
    fn sought(&self, index: usize) -> Option<Sought>;

    /// What has to be beside its value.
    #[inline(always)]
    fn extra(&self, _index: usize) -> &[u8] {
        &[]
    }
}

/// Any keys of k <= 32.
struct PackedKeys<'a> {
    database: &'a Database,
    keys: &'a [u64],
}

impl Wanted for PackedKeys<'_> {
    #[inline(always)]
    fn sought(&self, index: usize) -> Option<Sought> {
        self.database.seek_packed(self.keys[index])
    }
}

/// Keys of k > 32.
struct LongKeys<'a> {
    database: &'a Database,
    sought: Vec<Option<Sought>>,
    /// What is beside the values, for each of the same length.
    extra: Vec<u8>,
    scratch: (Vec<u8>, Vec<u8>),
}

impl<'a> LongKeys<'a> {
    fn new(database: &'a Database) -> Self {
        Self {
            database,
            sought: Vec::new(),
            extra: Vec::new(),
            scratch: Default::default(),
        }
    }

    fn reserve(&mut self, kmers: usize) {
        self.sought.reserve(kmers);
        self.extra.reserve(kmers * self.database.extra);
    }

    fn append(&mut self, mut other: Self) {
        self.sought.append(&mut other.sought);
        self.extra.append(&mut other.extra);
    }

    fn push(&mut self, kmer: &[u8]) {
        let end = self.extra.len() + self.database.extra;
        let value = if kmer.len() == self.database.header.k {
            self.value(kmer)
        } else {
            None
        };
        self.extra.resize(end, 0);
        let sought = value.and_then(|value| match self.database.header.binning {
            // A k-mer with only A, C, G and T in it has a value and a bin.
            Binning::Minimizer => Some(Sought {
                value,
                bin: bin_of(kmer)? as u32,
            }),
            Binning::Value => Some(self.database.sought(value)),
        });
        self.sought.push(sought);
    }

    /// The value of a k-mer, what is beside it having been added.
    fn value(&mut self, kmer: &[u8]) -> Option<u64> {
        long_value(self.database, kmer, &mut self.scratch, &mut self.extra)
    }
}

/// The value of a k-mer of k > 32 in `database`, unless it has other bases than
/// A, C, G and T, with what is beside it added to `extra`.
fn long_value(
    database: &Database,
    kmer: &[u8],
    (forward, reverse): &mut (Vec<u8>, Vec<u8>),
    extra: &mut Vec<u8>,
) -> Option<u64> {
    /// The low word is said by the value and the high part.
    fn seek<H: HighKey>((hi, lo): (H, u64), size: usize, extra: &mut Vec<u8>) -> u64 {
        extra.extend_from_slice(&hi.to_extra()[..size]);
        mix_lo(hi, lo)
    }
    let size = database.extra;
    let strand = database.header.strand;
    let start = extra.len();
    let value = match kmer.len() {
        ..=40 => seek(pack_words::<2, u16>(kmer, strand)?, size, extra),
        41..=48 => seek(pack_words::<2, u32>(kmer, strand)?, size, extra),
        49..=64 => seek(pack_words::<2, u64>(kmer, strand)?, size, extra),
        65..=96 => seek(pack_words::<3, [u64; 2]>(kmer, strand)?, size, extra),
        97..=128 => seek(pack_words::<4, [u64; 3]>(kmer, strand)?, size, extra),
        _ => {
            pack_bases(normalize_bytes(kmer, strand, forward, reverse)?, extra);
            hash_whole(&extra[start..])
        }
    };
    debug_assert_eq!(extra.len() - start, database.extra);
    Some(value)
}

impl Wanted for LongKeys<'_> {
    fn sought(&self, index: usize) -> Option<Sought> {
        self.sought[index]
    }

    fn extra(&self, index: usize) -> &[u8] {
        let size = self.database.extra;
        &self.extra[size * index..][..size]
    }
}

/// What is kept from one lookup along sequences to the next: what is sought
/// of every k-mer, and the counts that are found.
#[derive(Default)]
pub(crate) struct Along {
    /// Of k <= 32: the keys, of the strand that is stored, and their bins, or
    /// [`NO_BIN`].
    keys: Vec<u64>,
    bins: Vec<u16>,
    /// Of k > 32.
    sought: Vec<Option<Sought>>,
    extra: Vec<u8>,
    /// Where they are looked up a bin at a time.
    runs: Vec<bins::Runs>,
    /// The counts of the k-mers of all sequences, one after the other, or if
    /// they were looked up a bin at a time, none, and `small` has them.
    counts: Vec<u64>,
    small: bins::SmallCounts,
    /// Where the k-mers of each sequence end among them.
    pub(crate) ends: Vec<usize>,
}

impl Along {
    /// The counts of a range of the k-mers of all sequences, perhaps put in
    /// `counts`.
    #[inline]
    pub(crate) fn counts<'a>(&'a self, kmers: Range<usize>, counts: &'a mut Vec<u64>) -> &'a [u64] {
        if self.small.len() == 0 {
            return &self.counts[kmers];
        }
        if counts.len() < kmers.len() {
            counts.resize(kmers.len(), 0);
        }
        let counts = &mut counts[..kmers.len()];
        self.small.copy(kmers, counts);
        counts
    }

    /// The counts of all k-mers.
    fn into_counts(self, threads: usize) -> io::Result<Vec<u64>> {
        let kmers = self.small.len();
        if kmers == 0 {
            return Ok(self.counts);
        }
        let mut counts = vec![0; kmers];
        let each = kmers.div_ceil(threads);
        on_each(counts.chunks_mut(each).enumerate(), |(index, counts)| {
            let first = index * each;
            self.small.copy(first..first + counts.len(), counts);
        })?;
        Ok(counts)
    }
}

/// What finding what is sought of k-mers of k > 32 takes.
#[derive(Default)]
struct LongScratch {
    normal: (Vec<u8>, Vec<u8>),
    extra: Vec<u8>,
}

/// Part of a sequence: the bases of some of its k-mers.
struct Segment<'s> {
    /// Which sequence it is of, and which base of it is the first.
    sequence: usize,
    from: usize,
    bases: &'s [u8],
}

/// The bases of the `kmers` k-mers from the `first` on, of those of all
/// `sequences` one after the other, whose k-mers end at `ends`: of every
/// sequence that has some of them, the part with those.
fn segments<'a, 's: 'a>(
    sequences: &'a [&'s [u8]],
    ends: &'a [usize],
    k: usize,
    first: usize,
    kmers: usize,
) -> impl Iterator<Item = Segment<'s>> + 'a {
    let last = first + kmers;
    let skipped = ends.partition_point(|&end| end <= first);
    let sequences = sequences[skipped..].iter().zip(&ends[skipped..]).enumerate();
    sequences
        .map_while(move |(index, (&sequence, &end))| {
            let start = end - (sequence.len() + 1).saturating_sub(k);
            (start < last).then_some((skipped + index, sequence, start, end))
        })
        .filter(|&(_, _, start, end)| start < end)
        .map(move |(index, sequence, start, end)| {
            let (from, to) = (first.max(start) - start, last.min(end) - start);
            Segment {
                sequence: index,
                from,
                bases: &sequence[from..to + k - 1],
            }
        })
}

/// Keys along sequences, of k <= 32, of a database whose bins are those of
/// the minimizers of k-mers if `MINIMIZER`, and else said by their values.
struct AlongKeys<'a, const MINIMIZER: bool> {
    database: &'a Database,
    keys: &'a [u64],
    bins: &'a [u16],
}

impl<const MINIMIZER: bool> Wanted for AlongKeys<'_, MINIMIZER> {
    #[inline(always)]
    fn sought(&self, index: usize) -> Option<Sought> {
        let value = self.database.mixer.mix(self.keys[index]);
        let bin = self.bins[index];
        if MINIMIZER {
            // A database has no bin of NO_BIN.
            return Some(Sought {
                value,
                bin: bin.into(),
            });
        }
        (bin != NO_BIN).then(|| self.database.sought(value))
    }
}

/// Keys of k > 32, as [`LongKeys`] has them.
struct LongSlices<'a> {
    database: &'a Database,
    sought: &'a [Option<Sought>],
    extra: &'a [u8],
}

impl Wanted for LongSlices<'_> {
    #[inline(always)]
    fn sought(&self, index: usize) -> Option<Sought> {
        self.sought[index]
    }

    #[inline(always)]
    fn extra(&self, index: usize) -> &[u8] {
        let size = self.database.extra;
        &self.extra[size * index..][..size]
    }
}

/// The counts of the k-mers along many sequences, from the first k-mer of
/// each on, as [`Database::counts_along_many`] finds them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CountsAlong {
    counts: Vec<u64>,
    ends: Vec<usize>,
}

impl CountsAlong {
    /// The number of sequences.
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    /// The counts of the k-mers of the sequence with that index.
    pub fn get(&self, index: usize) -> Option<&[u64]> {
        let end = *self.ends.get(index)?;
        let start = index.checked_sub(1).map_or(0, |before| self.ends[before]);
        Some(&self.counts[start..end])
    }

    /// The counts of the k-mers of every sequence, in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[u64]> + '_ {
        (0..self.len()).map(|index| self.get(index).expect("a sequence"))
    }

    /// The counts of the k-mers of all sequences, one after the other.
    pub fn counts(&self) -> &[u64] {
        &self.counts
    }

    /// Where the counts of each sequence end in [`Self::counts`].
    pub fn ends(&self) -> &[usize] {
        &self.ends
    }

    /// The counts of all sequences and where those of each end.
    pub fn into_parts(self) -> (Vec<u64>, Vec<usize>) {
        (self.counts, self.ends)
    }
}
