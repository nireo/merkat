//! Counting within a memory limit, for inputs whose k-mers need not fit in
//! RAM.
//!
//! Counting runs in two phases. In the first, workers cut every read into
//! super-k-mers: runs of consecutive k-mers that share a minimizer (see
//! `crate::superkmer`). A k-mer and its reverse complement have the same
//! minimizer wherever they occur, so the minimizer picks one of `BINS` bins,
//! and every occurrence of a k-mer lands in the same bin. A super-k-mer is
//! stored as its bases, two bits each, so a bin takes about a seventh of the
//! space of the k-mers it holds. Bins are kept in memory as blocks while half
//! the memory limit allows; later blocks are written to one temporary file
//! shared by all bins, their locations kept in memory.
//!
//! In the second phase each bin is counted on its own, by sorting rather
//! than by hash tables (see `crate::sortcount`): every k-mer of the bin
//! becomes an update, the updates are sorted by mixed key, and equal keys are
//! summed as they are written out, already in the order the output wants.
//! Memory then follows the bins being counted at once, not the input: a bin
//! has at most one update per k-mer, it is admitted only when that many fit
//! in the remaining budget, and a bin too large for the whole budget is
//! counted in several passes, each taking a slice of its k-mers.
//!
//! Large inputs set three choices here. Bins are many, so that each thread's
//! updates are a small part of the budget and every thread can count at
//! once; the largest are counted first, so that none is left for the end. A
//! thread that would still wait for memory writes the blocks kept in memory
//! of a bin not yet counted to the file instead, which frees their memory
//! for updates. And the file is written past the system's cache once it is
//! too large for that, and read back with a hint to the OS to read ahead, so
//! that the threads rarely wait for the disk.
//!
//! Reads overlap, so at any depth of coverage most super-k-mers occur many
//! times over. As a bin is read, equal records are merged: each distinct
//! record is expanded once, and its k-mers counted with the number of copies.
//! Input without such repeats, a genome for instance, shows it in the first
//! bin, and most later bins skip the merging.
//!
//! Samples can be counted apart in one pass (see `samples`): every stretch of
//! a block's records is then preceded by a mark of the sample they are of.
//!
//! K-mers of 33 to [`MAX_K`] bases go the same way, in records of more words,
//! and are counted as updates of several words each. `write` has the outputs.

mod samples;
mod write;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, Write};
#[cfg(not(unix))]
use std::io::{Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

use crate::database::{DatabaseHeader, Group};
use crate::files::about;
use crate::parallel::{Backend, ParallelInput, Workers, add_files};
use crate::sink::Output;
use crate::sortcount::{Keys, Merger, RECORD_SLACK, Updates};
use crate::superkmer::{
    BINS, Cutter, MARK_BYTES, MAX_K, MAX_RECORD, MAX_RUN, RECORD_ROOM, Scratch, WEIGHTED, max_record,
    record_bytes, record_room, write_mark,
};
use crate::table::Buckets;
use crate::{CountFilter, Error, StrandMode, lock, wait};

/// Largest block of one bin's records, the unit kept in memory or written.
const MAX_BLOCK: usize = 256 * 1024;
/// The smallest block: more than the longest record of k <= 32, and blocks of
/// longer k have room for one at least.
const MIN_BLOCK: usize = 64;
const _: () = assert!(MAX_RECORD <= MIN_BLOCK);
/// Bytes a worker collects for a bin before taking the bin's lock.
const LOCAL: usize = 1024;
/// Two-stage bin scatter for 4 KiB-page targets (x86 / non-Apple ARM):
/// Stage 1 writes into 64 coarse 4 KiB pages (256 KiB = 64 pages, fitting
/// inside Broadwell's 64-entry L1 dTLB instead of scattering across 540 pages).
/// Stage 2 flushes each full 4 KiB coarse page into its 32 fine bins (32 cache
/// lines = 2 KiB, 100% L1d and L1 dTLB hit). Apple Silicon's 16 KiB pages and
/// 192-entry L1 dTLB already keep direct scatter inside the L1 dTLB and L2.
const USE_TWO_STAGE: bool = !cfg!(all(target_arch = "aarch64", target_vendor = "apple"));
const COARSE_GROUPS: usize = 64;
const FINE_PER_COARSE: usize = BINS / COARSE_GROUPS;
const COARSE_SHIFT: usize = FINE_PER_COARSE.trailing_zeros() as usize;
const COARSE_STRIDE: usize = 4096;
const COARSE_LIMIT: usize = COARSE_STRIDE - (1 + RECORD_ROOM);
const _: () = assert!(COARSE_GROUPS * FINE_PER_COARSE == BINS && FINE_PER_COARSE <= 256);
/// Bins a thread counts without merging after one with few repeats.
const UNMERGED: usize = if cfg!(test) { 1 } else { 7 };

/// Large blocks are written whole pages at a time, at multiples of this.
const PAGE: usize = 16 * 1024;
/// The smallest block for which that is done; it wastes half a page or so.
const MIN_PADDED: usize = 64 * 1024;

/// The temporary file shared by all bins, created when something is first
/// written to it. Blocks are appended at offsets reserved atomically, so
/// writers never wait for each other.
///
/// While the file is small it stays in the system's cache, and most of it
/// may never reach the disk before it is read back. A large one does not fit
/// there, and passing it through the cache slows writers to the pace at which
/// the system cleans it: on macOS a fifth of what the disk can do. Once the
/// file has outgrown `cached`, it is written and read past the cache, which
/// takes whole pages, in memory and in the file.
pub(crate) struct Spill {
    directory: PathBuf,
    file: OnceLock<TemporaryFile>,
    creating: Mutex<()>,
    end: AtomicU64,
    cached: u64,
    uncached: AtomicBool,
    // Positional I/O needs no lock on Unix.
    #[cfg(not(unix))]
    position: Mutex<()>,
}

impl Spill {
    /// A file yet to be created in `directory`, which must exist.
    pub(crate) fn create(directory: &Path) -> io::Result<Self> {
        let with_path = about(directory);
        if !std::fs::metadata(directory).map_err(&with_path)?.is_dir() {
            return Err(with_path(io::Error::other("not a directory")));
        }
        Ok(Self {
            directory: directory.to_owned(),
            file: OnceLock::new(),
            creating: Mutex::default(),
            end: AtomicU64::new(0),
            cached: crate::total_memory() / 8,
            uncached: AtomicBool::new(false),
            #[cfg(not(unix))]
            position: Mutex::new(()),
        })
    }

    fn file(&self) -> io::Result<&File> {
        if let Some(file) = self.file.get() {
            return Ok(file);
        }
        let _creating = lock(&self.creating);
        if self.file.get().is_none() {
            let file = TemporaryFile::create(&self.directory)?;
            return Ok(self.file.get_or_init(|| file));
        }
        Ok(self.file.get().expect("another thread created it"))
    }

    /// Write the first `len` bytes of `data`, or rather, unless they are few,
    /// the pages that hold them. [`Spill::read_block`] reads them back.
    fn append_block(&self, data: &[u8], len: usize) -> io::Result<u64> {
        if len < MIN_PADDED {
            return self.append(&data[..len]);
        }
        let padded = len.next_multiple_of(PAGE);
        if let Some(pages) = data.get(..padded) {
            return self.append(pages);
        }
        let mut pages = data[..len].to_vec();
        pages.resize(padded, 0);
        self.append(&pages)
    }

    pub(crate) fn append(&self, bytes: &[u8]) -> io::Result<u64> {
        let file = self.file()?;
        let offset = self.end.fetch_add(bytes.len() as u64, Ordering::Relaxed);
        if offset > self.cached && !self.uncached.swap(true, Ordering::Relaxed) {
            bypass_cache(file);
        }
        #[cfg(unix)]
        std::os::unix::fs::FileExt::write_all_at(file, bytes, offset).map_err(about(&self.directory))?;
        #[cfg(not(unix))]
        {
            let _held = lock(&self.position);
            let mut file = file;
            file.seek(SeekFrom::Start(offset))?;
            file.write_all(bytes)?;
        }
        Ok(offset)
    }

    /// Ask the OS to start reading `len` bytes at `offset` into its cache,
    /// so that a later [`Spill::read`] of them need not wait for the disk.
    /// Only a hint: failures are ignored, and some systems ignore it.
    pub(crate) fn advise(&self, offset: u64, len: u32) {
        if let Some(file) = self.file.get() {
            advise(file, offset, len);
        }
    }

    /// Read `len` bytes written by [`Spill::append_block`] into `buffer`,
    /// which is made large enough for them and the slack after them.
    fn read_block(&self, buffer: &mut Buckets<u8>, offset: u64, len: usize) -> io::Result<()> {
        let written = if len < MIN_PADDED {
            len
        } else {
            len.next_multiple_of(PAGE)
        };
        if buffer.len() < written + RECORD_SLACK {
            *buffer = Buckets::new();
            let bytes = (written + RECORD_SLACK).next_multiple_of(PAGE);
            *buffer = Buckets::zeroed(bytes)?;
        }
        self.read(&mut buffer[..written], offset)
    }

    pub(crate) fn read(&self, bytes: &mut [u8], offset: u64) -> io::Result<()> {
        let file = self.file()?;
        #[cfg(unix)]
        return std::os::unix::fs::FileExt::read_exact_at(file, bytes, offset);
        #[cfg(not(unix))]
        {
            let _held = lock(&self.position);
            let mut file = file;
            file.seek(SeekFrom::Start(offset))?;
            io::Read::read_exact(&mut file, bytes)
        }
    }
}

/// A file that does not outlive this.
#[doc(hidden)]
pub struct TemporaryFile {
    file: File,
    #[cfg(not(unix))]
    path: PathBuf,
}

impl TemporaryFile {
    pub fn create(directory: &Path) -> io::Result<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |elapsed| elapsed.as_nanos());
        let sequence = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = directory.join(format!(
            "merkat-{}-{unique:x}-{sequence}.tmp",
            std::process::id()
        ));
        let file = File::options()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)
            .map_err(about(&path))?;
        // An unlinked file disappears with the process, however it ends.
        #[cfg(unix)]
        std::fs::remove_file(&path)?;
        Ok(Self {
            file,
            #[cfg(not(unix))]
            path,
        })
    }
}

impl std::ops::Deref for TemporaryFile {
    type Target = File;

    fn deref(&self) -> &File {
        &self.file
    }
}

#[cfg(not(unix))]
impl Drop for TemporaryFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// Have what is written to `file` and read from it go past the system's
/// cache, where that is worth it and possible.
#[doc(hidden)]
pub fn bypass_cache(file: &File) {
    #[cfg(target_os = "macos")]
    {
        use std::os::fd::AsRawFd;
        // SAFETY: a plain flag of an open descriptor.
        unsafe { libc::fcntl(file.as_raw_fd(), libc::F_NOCACHE, 1) };
    }
    #[cfg(not(target_os = "macos"))]
    let _ = file;
}

/// Ask the OS to start reading `len` bytes at `offset` into its cache, so
/// that reading them later need not wait for the disk. Only a hint: failures
/// are ignored, and some systems ignore it.
pub(crate) fn advise(file: &File, offset: u64, len: u32) {
    #[cfg(target_os = "macos")]
    {
        use std::os::fd::AsRawFd;
        let advice = libc::radvisory {
            ra_offset: offset as libc::off_t,
            ra_count: len as libc::c_int,
        };
        // SAFETY: F_RDADVISE reads the struct and nothing else.
        unsafe { libc::fcntl(file.as_raw_fd(), libc::F_RDADVISE, &advice) };
    }
    #[cfg(target_os = "linux")]
    {
        use std::os::fd::AsRawFd;
        // SAFETY: a plain advisory call on an open descriptor.
        unsafe {
            libc::posix_fadvise(
                file.as_raw_fd(),
                offset as libc::off_t,
                libc::off_t::from(len),
                libc::POSIX_FADV_WILLNEED,
            )
        };
    }
    #[cfg(not(any(target_os = "macos", target_os = "linux")))]
    let _ = (file, offset, len);
}

/// One block of super-k-mer records, backed by [`Buckets`] so large blocks
/// return their memory directly to the OS when a bin is dropped. Its
/// allocation ends with [`RECORD_SLACK`] unused bytes.
struct Block {
    data: Buckets<u8>,
    len: usize,
}

impl Default for Block {
    fn default() -> Self {
        Self {
            data: Buckets::new(),
            len: 0,
        }
    }
}

impl Block {
    fn len(&self) -> usize {
        self.len
    }

    fn capacity(&self) -> usize {
        self.data.len()
    }

    /// The whole allocation.
    fn data(&self) -> &[u8] {
        &self.data
    }

    /// The records and the slack after them.
    fn with_slack(&self) -> &[u8] {
        if self.data.is_empty() {
            return &[0; RECORD_SLACK];
        }
        &self.data[..self.len + RECORD_SLACK]
    }

    fn clear(&mut self) {
        self.len = 0;
    }

    fn ensure_capacity(&mut self, capacity: usize) -> Result<(), Error> {
        if self.data.is_empty() {
            let mut bytes = capacity + RECORD_SLACK;
            if bytes >= MIN_PADDED {
                bytes = bytes.next_multiple_of(PAGE);
            }
            self.data = Buckets::zeroed(bytes)?;
        }
        Ok(())
    }

    fn extend_from_slice(&mut self, bytes: &[u8]) {
        self.data[self.len..self.len + bytes.len()].copy_from_slice(bytes);
        self.len += bytes.len();
    }
}

/// One bin's records, as blocks of whole records in no particular order.
#[derive(Default)]
struct Bin {
    /// The block being filled.
    open: Block,
    /// Full blocks kept in memory.
    held: Vec<Block>,
    /// Full blocks in the file: offset and length.
    written: Vec<(u64, u32)>,
    /// K-mers of the records, weighted ones once, and records that are not
    /// weighted.
    kmers: u64,
    records: u64,
}

/// The first failure to write the temporary file, kept for its message.
type Failure = Arc<Mutex<Option<io::Error>>>;

/// Shared state of the splitting phase.
pub(crate) struct Bins {
    k: usize,
    cutter: Cutter,
    canonical: bool,
    /// Whether samples are counted apart, and records marked with theirs.
    marked: bool,
    /// Whether there are weighted records, and how much more they weigh than
    /// their k-mers are (or less, below zero, as those of weight zero are too).
    weighted: AtomicBool,
    repeats: AtomicU64,
    /// Memory to count within, about.
    memory: u64,
    /// Bytes in a full block.
    block: usize,
    /// Bytes of the longest record, with a mark before it if there are any,
    /// and that writing one may take.
    longest: usize,
    room: usize,
    /// Bytes of full blocks that may stay in memory, and how many do.
    limit: usize,
    held: AtomicUsize,
    spill: Spill,
    bins: Vec<Mutex<Bin>>,
    failure: Failure,
}

/// A worker's records for one bin, not yet handed to it.
#[derive(Clone, Copy, Default)]
struct Local {
    bytes: u32,
    kmers: u32,
    records: u32,
    /// The sample of its last record, if records are marked.
    sample: u32,
}

/// One worker's splitting state.
pub(crate) struct BinBuffers {
    scratch: Box<Scratch>,
    locals: Locals,
}

/// A worker's records not yet handed to their bins.
struct Locals {
    /// `stride` bytes for each bin, and how much of them is in use.
    records: Buckets<u8>,
    stride: usize,
    local: Vec<Local>,
    /// Stage-1 coarse buffers (only allocated when `USE_TWO_STAGE` is true).
    coarse_records: Buckets<u8>,
    coarse_len: Vec<u16>,
    /// An empty block to replace the next one this worker fills.
    spare: Block,
}

impl Bins {
    /// For `k` from 1 to [`MAX_K`], counted within about `memory` bytes, with
    /// a temporary file in `directory` if that is too little; samples are
    /// counted apart if `marked`.
    pub(crate) fn new(
        k: usize,
        strand: StrandMode,
        memory: u64,
        directory: &Path,
        marked: bool,
    ) -> io::Result<Self> {
        let mark = if marked { MARK_BYTES } else { 0 };
        let (longest, room) = (mark + max_record(k), mark + record_room(k));
        // Half the memory may hold bins; a quarter of that, their open blocks.
        let blocks = usize::try_from(memory / 2).unwrap_or(usize::MAX);
        // (One has room for the longest record, also if that is weighted.)
        let block = (blocks / BINS / 4).clamp(MIN_BLOCK.max(longest) + MAX_RUN, MAX_BLOCK);
        Ok(Self {
            k,
            cutter: Cutter::new(k, strand.is_canonical()),
            canonical: strand.is_canonical(),
            marked,
            weighted: AtomicBool::new(false),
            repeats: AtomicU64::new(0),
            memory,
            block,
            longest,
            room,
            limit: blocks.saturating_sub(BINS * block),
            held: AtomicUsize::new(0),
            spill: Spill::create(directory)?,
            bins: (0..BINS).map(|_| Mutex::default()).collect(),
            failure: Failure::default(),
        })
    }

    /// Start `threads` workers that split input into these bins.
    pub(crate) fn start(self, threads: usize) -> Result<Workers<Self>, Error> {
        let memory = self.memory;
        Ok(Workers::start(self.k, threads, self)?.decoding_within(memory / 8))
    }

    /// The bins once all input has been split into them, to be counted on
    /// `threads` threads.
    pub(crate) fn into_counts(self, strand: StrandMode, threads: usize) -> DiskCounts {
        DiskCounts {
            k: self.k,
            strand,
            threads,
            memory: self.memory,
            sorted: false,
            filter: CountFilter::default(),
            ordered: false,
            spill: self.spill,
            bins: self.bins,
            weighted: self.weighted.into_inner(),
            repeats: self.repeats.into_inner(),
        }
    }

    /// Bytes a worker collects for a bin before handing them over.
    fn local_bytes(&self) -> usize {
        LOCAL.min(self.block)
    }

    /// [`Backend::count`], for k <= 32 or (if `LONG`) longer k, with a mark
    /// before the records of each sample if `MARKED`.
    #[inline(always)]
    fn split_with<'r, const LONG: bool, const MARKED: bool>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        sample: u32,
        buffers: &mut BinBuffers,
    ) -> Result<(), Error> {
        let (k, full) = (self.k, self.local_bytes());
        let longest = if LONG || MARKED { self.longest } else { MAX_RECORD };
        let BinBuffers { scratch, locals } = buffers;
        if USE_TWO_STAGE && !LONG && !MARKED {
            for record in records {
                self.cutter.cut(record, scratch, |run| {
                    let bytes = record_bytes(run.kmers, k);
                    let coarse = run.bin >> COARSE_SHIFT;
                    let fine = (run.bin & (FINE_PER_COARSE - 1)) as u8;
                    // SAFETY: `coarse < COARSE_GROUPS`, and before each write
                    // `len <= COARSE_LIMIT - (1 + MAX_RECORD)` so writing 1
                    // fine byte + `RECORD_ROOM` bytes stays within `COARSE_STRIDE`.
                    unsafe {
                        let len = locals.coarse_len.get_unchecked_mut(coarse);
                        let at = locals
                            .coarse_records
                            .as_mut_ptr()
                            .add(coarse * COARSE_STRIDE + usize::from(*len));
                        *at = fine;
                        run.write(at.add(1));
                        *len += (1 + bytes) as u16;
                        if usize::from(*len) + 1 + MAX_RECORD > COARSE_LIMIT {
                            return self.flush_coarse(locals, coarse);
                        }
                    }
                    Ok(())
                })?;
            }
            return Ok(());
        }
        for record in records {
            self.cutter.cut(record, scratch, |run| {
                let bytes = record_bytes(run.kmers, k);
                // SAFETY: there are `BINS` bins, each with `stride` bytes; a
                // record is added where those before it leave room for one
                // of any length, and a mark.
                unsafe {
                    let local = locals.local.get_unchecked_mut(run.bin);
                    let end = run.bin * locals.stride + local.bytes as usize;
                    let mut at = locals.records.as_mut_ptr().add(end);
                    // What a worker hands on may come after the records of
                    // any sample, so it starts with a mark.
                    if MARKED && (local.bytes == 0 || local.sample != sample) {
                        write_mark(at, sample);
                        at = at.add(MARK_BYTES);
                        local.bytes += MARK_BYTES as u32;
                        local.sample = sample;
                    }
                    if LONG {
                        run.write_long(at, k);
                    } else {
                        run.write(at);
                    }
                    local.bytes += bytes as u32;
                    local.kmers += run.kmers as u32;
                    local.records += 1;
                    if local.bytes as usize + longest > full {
                        return self.hand(locals, run.bin);
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    }

    /// [`Backend::count_weighted`]. A record has the weights of its k-mers after
    /// its bases, in the order that it has the k-mers in. Weights that do not
    /// fit a byte take several records.
    fn split_weighted<'r>(
        &self,
        stretches: impl Iterator<Item = (&'r [u8], &'r [u32])>,
        buffers: &mut BinBuffers,
    ) -> Result<(), Error> {
        let (k, full) = (self.k, self.local_bytes());
        // Room that records of any length expect to find.
        let longest = if k <= 32 { MAX_RECORD } else { self.longest };
        let BinBuffers { scratch, locals } = buffers;
        let mut repeats = 0_u64;
        for (bases, mut weights) in stretches {
            repeats = weights.iter().fold(repeats, |sum, &weight| sum.wrapping_add(u64::from(weight)));
            // Runs come in order, and every k-mer is in one.
            self.cutter.cut(bases, scratch, |run| {
                let (of_run, rest) = weights.split_at(run.kmers);
                weights = rest;
                let most = of_run.iter().copied().max().unwrap_or(0);
                let bytes = record_bytes(run.kmers, k);
                let all = bytes + run.kmers;
                for before in (0..most).step_by(usize::from(u8::MAX)) {
                    if locals.local[run.bin].bytes as usize + all > full {
                        self.hand(locals, run.bin)?;
                    }
                    let local = &mut locals.local[run.bin];
                    let start = run.bin * locals.stride + local.bytes as usize;
                    // SAFETY: the bin has `stride` bytes, which are `full` and
                    // room to write a record; this one starts before `full`.
                    unsafe {
                        let at = locals.records.as_mut_ptr().add(start);
                        match k {
                            ..=32 => run.write(at),
                            _ => run.write_long(at, k),
                        }
                        *at |= WEIGHTED;
                    }
                    let to = &mut locals.records[start + bytes..start + all];
                    let left = |&weight: &u32| weight.saturating_sub(before).min(u32::from(u8::MAX)) as u8;
                    match run.flipped {
                        true => to.iter_mut().zip(of_run.iter().rev()).for_each(|(to, weight)| *to = left(weight)),
                        false => to.iter_mut().zip(of_run).for_each(|(to, weight)| *to = left(weight)),
                    }
                    local.bytes += all as u32;
                    local.kmers += run.kmers as u32;
                    repeats = repeats.wrapping_sub(run.kmers as u64);
                    if local.bytes as usize + longest > full {
                        self.hand(locals, run.bin)?;
                    }
                }
                Ok::<_, Error>(())
            })?;
            debug_assert!(weights.is_empty());
        }
        // (Which wraps around, as this does.)
        self.repeats.fetch_add(repeats, Ordering::Relaxed);
        self.weighted.store(true, Ordering::Relaxed);
        Ok(())
    }

    /// Scatter one full 4 KiB coarse buffer into its 32 fine local bins.
    #[cold]
    fn flush_coarse(&self, locals: &mut Locals, coarse: usize) -> Result<(), Error> {
        let len = usize::from(std::mem::replace(&mut locals.coarse_len[coarse], 0));
        if len == 0 {
            return Ok(());
        }
        let (k, full) = (self.k, self.local_bytes());
        let base_bin = coarse << COARSE_SHIFT;
        let start = coarse * COARSE_STRIDE;
        let mut pos = 0;
        while pos < len {
            // SAFETY: every entry written to `coarse_records` is 1 fine-bin
            // byte followed by a valid k <= 32 record of `bytes` bytes.
            unsafe {
                let src = locals.coarse_records.as_ptr().add(start + pos);
                let fine = usize::from(*src);
                let header = *src.add(1);
                let kmers = usize::from(header & (MAX_RUN - 1) as u8) + 1;
                let bytes = record_bytes(kmers, k);
                let bin = base_bin | fine;
                let local = locals.local.get_unchecked_mut(bin);
                let dst = locals
                    .records
                    .as_mut_ptr()
                    .add(bin * locals.stride + local.bytes as usize);
                // Fixed-size 32-byte copy avoids a `memcpy` call per record;
                // both `coarse_records` (`COARSE_LIMIT = COARSE_STRIDE - 33`)
                // and `locals.records` (`stride = full + RECORD_ROOM`) leave
                // at least 32 bytes of slack after `bytes`.
                let chunk = src.add(1).cast::<[u8; RECORD_ROOM]>().read_unaligned();
                dst.cast::<[u8; RECORD_ROOM]>().write_unaligned(chunk);
                local.bytes += bytes as u32;
                local.kmers += kmers as u32;
                local.records += 1;
                if local.bytes as usize + MAX_RECORD > full {
                    self.hand(locals, bin)?;
                }
                pos += 1 + bytes;
            }
        }
        Ok(())
    }

    /// Hand a worker's records for `bin` to the bin.
    #[cold]
    fn hand(&self, locals: &mut Locals, bin: usize) -> Result<(), Error> {
        let local = std::mem::take(&mut locals.local[bin]);
        let start = bin * locals.stride;
        let records = &locals.records[start..start + local.bytes as usize];
        let mut full = None;
        {
            let mut shared = self.bins[bin].lock().map_err(|_| Error::WorkerFailed)?;
            shared.kmers += u64::from(local.kmers);
            shared.records += u64::from(local.records);
            if shared.open.len() + records.len() > self.block {
                // The block is full. Keep it while memory allows; otherwise
                // write it below, outside the lock.
                let block = std::mem::replace(&mut shared.open, std::mem::take(&mut locals.spare));
                if self.held.fetch_add(block.capacity(), Ordering::Relaxed) + block.capacity()
                    <= self.limit
                {
                    shared.held.push(block);
                } else {
                    self.held.fetch_sub(block.capacity(), Ordering::Relaxed);
                    full = Some(block);
                }
            }
            if shared.open.capacity() == 0 {
                shared.open.ensure_capacity(self.block)?;
            }
            shared.open.extend_from_slice(records);
        }
        let Some(mut block) = full else {
            return Ok(());
        };
        match self.spill.append_block(block.data(), block.len()) {
            Ok(offset) => {
                let mut shared = self.bins[bin].lock().map_err(|_| Error::WorkerFailed)?;
                shared.written.push((offset, block.len() as u32));
                block.clear();
                locals.spare = block;
                Ok(())
            }
            Err(error) => {
                lock(&self.failure).get_or_insert(error);
                Err(Error::TemporaryFile)
            }
        }
    }
}

impl Backend for Bins {
    type Buffers = BinBuffers;

    fn buffers(&self) -> Result<BinBuffers, Error> {
        let stride = self.local_bytes() + self.room;
        let (coarse_records, coarse_len) = if USE_TWO_STAGE && self.k <= 32 && !self.marked {
            (
                Buckets::zeroed(COARSE_GROUPS * COARSE_STRIDE)?,
                vec![0; COARSE_GROUPS],
            )
        } else {
            (Buckets::new(), Vec::new())
        };
        Ok(BinBuffers {
            scratch: Scratch::new(),
            locals: Locals {
                records: Buckets::zeroed(BINS * stride)?,
                stride,
                local: vec![Local::default(); BINS],
                coarse_records,
                coarse_len,
                spare: Block::default(),
            },
        })
    }

    /// Cut each of `records` into super-k-mers and append them to their bins.
    fn count<'r>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        sample: u32,
        buffers: &mut BinBuffers,
        _turn: usize,
    ) -> Result<(), Error> {
        match (self.k <= 32, self.marked) {
            (true, false) => self.split_with::<false, false>(records, sample, buffers),
            (false, false) => self.split_with::<true, false>(records, sample, buffers),
            (true, true) => self.split_with::<false, true>(records, sample, buffers),
            (false, true) => self.split_with::<true, true>(records, sample, buffers),
        }
    }

    /// Samples are merged as whole records, and the weights of a stretch are
    /// of both strands.
    fn takes_weights(&self) -> bool {
        self.canonical && !self.marked
    }

    fn count_weighted<'r>(
        &self,
        stretches: impl Iterator<Item = (&'r [u8], &'r [u32])>,
        buffers: &mut BinBuffers,
    ) -> Result<(), Error> {
        self.split_weighted(stretches, buffers)
    }

    fn flush(&self, buffers: &mut BinBuffers) -> Result<(), Error> {
        for coarse in 0..buffers.locals.coarse_len.len() {
            if buffers.locals.coarse_len[coarse] > 0 {
                self.flush_coarse(&mut buffers.locals, coarse)?;
            }
        }
        for bin in 0..BINS {
            if buffers.locals.local[bin].bytes > 0 {
                self.hand(&mut buffers.locals, bin)?;
            }
        }
        Ok(())
    }
}

struct BudgetState<K: Keys, const R: usize> {
    /// Bytes currently available for active and pooled updates. Grows as
    /// in-memory bin blocks are freed during pass 2.
    limit: u64,
    /// Bytes reserved by currently active workers.
    reserved: u64,
    /// Emptied updates awaiting reuse by the next worker. Keeping them in a
    /// shared pool prevents idle threads waiting for budget from holding onto
    /// grown allocations.
    pool: Vec<Updates<K, R>>,
}

/// Memory for updates, and reusable updates (see [`Updates`]), shared by
/// the counting workers.
struct Budget<K: Keys, const R: usize> {
    max_limit: u64,
    state: Mutex<BudgetState<K, R>>,
    released: Condvar,
}

/// An active worker's leased updates and its reservation in [`Budget`].
struct Lease<'a, K: Keys, const R: usize> {
    budget: &'a Budget<K, R>,
    updates: Option<Updates<K, R>>,
    reserved: u64,
    /// Bytes of a bin in memory that were freed meanwhile.
    freed: u64,
}

impl<K: Keys, const R: usize> Budget<K, R> {
    fn new(initial_limit: u64, max_limit: u64) -> Self {
        let max_limit = max_limit.max(1);
        let initial_limit = initial_limit.clamp(1, max_limit);
        Self {
            max_limit,
            state: Mutex::new(BudgetState {
                limit: initial_limit,
                reserved: 0,
                pool: Vec::new(),
            }),
            released: Condvar::new(),
        }
    }

    /// Wait until room for `needed` bytes is free, returning leased
    /// updates (reused from the pool when they fit, or new). Evicts
    /// pooled ones before blocking so idle memory is returned to the OS.
    /// Before blocking, `free` is called without the lock held; it may make
    /// room (returning true, and crediting what it freed) instead of waiting.
    fn acquire(
        &self,
        k: usize,
        canonical: bool,
        needed: u64,
        mut free: impl FnMut() -> io::Result<bool>,
    ) -> io::Result<Lease<'_, K, R>> {
        let mut state = lock(&self.state);
        let mut can_free = true;
        let (reused, reserved) = loop {
            let total_pool: u64 = state.pool.iter().map(Updates::bytes).sum();
            let candidate = state
                .pool
                .iter()
                .enumerate()
                .filter(|(_, t)| {
                    let bytes = t.bytes();
                    bytes <= needed.saturating_mul(2) && bytes <= state.limit
                })
                .max_by_key(|(_, t)| t.bytes())
                .map(|(index, _)| index);
            let (want, other_pool) = match candidate {
                Some(index) => {
                    let bytes = state.pool[index].bytes();
                    (
                        needed.max(bytes).min(state.limit),
                        total_pool.saturating_sub(bytes),
                    )
                }
                None => (needed.min(state.limit), total_pool),
            };
            if state.reserved + other_pool + want <= state.limit {
                let updates = candidate.map(|index| state.pool.swap_remove(index));
                state.reserved += want;
                break (updates, want);
            }
            if state.reserved == 0 {
                // Always allow at least one worker to make progress even under
                // tiny memory limits, reusing idle empty updates if present.
                let updates = if state.pool.len() == 1 && state.pool[0].bytes() <= 16 * 1024 {
                    Some(state.pool.swap_remove(0))
                } else {
                    None
                };
                if updates.is_some() || state.pool.is_empty() {
                    state.reserved += want;
                    break (updates, want);
                }
            }
            if !state.pool.is_empty() {
                // Evict the largest idle updates not selected as our candidate
                // (or the candidate itself if nothing else remains).
                let evict = state
                    .pool
                    .iter()
                    .enumerate()
                    .filter(|&(index, _)| Some(index) != candidate)
                    .max_by_key(|(_, t)| t.bytes())
                    .map(|(index, _)| index)
                    .unwrap_or_else(|| candidate.expect("non-empty pool"));
                let evicted = state.pool.swap_remove(evict);
                drop(state);
                drop(evicted);
                state = lock(&self.state);
                continue;
            }
            if can_free {
                // Whether or not this frees anything, look again under the
                // lock: a worker may have released its updates meanwhile.
                drop(state);
                can_free = free()?;
                state = lock(&self.state);
                continue;
            }
            state = wait(&self.released, state);
        };
        drop(state);
        let updates = match reused {
            Some(updates) => updates,
            None => Updates::new(k, canonical),
        };
        Ok(Lease {
            budget: self,
            updates: Some(updates),
            reserved,
            freed: 0,
        })
    }

    fn release_raw(&self, updates: Option<Updates<K, R>>, reserved: u64, freed_bin_bytes: u64) {
        let mut evicted = None;
        {
            let mut state = lock(&self.state);
            state.reserved = state.reserved.saturating_sub(reserved);
            state.limit = state
                .limit
                .saturating_add(freed_bin_bytes)
                .min(self.max_limit);
            if let Some(mut updates) = updates {
                updates.clear();
                let total_pool: u64 = state.pool.iter().map(Updates::bytes).sum();
                let tiny_fallback = state.pool.is_empty() && updates.bytes() <= 16 * 1024;
                if state.reserved + total_pool + updates.bytes() <= state.limit || tiny_fallback {
                    state.pool.push(updates);
                } else {
                    evicted = Some(updates);
                }
            }
            self.released.notify_all();
        }
        drop(evicted);
    }

    fn credit_bin_bytes(&self, freed_bin_bytes: u64) {
        if freed_bin_bytes > 0 {
            self.release_raw(None, 0, freed_bin_bytes);
        }
    }
}

impl<K: Keys, const R: usize> Lease<'_, K, R> {
    fn updates(&mut self) -> &mut Updates<K, R> {
        self.updates.as_mut().expect("active lease holds updates")
    }

    /// Return the updates to the pool (or drop them if over budget) and
    /// credit any freed in-memory bin bytes to the budget limit.
    fn release(mut self, freed_bin_bytes: u64) {
        self.freed = freed_bin_bytes;
    }
}

impl<K: Keys, const R: usize> Drop for Lease<'_, K, R> {
    fn drop(&mut self) {
        self.budget
            .release_raw(self.updates.take(), self.reserved, self.freed);
    }
}

/// An exact streaming counter for k up to [`MAX_K`] (256) that keeps its
/// k-mers on disk.
///
/// Input is submitted as to a [`ParallelCounter`]. Memory stays near the
/// limit given at construction however many distinct k-mers the input holds;
/// the limit is a target for the count tables and buffers, not a hard cap.
/// Up to half of it holds the split input; the rest of the input goes to a
/// temporary file, a little under one byte per input base.
pub struct DiskCounter {
    workers: Workers<Bins>,
    strand: StrandMode,
    failure: Failure,
}

impl DiskCounter {
    /// The longest k-mers counted.
    pub const MAX_K: usize = MAX_K;

    /// Start `threads` workers splitting input into bins, in memory and then
    /// in a temporary file under `directory`, to be counted within about
    /// `memory` bytes.
    ///
    /// Rejects k = 0 and k > [`MAX_K`] (256) with `Error::InvalidK`.
    pub fn new(
        k: usize,
        strand: StrandMode,
        threads: usize,
        memory: u64,
        directory: &Path,
    ) -> io::Result<Self> {
        Self::start(k, strand, threads, memory, directory, false)
    }

    /// A counter of samples apart, if `marked`, which inputs are then told
    /// with [`ParallelInput::set_sample`].
    pub(crate) fn start(
        k: usize,
        strand: StrandMode,
        threads: usize,
        memory: u64,
        directory: &Path,
        marked: bool,
    ) -> io::Result<Self> {
        if !(1..=MAX_K).contains(&k) || threads == 0 {
            return Err(if threads == 0 { Error::InvalidThreads } else { Error::InvalidK }.into());
        }
        let bins = Bins::new(k, strand, memory, directory, marked)?;
        let failure = Arc::clone(&bins.failure);
        Ok(Self {
            workers: bins.start(threads)?,
            strand,
            failure,
        })
    }

    /// Create an independent input producer; see [`crate::ParallelCounter::input`].
    pub fn input(&self) -> ParallelInput<'_> {
        self.workers.input()
    }

    add_files!(why);

    /// Wait for all submitted input to be split into bins.
    pub fn finish(self) -> io::Result<DiskCounts> {
        let threads = self.workers.threads;
        match self.workers.join() {
            Ok(bins) => Ok(bins.into_counts(self.strand, threads)),
            Err(error) => Err(lock(&self.failure).take().unwrap_or(error.into())),
        }
    }

    /// Why reading input failed with `error`: if that is because the temporary
    /// file could not be written, what is wrong with it, such as a full disk.
    pub fn why(&self, error: io::Error) -> io::Error {
        let failure = lock(&self.failure);
        failure.as_ref().map_or(error, |why| io::Error::new(why.kind(), why.to_string()))
    }
}

/// Input split into bins, ready to be counted and written out.
pub struct DiskCounts {
    pub(crate) k: usize,
    strand: StrandMode,
    threads: usize,
    memory: u64,
    /// Whether to write k-mers in their own order; see `crate::sorted`.
    sorted: bool,
    /// K-mers with other counts are not written.
    filter: CountFilter,
    /// Whether to write bins in the order they are counted in.
    ordered: bool,
    spill: Spill,
    /// Each bin is taken, leaving it empty, by the thread that counts it.
    bins: Vec<Mutex<Bin>>,
    /// As in [`Bins`].
    weighted: bool,
    repeats: u64,
}

impl DiskCounts {
    /// Count on `threads` threads (at least one) instead of as many as split
    /// the input; threads that were reading input are free by now.
    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    /// Write k-mers in ascending order (A < C < G < T) instead of bin by
    /// bin. This takes another temporary file, of 8 bytes per distinct
    /// k-mer, and one more pass over them.
    pub fn sorted(mut self, sorted: bool) -> Self {
        self.sorted = sorted;
        self
    }

    /// Write bins in an order that depends on nothing but the input, so that
    /// the same k-mers and counts always give the same output. Otherwise a
    /// bin is written as it is counted. The output of bins that are done
    /// before their turn waits in memory.
    pub fn ordered(mut self, ordered: bool) -> Self {
        self.ordered = ordered;
        self
    }

    /// Write only k-mers whose counts match `filter`. The others are still
    /// counted, exactly, and are in the histogram, but are left out of the
    /// output.
    pub fn filter(mut self, filter: CountFilter) -> Self {
        self.filter = filter;
        self
    }

    /// K-mers in the input, counting repeats.
    pub fn kmers(&self) -> u64 {
        self.updates().wrapping_add(self.repeats)
    }

    /// K-mers that are counted, some of them with a weight: at least as many as
    /// there are different ones.
    fn updates(&self) -> u64 {
        self.of_bins(|bin| bin.kmers).sum()
    }

    /// What `of` tells of each bin.
    fn of_bins(&self, of: fn(&Bin) -> u64) -> impl Iterator<Item = u64> + '_ {
        self.bins.iter().map(move |bin| of(&lock(bin)))
    }

    /// Bytes written to the temporary file.
    pub fn temporary_bytes(&self) -> u64 {
        self.spill.end.load(Ordering::Relaxed)
    }

    /// Write the blocks still in memory of the last bin in order not yet
    /// taken to the temporary file, and give their memory to the updates.
    /// Returns false once no bin is left to spill.
    ///
    /// Blocks kept in memory spare the disk only while the updates have room:
    /// counting a large input needs every byte for updates, and a thread that
    /// would wait for memory does better to write blocks out than to idle.
    fn spill_held<K: Keys, const R: usize>(
        &self,
        progress: &Progress,
        budget: &Budget<K, R>,
    ) -> io::Result<bool> {
        while let Ok(spilled) =
            progress
                .spilled
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |spilled| {
                    (spilled < progress.order.len()).then_some(spilled + 1)
                })
        {
            let position = progress.order.len() - 1 - spilled;
            if position < progress.next.load(Ordering::Relaxed) {
                break;
            }
            let mut bin = lock(&self.bins[progress.order[position]]);
            let freed = Self::bin_bytes(&bin);
            if freed == 0 {
                continue;
            }
            let Bin {
                open,
                held,
                written,
                ..
            } = &mut *bin;
            let open = std::mem::take(open);
            for block in held.drain(..).chain(std::iter::once(open)) {
                if block.len() > 0 {
                    let offset = self.spill.append_block(block.data(), block.len())?;
                    written.push((offset, block.len() as u32));
                }
            }
            drop(bin);
            budget.credit_bin_bytes(freed);
            return Ok(true);
        }
        Ok(false)
    }

    /// Bytes currently held in RAM by one bin's in-memory blocks.
    fn bin_bytes(bin: &Bin) -> u64 {
        let held: usize = bin.held.iter().map(Block::capacity).sum();
        (bin.open.capacity() + held) as u64
    }

    /// Count bins on `threads` threads, encoding each with `encode`, which is
    /// given its number and drains its updates (of one pass, if there are
    /// several), and writing the encoded chunks, in no particular order, from
    /// this thread.
    fn count<K: Keys, const R: usize>(
        &self,
        writer: &mut dyn Write,
        extra_reserved: u64,
        encode: impl Fn(usize, &mut Updates<K, R>, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        // An eighth of the memory, between the threads, merges equal records.
        // The largest bin, counted first, sets how much of that is used.
        let largest = self.of_bins(|bin| bin.records).max().unwrap_or(0);
        let merger_bytes =
            (self.memory / 8 / self.threads as u64).min(Merger::<R>::needed(largest).max(1));
        let repeats_bytes = merger_bytes * self.threads as u64;
        // The largest bins first, so that no large one is left for the end
        // while the other threads idle.
        let mut order: Vec<(u64, usize)> = self.of_bins(|bin| bin.kmers).zip(0..).collect();
        order.sort_unstable_by(|a, b| b.cmp(a));
        let order = order.into_iter().map(|(_, index)| index).collect();
        self.on_threads(writer, repeats_bytes + extra_reserved, order, |bins| {
            self.count_bins(bins, merger_bytes, &encode)
        })
    }

    /// Have `threads` threads each `count` the bins that it takes, in this
    /// order, and write from this thread what they make of them. Updates get
    /// the memory that neither this nor `reserved` bytes take.
    fn on_threads<K: Keys, const R: usize>(
        &self,
        writer: &mut dyn Write,
        reserved: u64,
        order: Vec<usize>,
        count: impl Fn(Turns<'_, K, R>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        // Bounded output channel plus one in-flight buffer per worker.
        let output_bytes = (3 * self.threads * crate::OUTPUT_CHUNK) as u64;
        // Reserve headroom for allocator retention (e.g. pass-1 buffers) and
        // transient resize spikes, clamped so both small and large limits behave well.
        let headroom = (self.memory / 10).clamp(64 << 20, 256 << 20);
        let held_bytes: u64 = self.of_bins(Self::bin_bytes).sum();
        let max_limit = self
            .memory
            .saturating_sub(output_bytes + headroom + reserved)
            .max(self.memory * 3 / 8)
            .max(1);
        let initial_limit = max_limit
            .saturating_sub(held_bytes)
            .max(self.memory / 8)
            .min(max_limit)
            .max(1);
        let budget = Budget::new(initial_limit, max_limit);
        let progress = Progress {
            order,
            most_waiting: self.memory / 8,
            ..Progress::default()
        };
        let (sender, receiver) = crossbeam_channel::bounded::<BinChunk>(2 * self.threads);
        let (recycle, recycled) = crossbeam_channel::unbounded::<Vec<u8>>();
        std::thread::scope(|scope| {
            // Whatever happens, no thread must go on waiting for its turn.
            let _released = ReleaseTurns(&progress);
            for index in 0..self.threads {
                let (sender, recycled) = (sender.clone(), recycled.clone());
                let (budget, progress, count) = (&budget, &progress, &count);
                std::thread::Builder::new()
                    .name(format!("bin-{index}"))
                    .spawn_scoped(scope, move || {
                        let turns = Turns {
                            budget,
                            progress,
                            sender: &sender,
                            recycled: &recycled,
                        };
                        if let Err(error) = count(turns) {
                            // Fails harmlessly if the writer already stopped.
                            let _ = sender.send((0, Err(error)));
                        }
                    })?;
            }
            drop((sender, recycled));
            let mut waiting = BTreeMap::<usize, (Vec<Vec<u8>>, bool)>::new();
            let mut turn = 0;
            let mut write = |mut chunk: Vec<u8>| {
                writer.write_all(&chunk)?;
                chunk.clear();
                let _ = recycle.send(chunk);
                io::Result::Ok(())
            };
            // Returning early drops the receiver, which stops the workers.
            for (position, chunk) in receiver {
                let chunk = chunk?;
                if self.ordered && position != turn {
                    let (chunks, done) = waiting.entry(position).or_default();
                    *done |= chunk.is_none();
                    if let Some(chunk) = chunk {
                        progress.waiting.fetch_add(chunk.len() as u64, Ordering::Relaxed);
                        chunks.push(chunk);
                    }
                    continue;
                }
                if let Some(chunk) = chunk {
                    write(chunk)?;
                } else if self.ordered {
                    // The next bin's turn, and that of any after it which are
                    // done already.
                    loop {
                        turn += 1;
                        let (chunks, done) = waiting.remove(&turn).unwrap_or_default();
                        for chunk in chunks {
                            progress.waiting.fetch_sub(chunk.len() as u64, Ordering::Relaxed);
                            write(chunk)?;
                        }
                        if !done {
                            break;
                        }
                    }
                    progress.next_turn(turn);
                }
            }
            Ok(())
        })
    }

    /// Take bins until none are left, and `count` each, which is given its
    /// number. Empty ones are passed over.
    fn each_bin<K: Keys, const R: usize>(
        &self,
        turns: &Turns<'_, K, R>,
        mut count: impl FnMut(usize, Bin, &mut Output<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        let Turns { budget, progress, sender, recycled } = *turns;
        let mut buffer = Vec::new();
        loop {
            let position = progress.next.fetch_add(1, Ordering::Relaxed);
            let Some(&index) = progress.order.get(position) else {
                return Ok(());
            };
            if self.ordered {
                progress.wait_turn(position, 8 * self.threads);
            }
            // A disconnected receiver means the writer stopped after an error;
            // it reports that error itself.
            let send = |chunk: Option<Vec<u8>>| {
                sender
                    .send((position, Ok(chunk)))
                    .map_err(|_| io::Error::from(io::ErrorKind::BrokenPipe))
            };
            let mut hand_on = |buffer: &mut Vec<u8>| {
                let replacement = recycled.try_recv().unwrap_or_default();
                send(Some(std::mem::replace(buffer, replacement)))
            };
            let mut output = Output::new(std::mem::take(&mut buffer), &mut hand_on);
            let bin = std::mem::take(&mut *lock(&self.bins[index]));
            if bin.kmers == 0 {
                let freed = Self::bin_bytes(&bin);
                drop(bin);
                budget.credit_bin_bytes(freed);
            } else {
                count(index, bin, &mut output)?;
            }
            buffer = output.finish()?;
            send(None)?;
        }
    }

    /// Have the blocks of a bin that are in the file be read while those in
    /// memory are counted.
    fn advise_bin(&self, bin: &Bin) {
        for &(offset, len) in &bin.written {
            self.spill.advise(offset, len);
        }
    }

    /// `read` every block of a bin, with the slack after it; those in the file
    /// are read into `block`.
    fn read_bin(
        &self,
        bin: &Bin,
        block: &mut Buckets<u8>,
        mut read: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        for held in bin.held.iter().chain(std::iter::once(&bin.open)) {
            read(held.with_slack())?;
        }
        for &(offset, len) in &bin.written {
            let len = len as usize;
            self.spill.read_block(block, offset, len)?;
            read(&block[..len + RECORD_SLACK])?;
        }
        Ok(())
    }

    /// One counting thread: take bins until none are left.
    fn count_bins<K: Keys, const R: usize>(
        &self,
        turns: Turns<'_, K, R>,
        merger_bytes: u64,
        encode: &(impl Fn(usize, &mut Updates<K, R>, &mut Output<'_>) -> io::Result<()> + Sync),
    ) -> io::Result<()> {
        let (budget, canonical) = (turns.budget, self.strand.is_canonical());
        let mut merger = Merger::new(merger_bytes);
        // Bins this thread still counts without merging; see below.
        let mut unmerged = 0;
        // Updates per k-mer of the last bin counted with merging, in 256ths.
        let mut share = 256;
        let mut block = Buckets::new();
        self.each_bin(&turns, |index, bin, output| {
            // Taking the bin frees its blocks once it has been counted.
            let freed_bin_bytes = Self::bin_bytes(&bin);
            let bin_kmers = bin.kmers;
            let merging = unmerged == 0;
            // A bin has at most one update per k-mer. One too large for the
            // whole budget is counted in passes, each taking the k-mers whose
            // mixed key falls in one residue class.
            let passes = Updates::<K, R>::needed(bin_kmers).div_ceil(budget.max_limit);
            let updates_per_pass = bin_kmers.div_ceil(passes);
            let needed = Updates::<K, R>::needed(updates_per_pass);
            let mut lease = budget.acquire(self.k, canonical, needed, || {
                self.spill_held(turns.progress, budget)
            })?;
            self.advise_bin(&bin);
            let updates = lease.updates();
            // Merging leaves fewer. Expecting fewer makes fewer groups, which
            // is faster; if there are more after all, the groups overflow.
            let expected = if merging {
                (updates_per_pass * share / 256).max(updates_per_pass / 16)
            } else {
                updates_per_pass
            };
            updates.set_weighted(self.weighted);
            for pass in 0..passes {
                updates.reserve(expected)?;
                updates.set_pass(pass, passes);
                if merging {
                    merger.reserve(bin.records)?;
                }
                self.read_bin(&bin, &mut block, |block| {
                    if merging {
                        updates.merge_block(&mut merger, block)
                    } else {
                        updates.add_block(block)
                    }
                })?;
                if merging {
                    updates.finish_merging(&mut merger)?;
                    share = (updates.added() * 288 / updates_per_pass / passes).clamp(16, 256);
                }
                encode(index, updates, output)?;
            }
            drop(bin);
            lease.release(freed_bin_bytes);
            // Bins are alike: where few of a bin's records were copies,
            // merging costs more than it saves, so the next bins go without
            // it until one is tried again.
            if !merging {
                unmerged -= 1;
            } else if !merger.was_useful() {
                unmerged = UNMERGED;
            }
            Ok(())
        })
    }
}

/// What a thread takes bins from, and hands on what it makes of them with.
struct Turns<'a, K: Keys, const R: usize> {
    budget: &'a Budget<K, R>,
    progress: &'a Progress,
    sender: &'a crossbeam_channel::Sender<BinChunk>,
    recycled: &'a crossbeam_channel::Receiver<Vec<u8>>,
}

/// The group of the sections of a bin of a database that one of `passes`
/// passes counts, of keys that differ in `added_bits` bits.
fn pass_group(
    header: &DatabaseHeader,
    bin: usize,
    (pass, passes): (u64, u64),
    added_bits: u32,
) -> io::Result<Group> {
    let parts = u16::try_from(pass).ok().zip(u16::try_from(passes).ok());
    let (pass, passes) =
        parts.ok_or_else(|| io::Error::other("too little memory for a database"))?;
    Ok(Group {
        pass,
        passes,
        added_bits,
        ..Group::of_bin(header, bin as u32)
    })
}

/// Output of the bin at some position in the order, the end of it, or an
/// error in counting it.
type BinChunk = (usize, io::Result<Option<Vec<u8>>>);

/// Bins handed out and counted so far.
#[derive(Default)]
struct Progress {
    /// Bins in the order they are counted, and how many have been taken.
    order: Vec<usize>,
    next: AtomicUsize,
    /// Bins, from the last in order, whose blocks have been written out.
    spilled: AtomicUsize,
    /// Where bins are written in order, the one being written.
    turn: Mutex<usize>,
    turned: Condvar,
    /// Bytes of output that wait for their bin's turn, and how many may before
    /// threads wait for that too.
    waiting: AtomicU64,
    most_waiting: u64,
}

impl Progress {
    /// Wait until no more than `ahead` bins are written before this one, and
    /// not too much waits already, unless this is the next.
    fn wait_turn(&self, position: usize, ahead: usize) {
        let mut turn = lock(&self.turn);
        while position > *turn
            && (position > turn.saturating_add(ahead)
                || self.waiting.load(Ordering::Relaxed) > self.most_waiting)
        {
            turn = wait(&self.turned, turn);
        }
    }

    fn next_turn(&self, position: usize) {
        *lock(&self.turn) = position;
        self.turned.notify_all();
    }
}

/// Lets all threads go on when the one that writes is done.
struct ReleaseTurns<'a>(&'a Progress);

impl Drop for ReleaseTurns<'_> {
    fn drop(&mut self) {
        self.0.next_turn(usize::MAX);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{
        Random, Table, TempDir, binned, counted, histogram_of, kept, opened, reverse_complement, rows,
        sequence, table, table_of, written,
    };
    use crate::Counter;
    use crate::database::Summary;

    /// What there is to say of these k-mers, all of which are written.
    fn all_of(kmers: &Table) -> Summary {
        Summary::of(histogram_of(kmers), CountFilter::default())
    }

    /// Stretches of k-mers that occur as often as their weights say, with
    /// records of others between them.
    #[test]
    fn weighted_kmers_are_counted_as_often_as_they_weigh() {
        let (mut random, canonical) = (Random(31), StrandMode::Canonical);
        for k in [1, 2, 21, 31, 32, 33, 65, 129, 256] {
            let records: Vec<_> = (0..12).map(|seed| sequence(300 + 40 * seed, 0, seed as u64)).collect();
            let mut expected = table(&counted(&records, k, canonical));
            let weight = |random: &mut Random| match random.below(20) {
                // More than a byte holds, and than the weight of an update does.
                0 => 255 + random.below(3) as u32,
                1 => 1 + random.below(3000) as u32,
                _ => 1 + random.below(40) as u32,
            };
            let mut stretches = Vec::new();
            for seed in 0..20 {
                // Some are of a record too.
                let bases = match seed % 3 {
                    0 => records[seed / 3][..k + 7 * seed].to_ascii_uppercase(),
                    _ => sequence(k + 50 * seed, 0, 100 + seed as u64),
                };
                let weights: Vec<u32> = (0..=bases.len() - k).map(|_| weight(&mut random)).collect();
                for (kmer, &weight) in bases.windows(k).zip(&weights) {
                    let kmer = kmer.to_ascii_uppercase();
                    let kmer = reverse_complement(&kmer).min(kmer);
                    *expected.entry(kmer).or_default() += u64::from(weight);
                }
                stretches.push((bases, weights));
            }
            for memory in [1 << 30, 80 << 10, 4096] {
                let directory = TempDir::new();
                let count = || {
                    let bins = Bins::new(k, canonical, memory, &directory.join(""), false).unwrap();
                    let mut buffers = bins.buffers().unwrap();
                    for (records, stretches) in records.chunks(3).zip(stretches.chunks(5)) {
                        bins.count(records.iter().map(Vec::as_slice), 0, &mut buffers, 0).unwrap();
                        let stretches = stretches.iter().map(|(bases, weights)| (&bases[..], &weights[..]));
                        bins.count_weighted(stretches, &mut buffers).unwrap();
                    }
                    bins.flush(&mut buffers).unwrap();
                    bins.into_counts(canonical, 2)
                };
                assert_eq!(count().kmers(), expected.values().sum::<u64>(), "k={k}");
                let tsv = written(|out| count().write_tsv(out));
                assert!(table_of(&tsv) == expected, "k={k} memory={memory}");
                let sorted = written(|out| count().sorted(true).write_tsv(out));
                assert!(rows(&sorted).into_iter().eq(expected.clone()), "k={k} memory={memory}");
                assert_eq!(count().histogram().unwrap(), histogram_of(&expected));
            }
        }
    }

    #[test]
    fn matches_serial_counts_in_any_order_for_any_k() {
        let records: Vec<_> = (0..40)
            .map(|seed| sequence(50 + 37 * seed, 97, seed as u64))
            .collect();
        let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
        let cases = [
            (1, forward), (21, canonical), (32, forward), (33, canonical),
            (65, forward), (129, canonical), (256, forward),
        ];
        for (k, strand) in cases {
            let expected = table(&counted(&records, k, strand));
            // Everything in memory; part in the file; all of it in the
            // file in tiny blocks, with several passes per bin.
            for memory in [1 << 30, 80 << 10, 4096] {
                let counts = binned(&records, k, strand, memory);
                let kmers = counts.kmers();
                assert_eq!(kmers, expected.values().sum::<u64>(), "k={k}");
                let mut tsv = Vec::new();
                let summary = counts.write_tsv(&mut tsv).unwrap();
                assert_eq!(table_of(&tsv), expected, "k={k} {strand:?} memory={memory}");
                assert_eq!(summary, all_of(&expected));
                let counts = binned(&records, k, strand, memory);
                assert_eq!(counts.histogram().unwrap(), summary.histogram);
                // Sorted, buckets are admitted one at a time when the
                // limit is below any of them; a map lists keys in order.
                let mut sorted = Vec::new();
                binned(&records, k, strand, memory)
                    .sorted(true)
                    .write_tsv(&mut sorted)
                    .unwrap();
                assert!(rows(&sorted).into_iter().eq(expected.clone()), "k={k} memory={memory}");
            }
        }
    }

    #[test]
    fn blocks_kept_in_memory_are_written_out_when_tables_need_the_room() {
        let records: Vec<_> = (0..8)
            .map(|seed| sequence(60_000, 97, 100 + seed as u64))
            .collect();
        let k = 31;
        let expected = table(&counted(&records, k, StrandMode::Canonical));
        let counts = binned(&records, k, StrandMode::Canonical, 512 << 10);
        let held: u64 = counts
            .bins
            .iter()
            .map(|bin| DiskCounts::bin_bytes(&bin.lock().unwrap()))
            .sum();
        assert!(held > 0, "the first phase kept no blocks in memory");
        let before = counts.temporary_bytes();
        let mut tsv = Vec::new();
        counts
            .count(&mut tsv, 0, |_, updates: &mut Updates, output| {
                let shape = updates.keys();
                let all = CountFilter::default();
                updates.drain(all, None, |keys, counts| shape.push_rows(keys, counts, output))
            })
            .unwrap();
        assert!(
            counts.temporary_bytes() > before,
            "no blocks were written out while counting"
        );
        assert_eq!(table_of(&tsv), expected);
    }

    #[test]
    fn binary_output_is_a_complete_database() {
        let records: Vec<_> = (0..20).map(|seed| sequence(400, 97, 100 + seed)).collect();
        for k in [31, 33, 129, 256] {
            for memory in [1 << 30, 4096] {
                let expected = table(&counted(&records, k, StrandMode::Canonical));
                let mut database = Vec::new();
                let summary = binned(&records, k, StrandMode::Canonical, memory)
                    .write_binary(&mut database)
                    .unwrap();
                assert_eq!(summary, all_of(&expected));
                let loaded = Counter::read_binary(database.as_slice()).unwrap();
                assert!(table(&loaded) == expected, "k={k}");
                opened(&database).unwrap().verify().unwrap();
            }
        }
        // Databases are not sorted.
        let counts = binned(&records, 31, StrandMode::Canonical, 1 << 30);
        let error = counts.sorted(true).write_binary(Vec::new()).unwrap_err();
        assert!(error.to_string().contains("not sorted"), "{error}");
    }

    #[test]
    fn filters_leave_out_kmers_in_every_output_but_not_the_histogram() {
        let mut records: Vec<_> = (0..40)
            .map(|seed| sequence(50 + 37 * seed, 97, 3 + seed as u64))
            .collect();
        // Some reads twice or three times, so that long k-mers recur too.
        records.extend_from_within(5..15);
        records.extend_from_within(10..13);
        for k in [21, 150] {
            let all = table(&counted(&records, k, StrandMode::Canonical));
            for filter in [
                CountFilter::at_least(3),
                CountFilter::between(1, 1),
                CountFilter::between(2, 3),
            ] {
                let expected = kept(&all, |count| filter.matches(count));
                assert!(!expected.is_empty() && expected.len() < all.len());
                // A limit below any bin counts bins in several passes.
                for memory in [1 << 30, 4096] {
                    for sorted in [false, true] {
                        let counts = || {
                            binned(&records, k, StrandMode::Canonical, memory)
                                .sorted(sorted)
                                .filter(filter)
                        };
                        let mut tsv = Vec::new();
                        let summary = counts().write_tsv(&mut tsv).unwrap();
                        assert_eq!(summary.entries, expected.len() as u64);
                        assert_eq!(summary.filter, filter);
                        assert_eq!(summary.histogram, all_of(&all).histogram);
                        assert!(
                            table_of(&tsv) == expected,
                            "{filter:?} memory={memory} sorted={sorted}"
                        );

                        let mut database = Vec::new();
                        if sorted {
                            continue;
                        }
                        assert_eq!(counts().write_binary(&mut database).unwrap(), summary);
                        let loaded = Counter::read_binary(database.as_slice()).unwrap();
                        assert_eq!(table(&loaded), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn long_runs_of_one_base_and_empty_input_are_supported() {
        let records = vec![vec![b'A'; 5000], b"ACGTN".repeat(300), Vec::new()];
        let expected = table(&counted(&records, 21, StrandMode::Canonical));
        let mut tsv = Vec::new();
        binned(&records, 21, StrandMode::Canonical, 4096)
            .write_tsv(&mut tsv)
            .unwrap();
        assert_eq!(table_of(&tsv), expected);
        let mut tsv = Vec::new();
        let empty = binned([b""; 0], 21, StrandMode::Canonical, 4096);
        assert_eq!((empty.kmers(), empty.temporary_bytes()), (0, 0));
        assert_eq!(empty.write_tsv(&mut tsv).unwrap().entries, 0);
        assert!(tsv.is_empty());
    }

    #[test]
    fn repeated_reads_are_merged_and_counted_with_their_copies() {
        // Hundreds of copies of a few reads, in both orientations and cut at
        // different places: more copies than one update can carry.
        let reads: Vec<_> = (0..4).map(|seed| sequence(120, 97, 900 + seed)).collect();
        let mut records = Vec::new();
        for copy in 0..300 {
            let read = &reads[copy % reads.len()];
            records.push(read[copy % 7..].to_vec());
            records.push(reverse_complement(&read[..read.len() - copy % 5]));
        }
        for k in [9, 33, 100] {
            let expected = table(&counted(&records, k, StrandMode::Canonical));
            assert!(expected.values().any(|&count| count > 127));
            for memory in [1 << 30, 4096] {
                let mut tsv = Vec::new();
                binned(&records, k, StrandMode::Canonical, memory)
                    .write_tsv(&mut tsv)
                    .unwrap();
                assert_eq!(table_of(&tsv), expected, "k={k} memory={memory}");
            }
        }
    }

    #[test]
    fn ordered_output_is_the_same_for_any_number_of_threads() {
        let records: Vec<_> = (0..60)
            .map(|seed| sequence(3000, 97, 40 + seed as u64))
            .collect();
        let expected = table(&counted(&records, 31, StrandMode::Canonical));
        let mut outputs = Vec::new();
        for threads in [1, 2, 7] {
            let mut database = Vec::new();
            binned(&records, 31, StrandMode::Canonical, 1 << 30)
                .with_threads(threads)
                .ordered(true)
                .write_binary(&mut database)
                .unwrap();
            outputs.push(database);
        }
        assert!(outputs.iter().all(|output| *output == outputs[0]));
        let loaded = Counter::read_binary(outputs[0].as_slice()).unwrap();
        assert_eq!(table(&loaded), expected);
    }

    #[test]
    fn a_failing_writer_ends_the_count_in_any_order() {
        struct Full(usize);
        impl Write for Full {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                self.0 = self
                    .0
                    .checked_sub(bytes.len())
                    .ok_or_else(|| io::Error::other("disk full"))?;
                Ok(bytes.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let records: Vec<_> = (0..60).map(|seed| sequence(3000, 97, 70 + seed)).collect();
        for ordered in [false, true] {
            let error = binned(&records, 31, StrandMode::Canonical, 1 << 30)
                .ordered(ordered)
                .write_tsv(Full(100_000))
                .unwrap_err();
            assert_eq!(error.to_string(), "disk full");
        }
    }

    #[test]
    fn rejects_unsupported_k() {
        let directory = std::env::temp_dir();
        for k in [0, MAX_K + 1] {
            assert!(DiskCounter::new(k, StrandMode::Canonical, 2, 1 << 20, &directory).is_err());
        }
    }
}
