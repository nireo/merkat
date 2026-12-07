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
//! K-mers of 33 to [`MAX_K`] bases go the same way, in records of more words,
//! and are counted as updates of several words each (see
//! `crate::sortcount::LongUpdates`); `long` writes them out.

mod long;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, Write};
#[cfg(not(unix))]
use std::io::{Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

use crate::convert::{KffFile, KmcWriter, Sections};
use crate::database::{Binning, DatabaseHeader, DatabaseWriter, Group, SectionWriter, Summary};
use crate::histogram::{Histogram, Tallies};
use crate::parallel::{ParallelCounter, ParallelInput};
use crate::sink::{Output, push_mixed_rows};
use crate::sortcount::{BinCounter, RECORD_SLACK, Updates};
use crate::sorted::{self, Sorter};
use crate::superkmer::{
    BINS, Cutter, MAX_K, MAX_RECORD, Scratch, max_record, record_bytes, record_room,
};
use crate::table::{Buckets, PackedCounts, TableSlots, key_bits};
use crate::{CountFilter, Error, StrandMode};

/// Largest block of one bin's records, the unit kept in memory or written.
const MAX_BLOCK: usize = 256 * 1024;
/// The smallest block: more than the longest record of k <= 32, and blocks of
/// longer k have room for one at least.
const MIN_BLOCK: usize = 64;
const _: () = assert!(MAX_RECORD <= MIN_BLOCK);
/// Bytes a worker collects for a bin before taking the bin's lock.
const LOCAL: usize = 1024;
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
        let with_path = |error: io::Error| {
            io::Error::new(error.kind(), format!("{}: {error}", directory.display()))
        };
        if !std::fs::metadata(directory).map_err(with_path)?.is_dir() {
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
        let _creating = self
            .creating
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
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
        std::os::unix::fs::FileExt::write_all_at(file, bytes, offset)?;
        #[cfg(not(unix))]
        {
            let _held = self
                .position
                .lock()
                .map_err(|_| io::Error::other("poisoned"))?;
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
            *buffer = Buckets::zeroed(bytes).map_err(io::Error::other)?;
        }
        self.read(&mut buffer[..written], offset)
    }

    pub(crate) fn read(&self, bytes: &mut [u8], offset: u64) -> io::Result<()> {
        let file = self.file()?;
        #[cfg(unix)]
        return std::os::unix::fs::FileExt::read_exact_at(file, bytes, offset);
        #[cfg(not(unix))]
        {
            let _held = self
                .position
                .lock()
                .map_err(|_| io::Error::other("poisoned"))?;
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
            .map_err(|error| {
                io::Error::new(error.kind(), format!("{}: {error}", path.display()))
            })?;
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
    kmers: u64,
    records: u64,
}

/// The first failure to write the temporary file, kept for its message.
type Failure = Arc<Mutex<Option<io::Error>>>;

/// Shared state of the splitting phase.
pub(crate) struct Bins {
    k: usize,
    cutter: Cutter,
    /// Memory to count within, about.
    memory: u64,
    /// Bytes in a full block.
    block: usize,
    /// Bytes of the longest record, and that writing one may take.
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
    /// An empty block to replace the next one this worker fills.
    spare: Block,
}

impl Bins {
    /// For `k` from 1 to [`MAX_K`], counted within about `memory` bytes, with
    /// a temporary file in `directory` if that is too little.
    pub(crate) fn new(
        k: usize,
        strand: StrandMode,
        memory: u64,
        directory: &Path,
    ) -> io::Result<Self> {
        // Half the memory may hold bins; a quarter of that, their open blocks.
        let blocks = usize::try_from(memory / 2).unwrap_or(usize::MAX);
        let block = (blocks / BINS / 4).clamp(MIN_BLOCK.max(max_record(k)), MAX_BLOCK);
        Ok(Self {
            k,
            cutter: Cutter::new(k, strand == StrandMode::Canonical),
            memory,
            block,
            longest: max_record(k),
            room: record_room(k),
            limit: blocks.saturating_sub(BINS * block),
            held: AtomicUsize::new(0),
            spill: Spill::create(directory)?,
            bins: (0..BINS).map(|_| Mutex::default()).collect(),
            failure: Failure::default(),
        })
    }

    pub(crate) fn memory(&self) -> u64 {
        self.memory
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
        }
    }

    /// Bytes a worker collects for a bin before handing them over.
    fn local_bytes(&self) -> usize {
        LOCAL.min(self.block)
    }

    pub(crate) fn buffers(&self) -> Result<BinBuffers, Error> {
        let stride = self.local_bytes() + self.room;
        Ok(BinBuffers {
            scratch: Scratch::new(),
            locals: Locals {
                records: Buckets::zeroed(BINS * stride)?,
                stride,
                local: vec![Local::default(); BINS],
                spare: Block::default(),
            },
        })
    }

    /// Cut each of `records` into super-k-mers and append them to their bins.
    pub(crate) fn split<'r>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        buffers: &mut BinBuffers,
    ) -> Result<(), Error> {
        match self.k {
            ..=32 => self.split_with::<false>(records, buffers),
            _ => self.split_with::<true>(records, buffers),
        }
    }

    /// [`Bins::split`], for k <= 32 or (if `LONG`) longer k.
    #[inline(always)]
    fn split_with<'r, const LONG: bool>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        buffers: &mut BinBuffers,
    ) -> Result<(), Error> {
        let (k, full) = (self.k, self.local_bytes());
        let longest = if LONG { self.longest } else { MAX_RECORD };
        let BinBuffers { scratch, locals } = buffers;
        for record in records {
            self.cutter.cut(record, scratch, |run| {
                let bytes = record_bytes(run.kmers, k);
                // SAFETY: there are `BINS` bins, each with `stride` bytes; a
                // record is added where those before it leave room for one
                // of any length.
                unsafe {
                    let local = locals.local.get_unchecked_mut(run.bin);
                    let end = run.bin * locals.stride + local.bytes as usize;
                    let at = locals.records.as_mut_ptr().add(end);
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
                let mut failure = self
                    .failure
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner());
                failure.get_or_insert(error);
                Err(Error::TemporaryFile)
            }
        }
    }

    /// Hand over everything a finishing worker still holds.
    pub(crate) fn flush(&self, buffers: &mut BinBuffers) -> Result<(), Error> {
        for bin in 0..BINS {
            if buffers.locals.local[bin].bytes > 0 {
                self.hand(&mut buffers.locals, bin)?;
            }
        }
        Ok(())
    }
}

struct BudgetState<U> {
    /// Bytes currently available for active and pooled updates. Grows as
    /// in-memory bin blocks are freed during pass 2.
    limit: u64,
    /// Bytes reserved by currently active workers.
    reserved: u64,
    /// Emptied updates awaiting reuse by the next worker. Keeping them in a
    /// shared pool prevents idle threads waiting for budget from holding onto
    /// grown allocations.
    pool: Vec<U>,
}

/// Memory for updates, and reusable updates (see [`BinCounter`]), shared by
/// the counting workers.
struct Budget<U> {
    max_limit: u64,
    state: Mutex<BudgetState<U>>,
    released: Condvar,
}

/// An active worker's leased updates and its reservation in [`Budget`].
struct Lease<'a, U: BinCounter> {
    budget: &'a Budget<U>,
    updates: Option<U>,
    reserved: u64,
}

impl<U: BinCounter> Budget<U> {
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
    ) -> io::Result<Lease<'_, U>> {
        let mut state = self
            .state
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        let mut can_free = true;
        let (reused, reserved) = loop {
            let total_pool: u64 = state.pool.iter().map(U::bytes).sum();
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
                state = self
                    .state
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner());
                continue;
            }
            if can_free {
                // Whether or not this frees anything, look again under the
                // lock: a worker may have released its updates meanwhile.
                drop(state);
                can_free = free()?;
                state = self
                    .state
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner());
                continue;
            }
            state = self
                .released
                .wait(state)
                .unwrap_or_else(|poison| poison.into_inner());
        };
        drop(state);
        let updates = match reused {
            Some(updates) => updates,
            None => U::new(k, canonical),
        };
        Ok(Lease {
            budget: self,
            updates: Some(updates),
            reserved,
        })
    }

    fn release_raw(&self, updates: Option<U>, reserved: u64, freed_bin_bytes: u64) {
        let mut evicted = None;
        {
            let mut state = self
                .state
                .lock()
                .unwrap_or_else(|poison| poison.into_inner());
            state.reserved = state.reserved.saturating_sub(reserved);
            state.limit = state
                .limit
                .saturating_add(freed_bin_bytes)
                .min(self.max_limit);
            if let Some(mut updates) = updates {
                updates.clear();
                let total_pool: u64 = state.pool.iter().map(U::bytes).sum();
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
        if freed_bin_bytes == 0 {
            return;
        }
        let mut state = self
            .state
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        state.limit = state
            .limit
            .saturating_add(freed_bin_bytes)
            .min(self.max_limit);
        self.released.notify_all();
    }
}

impl<U: BinCounter> Lease<'_, U> {
    fn updates(&mut self) -> &mut U {
        self.updates.as_mut().expect("active lease holds updates")
    }

    /// Return the updates to the pool (or drop them if over budget) and
    /// credit any freed in-memory bin bytes to the budget limit.
    fn release(mut self, freed_bin_bytes: u64) {
        let updates = self.updates.take();
        let reserved = std::mem::replace(&mut self.reserved, 0);
        self.budget.release_raw(updates, reserved, freed_bin_bytes);
    }
}

impl<U: BinCounter> Drop for Lease<'_, U> {
    fn drop(&mut self) {
        if self.reserved > 0 || self.updates.is_some() {
            let updates = self.updates.take();
            let reserved = std::mem::replace(&mut self.reserved, 0);
            self.budget.release_raw(updates, reserved, 0);
        }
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
    parallel: ParallelCounter,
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
        if !(1..=MAX_K).contains(&k) || threads == 0 {
            return Err(io::Error::other(if threads == 0 {
                Error::InvalidThreads
            } else {
                Error::InvalidK
            }));
        }
        let bins = Bins::new(k, strand, memory, directory)?;
        let failure = Arc::clone(&bins.failure);
        let parallel =
            ParallelCounter::with_bins(k, strand, threads, bins).map_err(io::Error::other)?;
        Ok(Self { parallel, failure })
    }

    /// Create an independent input producer; see [`ParallelCounter::input`].
    pub fn input(&self) -> ParallelInput<'_> {
        self.parallel.input()
    }

    /// Stream FASTA or FASTQ records from `reader`, auto-detecting gzip
    /// compression from content, and submit them for binning.
    pub fn add_reader(
        &self,
        reader: impl io::Read + Send + 'static,
    ) -> io::Result<crate::InputStats> {
        let mut stream = crate::input::Stream::parallel(self.input());
        stream.add_reader(reader)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from the file at `path`, auto-detecting
    /// gzip compression from content, and submit them for binning.
    pub fn add_file(&self, path: impl AsRef<Path>) -> io::Result<crate::InputStats> {
        let mut stream = crate::input::Stream::parallel(self.input());
        stream.add_file(path)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from `paths` using up to `readers`
    /// concurrent file-reading threads (when all paths are regular files),
    /// auto-detecting gzip compression from content.
    pub fn add_files<P: AsRef<Path> + Sync>(
        &self,
        paths: &[P],
        readers: usize,
    ) -> io::Result<crate::InputStats> {
        crate::input::count_parallel_files(|| self.input(), paths, readers, None)
    }

    /// Wait for all submitted input to be split into bins.
    pub fn finish(self) -> io::Result<DiskCounts> {
        let (strand, threads) = self.parallel.shape();
        match self.parallel.into_bins() {
            Ok(bins) => Ok(bins.into_counts(strand, threads)),
            Err(error) => Err(self
                .failure
                .lock()
                .unwrap_or_else(|poison| poison.into_inner())
                .take()
                .unwrap_or_else(|| io::Error::other(error))),
        }
    }
}

/// Input split into bins, ready to be counted and written out.
pub struct DiskCounts {
    k: usize,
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
        self.bins
            .iter()
            .map(|bin| bin.lock().map_or(0, |bin| bin.kmers))
            .sum()
    }

    /// Bytes written to the temporary file.
    pub fn temporary_bytes(&self) -> u64 {
        self.spill.end.load(Ordering::Relaxed)
    }

    /// Count every bin and return how many k-mers have which counts, without
    /// writing any.
    pub fn histogram(self) -> io::Result<Histogram> {
        if self.k > 32 {
            return long::histogram(self);
        }
        let tallies = Tallies::default();
        self.count::<Updates>(&mut io::sink(), 0, |_, updates, _| {
            tallies.with(|tally| updates.tally(tally))
        })?;
        Ok(tallies.finish())
    }

    /// Count every bin and write headerless `KMER<TAB>COUNT` rows, in
    /// unspecified order. Does not flush; failures may leave partial output.
    pub fn write_tsv(self, mut writer: impl Write) -> io::Result<Summary> {
        if self.k > 32 {
            return long::write_tsv(self, &mut writer);
        }
        let (k, filter) = (self.k, self.filter);
        if self.sorted {
            return self.count_sorted(&mut writer, sorted::tsv_rows(k));
        }
        let tallies = Tallies::default();
        self.count::<Updates>(&mut writer, 0, |_, updates, output| {
            let mixer = updates.mixer();
            tallies.with(|tally| {
                updates.drain(filter, Some(tally), |keys, counts| {
                    push_mixed_rows(keys, counts, k, mixer, output)
                })
            })
        })?;
        Ok(Summary::of(tallies.finish(), filter))
    }

    /// Count every bin and write a database (see [`crate::database`]). Does not
    /// flush; failures may leave partial output. Databases are in an order of
    /// their own, so this fails after [`DiskCounts::sorted`].
    pub fn write_binary(self, mut writer: impl Write) -> io::Result<Summary> {
        if self.sorted {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "databases are not sorted; dump them sorted instead",
            ));
        }
        if self.k > 32 {
            return long::write_binary(self, &mut writer);
        }
        let (filter, header) = (self.filter, self.database_header());
        let mut writer = DatabaseWriter::new(&mut writer, header)?;
        let tallies = Tallies::default();
        self.count::<Updates>(&mut writer, 0, |bin, updates, output| {
            let group = pass_group(&header, bin, updates.pass(), updates.group_bits())?;
            let mut tally = tallies.take();
            if filter.is_all() {
                // Encoding the counts comes by what there is to tally.
                let mut sections = SectionWriter::new(group, Some(tally));
                updates.drain(filter, None, |keys, counts| {
                    sections.add(keys, counts, &[], output)
                })?;
                let tally = sections.finish(output)?;
                tally.into_iter().for_each(|tally| tallies.put(tally));
            } else {
                let mut sections = SectionWriter::new(group, None);
                updates.drain(filter, Some(&mut tally), |keys, counts| {
                    sections.add(keys, counts, &[], output)
                })?;
                sections.finish(output)?;
                tallies.put(tally);
            }
            Ok(())
        })?;
        let summary = Summary::of(tallies.finish(), filter);
        writer.finish(&summary)?;
        Ok(summary)
    }

    /// The header of a database of what is counted, a bin after another.
    fn database_header(&self) -> DatabaseHeader {
        DatabaseHeader {
            k: self.k,
            strand: self.strand,
            binning: Binning::Minimizer,
            bins: BINS as u32,
        }
    }

    /// Count every bin and write a KMC database, of the first version, to its
    /// two files: that of prefixes (`.kmc_pre`) and that of suffixes
    /// (`.kmc_suf`). K-mers are sorted as [`DiskCounts::sorted`] sorts them.
    /// Counts above 4294967295, which KMC does not hold, are written as that.
    /// Does not flush; failures may leave partial output.
    pub fn write_kmc(self, mut prefixes: impl Write, mut suffixes: impl Write) -> io::Result<Summary> {
        if self.k > 32 {
            return long::write_kmc(self, &mut prefixes, &mut suffixes);
        }
        // Every k-mer of the input may be a distinct one, and of any count.
        let (k, kmers) = (self.k, self.kmers());
        let kmc = KmcWriter::new(k, self.strand, kmers, u64::MAX, self.filter, &mut suffixes)?;
        let summary = self.count_sorted(&mut suffixes, |entries, output| {
            kmc.encode(entries.map(|(key, count)| ([key], count)), output)
        })?;
        kmc.finish(&mut prefixes, &mut suffixes)?;
        Ok(summary)
    }

    /// Count every bin and write a KFF file, of sections of up to 65,536
    /// k-mers as they are counted, each sorted, which is what KMC needs of
    /// them. Counts above 4294967295 are written as that, as KMC does. Does
    /// not flush; failures may leave partial output.
    pub fn write_kff(self, mut writer: impl Write) -> io::Result<Summary> {
        /// Records of a section, at most.
        const SECTION: usize = 1 << 16;
        if self.k > 32 {
            return long::write_kff(self, &mut writer);
        }
        let (k, filter) = (self.k, self.filter);
        let sections = Sections::new(k, u64::from(u32::MAX), filter);
        let mut file = KffFile::new(&mut writer, self.strand, true, sections)?;
        let tallies = Tallies::default();
        // A section, of records of a k-mer and its count, sorted and written.
        let section = |records: &mut Vec<u64>, output: &mut Output<'_>| {
            sorted::sort_records(records, 2);
            sections.push(records, output.buffer());
            records.clear();
            output.added()
        };
        self.count::<Updates>(&mut file, 0, |_, updates, output| {
            let mixer = updates.mixer();
            let mut records = Vec::with_capacity(2 * SECTION);
            tallies.with(|tally| {
                updates.drain(filter, Some(tally), |keys, counts| {
                    for (&key, &count) in keys.iter().zip(counts) {
                        records.extend_from_slice(&[mixer.unmix(key), count]);
                        if records.len() == 2 * SECTION {
                            section(&mut records, output)?;
                        }
                    }
                    Ok(())
                })
            })?;
            match records.is_empty() {
                true => Ok(()),
                false => section(&mut records, output),
            }
        })?;
        file.finish()?;
        Ok(Summary::of(tallies.finish(), filter))
    }

    /// Count every bin into a sorter, then write its buckets, each as
    /// `encode` makes of its records.
    ///
    /// The sorter's records wait in memory if there is plenty, and otherwise
    /// in a second temporary file, 8 bytes per distinct k-mer; sorting them
    /// takes about half the memory limit.
    fn count_sorted(
        &self,
        writer: &mut dyn Write,
        encode: impl Fn(sorted::Sorted<'_>, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<Summary> {
        // Every k-mer of the input may be a distinct one. If they fit in half
        // the memory, with room for the sorter's buffers to grow, no file is
        // needed.
        let kmers = self.kmers();
        let in_memory = kmers.saturating_mul(16) <= self.memory / 2;
        let (sorter, reserved) = if in_memory {
            (
                Sorter::in_memory(key_bits(self.k), kmers),
                self.memory / 2,
            )
        } else {
            let sorter = Sorter::on_disk(
                key_bits(self.k),
                kmers,
                self.memory,
                self.threads,
                &self.spill.directory,
            )?;
            (sorter, self.memory / 8)
        };
        let tallies = Tallies::default();
        self.count::<Updates>(writer, reserved, |_, updates, _| {
            let mixer = updates.mixer();
            let mut batch = sorted::Batch::default();
            tallies.with(|tally| {
                updates.drain(self.filter, Some(tally), |keys, counts| {
                    keys.iter()
                        .zip(counts)
                        .try_for_each(|(&key, &count)| sorter.push(&mut batch, mixer.unmix(key), count))
                })
            })?;
            sorter.flush(&mut batch)
        })?;
        sorter.write(self.threads, writer, encode)?;
        Ok(Summary::of(tallies.finish(), self.filter))
    }

    /// Write the blocks still in memory of the last bin in order not yet
    /// taken to the temporary file, and give their memory to the updates.
    /// Returns false once no bin is left to spill.
    ///
    /// Blocks kept in memory spare the disk only while the updates have room:
    /// counting a large input needs every byte for updates, and a thread that
    /// would wait for memory does better to write blocks out than to idle.
    fn spill_held<U: BinCounter>(&self, progress: &Progress, budget: &Budget<U>) -> io::Result<bool> {
        while let Ok(spilled) =
            progress
                .spilled
                .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |spilled| {
                    (spilled < progress.order.len()).then_some(spilled + 1)
                })
        {
            let position = progress.order.len() - 1 - spilled;
            if position < progress.next.load(Ordering::Relaxed) {
                break;
            }
            let mut bin = self.bins[progress.order[position]]
                .lock()
                .map_err(|_| io::Error::other("poisoned"))?;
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

    /// Count every bin into tables in memory, from which counts can be looked
    /// up.
    ///
    /// A bin holds a few k-mers of every table, and adding them one bin at a
    /// time would miss the cache with each. They are collected by table first,
    /// as the slots they are going to be, and then each table is built at once.
    pub(crate) fn into_packed(self) -> Result<PackedCounts, Error> {
        debug_assert!(self.k <= 32, "only k <= 32 is counted into packed tables");
        let bits = crate::PACKED_PARTITION_BITS;
        let (mixer, layout, partitions) = PackedCounts::shape(self.k, bits);
        let slots: Vec<Mutex<TableSlots>> = (0..partitions).map(|_| Mutex::default()).collect();
        let failed = || io::Error::other(Error::WorkerFailed);
        let counted = self.count::<Updates>(&mut io::sink(), 0, |_, updates, _| {
            updates.drain(CountFilter::default(), None, |keys, counts| {
                // Keys ascend, so those of a table follow each other.
                let table_of = |key: u64| (key >> layout.remainder_bits) as usize;
                let mut rest = 0;
                while let Some(&first) = keys.get(rest) {
                    let table = table_of(first);
                    let end = rest + keys[rest..].partition_point(|&key| table_of(key) == table);
                    let mut slots = slots[table].lock().map_err(|_| failed())?;
                    slots
                        .extend(layout, &keys[rest..end], &counts[rest..end])
                        .map_err(io::Error::other)?;
                    rest = end;
                }
                Ok(())
            })
        });
        counted.map_err(|error| {
            let inner = error.get_ref().and_then(|error| error.downcast_ref());
            inner.copied().unwrap_or(Error::TemporaryFile)
        })?;
        // Every thread builds each `threads`-th table.
        let threads = self.threads.min(partitions);
        let mut built = std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads)
                .map(|first| {
                    let slots = &slots;
                    scope.spawn(move || {
                        (first..partitions)
                            .step_by(threads)
                            .map(|table| {
                                let mut slots =
                                    slots[table].lock().map_err(|_| Error::WorkerFailed)?;
                                std::mem::take(&mut *slots).build(layout, table, partitions)
                            })
                            .collect::<Result<Vec<_>, Error>>()
                    })
                })
                .collect();
            workers
                .into_iter()
                .map(|worker| Ok(worker.join().map_err(|_| Error::WorkerFailed)??.into_iter()))
                .collect::<Result<Vec<_>, Error>>()
        })?;
        let tables = (0..partitions)
            .map(|table| built[table % threads].next().ok_or(Error::WorkerFailed))
            .collect::<Result<_, _>>()?;
        Ok(PackedCounts::from_tables(mixer, layout, tables))
    }

    /// Count every bin into wide tables in memory (33 <= k <= 256), as
    /// [`Self::into_packed`] does for shorter k-mers.
    pub(crate) fn into_wide(self) -> Result<crate::WideCounts, Error> {
        long::into_wide(self)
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
    fn count<U: BinCounter>(
        &self,
        writer: &mut dyn Write,
        extra_reserved: u64,
        encode: impl Fn(usize, &mut U, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        // An eighth of the memory, between the threads, merges equal records.
        // The largest bin, counted first, sets how much of that is used.
        let largest = self
            .bins
            .iter()
            .map(|bin| bin.lock().map_or(0, |bin| bin.records))
            .max()
            .unwrap_or(0);
        let merger_bytes =
            (self.memory / 8 / self.threads as u64).min(U::merger_needed(largest).max(1));
        let repeats_bytes = merger_bytes * self.threads as u64;
        // Bounded output channel plus one in-flight buffer per worker.
        let output_bytes = (3 * self.threads * crate::OUTPUT_CHUNK) as u64;
        // Reserve headroom for allocator retention (e.g. pass-1 buffers) and
        // transient resize spikes, clamped so both small and large limits behave well.
        let headroom = (self.memory / 10).clamp(64 << 20, 256 << 20);
        let held_bytes: u64 = self
            .bins
            .iter()
            .map(|bin| {
                bin.lock()
                    .map_or(0, |bin| Self::bin_bytes(&bin))
            })
            .sum();
        let max_limit = self
            .memory
            .saturating_sub(repeats_bytes + output_bytes + headroom + extra_reserved)
            .max(self.memory * 3 / 8)
            .max(1);
        let initial_limit = max_limit
            .saturating_sub(held_bytes)
            .max(self.memory / 8)
            .min(max_limit)
            .max(1);
        let budget = Budget::<U>::new(initial_limit, max_limit);
        // The largest bins first, so that no large one is left for the end
        // while the other threads idle.
        let mut order: Vec<(u64, usize)> = self
            .bins
            .iter()
            .enumerate()
            .map(|(index, bin)| (bin.lock().map_or(0, |bin| bin.kmers), index))
            .collect();
        order.sort_unstable_by(|a, b| b.cmp(a));
        let progress = Progress {
            order: order.into_iter().map(|(_, index)| index).collect(),
            ..Progress::default()
        };
        let (sender, receiver) = crossbeam_channel::bounded::<BinChunk>(2 * self.threads);
        let (recycle, recycled) = crossbeam_channel::unbounded::<Vec<u8>>();
        std::thread::scope(|scope| {
            // Whatever happens, no thread must go on waiting for its turn.
            let _released = ReleaseTurns(&progress);
            for index in 0..self.threads {
                let (sender, recycled) = (sender.clone(), recycled.clone());
                let (budget, progress, encode) = (&budget, &progress, &encode);
                std::thread::Builder::new()
                    .name(format!("bin-{index}"))
                    .spawn_scoped(scope, move || {
                        let result = self.count_bins(
                            budget,
                            progress,
                            merger_bytes,
                            encode,
                            &sender,
                            &recycled,
                        );
                        if let Err(error) = result {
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
                    chunks.extend(chunk);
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
                        chunks.into_iter().try_for_each(&mut write)?;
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

    /// One counting thread: take bins until none are left.
    fn count_bins<U: BinCounter>(
        &self,
        budget: &Budget<U>,
        progress: &Progress,
        merger_bytes: u64,
        encode: &(impl Fn(usize, &mut U, &mut Output<'_>) -> io::Result<()> + Sync),
        sender: &crossbeam_channel::Sender<BinChunk>,
        recycled: &crossbeam_channel::Receiver<Vec<u8>>,
    ) -> io::Result<()> {
        let canonical = self.strand == StrandMode::Canonical;
        let mut merger = U::merger(merger_bytes, self.k);
        // Bins this thread still counts without merging; see below.
        let mut unmerged = 0;
        // Updates per k-mer of the last bin counted with merging, in 256ths.
        let mut share = 256;
        let mut block = Buckets::new();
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
            let bin = &self.bins[index];
            // Taking the bin frees its blocks once it has been counted.
            let bin = std::mem::take(&mut *bin.lock().map_err(|_| io::Error::other("poisoned"))?);
            let freed_bin_bytes = Self::bin_bytes(&bin);
            if bin.kmers == 0 {
                drop(bin);
                budget.credit_bin_bytes(freed_bin_bytes);
                buffer = output.finish()?;
                send(None)?;
                continue;
            }
            let bin_kmers = bin.kmers;
            let merging = unmerged == 0;
            // A bin has at most one update per k-mer. One too large for the
            // whole budget is counted in passes, each taking the k-mers whose
            // mixed key falls in one residue class.
            let passes = U::needed(bin_kmers).div_ceil(budget.max_limit);
            let updates_per_pass = bin_kmers.div_ceil(passes);
            let needed = U::needed(updates_per_pass);
            let mut lease = budget.acquire(self.k, canonical, needed, || {
                self.spill_held(progress, budget)
            })?;
            // Its blocks in the file are read while those in memory are counted.
            for &(offset, len) in &bin.written {
                self.spill.advise(offset, len);
            }
            let updates = lease.updates();
            // Merging leaves fewer. Expecting fewer makes fewer groups, which
            // is faster; if there are more after all, the groups overflow.
            let expected = if merging {
                (updates_per_pass * share / 256).max(updates_per_pass / 16)
            } else {
                updates_per_pass
            };
            for pass in 0..passes {
                updates.reserve(expected).map_err(io::Error::other)?;
                updates.set_pass(pass, passes);
                if merging {
                    U::reserve_merger(&mut merger, bin.records).map_err(io::Error::other)?;
                }
                let mut read = |block: &[u8]| {
                    if merging {
                        updates.merge_block(&mut merger, block)
                    } else {
                        updates.add_block(block)
                    }
                };
                for block in bin.held.iter().chain(std::iter::once(&bin.open)) {
                    read(block.with_slack())?;
                }
                for &(offset, len) in &bin.written {
                    let len = len as usize;
                    self.spill.read_block(&mut block, offset, len)?;
                    read(&block[..len + RECORD_SLACK])?;
                }
                if merging {
                    updates.finish_merging(&mut merger).map_err(io::Error::other)?;
                    share = (updates.added() * 288 / updates_per_pass / passes).clamp(16, 256);
                }
                encode(index, updates, &mut output)?;
            }
            buffer = output.finish()?;
            send(None)?;
            drop(bin);
            lease.release(freed_bin_bytes);
            progress.kmers.fetch_add(bin_kmers, Ordering::Relaxed);
            // Bins are alike: where few of a bin's records were copies,
            // merging costs more than it saves, so the next bins go without
            // it until one is tried again.
            if !merging {
                unmerged -= 1;
            } else if !U::merging_was_useful(&merger) {
                unmerged = UNMERGED;
            }
        }
    }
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
    kmers: AtomicU64,
    /// Where bins are written in order, the one being written.
    turn: Mutex<usize>,
    turned: Condvar,
}

impl Progress {
    /// Wait until no more than `ahead` bins are written before this one.
    fn wait_turn(&self, position: usize, ahead: usize) {
        let mut turn = self.turn.lock().unwrap_or_else(|poison| poison.into_inner());
        while position > turn.saturating_add(ahead) {
            turn = self
                .turned
                .wait(turn)
                .unwrap_or_else(|poison| poison.into_inner());
        }
    }

    fn next_turn(&self, position: usize) {
        *self.turn.lock().unwrap_or_else(|poison| poison.into_inner()) = position;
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
    use crate::Counter;
    use std::collections::BTreeMap;

    /// What there is to say of these k-mers, all of which are written.
    fn all_of(kmers: &BTreeMap<Vec<u8>, u64>) -> Summary {
        let rows = kmers.values().map(|&count| (count, 1));
        Summary::of(Histogram::from_rows(rows), CountFilter::default())
    }

    /// A deterministic pseudo-random sequence with repeats and invalid bases.
    fn sequence(length: usize, mut state: u64) -> Vec<u8> {
        let mut bases = Vec::with_capacity(length);
        while bases.len() < length {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let value = state >> 33;
            if value.is_multiple_of(97) {
                bases.push(b'N');
            } else if value.is_multiple_of(53) && bases.len() >= 40 {
                // Repeat an earlier stretch, so that k-mers recur.
                let from = (value as usize / 53) % (bases.len() - 39);
                bases.extend_from_within(from..from + 40);
            } else {
                bases.push(b"ACGTacgt"[(value % 8) as usize]);
            }
        }
        bases.truncate(length);
        bases
    }

    fn serial(records: &[Vec<u8>], k: usize, strand: StrandMode) -> BTreeMap<Vec<u8>, u64> {
        let mut counter = Counter::new(k, strand).unwrap();
        for record in records {
            counter.add_record(record).unwrap();
        }
        counter.counts().collect()
    }

    fn on_disk(records: &[Vec<u8>], k: usize, strand: StrandMode, memory: u64) -> DiskCounts {
        let counter = DiskCounter::new(k, strand, 3, memory, &std::env::temp_dir()).unwrap();
        let mut input = counter.input();
        for record in records {
            input.add_record(record).unwrap();
        }
        input.finish().unwrap();
        counter.finish().unwrap()
    }

    fn rows(tsv: &[u8]) -> BTreeMap<Vec<u8>, u64> {
        let mut rows = BTreeMap::new();
        for line in tsv
            .split(|&byte| byte == b'\n')
            .filter(|line| !line.is_empty())
        {
            let tab = line.iter().position(|&byte| byte == b'\t').unwrap();
            let count = std::str::from_utf8(&line[tab + 1..])
                .unwrap()
                .parse()
                .unwrap();
            assert!(
                rows.insert(line[..tab].to_vec(), count).is_none(),
                "duplicate key"
            );
        }
        rows
    }

    #[test]
    fn matches_serial_counts_for_every_k_and_both_strands() {
        let records: Vec<_> = (0..40)
            .map(|seed| sequence(50 + 37 * seed, seed as u64))
            .collect();
        for k in [1, 2, 5, 11, 21, 22, 31, 32, 33, 41, 63, 64, 65, 100, 128, 129, 160, 200, 256] {
            for strand in [StrandMode::Canonical, StrandMode::Forward] {
                let expected = serial(&records, k, strand);
                // Everything in memory; part in the file; all of it in the
                // file in tiny blocks, with several passes per bin.
                for memory in [1 << 30, 80 << 10, 4096] {
                    let counts = on_disk(&records, k, strand, memory);
                    let kmers = counts.kmers();
                    assert_eq!(kmers, expected.values().sum::<u64>(), "k={k}");
                    let mut tsv = Vec::new();
                    let summary = counts.write_tsv(&mut tsv).unwrap();
                    assert_eq!(rows(&tsv), expected, "k={k} {strand:?} memory={memory}");
                    assert_eq!(summary, all_of(&expected));
                    let counts = on_disk(&records, k, strand, memory);
                    assert_eq!(counts.histogram().unwrap(), summary.histogram);
                }
            }
        }
    }

    #[test]
    fn blocks_kept_in_memory_are_written_out_when_tables_need_the_room() {
        let records: Vec<_> = (0..8)
            .map(|seed| sequence(60_000, 100 + seed as u64))
            .collect();
        let k = 31;
        let expected = serial(&records, k, StrandMode::Canonical);
        let counts = on_disk(&records, k, StrandMode::Canonical, 512 << 10);
        let held: u64 = counts
            .bins
            .iter()
            .map(|bin| DiskCounts::bin_bytes(&bin.lock().unwrap()))
            .sum();
        assert!(held > 0, "the first phase kept no blocks in memory");
        let before = counts.temporary_bytes();
        let mut tsv = Vec::new();
        counts
            .count::<Updates>(&mut tsv, 0, |_, updates, output| {
                let mixer = updates.mixer();
                updates.drain(CountFilter::default(), None, |keys, counts| {
                    push_mixed_rows(keys, counts, k, mixer, output)
                })
            })
            .unwrap();
        assert!(
            counts.temporary_bytes() > before,
            "no blocks were written out while counting"
        );
        assert_eq!(rows(&tsv), expected);
    }

    #[test]
    fn sorted_output_is_in_kmer_order_whatever_the_memory() {
        let records: Vec<_> = (0..40)
            .map(|seed| sequence(50 + 37 * seed, 7 + seed as u64))
            .collect();
        for k in [1, 5, 21, 31, 32, 33, 64, 65, 129, 256] {
            for strand in [StrandMode::Canonical, StrandMode::Forward] {
                // A map lists its keys in order.
                let expected: Vec<(Vec<u8>, u64)> =
                    serial(&records, k, strand).into_iter().collect();
                // Buckets in memory, mostly in the file, and (with a limit
                // below any bucket) admitted one at a time.
                for memory in [1 << 30, 80 << 10, 4096] {
                    let mut tsv = Vec::new();
                    let summary = on_disk(&records, k, strand, memory)
                        .sorted(true)
                        .write_tsv(&mut tsv)
                        .unwrap();
                    assert_eq!(summary.entries, expected.len() as u64);
                    let rows: Vec<(Vec<u8>, u64)> = tsv
                        .split(|&byte| byte == b'\n')
                        .filter(|row| !row.is_empty())
                        .map(|row| {
                            let tab = row.iter().position(|&byte| byte == b'\t').unwrap();
                            let count = std::str::from_utf8(&row[tab + 1..]).unwrap();
                            (row[..tab].to_vec(), count.parse().unwrap())
                        })
                        .collect();
                    assert!(rows == expected, "k={k} {strand:?} memory={memory}");
                }
            }
        }
    }

    #[test]
    fn binary_output_is_a_complete_database() {
        let records: Vec<_> = (0..20).map(|seed| sequence(400, 100 + seed)).collect();
        for k in [31, 33, 64, 100, 128, 129, 200, 256] {
            for memory in [1 << 30, 4096] {
                let expected = serial(&records, k, StrandMode::Canonical);
                let mut database = Vec::new();
                let summary = on_disk(&records, k, StrandMode::Canonical, memory)
                    .write_binary(&mut database)
                    .unwrap();
                assert_eq!(summary, all_of(&expected));
                let loaded = Counter::read_binary(database.as_slice()).unwrap();
                assert!(loaded.counts().collect::<BTreeMap<_, _>>() == expected, "k={k}");
                // Every k-mer is found where it is looked for.
                let file = TemporaryFile::create(&std::env::temp_dir()).unwrap();
                (&*file).write_all(&database).unwrap();
                let opened = crate::Database::of_file(file.try_clone().unwrap()).unwrap();
                opened.verify().unwrap();
                let kmers: Vec<&[u8]> = expected.keys().map(Vec::as_slice).collect();
                let found = opened.get_many(kmers.iter().copied()).unwrap();
                assert!(found.iter().eq(expected.values()), "k={k} memory={memory}");
                for (kmer, &count) in expected.iter().take(50) {
                    assert_eq!(opened.get(kmer).unwrap(), count);
                }
                assert_eq!(opened.get(&vec![b'A'; k]).unwrap(), expected.get(&vec![b'A'; k]).copied().unwrap_or(0));
            }
        }
        // Databases are not sorted.
        let counts = on_disk(&records, 31, StrandMode::Canonical, 1 << 30);
        let error = counts.sorted(true).write_binary(Vec::new()).unwrap_err();
        assert!(error.to_string().contains("not sorted"), "{error}");
    }

    #[test]
    fn filters_leave_out_kmers_in_every_output_but_not_the_histogram() {
        let mut records: Vec<_> = (0..40)
            .map(|seed| sequence(50 + 37 * seed, 3 + seed as u64))
            .collect();
        // Some reads twice or three times, so that long k-mers recur too.
        records.extend_from_within(5..15);
        records.extend_from_within(10..13);
        for k in [21, 45, 150] {
        let all = serial(&records, k, StrandMode::Canonical);
        for filter in [
            CountFilter::at_least(2),
            CountFilter::at_least(3),
            CountFilter::between(1, 1),
            CountFilter::between(2, 3),
        ] {
            let expected: BTreeMap<_, _> = all
                .iter()
                .filter(|&(_, &count)| filter.matches(count))
                .map(|(key, &count)| (key.clone(), count))
                .collect();
            assert!(!expected.is_empty() && expected.len() < all.len());
            // A limit below any bin counts bins in several passes.
            for memory in [1 << 30, 4096] {
                for sorted in [false, true] {
                    let counts = || {
                        on_disk(&records, k, StrandMode::Canonical, memory)
                            .sorted(sorted)
                            .filter(filter)
                    };
                    let mut tsv = Vec::new();
                    let summary = counts().write_tsv(&mut tsv).unwrap();
                    assert_eq!(summary.entries, expected.len() as u64);
                    assert_eq!(summary.filter, filter);
                    assert_eq!(summary.histogram, all_of(&all).histogram);
                    assert!(
                        rows(&tsv) == expected,
                        "{filter:?} memory={memory} sorted={sorted}"
                    );

                    let mut database = Vec::new();
                    if sorted {
                        continue;
                    }
                    assert_eq!(counts().write_binary(&mut database).unwrap(), summary);
                    let loaded = Counter::read_binary(database.as_slice()).unwrap();
                    assert_eq!(loaded.counts().collect::<BTreeMap<_, _>>(), expected);
                }
            }
        }
        }
    }

    #[test]
    fn long_runs_of_one_base_and_empty_input_are_supported() {
        let records = vec![vec![b'A'; 5000], b"ACGTN".repeat(300), Vec::new()];
        let expected = serial(&records, 21, StrandMode::Canonical);
        let mut tsv = Vec::new();
        on_disk(&records, 21, StrandMode::Canonical, 4096)
            .write_tsv(&mut tsv)
            .unwrap();
        assert_eq!(rows(&tsv), expected);
        let mut tsv = Vec::new();
        let empty = on_disk(&[], 21, StrandMode::Canonical, 4096);
        assert_eq!((empty.kmers(), empty.temporary_bytes()), (0, 0));
        assert_eq!(empty.write_tsv(&mut tsv).unwrap().entries, 0);
        assert!(tsv.is_empty());
    }

    #[test]
    fn repeated_reads_are_merged_and_counted_with_their_copies() {
        // Hundreds of copies of a few reads, in both orientations and cut at
        // different places: more copies than one update can carry.
        let reads: Vec<_> = (0..4).map(|seed| sequence(120, 900 + seed)).collect();
        let complement = |read: &[u8]| -> Vec<u8> {
            let bases = read.iter().rev();
            bases
                .map(|&base| {
                    b"TGCAN"[b"ACGTN"
                        .iter()
                        .position(|&b| b == base.to_ascii_uppercase())
                        .unwrap()]
                })
                .collect()
        };
        let mut records = Vec::new();
        for copy in 0..300 {
            let read = &reads[copy % reads.len()];
            records.push(read[copy % 7..].to_vec());
            records.push(complement(&read[..read.len() - copy % 5]));
        }
        for k in [9, 31, 32, 33, 64, 96, 100] {
            let expected = serial(&records, k, StrandMode::Canonical);
            assert!(expected.values().any(|&count| count > 127));
            for memory in [1 << 30, 4096] {
                let mut tsv = Vec::new();
                on_disk(&records, k, StrandMode::Canonical, memory)
                    .write_tsv(&mut tsv)
                    .unwrap();
                assert_eq!(rows(&tsv), expected, "k={k} memory={memory}");
            }
        }
    }

    #[test]
    fn ordered_output_is_the_same_for_any_number_of_threads() {
        let records: Vec<_> = (0..60)
            .map(|seed| sequence(3000, 40 + seed as u64))
            .collect();
        let expected = serial(&records, 31, StrandMode::Canonical);
        let mut outputs = Vec::new();
        for threads in [1, 2, 7] {
            let mut database = Vec::new();
            on_disk(&records, 31, StrandMode::Canonical, 1 << 30)
                .with_threads(threads)
                .ordered(true)
                .write_binary(&mut database)
                .unwrap();
            outputs.push(database);
        }
        assert!(outputs.iter().all(|output| *output == outputs[0]));
        let loaded = Counter::read_binary(outputs[0].as_slice()).unwrap();
        assert_eq!(loaded.counts().collect::<BTreeMap<_, _>>(), expected);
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
        let records: Vec<_> = (0..60).map(|seed| sequence(3000, 70 + seed)).collect();
        for ordered in [false, true] {
            let error = on_disk(&records, 31, StrandMode::Canonical, 1 << 30)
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
