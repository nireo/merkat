//! Counting on several threads. Batches of sequence go to workers, which split
//! them into bins for k <= 256 (see `crate::disk`), counted into tables when
//! the input has ended, and for longer k buffer updates to exclusively owned
//! byte-string maps: partition locks are acquired once per batch, never once
//! per k-mer.

use crossbeam_channel as channel;
use std::hash::BuildHasher;
use std::path::Path;
#[cfg(any(unix, windows))]
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use crate::disk::Bins;
#[cfg(any(unix, windows))]
use crate::pargz;
#[cfg(any(unix, windows))]
use crate::plain::{Parser, Part};
use crate::{ByteCounts, ByteMap, Counter, Counts, Error, MAX_WIDE_K, StrandMode, add_delta, lock, visit_bytes};

/// Bases of a batch, once there have been a few: the first ones are smaller.
/// Tests have smaller batches, so that many take less input.
const BATCH_BASES: usize = if cfg!(test) { 64 * 1024 } else { 1024 * 1024 };
const INITIAL_BATCH_BASES: usize = BATCH_BASES / 16;
const BYTE_UPDATE_BYTES: usize = 256 * 1024;
/// What a thread that decompresses has in memory, with the chunks that wait
/// for it or for the reader (see `crate::pargz`).
const DECODER_BYTES: u64 = 24 << 20;

#[derive(Default)]
struct Batch {
    bases: Vec<u8>,
    ends: Vec<usize>,
    /// The sample that all of it is of.
    sample: u32,
}

impl Batch {
    fn records(&self) -> impl Iterator<Item = &[u8]> {
        let mut start = 0;
        self.ends.iter().map(move |&end| {
            let record = &self.bases[start..end];
            start = end;
            record
        })
    }

    fn clear(&mut self) {
        self.bases.clear();
        self.ends.clear();
    }
}

/// What became of a chunk.
#[cfg(any(unix, windows))]
pub(crate) enum Parsed {
    /// So many records of it were counted.
    Records(u64),
    /// It is not of records of four lines (wrapped or malformed FASTQ), and
    /// nothing in this range of it was counted.
    Rejected(Vec<u8>, std::ops::Range<usize>),
}

#[cfg(any(unix, windows))]
#[derive(Default)]
struct TrackerState {
    pending: usize,
    /// Of every chunk, in the order of the file.
    parsed: Vec<Parsed>,
}

/// Tracks decoded FASTQ chunks parsed and counted directly on worker threads.
#[cfg(any(unix, windows))]
pub(crate) struct ChunkTracker {
    pub(crate) records: AtomicU64,
    pub(crate) bases: AtomicU64,
    pub(crate) aborted: AtomicBool,
    state: Mutex<TrackerState>,
    done: Condvar,
}

#[cfg(any(unix, windows))]
impl ChunkTracker {
    pub(crate) fn new() -> Arc<Self> {
        Arc::new(Self {
            records: AtomicU64::new(0),
            bases: AtomicU64::new(0),
            aborted: AtomicBool::new(false),
            state: Mutex::default(),
            done: Condvar::new(),
        })
    }

    /// Expect another chunk, and return its number.
    fn add_pending(&self) -> usize {
        let mut state = lock(&self.state);
        state.pending += 1;
        state.parsed.push(Parsed::Records(0));
        state.parsed.len() - 1
    }

    /// Bound in-flight `FastqChunk` memory by waiting until fewer than `limit`
    /// chunks for this file are pending on workers.
    pub(crate) fn wait_room(&self, limit: usize) {
        let mut state = lock(&self.state);
        while state.pending >= limit {
            state = self
                .done
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
        }
    }

    fn complete(&self, number: usize, parsed: Parsed) {
        let mut state = lock(&self.state);
        state.parsed[number] = parsed;
        state.pending -= 1;
        self.done.notify_all();
    }

    /// Wait until all submitted chunks have finished, and return what became
    /// of each.
    pub(crate) fn wait_all(&self) -> Vec<Parsed> {
        let mut state = lock(&self.state);
        while state.pending > 0 {
            state = self
                .done
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
        }
        std::mem::take(&mut state.parsed)
    }
}

/// A decoded FASTQ chunk aligned on record boundaries, parsed and counted
/// directly by a worker thread without copying sequences into a [`Batch`].
#[cfg(any(unix, windows))]
pub(crate) struct FastqChunk {
    bytes: Vec<u8>,
    start: usize,
    end: usize,
    sample: u32,
    recycler: pargz::Recycler,
    tracker: Arc<ChunkTracker>,
    /// Which chunk of the file it is.
    number: usize,
    parsed: Parsed,
}

#[cfg(any(unix, windows))]
impl FastqChunk {
    pub(crate) fn new(
        bytes: Vec<u8>,
        start: usize,
        end: usize,
        sample: u32,
        recycler: pargz::Recycler,
        tracker: Arc<ChunkTracker>,
    ) -> Self {
        Self {
            bytes,
            start,
            end,
            sample,
            recycler,
            number: tracker.add_pending(),
            tracker,
            parsed: Parsed::Records(0),
        }
    }

    fn reject(mut self) {
        self.tracker.aborted.store(true, Ordering::Relaxed);
        self.parsed = Parsed::Rejected(std::mem::take(&mut self.bytes), self.start..self.end);
    }

    fn finish(mut self, records: u64, bases: u64) {
        self.tracker.records.fetch_add(records, Ordering::Relaxed);
        self.tracker.bases.fetch_add(bases, Ordering::Relaxed);
        self.recycler.recycle(std::mem::take(&mut self.bytes));
        self.parsed = Parsed::Records(records);
    }
}

/// However it ends, also by a worker that fails, the reader is not to wait for
/// it any longer.
#[cfg(any(unix, windows))]
impl Drop for FastqChunk {
    fn drop(&mut self) {
        let parsed = std::mem::replace(&mut self.parsed, Parsed::Records(0));
        self.tracker.complete(self.number, parsed);
    }
}

/// What workers do next.
enum Work {
    Batch(Batch),
    /// Read some of a file of a sample, and count that.
    #[cfg(any(unix, windows))]
    Part(Part, u32),
    /// Parse a decoded FASTQ chunk directly on the worker and count it.
    #[cfg(any(unix, windows))]
    FastqChunk(FastqChunk),
}

// Keep unrelated partition locks off the same cache line.
#[repr(align(128))]
struct Shard<T>(Mutex<T>);

struct ByteShared {
    k: usize,
    strand: StrandMode,
    shards: Vec<Shard<ByteMap>>,
    hash: foldhash::fast::RandomState,
}

impl ByteShared {
    fn new(
        k: usize,
        strand: StrandMode,
        partitions: usize,
        capacity: usize,
    ) -> Result<Self, Error> {
        let mut shards = Vec::new();
        shards.try_reserve_exact(partitions)?;
        for index in 0..partitions {
            let mut map = ByteMap::default();
            map.try_reserve(capacity / partitions + usize::from(index < capacity % partitions))?;
            shards.push(Shard(Mutex::new(map)));
        }
        Ok(Self {
            k,
            strand,
            shards,
            hash: foldhash::fast::RandomState::default(),
        })
    }

    /// Apply each nonempty worker-local partition buffer to its shard.
    ///
    /// Different workers start at different partitions, and a partition held by
    /// another worker is skipped and revisited instead of waited on. Only when
    /// every remaining partition is busy does a worker block on one.
    fn apply(&self, buffers: &mut ByteUpdates, offset: usize) -> Result<(), Error> {
        let drain = |map: &mut ByteMap, updates: &mut Vec<(Vec<u8>, u64)>| {
            updates
                .drain(..)
                .try_for_each(|(key, delta)| add_delta(map, key, delta))
        };
        buffers.pending.clear();
        let mask = self.shards.len() - 1;
        buffers.pending.extend(
            (0..self.shards.len())
                .map(|step| (step + offset) & mask)
                .filter(|&index| !buffers.partitions[index].is_empty()),
        );
        while !buffers.pending.is_empty() {
            let before = buffers.pending.len();
            let mut result = Ok(());
            buffers.pending.retain(|&index| {
                if result.is_err() {
                    return true;
                }
                match self.shards[index].0.try_lock() {
                    Ok(mut table) => {
                        result = drain(&mut table, &mut buffers.partitions[index]);
                        false
                    }
                    Err(std::sync::TryLockError::WouldBlock) => true,
                    Err(std::sync::TryLockError::Poisoned(_)) => {
                        result = Err(Error::WorkerFailed);
                        true
                    }
                }
            });
            result?;
            if buffers.pending.len() == before {
                let index = buffers.pending.swap_remove(0);
                let mut table = self.shards[index]
                    .0
                    .lock()
                    .map_err(|_| Error::WorkerFailed)?;
                drain(&mut table, &mut buffers.partitions[index])?;
            }
        }
        buffers.buffered_bytes = 0;
        Ok(())
    }

    fn into_counts(self) -> Result<ByteCounts, Error> {
        let maps = self
            .shards
            .into_iter()
            .map(|shard| shard.0.into_inner().map_err(|_| Error::WorkerFailed))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(ByteCounts::from_maps(maps, self.hash))
    }
}

struct ByteUpdates {
    partitions: Vec<Vec<(Vec<u8>, u64)>>,
    // Reused list of nonempty partitions still waiting for their lock.
    pending: Vec<usize>,
    buffered_bytes: usize,
    #[cfg(test)]
    peak_buffered_bytes: usize,
}

impl ByteUpdates {
    fn new(partitions: usize) -> Self {
        Self {
            partitions: (0..partitions).map(|_| Vec::new()).collect(),
            pending: Vec::with_capacity(partitions),
            buffered_bytes: 0,
            #[cfg(test)]
            peak_buffered_bytes: 0,
        }
    }

    #[inline(always)]
    fn push(&mut self, hash: &foldhash::fast::RandomState, key: &[u8]) -> Result<(), Error> {
        let index = hash.hash_one(key) as usize & (self.partitions.len() - 1);
        let buffer = &mut self.partitions[index];
        if let Some((previous, delta)) = buffer.last_mut()
            && previous.as_slice() == key
        {
            *delta = delta.checked_add(1).ok_or(Error::CountOverflow)?;
        } else {
            buffer.push((key.to_vec(), 1));
            self.buffered_bytes = self
                .buffered_bytes
                .saturating_add(key.len())
                .saturating_add(std::mem::size_of::<(Vec<u8>, u64)>());
            #[cfg(test)]
            {
                self.peak_buffered_bytes = self.peak_buffered_bytes.max(self.buffered_bytes);
            }
        }
        Ok(())
    }
}

/// What workers count into, each with buffers of its own.
pub(crate) trait Backend: Send + Sync + 'static {
    type Buffers;

    fn buffers(&self) -> Result<Self::Buffers, Error>;

    /// Count the k-mers of a batch of `sample`, the `turn`-th or so. Samples
    /// are all 0 unless they are counted apart.
    fn count<'r>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        sample: u32,
        buffers: &mut Self::Buffers,
        turn: usize,
    ) -> Result<(), Error>;

    /// Hand over whatever a finishing worker still holds in `buffers`.
    fn flush(&self, _buffers: &mut Self::Buffers) -> Result<(), Error> {
        Ok(())
    }
}

/// K-mers of more than 256 bases are byte strings in maps that workers update
/// after every batch.
impl Backend for ByteShared {
    type Buffers = ByteUpdates;

    fn buffers(&self) -> Result<ByteUpdates, Error> {
        Ok(ByteUpdates::new(self.shards.len()))
    }

    fn count<'r>(
        &self,
        records: impl Iterator<Item = &'r [u8]>,
        _sample: u32,
        buffers: &mut ByteUpdates,
        turn: usize,
    ) -> Result<(), Error> {
        let (k, strand) = (self.k, self.strand);
        for record in records.filter(|record| record.len() >= k) {
            visit_bytes(record, k, strand, |key| {
                buffers.push(&self.hash, key)?;
                // Large exact keys must not accumulate for an entire
                // sequence batch. Limit owned key payload per worker,
                // allowing at most one key to cross the byte budget.
                if buffers.buffered_bytes >= BYTE_UPDATE_BYTES {
                    self.apply(buffers, turn)?;
                }
                Ok(())
            })?;
        }
        self.apply(buffers, turn)
    }
}

/// Wall-clock phases measured from construction to completion, excluding output.
#[derive(Debug, Clone, Copy)]
pub struct ParallelStats {
    /// Input submission and extraction, including waiting for workers, and for
    /// k > 256 counting.
    pub counting: Duration,
    /// Counting bins (k <= 256).
    pub finishing: Duration,
}

/// Coordinates counting workers stealing gzip decode/resolve jobs from active
/// [`pargz::ParallelDecoder`] instances whenever the counting queue is empty.
#[cfg(any(unix, windows))]
pub(crate) struct DecodeHub {
    wakeup: Arc<pargz::Wakeup>,
    helpers: Mutex<Vec<pargz::Helper>>,
    active: AtomicUsize,
    /// Whether a worker failed. Changed only with `helpers` locked.
    closed: AtomicBool,
}

#[cfg(any(unix, windows))]
impl DecodeHub {
    fn new() -> Arc<Self> {
        Arc::new(Self {
            wakeup: Arc::new(pargz::Wakeup::new()),
            helpers: Mutex::new(Vec::new()),
            active: AtomicUsize::new(0),
            closed: AtomicBool::new(false),
        })
    }

    pub(crate) fn wakeup(&self) -> Arc<pargz::Wakeup> {
        Arc::clone(&self.wakeup)
    }

    fn has_helpers(&self) -> bool {
        self.active.load(Ordering::Acquire) > 0
    }

    pub(crate) fn register(self: &Arc<Self>, helper: pargz::Helper) -> HelperGuard {
        let id = helper.id();
        let mut helpers = lock(&self.helpers);
        if self.closed.load(Ordering::Relaxed) {
            helper.close();
        }
        helpers.push(helper);
        drop(helpers);
        self.active.fetch_add(1, Ordering::Release);
        self.wakeup.notify_all();
        HelperGuard {
            hub: Arc::clone(self),
            id,
        }
    }

    /// Fail the decoders that there are and will be: workers that are to decode
    /// may all have stopped.
    fn close(&self) {
        let helpers = lock(&self.helpers);
        self.closed.store(true, Ordering::Relaxed);
        helpers.iter().for_each(pargz::Helper::close);
    }

    fn steal(&self, scratch: &mut pargz::DecodeScratch, cursor: &mut usize) -> bool {
        let helpers: Vec<pargz::Helper> = lock(&self.helpers).clone();
        let len = helpers.len();
        if len == 0 {
            return false;
        }
        let start = *cursor % len;
        *cursor = cursor.wrapping_add(1);
        for offset in 0..len {
            if helpers[(start + offset) % len].step(scratch) {
                return true;
            }
        }
        false
    }
}

/// Unregisters a cooperative `pargz` decoder helper when dropped.
#[cfg(any(unix, windows))]
pub(crate) struct HelperGuard {
    hub: Arc<DecodeHub>,
    id: u64,
}

#[cfg(any(unix, windows))]
impl Drop for HelperGuard {
    fn drop(&mut self) {
        let mut helpers = lock(&self.hub.helpers);
        let before = helpers.len();
        helpers.retain(|helper| helper.id() != self.id);
        let removed = before - helpers.len();
        drop(helpers);
        if removed > 0 {
            self.hub.active.fetch_sub(removed, Ordering::Release);
            self.hub.wakeup.notify_all();
        }
    }
}

/// Threads that count batches of sequence. Drop closes and joins them.
pub(crate) struct Workers<B: Backend> {
    sender: Option<channel::Sender<Work>>,
    recycled: channel::Receiver<Batch>,
    handles: Vec<JoinHandle<Result<(), Error>>>,
    failure: Arc<Mutex<Option<Error>>>,
    shared: Option<Arc<B>>,
    #[cfg(any(unix, windows))]
    hub: Arc<DecodeHub>,
    pub(crate) k: usize,
    pub(crate) threads: usize,
    /// Threads that decompress gzip files, between the files read at once.
    decoders: usize,
}

impl<B: Backend> Workers<B> {
    /// Start `threads` workers that count k-mers of `k` bases into `shared`.
    pub(crate) fn start(k: usize, threads: usize, shared: B) -> Result<Self, Error> {
        let queued = threads
            .checked_mul(2)
            .filter(|&n| n > 0)
            .ok_or(Error::InvalidThreads)?;
        let shared = Arc::new(shared);
        let mut handles = Vec::new();
        handles.try_reserve(threads)?;
        let (sender, receiver) = channel::bounded::<Work>(queued);
        let (recycle, recycled) = channel::unbounded();
        #[cfg(any(unix, windows))]
        let hub = DecodeHub::new();
        let mut workers = Self {
            sender: Some(sender),
            recycled,
            handles,
            failure: Arc::default(),
            shared: Some(Arc::clone(&shared)),
            #[cfg(any(unix, windows))]
            hub: Arc::clone(&hub),
            k,
            threads,
            // Cooperative workers share gzip decoding and counting dynamically,
            // so up to `threads` workers can contribute to decoding.
            decoders: threads,
        };
        for index in 0..threads {
            let (shared, failure) = (Arc::clone(&shared), Arc::clone(&workers.failure));
            let (receiver, recycle) = (receiver.clone(), recycle.clone());
            let unfinished = receiver.clone();
            #[cfg(any(unix, windows))]
            let (hub, failed_hub) = (Arc::clone(&hub), Arc::clone(&hub));
            let work = move || {
                let mut buffers = shared.buffers()?;
                let mut turn = index;
                #[cfg(any(unix, windows))]
                let mut parser = Parser::default();
                #[cfg(any(unix, windows))]
                let mut fastq_spans: Vec<(usize, usize)> = Vec::new();
                #[cfg(any(unix, windows))]
                let mut expected_len: usize = 0;
                #[cfg(any(unix, windows))]
                let mut decode_scratch: Option<pargz::DecodeScratch> = None;
                #[cfg(any(unix, windows))]
                let mut steal_cursor = index;
                let mut handle_work = |work: Work| -> Result<bool, Error> {
                    if let Some(error) = *failure.lock().map_err(|_| Error::WorkerFailed)? {
                        return Err(error);
                    }
                    match work {
                        Work::Batch(mut batch) => {
                            shared.count(batch.records(), batch.sample, &mut buffers, turn)?;
                            batch.clear();
                            if recycle.send(batch).is_err() {
                                return Ok(false);
                            }
                        }
                        #[cfg(any(unix, windows))]
                        Work::Part(part, sample) => {
                            if let Some(records) = part.parse(&mut parser) {
                                shared.count(records, sample, &mut buffers, turn)?;
                            }
                        }
                        #[cfg(any(unix, windows))]
                        Work::FastqChunk(chunk) => {
                            if chunk.tracker.aborted.load(Ordering::Relaxed) {
                                chunk.reject();
                            } else if let Some((records, bases)) = crate::input::parse_fastq_spans(
                                &chunk.bytes[chunk.start..chunk.end],
                                chunk.start,
                                &mut fastq_spans,
                                &mut expected_len,
                            ) {
                                let bytes = &chunk.bytes;
                                let seqs = fastq_spans.iter().map(|&(s, e)| &bytes[s..e]);
                                shared.count(seqs, chunk.sample, &mut buffers, turn)?;
                                chunk.finish(records, bases);
                            } else {
                                chunk.reject();
                            }
                        }
                    }
                    turn = turn.wrapping_add(1);
                    Ok(true)
                };
                #[cfg(any(unix, windows))]
                loop {
                    match receiver.try_recv() {
                        Ok(work) => {
                            if !handle_work(work)? {
                                break;
                            }
                            continue;
                        }
                        Err(channel::TryRecvError::Disconnected) => break,
                        Err(channel::TryRecvError::Empty) => {}
                    }
                    let seen = hub.wakeup.snapshot();
                    match receiver.try_recv() {
                        Ok(work) => {
                            if !handle_work(work)? {
                                break;
                            }
                            continue;
                        }
                        Err(channel::TryRecvError::Disconnected) => break,
                        Err(channel::TryRecvError::Empty) => {}
                    }
                    if hub.has_helpers()
                        && hub.steal(
                            decode_scratch.get_or_insert_with(pargz::DecodeScratch::new),
                            &mut steal_cursor,
                        )
                    {
                        continue;
                    }
                    hub.wakeup.wait(seen);
                }
                #[cfg(not(any(unix, windows)))]
                while let Ok(work) = receiver.recv() {
                    if !handle_work(work)? {
                        break;
                    }
                }
                shared.flush(&mut buffers)
            };
            let failure = Arc::clone(&workers.failure);
            let worker = thread::Builder::new()
                .name(format!("count-{index}"))
                .spawn(move || {
                    // Turn panics into a shared failure, so that others stop.
                    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(work))
                        .unwrap_or(Err(Error::WorkerFailed));
                    if let Err(error) = result {
                        lock(&failure).get_or_insert(error);
                        #[cfg(any(unix, windows))]
                        failed_hub.close();
                        // Producers may wait for room in the queue, or for
                        // what is in it, which tells them when it is dropped.
                        unfinished.iter().for_each(drop);
                    }
                    result
                })
                .map_err(|_| Error::WorkerFailed)?;
            workers.handles.push(worker);
        }
        Ok(workers)
    }

    /// Let decoders work on no more than `bytes` bytes.
    pub(crate) fn decoding_within(mut self, bytes: u64) -> Self {
        let most = usize::try_from(bytes / DECODER_BYTES).unwrap_or(usize::MAX);
        self.decoders = most.clamp(1, self.decoders);
        self
    }

    /// A producer, which must be gone before [`Self::join`].
    fn producer<'a>(&self) -> ParallelInput<'a> {
        let sender = self.sender.clone().expect("workers are still receiving");
        ParallelInput {
            warm_batches: sender.capacity().unwrap_or(0),
            sender,
            recycled: self.recycled.clone(),
            failure: Arc::clone(&self.failure),
            #[cfg(any(unix, windows))]
            hub: Arc::clone(&self.hub),
            batch: self.recycled.try_recv().unwrap_or_default(),
            record_start: None,
            continuation: Vec::new(),
            batch_bases: INITIAL_BATCH_BASES,
            k: self.k,
            threads: self.threads,
            decoders: self.decoders,
            sample: 0,
            _counter: std::marker::PhantomData,
        }
    }

    /// Create an independent producer; see [`ParallelCounter::input`].
    pub(crate) fn input(&self) -> ParallelInput<'_> {
        self.producer()
    }

    /// Wait for the workers to count all that was submitted.
    pub(crate) fn join(mut self) -> Result<B, Error> {
        self.sender.take();
        #[cfg(any(unix, windows))]
        self.hub.wakeup.notify_all();
        while let Some(worker) = self.handles.pop() {
            worker.join().map_err(|_| Error::WorkerFailed)??;
        }
        #[cfg(any(unix, windows))]
        pargz::release_memory();
        let shared = self.shared.take().and_then(Arc::into_inner);
        shared.ok_or(Error::WorkerFailed)
    }
}

impl<B: Backend> Drop for Workers<B> {
    fn drop(&mut self) {
        self.sender.take();
        #[cfg(any(unix, windows))]
        self.hub.wakeup.notify_all();
        for worker in self.handles.drain(..) {
            let _ = worker.join();
        }
    }
}

/// The methods of a counter with an `input` of producers that read files, whose
/// errors `why` may know more of.
macro_rules! add_files {
    ($($why:ident)?) => {
        /// Stream FASTA, FASTQ or BAM records from `reader`, auto-detecting gzip
        /// compression from content, and submit them to this counter's workers.
        pub fn add_reader(
            &self,
            reader: impl std::io::Read + Send + 'static,
        ) -> std::io::Result<crate::InputStats> {
            let mut stream = crate::input::Stream::parallel(self.input());
            let read = stream.add_reader(reader).and_then(|()| stream.finish());
            $(let read = read.map_err(|error| self.$why(error));)?
            read
        }

        /// Stream FASTA, FASTQ or BAM records from the file at `path`, detecting
        /// gzip compression from content, and submit them to this counter's
        /// workers.
        pub fn add_file(
            &self,
            path: impl AsRef<std::path::Path>,
        ) -> std::io::Result<crate::InputStats> {
            self.add_files(&[path.as_ref()], 1)
        }

        /// Stream FASTA, FASTQ or BAM records from `paths` using up to `readers`
        /// concurrent file-reading threads (when all paths are regular files),
        /// auto-detecting gzip compression from content.
        pub fn add_files<P: AsRef<std::path::Path> + Sync>(
            &self,
            paths: &[P],
            readers: usize,
        ) -> std::io::Result<crate::InputStats> {
            let read = crate::input::count_parallel_files(|| self.input(), paths, readers, None);
            $(let read = read.map_err(|error| self.$why(error));)?
            read
        }
    };
}
pub(crate) use add_files;

/// An exact streaming counter with parallel extraction and key-owned partitions.
///
/// Bounded reusable sequence batches preserve record boundaries and split long
/// records with k−1 context bases.
///
/// For k <= 256, workers split the input into bins (see `crate::disk`), which
/// are counted when it has ended, and the counts collected into tables, each
/// built at once at its final size. The bins take up to three eighths of the
/// machine's memory before a temporary file holds the rest.
///
/// For longer k, workers aggregate updates of byte strings into reusable local
/// buffers, one per map, and hand each buffer to its map after a batch;
/// updates never lock once per k-mer. Input buffering is bounded by worker
/// count and batch size; the distinct-key maps remain unbounded.
///
/// Count tables remain partitioned through finalization, iteration, and output.
/// Drop closes and joins workers.
pub struct ParallelCounter {
    /// What is submitted to the counter itself. (Before the workers, as they
    /// are joined once all producers are gone.)
    own: ParallelInput<'static>,
    workers: Counting,
    k: usize,
    strand: StrandMode,
    started: Instant,
}

enum Counting {
    /// k > 256.
    Bytes(Workers<ByteShared>),
    /// k <= 256: input is split into bins, counted at the end.
    Bins(Workers<Bins>),
}

impl ParallelCounter {
    /// Start `threads` workers. The caller submits input separately.
    pub fn new(k: usize, strand: StrandMode, threads: usize) -> Result<Self, Error> {
        Self::with_capacity(k, strand, threads, 0)
    }

    /// Divide a total distinct-key capacity hint between key partitions, for
    /// k > 256; shorter k-mers are counted in bins, and their tables made at
    /// the size they need. The hint is not a limit.
    pub fn with_capacity(
        k: usize,
        strand: StrandMode,
        threads: usize,
        capacity: usize,
    ) -> Result<Self, Error> {
        Self::start(k, strand, threads, capacity, &std::env::temp_dir())
    }

    /// The same, with any temporary file in `directory`.
    pub(crate) fn start(
        k: usize,
        strand: StrandMode,
        threads: usize,
        capacity: usize,
        directory: &Path,
    ) -> Result<Self, Error> {
        if k == 0 {
            return Err(Error::InvalidK);
        }
        let started = Instant::now();
        let (own, workers) = if k <= MAX_WIDE_K {
            let memory = crate::total_memory() / 4 * 3;
            let bins = Bins::new(k, strand, memory, directory, false)
                .map_err(|_| Error::TemporaryFile)?;
            let workers = bins.start(threads)?;
            (workers.producer(), Counting::Bins(workers))
        } else {
            // Enough that workers rarely find a partition busy, few enough to
            // keep per-worker buffers cache friendly.
            let partitions = (threads.min(32) * 32).next_power_of_two().clamp(16, 1024);
            let shared = ByteShared::new(k, strand, partitions, capacity)?;
            let workers = Workers::start(k, threads, shared)?;
            (workers.producer(), Counting::Bytes(workers))
        };
        Ok(Self {
            own,
            workers,
            k,
            strand,
            started,
        })
    }

    /// Submit a complete record. Worker errors may be reported by `finish`.
    pub fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.own.add_record(sequence)
    }

    /// Begin a new streaming record; see [`ParallelInput::start_record`].
    pub fn start_record(&mut self) {
        self.own.start_record();
    }

    /// Append a fragment of the current streaming record.
    pub fn add_sequence(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.own.add_sequence(sequence)
    }

    /// Create an independent input producer for a scoped reader thread.
    /// Producers share the bounded work queue and recycle pool. Their borrow
    /// prevents finishing the counter until every producer has been released.
    pub fn input(&self) -> ParallelInput<'_> {
        match &self.workers {
            Counting::Bytes(workers) => workers.input(),
            Counting::Bins(workers) => workers.input(),
        }
    }

    add_files!();

    /// Wait for counting and retain the final key partitions without reinsertion.
    pub fn finish(self) -> Result<Counter, Error> {
        self.finish_with_stats().map(|(counter, _)| counter)
    }

    /// Finish counting and report counting/finalization durations.
    pub fn finish_with_stats(self) -> Result<(Counter, ParallelStats), Error> {
        let Self {
            own,
            workers,
            k,
            strand,
            started,
        } = self;
        own.finish()?;
        let (counts, threads, counted) = match workers {
            Counting::Bytes(workers) => {
                let (threads, shared) = (workers.threads, workers.join()?);
                let counted = Instant::now();
                (Counts::Bytes(shared.into_counts()?), threads, counted)
            }
            Counting::Bins(workers) => {
                let (threads, bins) = (workers.threads, workers.join()?);
                let counted = Instant::now();
                let bins = bins.into_counts(strand, threads);
                let counts = match k {
                    ..=32 => Counts::Packed(bins.into_packed()?),
                    _ => Counts::Wide(bins.into_wide()?),
                };
                (counts, threads, counted)
            }
        };
        let stats = ParallelStats {
            counting: counted - started,
            finishing: counted.elapsed(),
        };
        Ok((Counter::from_counts(k, strand, counts, threads), stats))
    }
}

/// An independent, bounded-memory producer for a [`ParallelCounter`].
/// Call `finish` to submit its last partial batch and report submission errors.
/// Drop also attempts submission; worker errors remain visible on the counter.
/// With P simultaneous producers, each may retain a partial batch plus k−1
/// context bases in addition to the globally bounded work queue.
#[must_use = "finish the producer to report submission errors"]
pub struct ParallelInput<'a> {
    sender: channel::Sender<Work>,
    recycled: channel::Receiver<Batch>,
    failure: Arc<Mutex<Option<Error>>>,
    #[cfg(any(unix, windows))]
    hub: Arc<DecodeHub>,
    batch: Batch,
    record_start: Option<usize>,
    continuation: Vec<u8>,
    batch_bases: usize,
    warm_batches: usize,
    k: usize,
    threads: usize,
    decoders: usize,
    /// The sample that what is submitted is of.
    sample: u32,
    _counter: std::marker::PhantomData<&'a ()>,
}

impl ParallelInput<'_> {
    /// Threads that are to decompress gzip files.
    pub(crate) fn decoders(&self) -> usize {
        self.decoders
    }

    pub(crate) fn k(&self) -> usize {
        self.k
    }

    /// Threads that count.
    pub(crate) fn threads(&self) -> usize {
        self.threads
    }

    /// Submit what follows as of `sample`, starting with a new record.
    pub(crate) fn set_sample(&mut self, sample: u32) -> Result<(), Error> {
        self.start_record();
        if sample != self.sample {
            self.submit()?;
            self.sample = sample;
        }
        Ok(())
    }

    /// Shared hub for cooperatively stealing `pargz` decoding jobs on workers.
    #[cfg(any(unix, windows))]
    pub(crate) fn decode_hub(&self) -> Arc<DecodeHub> {
        Arc::clone(&self.hub)
    }

    /// Have a worker read, parse and count a part of a file.
    #[cfg(any(unix, windows))]
    pub(crate) fn submit_part(&self, part: Part) -> Result<(), Error> {
        self.send(Work::Part(part, self.sample))
    }

    /// Have a worker parse and count a decoded FASTQ chunk directly.
    #[cfg(any(unix, windows))]
    pub(crate) fn submit_fastq_chunk(
        &mut self,
        bytes: Vec<u8>,
        start: usize,
        end: usize,
        recycler: pargz::Recycler,
        tracker: Arc<ChunkTracker>,
    ) -> Result<(), Error> {
        self.start_record();
        let chunk = FastqChunk::new(bytes, start, end, self.sample, recycler, tracker);
        self.send(Work::FastqChunk(chunk))
    }

    /// Whether workers have enough to do for now.
    #[cfg(any(unix, windows))]
    pub(crate) fn is_full(&self) -> bool {
        self.sender.is_full()
    }

    /// Why workers stopped.
    pub(crate) fn failed(&self) -> Error {
        lock(&self.failure).unwrap_or(Error::WorkerFailed)
    }

    /// Fail if a worker has.
    pub(crate) fn check(&self) -> Result<(), Error> {
        lock(&self.failure).map_or(Ok(()), Err)
    }

    /// Queue work, unless a worker has failed.
    fn send(&self, work: Work) -> Result<(), Error> {
        self.check()?;
        self.sender.send(work).map_err(|_| self.failed())?;
        #[cfg(any(unix, windows))]
        self.hub.wakeup.notify_one();
        Ok(())
    }

    /// Submit an independent complete record; never joins adjacent calls.
    /// Worker errors may be reported by `finish`.
    pub fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.start_record();
        if sequence.len() < self.k {
            return Ok(());
        }
        self.add_sequence(sequence)?;
        self.start_record();
        Ok(())
    }

    /// Begin a new streaming record. Subsequent `add_sequence` fragments belong
    /// to this record until the next `start_record` or independent `add_record`.
    /// This resets context without flushing short records into separate batches.
    pub fn start_record(&mut self) {
        self.record_start = None;
        self.continuation.clear();
    }

    /// Append a sequence fragment to the current record, preserving windows
    /// across fragments. Data is copied directly into reusable worker batches;
    /// only k−1 context bases are copied again at batch boundaries.
    /// A new producer implicitly starts its first streaming record.
    pub fn add_sequence(&mut self, mut sequence: &[u8]) -> Result<(), Error> {
        while !sequence.is_empty() {
            let limit = self.batch_bases.saturating_add(self.k - 1);
            if self.record_start.is_none() {
                self.record_start = Some(self.batch.bases.len());
                self.batch.bases.extend_from_slice(&self.continuation);
                self.continuation.clear();
                self.batch.ends.push(self.batch.bases.len());
            }
            let take = sequence.len().min(limit - self.batch.bases.len());
            self.batch.bases.extend_from_slice(&sequence[..take]);
            *self.batch.ends.last_mut().unwrap() = self.batch.bases.len();
            sequence = &sequence[take..];
            if self.batch.bases.len() == limit {
                let start = self.record_start.unwrap();
                let keep = (self.k - 1).min(self.batch.bases.len() - start);
                let tail = self.batch.bases.len() - keep;
                self.continuation
                    .extend_from_slice(&self.batch.bases[tail..]);
                self.record_start = None;
                self.submit()?;
            }
        }
        Ok(())
    }

    /// Submit the last partial batch and release this producer.
    pub fn finish(mut self) -> Result<(), Error> {
        self.submit()
    }

    fn submit(&mut self) -> Result<(), Error> {
        if self.batch.ends.is_empty() {
            return Ok(());
        }
        let replacement = self.recycled.try_recv().unwrap_or_default();
        let mut batch = std::mem::replace(&mut self.batch, replacement);
        batch.sample = self.sample;
        self.send(Work::Batch(batch))?;
        // Fill the worker pool quickly on small inputs, then amortize routing
        // and synchronization with larger batches on sustained streams.
        if self.warm_batches > 0 {
            self.warm_batches -= 1;
        } else {
            self.batch_bases = (self.batch_bases * 2).min(BATCH_BASES);
        }
        Ok(())
    }
}

impl Drop for ParallelInput<'_> {
    fn drop(&mut self) {
        let _ = self.submit();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{TempDir, counted, gzip, random_of, table, table_of, written};
    use std::collections::BTreeMap;

    /// Fails, or panics, once it has been given so many batches.
    struct Failing {
        left: AtomicUsize,
        panics: bool,
    }

    impl Backend for Failing {
        type Buffers = ();

        fn buffers(&self) -> Result<(), Error> {
            Ok(())
        }

        fn count<'r>(
            &self,
            records: impl Iterator<Item = &'r [u8]>,
            _: u32,
            _: &mut (),
            _: usize,
        ) -> Result<(), Error> {
            records.for_each(drop);
            // Long enough for the queue to fill.
            std::thread::sleep(Duration::from_millis(3));
            if self.left.try_update(Ordering::Relaxed, Ordering::Relaxed, |n| n.checked_sub(1)).is_ok() {
                return Ok(());
            }
            assert!(!self.panics, "a worker that is to panic does");
            Err(Error::TemporaryFile)
        }
    }

    /// Readers wait for workers to take work, to decompress, and to parse parts
    /// of a file. None does for ever once those have failed.
    #[test]
    fn reading_ends_when_workers_fail() {
        let directory = TempDir::new();
        let (mut text, mut state) = (Vec::new(), 7);
        for number in 0..6_000 {
            text.extend_from_slice(format!("@{number}\n").as_bytes());
            text.extend_from_slice(&random_of(b"ACGT", 100, &mut state));
            text.extend_from_slice(b"\n+\n");
            text.extend_from_slice(&random_of(b"FFF:,#@+", 100, &mut state));
            text.push(b'\n');
        }
        let files = [directory.file("reads.fq", &text), directory.file("reads.fq.gz", &gzip(&text, 6))];
        let (done, waiting) = channel::bounded(0);
        // With as many threads as cores, only workers decompress.
        let all = crate::files::all_cores();
        std::thread::spawn(move || {
            for file in &files {
                for (threads, readers) in [(1, 1), (3, 2), (all, 1), (all, 2)] {
                    for (left, panics) in [(0, false), (1, false), (7, false), (30, false), (2, true)] {
                        let failing = Failing { left: AtomicUsize::new(left), panics };
                        let workers = Workers::start(31, threads, failing).unwrap();
                        let paths = vec![file; 12];
                        let read = crate::input::count_parallel_files(|| workers.input(), &paths, readers, None);
                        let error = read.map_err(|error| error.to_string()).err();
                        let error = error.or(workers.join().err().map(|error| error.to_string()));
                        done.send((error, panics)).unwrap();
                    }
                }
            }
        });
        for _ in 0..2 * 4 * 5 {
            let (error, panics) = waiting.recv_timeout(Duration::from_secs(60)).expect("waited for ever");
            let expected = if panics { Error::WorkerFailed } else { Error::TemporaryFile };
            assert_eq!(error, Some(expected.to_string()));
        }
    }

    #[test]
    fn byte_keys_flush_mid_record_with_a_fixed_payload_budget() {
        let mut state = 43_u64;
        let genome = random_of(b"ACGT", 4096, &mut state);
        let sequence = genome.repeat(16);
        let k = 300;
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let shared = ByteShared::new(k, strand, 32, 0).unwrap();
            let mut updates = shared.buffers().unwrap();
            shared.count([&sequence[..]].into_iter(), 0, &mut updates, 0).unwrap();
            assert!(updates.peak_buffered_bytes >= BYTE_UPDATE_BYTES);
            assert!(
                updates.peak_buffered_bytes
                    <= BYTE_UPDATE_BYTES + k + std::mem::size_of::<(Vec<u8>, u64)>()
            );
            assert_eq!(updates.buffered_bytes, 0);
            let counts = Counts::Bytes(shared.into_counts().unwrap());
            let result = Counter::from_counts(k, strand, counts, 1);
            let expected = counted([&sequence], k, strand);
            assert_eq!(table(&result), table(&expected), "k={k} {strand:?}");
        }
    }

    #[test]
    fn streaming_fragments_and_independent_producers_preserve_windows() {
        let mut long = b"acGTTGCAGATTCGAC".repeat(BATCH_BASES / 8 + 13);
        for index in [BATCH_BASES - 1, BATCH_BASES + 29, 2 * BATCH_BASES] {
            long[index] = b'N';
        }
        for k in [1, 33, 129, 257] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let expected = counted([&long[..], b"AC", b"GT", &long, b"ACGTTGCA"], k, strand);
                let parallel = ParallelCounter::new(k, strand, 3).unwrap();
                let long = &long;
                thread::scope(|scope| {
                    let mut first = parallel.input();
                    let mut second = parallel.input();
                    scope.spawn(|| {
                        // The first record is implicit; empty fragments preserve it.
                        let mut offset = 0;
                        for size in [1, 17, INITIAL_BATCH_BASES, BATCH_BASES + 31].into_iter().cycle() {
                            let end = (offset + size).min(long.len());
                            first.add_sequence(&long[offset..end]).unwrap();
                            first.add_sequence(b"").unwrap();
                            offset = end;
                            if offset == long.len() {
                                break;
                            }
                        }
                        first.start_record();
                        first.add_sequence(b"AC").unwrap();
                        first.start_record();
                        first.add_sequence(b"GT").unwrap();
                        first.finish().unwrap();
                    });
                    scope.spawn(move || {
                        second.add_record(long).unwrap();
                        second.add_record(b"ACGTTGCA").unwrap();
                        // Dropping a producer also submits its partial batch.
                    });
                });
                let result = parallel.finish().unwrap();
                assert_eq!(table(&result), table(&expected), "k={k} {strand:?}");
            }
        }
    }

    #[test]
    fn partitioned_results_support_mutation_merging_and_both_outputs() {
        for k in [1, 32, 33, 65, 129, 256, 257] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let record = b"acGTTGCAGATTCGAC".repeat(300);
                let mut parallel = ParallelCounter::new(k, strand, 3).unwrap();
                parallel.add_record(&record).unwrap();
                let mut result = parallel.finish().unwrap();
                // Packed keys partition internally; wider keys keep separate maps.
                assert!(match &result.counts {
                    Counts::Packed(counts) => counts.tables().len() > 1,
                    Counts::Wide(counts) => counts.table_count() > 1,
                    Counts::Bytes(counts) => counts.maps.len() > 1,
                });
                result.add_record(&record).unwrap();
                let mut other = ParallelCounter::new(k, strand, 2).unwrap();
                other.add_record(&record).unwrap();
                // Each result has a different partition count and hash seed.
                result.merge(other.finish().unwrap()).unwrap();
                let mut expected = Counter::new(k, strand).unwrap();
                for _ in 0..3 {
                    expected.add_record(&record).unwrap();
                }
                assert_eq!(table(&result), table(&expected));
                let binary = written(|out| result.write_binary(out));
                assert_eq!(
                    table(&Counter::read_binary(binary.as_slice()).unwrap()),
                    table(&expected)
                );
                let tsv = written(|out| result.write_tsv(out));
                let mut dumped = Vec::new();
                crate::database::DatabaseReader::new(binary.as_slice())
                    .unwrap()
                    .write_tsv(&mut dumped)
                    .unwrap();
                assert!(table_of(&tsv) == table_of(&dumped));
                let mut plain = Counter::new(k, strand).unwrap();
                plain.merge(result).unwrap();
                assert_eq!(table(&plain), table(&expected));

                let mut partitioned = ParallelCounter::new(k, strand, 2).unwrap();
                partitioned.add_record(&vec![b'A'; k]).unwrap();
                let mut partitioned = partitioned.finish().unwrap();
                partitioned.counts.set_counts(u64::MAX);
                let before = table(&partitioned);
                assert_eq!(
                    partitioned.add_record(&vec![b'A'; k]),
                    Err(Error::CountOverflow)
                );
                assert_eq!(table(&partitioned), before);
                let delta = counted([&vec![b'A'; k]], k, strand);
                assert_eq!(partitioned.merge(delta), Err(Error::CountOverflow));
                assert_eq!(table(&partitioned), before);
            }
        }
    }

    #[test]
    fn worker_overflow_releases_a_producer_blocked_on_a_full_queue() {
        let (send, receive) = std::sync::mpsc::channel();
        let handle = thread::spawn(move || {
            let k = MAX_WIDE_K + 1;
            let mut counter = ParallelCounter::new(k, StrandMode::Forward, 3).unwrap();
            let Counting::Bytes(workers) = &counter.workers else {
                unreachable!()
            };
            let shared = workers.shared.as_ref().unwrap();
            let key = vec![b'A'; k];
            let shard = shared.hash.hash_one(&key) as usize & (shared.shards.len() - 1);
            shared.shards[shard].0.lock().unwrap().insert(key, u64::MAX);
            let result = counter.add_record(&vec![b'A'; BATCH_BASES * 32]);
            let result = result.and_then(|()| counter.finish().map(|_| ()));
            send.send(result).unwrap();
        });
        assert_eq!(
            receive.recv_timeout(Duration::from_secs(10)).unwrap(),
            Err(Error::CountOverflow)
        );
        handle.join().unwrap();
    }

    #[test]
    fn binned_wide_counts_match_serial_counts() {
        // Enough distinct keys that every table gets many, with repeats so
        // that counts above one, and above what a slot holds, are made.
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let genome = random_of(b"ACGT", 150_000, &mut state);
        let mut sequence = genome.clone();
        sequence.extend_from_slice(&genome[..60_000]);
        sequence.extend_from_slice(&vec![b'A'; 5_000]);
        for k in [33, 129, 256] {
            for threads in [1, 4] {
                let mut parallel = ParallelCounter::new(k, StrandMode::Canonical, threads).unwrap();
                let mut serial = Counter::new(k, StrandMode::Canonical).unwrap();
                for record in sequence.chunks(70_001) {
                    parallel.add_record(record).unwrap();
                    serial.add_record(record).unwrap();
                }
                let parallel = parallel.finish().unwrap();
                assert_eq!(table(&parallel), table(&serial), "k={k} threads={threads}");
            }
        }
    }

    #[test]
    fn parallel_matches_serial_across_batches_records_and_representations() {
        let mut long = b"acGTTGCAGATTCGAC".repeat(BATCH_BASES / 16 + 16);
        for index in [BATCH_BASES - 1, BATCH_BASES, BATCH_BASES + 1] {
            long[index] = b'N';
        }
        let mut state = 42_u64;
        let random = random_of(b"ACGT", 4096, &mut state);
        let records = [
            b"AC".as_slice(),
            b"GT",
            b"",
            &long,
            b"ACGTNNacgt",
            &long,
            &random,
        ];
        for k in [1, 32, 33, 65, 257] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let serial = counted(records, k, strand);
                for threads in [1, 3] {
                    let mut parallel =
                        ParallelCounter::with_capacity(k, strand, threads, 7).unwrap();
                    for record in records {
                        parallel.add_record(record).unwrap();
                    }
                    assert_eq!(
                        table(&parallel.finish().unwrap()),
                        table(&serial),
                        "k={k}, strand={strand:?}, threads={threads}"
                    );
                }
            }
        }
    }

    #[test]
    fn tiny_records_long_k_and_empty_input_are_counted() {
        let mut parallel = ParallelCounter::new(3, StrandMode::Canonical, 2).unwrap();
        for _ in 0..100_000 {
            parallel.add_record(b"ACG").unwrap();
            parallel.add_record(b"CGT").unwrap();
            parallel.add_record(b"AC").unwrap();
        }
        assert_eq!(
            table(&parallel.finish().unwrap()),
            BTreeMap::from([(b"ACG".to_vec(), 200_000)])
        );

        // A k-mer longer than a batch overlaps the next one whole.
        let k = BATCH_BASES + 1;
        let mut parallel = ParallelCounter::new(k, StrandMode::Forward, 2).unwrap();
        parallel.add_record(&vec![b'A'; k + 1]).unwrap();
        assert_eq!(
            table(&parallel.finish().unwrap()),
            BTreeMap::from([(vec![b'A'; k], 2)])
        );
        assert!(
            ParallelCounter::new(31, StrandMode::Canonical, 3)
                .unwrap()
                .finish()
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn checked_merge_matches_serial_and_rejects_incompatible_counters() {
        for k in [1, 33, 129, 257] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let sequence = b"ACGTTGCAAGTC".repeat(20);
                let mut left = Counter::new(k, strand).unwrap();
                let mut right = Counter::new(k, strand).unwrap();
                let mut expected = Counter::new(k, strand).unwrap();
                for record in [sequence.as_slice(), &[b'A'; 100]] {
                    left.add_record(record).unwrap();
                    expected.add_record(record).unwrap();
                }
                right.add_record(&sequence).unwrap();
                expected.add_record(&sequence).unwrap();
                left.merge(right).unwrap();
                assert_eq!(table(&left), table(&expected));

                let mut overflowing = counted([&vec![b'A'; k]], k, strand);
                overflowing.counts.set_counts(u64::MAX);
                let before = table(&overflowing);
                let delta = counted([&vec![b'A'; k]], k, strand);
                assert_eq!(overflowing.merge(delta), Err(Error::CountOverflow));
                assert_eq!(table(&overflowing), before);
            }
        }
        let mut counter = Counter::new(3, StrandMode::Forward).unwrap();
        for (k, strand) in [(4, StrandMode::Forward), (3, StrandMode::Canonical)] {
            assert_eq!(
                counter.merge(Counter::new(k, strand).unwrap()),
                Err(Error::IncompatibleCounters)
            );
        }
    }

    #[test]
    fn validates_configuration_and_joins_workers_on_failure_or_drop() {
        assert!(matches!(
            ParallelCounter::new(0, StrandMode::Forward, 2),
            Err(Error::InvalidK)
        ));
        for threads in [0, usize::MAX] {
            assert!(matches!(
                ParallelCounter::new(3, StrandMode::Forward, threads),
                Err(Error::InvalidThreads)
            ));
        }
        let mut failed = ParallelCounter::new(3, StrandMode::Forward, 2).unwrap();
        let Counting::Bins(workers) = &mut failed.workers else {
            unreachable!()
        };
        workers.handles.push(thread::spawn(|| Err(Error::CountOverflow)));
        assert!(matches!(failed.finish(), Err(Error::CountOverflow)));

        let mut dropped = ParallelCounter::new(31, StrandMode::Canonical, 2).unwrap();
        dropped.add_record(&vec![b'A'; BATCH_BASES * 10]).unwrap();
        drop(dropped);

        let mut disconnected = ParallelCounter::new(31, StrandMode::Canonical, 2).unwrap();
        let (sender, receiver) = channel::bounded(1);
        drop(receiver);
        disconnected.own.sender = sender;
        assert_eq!(
            disconnected.add_record(&vec![b'A'; BATCH_BASES + 31]),
            Err(Error::WorkerFailed)
        );
    }
}
