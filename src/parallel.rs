//! Counting on several threads. Batches of sequence go to workers, which split
//! them into bins for k <= 256 (see `crate::disk`), counted into tables when
//! the input has ended, and for longer k buffer updates to exclusively owned
//! byte-string maps: partition locks are acquired once per batch, never once
//! per k-mer.

use crossbeam_channel as channel;
use std::hash::BuildHasher;
use std::sync::{Arc, Mutex};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use crate::disk::{BinBuffers, Bins};
use crate::panel::{Panel, PanelBuffers};
use crate::{ByteCounts, ByteMap, Counter, Counts, Error, MAX_WIDE_K, StrandMode, add_delta, visit_bytes};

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

// Keep unrelated partition locks off the same cache line.
#[repr(align(128))]
struct Shard<T>(Mutex<T>);

struct ByteShared {
    shards: Vec<Shard<ByteMap>>,
    hash: foldhash::fast::RandomState,
}

impl ByteShared {
    fn new(partitions: usize, capacity: usize) -> Result<Self, Error> {
        let mut shards = Vec::new();
        shards
            .try_reserve_exact(partitions)
            .map_err(|_| Error::ReserveFailed)?;
        for index in 0..partitions {
            let mut map = ByteMap::default();
            map.try_reserve(capacity / partitions + usize::from(index < capacity % partitions))
                .map_err(|_| Error::ReserveFailed)?;
            shards.push(Shard(Mutex::new(map)));
        }
        Ok(Self {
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

enum SharedCounts {
    /// k > 256: byte strings in maps that workers update.
    Bytes(ByteShared),
    /// k <= 256: input is split into bins, counted at the end; see `crate::disk`.
    Bins(Bins),
    /// Only the k-mers of a panel are counted; see `crate::panel`.
    Panel(Panel),
}

enum Buffers {
    Bytes(ByteUpdates),
    Bins(BinBuffers),
    Panel(PanelBuffers),
}

impl SharedCounts {
    fn buffers(&self) -> Result<Buffers, Error> {
        Ok(match self {
            Self::Bytes(table) => Buffers::Bytes(ByteUpdates::new(table.shards.len())),
            Self::Bins(bins) => Buffers::Bins(bins.buffers()?),
            Self::Panel(panel) => Buffers::Panel(panel.buffers()),
        })
    }

    /// Hand over whatever a finishing worker still holds in `buffers`.
    fn flush(&self, buffers: &mut Buffers) -> Result<(), Error> {
        match (self, buffers) {
            (Self::Bins(bins), Buffers::Bins(buffers)) => bins.flush(buffers),
            (Self::Panel(panel), Buffers::Panel(buffers)) => panel.flush(buffers),
            // Counting workers submit their updates after every batch.
            _ => Ok(()),
        }
    }

    fn count(
        &self,
        batch: &Batch,
        buffers: &mut Buffers,
        k: usize,
        strand: StrandMode,
        offset: usize,
    ) -> Result<(), Error> {
        match (self, buffers) {
            (Self::Bytes(table), Buffers::Bytes(buffers)) => {
                for record in batch.records() {
                    if record.len() < k {
                        continue;
                    }
                    visit_bytes(record, k, strand, |key| {
                        buffers.push(&table.hash, key)?;
                        // Large exact keys must not accumulate for an entire
                        // sequence batch. Limit owned key payload per worker,
                        // allowing at most one key to cross the byte budget.
                        if buffers.buffered_bytes >= BYTE_UPDATE_BYTES {
                            table.apply(buffers, offset)?;
                        }
                        Ok(())
                    })?;
                }
                table.apply(buffers, offset)
            }
            (Self::Bins(bins), Buffers::Bins(buffers)) => bins.split(batch.records(), buffers),
            (Self::Panel(panel), Buffers::Panel(buffers)) => panel.count(batch.records(), buffers),
            _ => unreachable!("worker buffers match the shared key representation"),
        }
    }

    fn finish(self, k: usize, strand: StrandMode, threads: usize) -> Result<Counter, Error> {
        let counts = match self {
            Self::Bytes(table) => Counts::Bytes(table.into_counts()?),
            Self::Bins(bins) if k <= 32 => {
                Counts::Packed(bins.into_counts(strand, threads).into_packed()?)
            }
            Self::Bins(bins) => Counts::Wide(bins.into_counts(strand, threads).into_wide()?),
            Self::Panel(panel) => Counts::Packed(panel.into_counts(threads, false)?.0),
        };
        Ok(Counter::from_counts(k, strand, counts, threads))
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
    input: Batcher,
    workers: Vec<JoinHandle<Result<(), Error>>>,
    failure: Arc<Mutex<Option<Error>>>,
    shared: Option<Arc<SharedCounts>>,
    threads: usize,
    /// Threads that decompress gzip files, between the files read at once.
    decoders: usize,
    k: usize,
    strand: StrandMode,
    started: Instant,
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
        if k == 0 {
            return Err(Error::InvalidK);
        }
        if k <= MAX_WIDE_K {
            let memory = crate::total_memory() / 4 * 3;
            let bins = Bins::new(k, strand, memory, &std::env::temp_dir())
                .map_err(|_| Error::TemporaryFile)?;
            return Self::with_bins(k, strand, threads, bins);
        }
        // Enough that workers rarely find a
        // partition busy, few enough to keep per-worker buffers cache friendly.
        let partitions = (threads.min(32) * 32).next_power_of_two().clamp(16, 1024);
        let shared = SharedCounts::Bytes(ByteShared::new(partitions, capacity)?);
        Self::start(k, strand, threads, shared)
    }

    /// Start workers that split input into `bins`.
    pub(crate) fn with_bins(
        k: usize,
        strand: StrandMode,
        threads: usize,
        bins: Bins,
    ) -> Result<Self, Error> {
        // An eighth of the memory may hold what decoders work on.
        let decoders = bins.memory() / 8 / DECODER_BYTES;
        let mut counter = Self::start(k, strand, threads, SharedCounts::Bins(bins))?;
        counter.decoders = usize::try_from(decoders)
            .unwrap_or(usize::MAX)
            .clamp(1, counter.decoders);
        Ok(counter)
    }

    /// Start workers that count only the k-mers of `panel`.
    pub(crate) fn with_panel(panel: Panel, threads: usize) -> Result<Self, Error> {
        let (k, strand) = (panel.k(), panel.strand());
        Self::start(k, strand, threads, SharedCounts::Panel(panel))
    }

    fn start(
        k: usize,
        strand: StrandMode,
        threads: usize,
        shared: SharedCounts,
    ) -> Result<Self, Error> {
        let started = Instant::now();
        let queued = threads
            .checked_mul(2)
            .filter(|&n| n > 0)
            .ok_or(Error::InvalidThreads)?;
        let shared = Arc::new(shared);
        let mut workers = Vec::new();
        workers
            .try_reserve(threads)
            .map_err(|_| Error::ReserveFailed)?;
        let (sender, receiver) = channel::bounded::<Batch>(queued);
        let (recycle, recycled) = channel::unbounded();
        let failure = Arc::new(Mutex::new(None));
        let mut result = Self {
            input: Batcher {
                sender: Some(sender),
                recycled,
                failure: Arc::clone(&failure),
                batch: Batch::default(),
                record_start: None,
                continuation: Vec::new(),
                batch_bases: INITIAL_BATCH_BASES,
                warm_batches: queued,
                k,
            },
            workers,
            failure,
            shared: Some(Arc::clone(&shared)),
            threads,
            // Decoding reads takes about as long as splitting them.
            decoders: threads.div_ceil(2).max(threads.min(2)),
            k,
            strand,
            started,
        };
        for index in 0..threads {
            let shared = Arc::clone(&shared);
            let receiver = receiver.clone();
            let recycle = recycle.clone();
            let failure = Arc::clone(&result.failure);
            let worker = thread::Builder::new()
                .name(format!("count-{index}"))
                .spawn(move || {
                    // Turn panics into a shared failure so other receivers stop and
                    // a producer blocked on a full queue is eventually released.
                    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        let mut buffers = shared.buffers()?;
                        let mut offset = index;
                        while let Ok(mut batch) = receiver.recv() {
                            if let Some(error) = *failure.lock().map_err(|_| Error::WorkerFailed)? {
                                return Err(error);
                            }
                            shared.count(&batch, &mut buffers, k, strand, offset)?;
                            offset = offset.wrapping_add(1);
                            batch.clear();
                            if recycle.send(batch).is_err() {
                                break;
                            }
                        }
                        shared.flush(&mut buffers)
                    }))
                    .unwrap_or(Err(Error::WorkerFailed));
                    if let Err(error) = result {
                        let mut failure =
                            failure.lock().unwrap_or_else(|poison| poison.into_inner());
                        failure.get_or_insert(error);
                    }
                    result
                })
                .map_err(|_| Error::WorkerFailed)?;
            result.workers.push(worker);
        }
        Ok(result)
    }

    /// Submit a complete record. Worker errors may be reported by `finish`.
    pub fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.input.add_record(sequence)
    }

    /// Begin a new streaming record; see [`ParallelInput::start_record`].
    pub fn start_record(&mut self) {
        self.input.start_record();
    }

    /// Append a fragment of the current streaming record.
    pub fn add_sequence(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.input.add_sequence(sequence)
    }

    /// Create an independent input producer for a scoped reader thread.
    /// Producers share the bounded work queue and recycle pool. Their borrow
    /// prevents finishing the counter until every producer has been released.
    pub fn input(&self) -> ParallelInput<'_> {
        ParallelInput {
            batcher: Batcher {
                sender: self.input.sender.clone(),
                recycled: self.input.recycled.clone(),
                failure: Arc::clone(&self.failure),
                batch: self.input.recycled.try_recv().unwrap_or_default(),
                record_start: None,
                continuation: Vec::new(),
                batch_bases: INITIAL_BATCH_BASES,
                warm_batches: self.input.sender.as_ref().unwrap().capacity().unwrap(),
                k: self.k,
            },
            decoders: self.decoders,
            _counter: std::marker::PhantomData,
        }
    }

    /// Stream FASTA or FASTQ records from `reader`, auto-detecting gzip
    /// compression from content, and submit them to this counter's workers.
    pub fn add_reader(
        &self,
        reader: impl std::io::Read + Send + 'static,
    ) -> std::io::Result<crate::InputStats> {
        let mut stream = crate::input::Stream::parallel(self.input());
        stream.add_reader(reader)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from the file at `path`, auto-detecting
    /// gzip compression from content, and submit them to this counter's
    /// workers.
    pub fn add_file(&self, path: impl AsRef<std::path::Path>) -> std::io::Result<crate::InputStats> {
        let mut stream = crate::input::Stream::parallel(self.input());
        stream.add_file(path)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from `paths` using up to `readers`
    /// concurrent file-reading threads (when all paths are regular files),
    /// auto-detecting gzip compression from content.
    pub fn add_files<P: AsRef<std::path::Path> + Sync>(
        &self,
        paths: &[P],
        readers: usize,
    ) -> std::io::Result<crate::InputStats> {
        crate::input::count_parallel_files(|| self.input(), paths, readers, None)
    }

    /// Wait for counting and retain the final key partitions without reinsertion.
    pub fn finish(self) -> Result<Counter, Error> {
        self.finish_with_stats().map(|(counter, _)| counter)
    }

    /// Strand mode and worker count.
    pub(crate) fn shape(&self) -> (StrandMode, usize) {
        (self.strand, self.threads)
    }

    pub(crate) fn k(&self) -> usize {
        self.k
    }

    /// Submit remaining input, wait for the workers, and take the shared state.
    fn join(&mut self) -> Result<SharedCounts, Error> {
        self.input.submit()?;
        self.input.sender.take();
        while let Some(worker) = self.workers.pop() {
            worker.join().map_err(|_| Error::WorkerFailed)??;
        }
        Arc::try_unwrap(self.shared.take().unwrap()).map_err(|_| Error::WorkerFailed)
    }

    /// Wait for the workers of a counter started by `with_bins`.
    pub(crate) fn into_bins(mut self) -> Result<Bins, Error> {
        match self.join()? {
            SharedCounts::Bins(bins) => Ok(bins),
            _ => unreachable!("only `with_bins` counters are finished as bins"),
        }
    }

    /// Wait for the workers of a counter started by `with_panel`.
    pub(crate) fn into_panel(mut self) -> Result<Panel, Error> {
        match self.join()? {
            SharedCounts::Panel(panel) => Ok(panel),
            _ => unreachable!("only `with_panel` counters are finished as panels"),
        }
    }

    /// Finish counting and report counting/finalization durations.
    pub fn finish_with_stats(mut self) -> Result<(Counter, ParallelStats), Error> {
        let shared = self.join()?;
        let counting = self.started.elapsed();
        let finishing = Instant::now();
        let counter = shared.finish(self.k, self.strand, self.threads)?;
        Ok((
            counter,
            ParallelStats {
                counting,
                finishing: finishing.elapsed(),
            },
        ))
    }
}

impl Drop for ParallelCounter {
    fn drop(&mut self) {
        self.input.sender.take();
        for worker in self.workers.drain(..) {
            let _ = worker.join();
        }
    }
}
struct Batcher {
    sender: Option<channel::Sender<Batch>>,
    recycled: channel::Receiver<Batch>,
    failure: Arc<Mutex<Option<Error>>>,
    batch: Batch,
    record_start: Option<usize>,
    continuation: Vec<u8>,
    batch_bases: usize,
    warm_batches: usize,
    k: usize,
}

impl Batcher {
    /// Submit a complete record. Worker errors may be reported by `finish`.
    fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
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
    fn start_record(&mut self) {
        self.record_start = None;
        self.continuation.clear();
    }

    /// Append a sequence fragment to the current record, preserving windows
    /// across fragments. Data is copied directly into reusable worker batches;
    /// only k−1 context bases are copied again at batch boundaries.
    /// A fresh counter implicitly starts its first streaming record.
    fn add_sequence(&mut self, mut sequence: &[u8]) -> Result<(), Error> {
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

    fn submit(&mut self) -> Result<(), Error> {
        if self.batch.ends.is_empty() {
            return Ok(());
        }
        let replacement = self.recycled.try_recv().unwrap_or_default();
        let batch = std::mem::replace(&mut self.batch, replacement);
        self.sender.as_ref().unwrap().send(batch).map_err(|_| {
            self.failure
                .lock()
                .ok()
                .and_then(|error| *error)
                .unwrap_or(Error::WorkerFailed)
        })?;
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

/// An independent, bounded-memory producer for a [`ParallelCounter`].
/// Call `finish` to submit its last partial batch and report submission errors.
/// Drop also attempts submission; worker errors remain visible on the counter.
/// With P simultaneous producers, each may retain a partial batch plus k−1
/// context bases in addition to the globally bounded work queue.
#[must_use = "finish the producer to report submission errors"]
pub struct ParallelInput<'a> {
    batcher: Batcher,
    decoders: usize,
    _counter: std::marker::PhantomData<&'a ParallelCounter>,
}

impl ParallelInput<'_> {
    /// Threads that are to decompress gzip files.
    pub(crate) fn decoders(&self) -> usize {
        self.decoders
    }

    /// Submit an independent complete record; never joins adjacent calls.
    pub fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.batcher.add_record(sequence)
    }

    /// Begin a new record. Fragments added with `add_sequence` share context
    /// until the next `start_record` or independent `add_record` call.
    pub fn start_record(&mut self) {
        self.batcher.start_record();
    }

    /// Append a sequence fragment, copying directly into reusable batches.
    /// A new producer implicitly starts its first streaming record.
    pub fn add_sequence(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.batcher.add_sequence(sequence)
    }

    /// Submit the last partial batch and release this producer.
    pub fn finish(mut self) -> Result<(), Error> {
        self.batcher.submit()
    }
}

impl Drop for ParallelInput<'_> {
    fn drop(&mut self) {
        let _ = self.batcher.submit();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn table(counter: &Counter) -> BTreeMap<Vec<u8>, u64> {
        counter.counts().collect()
    }

    #[test]
    fn byte_keys_flush_mid_record_with_a_fixed_payload_budget() {
        let mut state = 43_u64;
        let genome: Vec<u8> = (0..4096)
            .map(|_| {
                crate::random(&mut state);
                b"ACGT"[(state & 3) as usize]
            })
            .collect();
        let sequence = genome.repeat(16);
        let k = 300;
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let shared = SharedCounts::Bytes(ByteShared::new(32, 0).unwrap());
            let mut buffers = shared.buffers().unwrap();
            let batch = Batch {
                bases: sequence.clone(),
                ends: vec![sequence.len()],
            };
            shared.count(&batch, &mut buffers, k, strand, 0).unwrap();
            let Buffers::Bytes(updates) = &buffers else {
                unreachable!()
            };
            assert!(updates.peak_buffered_bytes >= BYTE_UPDATE_BYTES);
            assert!(
                updates.peak_buffered_bytes
                    <= BYTE_UPDATE_BYTES + k + std::mem::size_of::<(Vec<u8>, u64)>()
            );
            assert_eq!(updates.buffered_bytes, 0);
            let result = shared.finish(k, strand, 1).unwrap();
            let mut expected = Counter::new(k, strand).unwrap();
            expected.add_record(&sequence).unwrap();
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
                let mut expected = Counter::new(k, strand).unwrap();
                for record in [&long[..], b"AC", b"GT", &long, b"ACGTTGCA"] {
                    expected.add_record(record).unwrap();
                }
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
                let mut binary = Vec::new();
                result.write_binary(&mut binary).unwrap();
                assert_eq!(
                    table(&Counter::read_binary(binary.as_slice()).unwrap()),
                    table(&expected)
                );
                let mut tsv = Vec::new();
                result.write_tsv(&mut tsv).unwrap();
                let mut dumped = Vec::new();
                crate::database::DatabaseReader::new(binary.as_slice())
                    .unwrap()
                    .write_tsv(&mut dumped)
                    .unwrap();
                let rows = |tsv: &[u8]| {
                    let mut rows: Vec<_> = tsv.split(|&byte| byte == b'\n').map(Vec::from).collect();
                    rows.sort();
                    rows
                };
                assert!(rows(&tsv) == rows(&dumped));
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
                let mut delta = Counter::new(k, strand).unwrap();
                delta.add_record(&vec![b'A'; k]).unwrap();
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
            let shared = counter.shared.as_ref().unwrap();
            let SharedCounts::Bytes(shared) = shared.as_ref() else {
                unreachable!()
            };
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
        let genome: Vec<u8> = (0..150_000)
            .map(|_| {
                crate::random(&mut state);
                b"ACGT"[(state >> 33 & 3) as usize]
            })
            .collect();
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
        let random: Vec<u8> = (0..4096)
            .map(|_| {
                crate::random(&mut state);
                b"ACGT"[(state & 3) as usize]
            })
            .collect();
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
                let mut serial = Counter::new(k, strand).unwrap();
                for record in records {
                    serial.add_record(record).unwrap();
                }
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

                let mut overflowing = Counter::new(k, strand).unwrap();
                overflowing.add_record(&vec![b'A'; k]).unwrap();
                overflowing.counts.set_counts(u64::MAX);
                let before = table(&overflowing);
                let mut delta = Counter::new(k, strand).unwrap();
                delta.add_record(&vec![b'A'; k]).unwrap();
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
        failed
            .workers
            .push(thread::spawn(|| Err(Error::CountOverflow)));
        assert!(matches!(failed.finish(), Err(Error::CountOverflow)));

        let mut dropped = ParallelCounter::new(31, StrandMode::Canonical, 2).unwrap();
        dropped.add_record(&vec![b'A'; BATCH_BASES * 10]).unwrap();
        drop(dropped);

        let mut disconnected = ParallelCounter::new(31, StrandMode::Canonical, 2).unwrap();
        let (sender, receiver) = channel::bounded(1);
        drop(receiver);
        disconnected.input.sender = Some(sender);
        assert_eq!(
            disconnected.add_record(&vec![b'A'; BATCH_BASES + 31]),
            Err(Error::WorkerFailed)
        );
    }
}
