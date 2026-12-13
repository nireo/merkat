//! Reads looked up in a database: the count of every k-mer of every read
//! ([`Profile`]), or the reads that their k-mers say to keep, trimmed or
//! masked by them ([`Filter`]).
//!
//! A thread reads the input into blocks of whole records while the block
//! before is looked up. All the k-mers of a block are looked up at once, as
//! [`Database::counts_along_many`] does, so that a database that is not in
//! memory is read in order rather than a page at a time. What is made of them
//! is written in pieces, on as many threads, and compressed there if it is to
//! be; another thread writes the pieces in order.

mod parse;
#[cfg(test)]
mod tests;

use std::io::{self, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use crossbeam_channel::{Receiver as Pool, Sender as Spare};

use crate::lookup::Along;
use crate::sink::{MAX_CELL, push_cell};
use crate::{CountFilter, Database, invalid, refused};
use parse::{Block, Reader, Record};

/// Bytes of memory for every byte of input in a block: the block, what is
/// looked up of it, and what is written of it, of which there may be three at
/// a time.
const MEMORY_PER_BYTE: u64 = 32;
/// The first block, and the largest.
const LEAST_BLOCK: usize = if cfg!(test) { 4 << 10 } else { 1 << 20 };
const MOST_BLOCK: usize = 1 << 30;
/// K-mers, and else reads, that a thread is worth starting for, to write what
/// is made of them.
const PIECE_KMERS: usize = 64 << 10;
const PIECE_READS: usize = 8 << 10;
/// Counts written at a time.
const CELLS: usize = 256;

/// A number of the k-mers of a read, or a share of them, from 0 to 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Limit {
    Kmers(u64),
    Share(f64),
}

impl Limit {
    /// Whether `found` k-mers of `kmers` are at most as many.
    fn at_most(self, found: u64, kmers: u64) -> bool {
        match self {
            Self::Kmers(most) => most >= found,
            Self::Share(share) => share * kmers as f64 >= found as f64,
        }
    }

    /// Whether `found` k-mers of `kmers` are at least as many. A read without
    /// k-mers has none of them found, of any share.
    fn at_least(self, found: u64, kmers: u64) -> bool {
        match self {
            Self::Kmers(least) => found >= least,
            Self::Share(share) if kmers == 0 => share <= 0.0,
            Self::Share(share) => found as f64 >= share * kmers as f64,
        }
    }
}

/// What a [`Filter`] does with every read, by which of its k-mers are found in
/// the database: those whose counts are within its limits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Action {
    /// Keep the reads of which from `min` to `max` k-mers are found, and leave
    /// out the others. The two reads of a pair count as one.
    Keep { min: Limit, max: Limit },
    /// Cut every read short where its first k-mer that is not found starts,
    /// keeping the bases of the k-mers before it. A read is left out if that
    /// is its first, or it has none, and the two reads of a pair are if one
    /// is.
    Trim,
    /// Write `N` for every base of every k-mer that is not found.
    Mask,
}

impl Action {
    /// What the command and the bindings are asked for: to keep the reads of
    /// which from `min` to `max` k-mers are found, at least one if neither is
    /// given, or else to trim or mask them.
    #[doc(hidden)]
    pub fn of(trim: bool, mask: bool, min: Option<Limit>, max: Option<Limit>) -> io::Result<Self> {
        let wrong = |message| Err(refused(message));
        match (trim, mask) {
            (true, true) => wrong("trim or mask, not both"),
            (false, false) => Ok(Self::Keep {
                min: min.unwrap_or(Limit::Kmers(u64::from(max.is_none()))),
                max: max.unwrap_or(Limit::Share(1.0)),
            }),
            _ if min.or(max).is_some() => {
                wrong("min_kmers and max_kmers are of keeping reads, not of trim or mask")
            }
            (trim, _) => Ok(if trim { Self::Trim } else { Self::Mask }),
        }
    }
}

/// The reads that were read, and those that were written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReadsSummary {
    /// The reads, and their bases.
    pub reads: u64,
    pub bases: u64,
    /// Their k-mers, and those of them that were found: for a [`Profile`],
    /// those in the database, and for a [`Filter`], those whose counts are
    /// within its limits.
    pub kmers: u64,
    pub found: u64,
    /// The reads that were written, and their bases, of which some may have
    /// been masked.
    pub written: u64,
    pub written_bases: u64,
    /// The bases that were masked.
    pub masked: u64,
}

impl std::ops::AddAssign for ReadsSummary {
    fn add_assign(&mut self, other: Self) {
        self.reads += other.reads;
        self.bases += other.bases;
        self.kmers += other.kmers;
        self.found += other.found;
        self.written += other.written;
        self.written_bases += other.written_bases;
        self.masked += other.masked;
    }
}

/// How the work is done.
#[derive(Clone, Copy)]
struct Options {
    threads: usize,
    memory: u64,
    gzip: Option<u32>,
}

impl Options {
    fn new() -> Self {
        Self {
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            memory: 1 << 30,
            gzip: None,
        }
    }

    /// Bytes of input that a block holds, at most.
    fn block(&self) -> usize {
        (self.memory / MEMORY_PER_BYTE).clamp(LEAST_BLOCK as u64, MOST_BLOCK as u64) as usize
    }
}

/// Writes the count of every k-mer of every read in a database.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::{Database, Profile};
/// let database = Database::open("counts.merkat")?;
/// let output = std::io::BufWriter::new(std::fs::File::create("reads.tsv")?);
/// Profile::new(&database).write_tsv(&["reads.fastq.gz"], output)?;
/// # Ok(())
/// # }
/// ```
pub struct Profile<'a> {
    database: &'a Database,
    options: Options,
}

impl<'a> Profile<'a> {
    pub fn new(database: &'a Database) -> Self {
        Self {
            database,
            options: Options::new(),
        }
    }

    /// Work on up to `threads` threads [default: all cores]. Reading,
    /// decompressing and writing have threads of their own besides.
    pub fn threads(mut self, threads: usize) -> Self {
        self.options.threads = threads.max(1);
        self
    }

    /// Look up as many k-mers at a time as about this many bytes of memory
    /// are enough for [default: 1 GiB]. More is faster if the database does
    /// not fit in memory.
    pub fn memory(mut self, memory: u64) -> Self {
        self.options.memory = memory;
        self
    }

    /// Compress what is written with gzip, at that level from 0 to 9, or not
    /// [default: not].
    pub fn gzip(mut self, level: Option<u32>) -> Self {
        self.options.gzip = level.map(|level| level.min(9));
        self
    }

    /// Write a line for every read of the FASTA or FASTQ files `inputs` ('-'
    /// is stdin), gzip or not, in order: its name, the first word of its
    /// header, and then the count of each of its k-mers from the first on,
    /// all separated by tabs. A k-mer with other bases than A, C, G and T has
    /// a count of 0.
    pub fn write_tsv(
        &self,
        inputs: &[impl AsRef<Path>],
        output: impl Write + Send,
    ) -> io::Result<ReadsSummary> {
        let inputs = inputs.iter().map(|path| (path.as_ref().to_owned(), None));
        let mut outputs: [Box<dyn Write + Send + '_>; 1] = [Box::new(output)];
        run(
            self.database,
            self.options,
            inputs.collect(),
            &ProfileJob,
            &mut outputs,
        )
    }
}

/// Writes the reads that their k-mers say to keep, trimmed or masked by them.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::{Action, Database, Filter, Limit};
/// let database = Database::open("contamination.merkat")?;
/// let output = std::io::BufWriter::new(std::fs::File::create("clean.fastq")?);
/// let keep = Action::Keep { min: Limit::Kmers(0), max: Limit::Kmers(0) };
/// Filter::new(&database).action(keep).write(&["reads.fastq.gz"], output)?;
/// # Ok(())
/// # }
/// ```
pub struct Filter<'a> {
    database: &'a Database,
    options: Options,
    found: CountFilter,
    action: Action,
}

impl<'a> Filter<'a> {
    /// Keep the reads of which at least one k-mer is in the database.
    pub fn new(database: &'a Database) -> Self {
        Self {
            database,
            options: Options::new(),
            found: CountFilter::default(),
            action: Action::Keep {
                min: Limit::Kmers(1),
                max: Limit::Share(1.0),
            },
        }
    }

    /// As [`Profile::threads`].
    pub fn threads(mut self, threads: usize) -> Self {
        self.options.threads = threads.max(1);
        self
    }

    /// As [`Profile::memory`].
    pub fn memory(mut self, memory: u64) -> Self {
        self.options.memory = memory;
        self
    }

    /// As [`Profile::gzip`].
    pub fn gzip(mut self, level: Option<u32>) -> Self {
        self.options.gzip = level.map(|level| level.min(9));
        self
    }

    /// A k-mer is found if its count is within these limits [default: at
    /// least 1, so any that the database has].
    pub fn found(mut self, counts: CountFilter) -> Self {
        self.found = counts;
        self
    }

    /// What to do with every read [default: keep those of which at least one
    /// k-mer is found].
    pub fn action(mut self, action: Action) -> Self {
        self.action = action;
        self
    }

    /// Write the reads of the FASTA or FASTQ files `inputs` ('-' is stdin),
    /// gzip or not, that the action keeps, in order and in their format. Reads
    /// that are kept as they are are written as they were read; others with
    /// the first line of their header, their sequence on one line, and for
    /// FASTQ a line of only '+'.
    pub fn write(
        &self,
        inputs: &[impl AsRef<Path>],
        output: impl Write + Send,
    ) -> io::Result<ReadsSummary> {
        let inputs = inputs.iter().map(|path| (path.as_ref().to_owned(), None));
        let mut outputs: [Box<dyn Write + Send + '_>; 1] = [Box::new(output)];
        run(
            self.database,
            self.options,
            inputs.collect(),
            &self.job(),
            &mut outputs,
        )
    }

    /// Write read pairs as [`Self::write`] writes reads, the first reads of
    /// every pair to `first` and the second to `second`, for every pair of
    /// files of `inputs`, which must have as many reads as each other.
    pub fn write_pairs(
        &self,
        inputs: &[(impl AsRef<Path>, impl AsRef<Path>)],
        first: impl Write + Send,
        second: impl Write + Send,
    ) -> io::Result<ReadsSummary> {
        let inputs = inputs
            .iter()
            .map(|(first, second)| (first.as_ref().to_owned(), Some(second.as_ref().to_owned())));
        let mut outputs: [Box<dyn Write + Send + '_>; 2] = [Box::new(first), Box::new(second)];
        run(
            self.database,
            self.options,
            inputs.collect(),
            &self.job(),
            &mut outputs,
        )
    }

    fn job(&self) -> FilterJob {
        let max = self.found.max_count.unwrap_or(u64::MAX);
        FilterJob {
            least: self.found.min_count,
            range: max.saturating_sub(self.found.min_count),
            empty: max < self.found.min_count,
            k: self.database.k(),
            action: self.action,
        }
    }
}

/// What has been read: blocks of records, of the second reads of pairs too.
#[derive(Default)]
struct Batch {
    first: Block,
    second: Block,
}

/// A batch, and the counts of the k-mers of all its reads: those of the first
/// reads, and then those of the second.
struct Looked<'a> {
    batch: &'a Batch,
    counts: &'a [u64],
    ends: &'a [usize],
}

impl Looked<'_> {
    /// The counts of the k-mers of the read with that index in the first
    /// block, or if it is `second`, in the second.
    fn counts(&self, index: usize, second: bool) -> &[u64] {
        let index = index
            + if second {
                self.batch.first.records.len()
            } else {
                0
            };
        let start = index.checked_sub(1).map_or(0, |before| self.ends[before]);
        &self.counts[start..self.ends[index]]
    }
}

/// What a thread has written of some reads: their lines for each output, and
/// what it found.
#[derive(Default)]
struct Piece {
    outputs: [Vec<u8>; 2],
    summary: ReadsSummary,
}

/// What is made of reads.
trait Job: Sync {
    /// Write what is made of the reads of `range` of a batch, or of the pairs
    /// if there are second reads.
    fn write(&self, looked: &Looked<'_>, range: Range<usize>, piece: &mut Piece);
}

struct ProfileJob;

impl Job for ProfileJob {
    fn write(&self, looked: &Looked<'_>, range: Range<usize>, piece: &mut Piece) {
        let block = &looked.batch.first;
        let output = &mut piece.outputs[0];
        for (index, record) in block.records[range.clone()].iter().enumerate() {
            let counts = looked.counts(range.start + index, false);
            output.extend_from_slice(block.name(record));
            push_counts(counts, output);
            output.push(b'\n');
            let summary = &mut piece.summary;
            summary.bases += record.sequence.len() as u64;
            summary.written_bases += record.sequence.len() as u64;
            summary.kmers += counts.len() as u64;
            summary.found += counts.iter().filter(|&&count| count > 0).count() as u64;
        }
        piece.summary.reads += range.len() as u64;
        piece.summary.written += range.len() as u64;
    }
}

/// Append `\tCOUNT` for every count.
fn push_counts(counts: &[u64], output: &mut Vec<u8>) {
    for counts in counts.chunks(CELLS) {
        output.reserve(counts.len() * MAX_CELL);
        // SAFETY: there is room for every cell and what is written past it.
        unsafe {
            let start = output.as_mut_ptr().add(output.len());
            let mut at = start;
            for &count in counts {
                at = at.add(push_cell(at, count));
            }
            output.set_len(output.len() + at.offset_from_unsigned(start));
        }
    }
}

struct FilterJob {
    /// Counts of k-mers that are found are from `least` to `least + range`,
    /// unless there are `empty`.
    least: u64,
    range: u64,
    empty: bool,
    k: usize,
    action: Action,
}

impl FilterJob {
    #[inline(always)]
    fn is_found(&self, count: u64) -> bool {
        count.wrapping_sub(self.least) <= self.range && !self.empty
    }

    fn found(&self, counts: &[u64]) -> u64 {
        counts.iter().filter(|&&count| self.is_found(count)).count() as u64
    }

    /// How many bases of the read to keep, if any, when trimming.
    fn trimmed(&self, counts: &[u64], length: usize) -> Option<usize> {
        match counts.iter().position(|&count| !self.is_found(count)) {
            _ if counts.is_empty() => None,
            Some(0) => None,
            Some(first) => Some(first + self.k - 1),
            None => Some(length),
        }
    }
}

impl Job for FilterJob {
    fn write(&self, looked: &Looked<'_>, range: Range<usize>, piece: &mut Piece) {
        let (first, second) = (&looked.batch.first, &looked.batch.second);
        let paired = !second.records.is_empty();
        let mut masked = Vec::new();
        for index in range {
            let read = (first, &first.records[index], looked.counts(index, false));
            let reads = match paired {
                true => [
                    read,
                    (second, &second.records[index], looked.counts(index, true)),
                ],
                false => [read; 2],
            };
            let reads = &reads[..1 + usize::from(paired)];
            let summary = &mut piece.summary;
            for &(_, record, counts) in reads {
                summary.reads += 1;
                summary.bases += record.sequence.len() as u64;
                summary.kmers += counts.len() as u64;
            }
            match self.action {
                Action::Keep { min, max } => {
                    let (mut found, mut kmers) = (0, 0);
                    for &(_, _, counts) in reads {
                        found += self.found(counts);
                        kmers += counts.len() as u64;
                    }
                    summary.found += found;
                    if !(min.at_least(found, kmers) && max.at_most(found, kmers)) {
                        continue;
                    }
                    for (output, &(block, record, _)) in piece.outputs.iter_mut().zip(reads) {
                        push_raw(block, record, output);
                        summary.written += 1;
                        summary.written_bases += record.sequence.len() as u64;
                    }
                }
                Action::Trim => {
                    let mut lengths = [0; 2];
                    for (length, &(_, record, counts)) in lengths.iter_mut().zip(reads) {
                        summary.found += self.found(counts);
                        *length = self.trimmed(counts, record.sequence.len()).unwrap_or(0);
                    }
                    if lengths[..reads.len()].contains(&0) {
                        continue;
                    }
                    let outputs = piece.outputs.iter_mut().zip(reads).zip(lengths);
                    for ((output, &(block, record, _)), length) in outputs {
                        if length == record.sequence.len() {
                            push_raw(block, record, output);
                        } else {
                            push_record(block, record, &block.sequence(record)[..length], output);
                        }
                        summary.written += 1;
                        summary.written_bases += length as u64;
                    }
                }
                Action::Mask => {
                    for (output, &(block, record, counts)) in piece.outputs.iter_mut().zip(reads) {
                        let sequence = block.sequence(record);
                        let found = self.found(counts);
                        summary.found += found;
                        summary.written += 1;
                        summary.written_bases += sequence.len() as u64;
                        if found == counts.len() as u64 {
                            push_raw(block, record, output);
                            continue;
                        }
                        masked.clear();
                        masked.extend_from_slice(sequence);
                        // Bases from `until` on are not masked yet.
                        let mut until = 0;
                        for (at, &count) in counts.iter().enumerate() {
                            if !self.is_found(count) {
                                let end = at + self.k;
                                summary.masked += (end - until.max(at)) as u64;
                                masked[until.max(at)..end].fill(b'N');
                                until = end;
                            }
                        }
                        push_record(block, record, &masked, output);
                    }
                }
            }
        }
    }
}

/// Append a record as it was read.
fn push_raw(block: &Block, record: &Record, output: &mut Vec<u8>) {
    let raw = block.raw(record);
    output.extend_from_slice(raw);
    if raw.last() != Some(&b'\n') {
        output.push(b'\n');
    }
}

/// Append a record with another sequence: its header, the sequence, and for
/// FASTQ the quality scores of as many bases.
fn push_record(block: &Block, record: &Record, sequence: &[u8], output: &mut Vec<u8>) {
    output.extend_from_slice(block.header(record));
    output.push(b'\n');
    output.extend_from_slice(sequence);
    output.push(b'\n');
    if let Some(quality) = record.quality {
        output.extend_from_slice(b"+\n");
        output.extend_from_slice(&block.get(quality)[..sequence.len()]);
        output.push(b'\n');
    }
}

/// Read every file of `inputs`, or pair of them, look the k-mers of every read
/// up in `database`, and write what `job` makes of them to `outputs`, one for
/// the first reads and one for the second.
fn run(
    database: &Database,
    options: Options,
    inputs: Vec<(PathBuf, Option<PathBuf>)>,
    job: &impl Job,
    outputs: &mut [Box<dyn Write + Send + '_>],
) -> io::Result<ReadsSummary> {
    let paired = inputs.iter().any(|(_, second)| second.is_some());
    debug_assert_eq!(outputs.len(), 1 + usize::from(paired));
    let (full, batches) = sync_channel(1);
    let (used, recycled) = sync_channel(2);
    // Reading may wait for a pipe: it is not waited for if something fails.
    let decoders = options.threads.div_ceil(if paired { 4 } else { 2 });
    let most = options.block();
    let reader = std::thread::Builder::new()
        .name("reads".into())
        .spawn(move || read(&inputs, decoders, most, &full, &recycled))?;
    let (spare, pool) = crossbeam_channel::unbounded();
    let mut summary = ReadsSummary::default();
    let result = std::thread::scope(|scope| {
        let (written, pieces) = sync_channel::<Vec<Piece>>(2);
        let writer = {
            let spare = spare.clone();
            std::thread::Builder::new()
                .name("writer".into())
                .spawn_scoped(scope, move || write(outputs, &pieces, &spare))?
        };
        let mut along = Along::default();
        let looked = (|| {
            for batch in batches {
                let buffers = (&spare, &pool);
                let pieces = look_up(database, options, &batch, job, &mut along, buffers)?;
                pieces.iter().for_each(|piece| summary += piece.summary);
                if written.send(pieces).is_err() {
                    break;
                }
                // (It is not needed if reading has ended.)
                let _ = used.send(batch);
            }
            Ok(())
        })();
        drop(written);
        let wrote = writer
            .join()
            .map_err(|_| io::Error::other(crate::Error::WorkerFailed))?;
        looked.and(wrote)
    });
    result?;
    reader
        .join()
        .map_err(|_| io::Error::other(crate::Error::WorkerFailed))??;
    Ok(summary)
}

/// Look up the k-mers of every read of a batch, and make the pieces of what
/// is written of them.
fn look_up(
    database: &Database,
    options: Options,
    batch: &Batch,
    job: &impl Job,
    along: &mut Along,
    (spare, pool): (&Spare<Vec<u8>>, &Pool<Vec<u8>>),
) -> io::Result<Vec<Piece>> {
    let (first, second) = (&batch.first, &batch.second);
    let sequences = first.records.iter().map(|record| first.sequence(record));
    let sequences = sequences.chain(second.records.iter().map(|record| second.sequence(record)));
    let sequences: Vec<&[u8]> = sequences.collect();
    database.look_up_along(&sequences, options.threads, along)?;
    drop(sequences);
    let reads = first.records.len();
    let looked = Looked {
        batch,
        counts: &along.counts,
        ends: &along.ends,
    };
    let kmers = along.ends[..reads].last().copied().unwrap_or(0);
    let pieces = (kmers / PIECE_KMERS).max(reads / PIECE_READS);
    let ranges = split(&along.ends[..reads], pieces.clamp(1, options.threads));
    on_each(ranges, |range| {
        let mut piece = Piece::default();
        for output in &mut piece.outputs {
            *output = pool.try_recv().unwrap_or_default();
        }
        job.write(&looked, range, &mut piece);
        if let Some(level) = options.gzip {
            for output in &mut piece.outputs {
                let compressed = gzip(output, level, pool.try_recv().unwrap_or_default())?;
                let mut raw = std::mem::replace(output, compressed);
                raw.clear();
                let _ = spare.send(raw);
            }
        }
        Ok(piece)
    })
}

/// `bytes` as a gzip member, at that level, in `target`, unless there are none.
fn gzip(bytes: &[u8], level: u32, mut target: Vec<u8>) -> io::Result<Vec<u8>> {
    target.clear();
    if bytes.is_empty() {
        return Ok(target);
    }
    let level = flate2::Compression::new(level);
    let mut encoder = flate2::write::GzEncoder::new(target, level);
    encoder.write_all(bytes)?;
    encoder.finish()
}

/// Ranges of the reads whose k-mers end at `ends`, as many as `pieces`, with
/// about as many k-mers each, or reads if there are none.
fn split(ends: &[usize], pieces: usize) -> Vec<Range<usize>> {
    let (reads, kmers) = (ends.len(), ends.last().copied().unwrap_or(0));
    let mut start = 0;
    let mut ranges = Vec::with_capacity(pieces);
    for piece in 1..=pieces {
        let end = match piece {
            _ if piece == pieces => reads,
            _ if kmers == 0 => reads * piece / pieces,
            _ => ends.partition_point(|&end| end <= kmers * piece / pieces),
        };
        let end = end.max(start);
        ranges.push(start..end);
        start = end;
    }
    ranges
}

/// What `work` makes of every item, each on a thread of its own but the first,
/// which this thread does.
fn on_each<T: Send>(
    items: Vec<Range<usize>>,
    work: impl Fn(Range<usize>) -> io::Result<T> + Sync,
) -> io::Result<Vec<T>> {
    let mut items = items.into_iter();
    let Some(first) = items.next() else {
        return Ok(Vec::new());
    };
    if items.as_slice().is_empty() {
        return Ok(vec![work(first)?]);
    }
    let work = &work;
    std::thread::scope(|scope| {
        let workers: Vec<_> = items.map(|item| scope.spawn(move || work(item))).collect();
        let mut made = vec![work(first)];
        for worker in workers {
            made.push(
                worker
                    .join()
                    .map_err(|_| io::Error::other(crate::Error::WorkerFailed))?,
            );
        }
        made.into_iter().collect()
    })
}

/// Read the files of `inputs`, or the pairs of them, into batches, the first
/// of `LEAST_BLOCK` bytes and then twice the size of the one before, up to
/// `most`.
fn read(
    inputs: &[(PathBuf, Option<PathBuf>)],
    decoders: usize,
    most: usize,
    full: &SyncSender<Batch>,
    recycled: &Receiver<Batch>,
) -> io::Result<()> {
    let mut size = LEAST_BLOCK.min(most);
    for (first, second) in inputs {
        let mut reader = Reader::open(first, decoders)?;
        let mut mates = match second {
            Some(second) => Some((Reader::open(second, decoders)?, second)),
            None => None,
        };
        loop {
            let mut batch: Batch = recycled.try_recv().unwrap_or_default();
            batch.first.clear();
            batch.second.clear();
            reader.fill(&mut batch.first, size, None)?;
            let reads = batch.first.records.len();
            if let Some((mates, path)) = &mut mates {
                // One more if there are, which there should not be.
                let wanted = if reads == 0 { 1 } else { reads };
                mates.fill(&mut batch.second, batch.first.bytes.len(), Some(wanted))?;
                if batch.second.records.len() != reads {
                    let than = match batch.second.records.len() < reads {
                        true => "fewer",
                        false => "more",
                    };
                    let (path, first) = (path.display(), first.display());
                    let message = format!("{path}: has {than} reads than {first}");
                    return Err(invalid(message));
                }
            }
            if reads == 0 {
                debug_assert!(reader.is_done());
                break;
            }
            if full.send(batch).is_err() {
                return Ok(());
            }
            size = (2 * size).min(most);
        }
    }
    Ok(())
}

/// Write the pieces in order, the first output of each to the first of
/// `outputs` and the second to the second, and give back their memory.
fn write(
    outputs: &mut [Box<dyn Write + Send + '_>],
    pieces: &Receiver<Vec<Piece>>,
    spare: &Spare<Vec<u8>>,
) -> io::Result<()> {
    for pieces in pieces {
        for piece in pieces {
            for (output, mut bytes) in outputs.iter_mut().zip(piece.outputs) {
                output.write_all(&bytes)?;
                bytes.clear();
                let _ = spare.send(bytes);
            }
        }
    }
    outputs.iter_mut().try_for_each(|output| output.flush())
}
