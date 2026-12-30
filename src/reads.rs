//! Reads looked up in a database: the count of every k-mer of every read
//! ([`Profile`]), or the reads that their k-mers say to keep, trimmed or
//! masked by them ([`Filter`]).
//!
//! A thread reads the input into blocks of whole records while the block
//! before is looked up. All the k-mers of a block are looked up at once, as
//! [`Database::counts_along_many`] does, so that a database that is not in
//! memory is read in order rather than a page at a time. What is made of them
//! is written in pieces, on as many threads, and compressed there if it is to
//! be; another thread writes the pieces in order, and few may wait for it.

pub(crate) mod parse;
#[cfg(test)]
mod tests;

use std::collections::HashMap;
use std::io::{self, Write};
use std::ops::{Range, RangeInclusive};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Condvar, Mutex};

use crossbeam_channel::{Receiver as Pool, Sender as Spare};

use crate::lookup::Along;
use crate::memory::total_memory;
use crate::routes::on_workers;
use crate::sink::{MAX_CELL, push_cell};
use crate::{CountFilter, Database, invalid, lock, refused, wait};
use parse::{Block, Reader, Record};

/// Bytes of memory for every byte of input in a block: two blocks, of which one
/// is read while the other is looked up, and what is looked up of it, at once
/// or a bin at a time.
const MEMORY_PER_BYTE: u64 = 32;
const MEMORY_PER_BYTE_IN_BINS: u64 = 12;
/// The part of the memory that what waits to be written may take, and about
/// how many bytes a piece of it has.
const WAITING: u64 = 8;
const PIECE_BYTES: u64 = 1 << 20;
/// What part of the size of the database the first block has, at least.
const FIRST: u64 = 16;
/// The first block, and the largest.
const LEAST_BLOCK: usize = if cfg!(test) { 4 << 10 } else { 1 << 20 };
const MOST_BLOCK: usize = 1 << 30;
/// K-mers, and else reads, that what is made of them is a piece of.
const PIECE_KMERS: usize = if cfg!(test) { 1 << 10 } else { 256 << 10 };
const PIECE_READS: usize = if cfg!(test) { 32 } else { 8 << 10 };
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
            Self::Share(most) => most >= share(found, kmers),
        }
    }

    /// Whether `found` k-mers of `kmers` are at least as many. A read without
    /// k-mers has none of them found, of any share.
    fn at_least(self, found: u64, kmers: u64) -> bool {
        match self {
            Self::Kmers(least) => found >= least,
            Self::Share(least) => share(found, kmers) >= least,
        }
    }
}

/// The share that `found` is of `kmers`: 55 of 100 are exactly the number that
/// is written 0.55, which 0.55 times 100 is not.
fn share(found: u64, kmers: u64) -> f64 {
    if kmers == 0 { 0.0 } else { found as f64 / kmers as f64 }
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
    /// If it was said how much.
    memory: Option<u64>,
    gzip: Option<u32>,
}

impl Options {
    fn new() -> Self {
        Self {
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            memory: None,
            gzip: None,
        }
    }

    /// Bytes of input that a block holds, at most, for lookups in `database`.
    fn block(&self, database: &Database) -> usize {
        let each = match database.has_bins() {
            true => MEMORY_PER_BYTE_IN_BINS,
            false => MEMORY_PER_BYTE,
        };
        (self.memory(database) / each).clamp(LEAST_BLOCK as u64, MOST_BLOCK as u64) as usize
    }

    /// Bytes of input that the first block holds, of `most` later. They start
    /// small, so that something is written soon, unless most of the time would
    /// go to reading all of the database for them.
    fn first_block(&self, database: &Database, most: usize) -> usize {
        let least = (database.bytes() / FIRST).min(most as u64) as usize;
        least.max(LEAST_BLOCK.min(most))
    }

    fn memory(&self, database: &Database) -> u64 {
        let default = || (2 * database.bytes()).min(total_memory() / 4).max(1 << 30);
        self.memory.unwrap_or_else(default)
    }

    /// How many pieces may wait to be written.
    fn waiting(&self, database: &Database) -> usize {
        ((self.memory(database) / WAITING / PIECE_BYTES) as usize).max(2 * self.threads)
    }
}

/// The methods that set [`Options`].
macro_rules! options {
    () => {
        /// Work on up to `threads` threads [default: all cores]. Reading,
        /// decompressing and writing have threads of their own besides.
        pub fn threads(mut self, threads: usize) -> Self {
            self.options.threads = threads.max(1);
            self
        }

        /// Look up as many k-mers at a time as about this many bytes of memory
        /// are enough for [default: 1 GiB, or twice as much as the database
        /// takes, but no more than a quarter of the machine's memory, for `None` too]. All of
        /// a large database is read each time, so more is faster.
        pub fn memory(mut self, memory: impl Into<Option<u64>>) -> Self {
            self.options.memory = memory.into();
            self
        }

        /// Compress what is written with gzip, at that level from 0 to 9, or not
        /// [default: not].
        pub fn gzip(mut self, level: Option<u32>) -> Self {
            self.options.gzip = level.map(|level| level.min(9));
            self
        }
    };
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

    options!();

    /// Write a line for every read of the FASTA, FASTQ or BAM files `inputs`
    /// ('-' is stdin), gzip or not, in order: its name, the first word of its
    /// header, and then the count of each of its k-mers from the first on,
    /// all separated by tabs. A k-mer with other bases than A, C, G and T has
    /// a count of 0.
    pub fn write_tsv(
        &self,
        inputs: &[impl AsRef<Path>],
        output: impl Write + Send,
    ) -> io::Result<ReadsSummary> {
        run_one(self.database, self.options, inputs, &ProfileJob, output)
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

    options!();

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

    /// Write the reads of the FASTA, FASTQ or BAM files `inputs` ('-' is stdin),
    /// gzip or not, that the action keeps, in order and in their format, or
    /// those of BAM files as FASTQ, as `samtools fastq` writes them. Reads
    /// that are kept as they are are written as they were read; others with
    /// the first line of their header, their sequence on one line, and for
    /// FASTQ a line of only '+'.
    pub fn write(
        &self,
        inputs: &[impl AsRef<Path>],
        output: impl Write + Send,
    ) -> io::Result<ReadsSummary> {
        run_one(self.database, self.options, inputs, &self.job(), output)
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
    along: &'a Along,
}

impl Looked<'_> {
    /// The counts of the k-mers of the read with that index in the first
    /// block, or if it is `second`, in the second, perhaps put in `counts`.
    #[inline]
    fn counts<'b>(&'b self, index: usize, second: bool, counts: &'b mut Vec<u64>) -> &'b [u64] {
        let index = index
            + if second {
                self.batch.first.records.len()
            } else {
                0
            };
        let ends = &self.along.ends;
        let start = index.checked_sub(1).map_or(0, |before| ends[before]);
        self.along.counts(start..ends[index], counts)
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
        let mut own = Vec::new();
        for (index, record) in block.records[range.clone()].iter().enumerate() {
            let counts = looked.counts(range.start + index, false, &mut own);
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
        let (mut own, mut mates) = (Vec::new(), Vec::new());
        for index in range {
            let read = (first, &first.records[index], looked.counts(index, false, &mut own));
            let reads = match paired {
                true => [
                    read,
                    (second, &second.records[index], looked.counts(index, true, &mut mates)),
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

/// [`run`] of files that are not in pairs.
fn run_one(
    database: &Database,
    options: Options,
    inputs: &[impl AsRef<Path>],
    job: &impl Job,
    output: impl Write + Send,
) -> io::Result<ReadsSummary> {
    let inputs = inputs.iter().map(|path| (path.as_ref().to_owned(), None));
    run(database, options, inputs.collect(), job, &mut [Box::new(output)])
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
    let most = options.block(database);
    let first = options.first_block(database, most);
    let reader = std::thread::Builder::new()
        .name("reads".into())
        .spawn(move || read(&inputs, decoders, first..=most, &full, &recycled))?;
    let (spare, pool) = crossbeam_channel::unbounded();
    let order = &Order::new(options.waiting(database));
    let result = std::thread::scope(|scope| {
        let (made, pieces) = crossbeam_channel::unbounded();
        let writer = {
            let spare = spare.clone();
            std::thread::Builder::new()
                .name("writer".into())
                .spawn_scoped(scope, move || {
                    let _stop = Stop(order);
                    write(outputs, &pieces, &spare, order, options.gzip)
                })?
        };
        let mut along = Along::default();
        let mut summary = ReadsSummary::default();
        let mut first = 0;
        let looked = (|| {
            for batch in batches {
                let making = Making {
                    options,
                    order,
                    made: &made,
                    spare: &spare,
                    pool: &pool,
                };
                let Some(found) = look_up(database, &batch, job, &mut along, &making, &mut first)?
                else {
                    break;
                };
                summary += found;
                // (It is not needed if reading has ended.)
                let _ = used.send(batch);
            }
            Ok(())
        })();
        drop(made);
        let wrote = writer
            .join()
            .map_err(|_| io::Error::other(crate::Error::WorkerFailed))?;
        looked.and(wrote).map(|()| summary)
    });
    let summary = result?;
    reader
        .join()
        .map_err(|_| io::Error::other(crate::Error::WorkerFailed))??;
    Ok(summary)
}

/// Which pieces may be made: as many as may wait after the last that was
/// written.
struct Order {
    /// How many have been written, and whether no more will be.
    written: Mutex<(usize, bool)>,
    moved: Condvar,
    waiting: usize,
}

impl Order {
    fn new(waiting: usize) -> Self {
        Self {
            written: Mutex::default(),
            moved: Condvar::new(),
            waiting,
        }
    }

    /// Wait until the piece with that number may be made. Returns false if it
    /// is not needed.
    fn wait_for(&self, piece: usize) -> bool {
        let mut written = lock(&self.written);
        while piece >= written.0 + self.waiting && !written.1 {
            written = wait(&self.moved, written);
        }
        !written.1
    }

    /// One more has been written.
    fn advance(&self) {
        lock(&self.written).0 += 1;
        self.moved.notify_all();
    }
}

/// Stops an [`Order`] when it is dropped, so that no thread waits for a piece
/// that another failed to make or to write.
struct Stop<'a>(&'a Order);

impl Drop for Stop<'_> {
    fn drop(&mut self) {
        lock(&self.0.written).1 = true;
        self.0.moved.notify_all();
    }
}

/// What making pieces takes: where they go, and memory that was used for some
/// before.
struct Making<'a> {
    options: Options,
    order: &'a Order,
    made: &'a Spare<(usize, Piece)>,
    spare: &'a Spare<Vec<u8>>,
    pool: &'a Pool<Vec<u8>>,
}

/// Look up the k-mers of every read of a batch, and make the pieces of what is
/// written of them, of which the first has the number `first`, which is moved
/// past them. Returns `None` if they are not needed any more.
fn look_up(
    database: &Database,
    batch: &Batch,
    job: &impl Job,
    along: &mut Along,
    making: &Making<'_>,
    first_piece: &mut usize,
) -> io::Result<Option<ReadsSummary>> {
    let options = making.options;
    let (first, second) = (&batch.first, &batch.second);
    let sequences = first.records.iter().map(|record| first.sequence(record));
    let sequences = sequences.chain(second.records.iter().map(|record| second.sequence(record)));
    let sequences: Vec<&[u8]> = sequences.collect();
    database.look_up_along(&sequences, options.threads, along)?;
    drop(sequences);
    let reads = first.records.len();
    let ends = &along.ends[..reads];
    let kmers = ends.last().copied().unwrap_or(0);
    let pieces = kmers.div_ceil(PIECE_KMERS).max(reads.div_ceil(PIECE_READS));
    let ranges = split(ends, pieces.max(1));
    let looked = Looked { batch, along };
    let next = AtomicUsize::new(0);
    let summaries = on_workers(options.threads.min(ranges.len()), || {
        let mut summary = ReadsSummary::default();
        loop {
            let index = next.fetch_add(1, Ordering::Relaxed);
            let Some(range) = ranges.get(index) else {
                return Ok(Some(summary));
            };
            let number = *first_piece + index;
            if !making.order.wait_for(number) {
                return Ok(None);
            }
            let stop = Stop(making.order);
            let piece = make(&looked, range.clone(), job, making)?;
            std::mem::forget(stop);
            summary += piece.summary;
            if making.made.send((number, piece)).is_err() {
                return Ok(None);
            }
        }
    })?;
    *first_piece += ranges.len();
    Ok(summaries.into_iter().try_fold(ReadsSummary::default(), |mut all, summary| {
        all += summary?;
        Some(all)
    }))
}

/// The piece of the reads of `range`.
fn make(
    looked: &Looked<'_>,
    range: Range<usize>,
    job: &impl Job,
    making: &Making<'_>,
) -> io::Result<Piece> {
    let mut piece = Piece::default();
    for output in &mut piece.outputs {
        *output = making.pool.try_recv().unwrap_or_default();
    }
    job.write(looked, range, &mut piece);
    if let Some(level) = making.options.gzip {
        for output in piece.outputs.iter_mut().filter(|output| !output.is_empty()) {
            let compressed = gzip(output, level, making.pool.try_recv().unwrap_or_default())?;
            let mut raw = std::mem::replace(output, compressed);
            raw.clear();
            let _ = making.spare.send(raw);
        }
    }
    Ok(piece)
}

/// `bytes` as a gzip member, at that level, in `target`.
fn gzip(bytes: &[u8], level: u32, mut target: Vec<u8>) -> io::Result<Vec<u8>> {
    target.clear();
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

/// Read the files of `inputs`, or the pairs of them, into batches, the first
/// of as many bytes as `sizes` start with, and then twice the size of the one
/// before, up to where they end.
fn read(
    inputs: &[(PathBuf, Option<PathBuf>)],
    decoders: usize,
    sizes: RangeInclusive<usize>,
    full: &SyncSender<Batch>,
    recycled: &Receiver<Batch>,
) -> io::Result<()> {
    let (mut size, most) = sizes.into_inner();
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

/// Write the pieces in the order of their numbers, the first output of each to
/// the first of `outputs` and the second to the second, and give back their
/// memory. If they are compressed, an output of nothing is so too: an empty
/// file is not gzip.
fn write(
    outputs: &mut [Box<dyn Write + Send + '_>],
    pieces: &Pool<(usize, Piece)>,
    spare: &Spare<Vec<u8>>,
    order: &Order,
    compressed: Option<u32>,
) -> io::Result<()> {
    let mut empty = [true; 2];
    let mut waiting = HashMap::new();
    let mut next = 0;
    for (number, piece) in pieces {
        waiting.insert(number, piece);
        while let Some(piece) = waiting.remove(&next) {
            for ((output, mut bytes), empty) in outputs.iter_mut().zip(piece.outputs).zip(&mut empty) {
                *empty &= bytes.is_empty();
                output.write_all(&bytes)?;
                bytes.clear();
                let _ = spare.send(bytes);
            }
            next += 1;
            order.advance();
        }
    }
    for (output, empty) in outputs.iter_mut().zip(empty) {
        if let Some(level) = compressed.filter(|_| empty) {
            output.write_all(&gzip(&[], level, Vec::new())?)?;
        }
        output.flush()?;
    }
    Ok(())
}
