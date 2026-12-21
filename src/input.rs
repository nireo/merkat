//! Streaming FASTA/FASTQ/BAM/CRAM input with automatic gzip detection and
//! concurrent decompression.
//!
//! What a file is, its first bytes say: gzip or not, and FASTA, FASTQ, BAM (see
//! [`crate::bam`]) or CRAM (see [`crate::cram`]) once it is decompressed. Members of BGZF, as BAM files
//! and `bgzip` have them, are decompressed on several threads also from a pipe
//! (see [`crate::bgzf`]); another gzip file if it is one that is large enough
//! (see [`crate::pargz`]), and otherwise on one thread. A large file that is not
//! compressed is read by the threads that count it (see [`crate::plain`]).
//!
//! Headers, sequence lines, and quality lines are consumed in buffer-sized
//! fragments, never accumulated as whole records. The parser accepts LF or
//! CRLF, wrapped FASTA and FASTQ, and an unterminated final line. FASTQ
//! quality lengths are validated without storing qualities.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::{Duration, Instant};

use crate::parallel::Parsed;
use crate::{pargz, plain};
use crate::files::about;
use crate::{Counter, ParallelInput, Reference, bam, bgzf, cram, gzip, invalid, refused};

const BUFFER_SIZE: usize = 64 * 1024;
/// Input read buffer. Larger reads mean fewer syscalls and fewer FASTQ
/// records straddling a refill, which fall back to the line-by-line parser.
const READ_BUFFER_SIZE: usize = 256 * 1024;
/// Decompressed bytes handed from the decoder thread to the parser at a time.
const DECODED_CHUNK_SIZE: usize = 1024 * 1024;
/// A decoded chunk's allocation: room for the decoder's window before the
/// data and its slack after (see `crate::gzip`).
const DECODED_BUFFER_SIZE: usize = gzip::WINDOW + DECODED_CHUNK_SIZE + gzip::SLACK;

/// Record and base counts reported after streaming FASTA/FASTQ input.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct InputStats {
    pub records: u64,
    pub bases: u64,
}

/// Periodic progress update emitted while streaming input.
#[derive(Debug, Clone, Copy)]
pub struct Progress<'a> {
    /// File currently being read when multiple files are read concurrently.
    pub source: Option<&'a Path>,
    pub records: u64,
    pub bases: u64,
    /// Distinct k-mers counted so far in single-threaded mode; `None` when
    /// counting asynchronously on worker threads.
    pub distinct: Option<usize>,
    pub elapsed: Duration,
}

/// Callback invoked periodically with [`Progress`] updates while reading input.
pub type ProgressCallback<'p> = &'p (dyn Fn(Progress<'_>) -> io::Result<()> + Sync);

struct SerialBuffer<'a> {
    counter: &'a mut Counter,
    // Batch up to 64 KiB of new sequence bytes from one or more records, then
    // count them together. `ends` closes each finished record in the batch;
    // the current record starts at `record_start`. Each flush keeps the current
    // record's last k-1 bytes so windows continue across flushes.
    overlap: Vec<u8>,
    ends: Vec<usize>,
    record_start: usize,
    pending: usize,
    k: usize,
}

impl SerialBuffer<'_> {
    fn start_record(&mut self) {
        if self.overlap.len() > self.record_start {
            self.ends.push(self.overlap.len());
        }
        self.record_start = self.overlap.len();
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.pending == 0 {
            return Ok(());
        }
        let (bytes, mut start) = (&self.overlap, 0);
        let records = self
            .ends
            .iter()
            .copied()
            .chain(std::iter::once(bytes.len()))
            .map(|end| {
                let record = &bytes[start..end];
                start = end;
                record
            });
        self.counter.add_records(records)?;
        let keep = (self.k - 1).min(self.overlap.len() - self.record_start);
        let start = self.overlap.len() - keep;
        self.overlap.copy_within(start.., 0);
        self.overlap.truncate(keep);
        self.ends.clear();
        self.record_start = 0;
        self.pending = 0;
        Ok(())
    }

    fn push(&mut self, mut remaining: &[u8]) -> io::Result<()> {
        while !remaining.is_empty() {
            let take = remaining.len().min(BUFFER_SIZE - self.pending);
            self.overlap.extend_from_slice(&remaining[..take]);
            self.pending += take;
            remaining = &remaining[take..];
            if self.pending == BUFFER_SIZE {
                self.flush()?;
            }
        }
        Ok(())
    }
}

enum CountSink<'a> {
    Serial(SerialBuffer<'a>),
    Parallel(ParallelInput<'a>),
}

/// Files smaller than this are read and decompressed at once by the thread that
/// parses them: starting another takes longer than what it could do meanwhile.
const SMALL_FILE: u64 = if cfg!(test) { 64 * 1024 } else { 256 * 1024 };

/// What small files are read into and decompressed with, one after the other.
#[derive(Default)]
struct SmallFiles {
    bytes: Vec<u8>,
    decoder: Option<gzip::GzDecoder<io::Cursor<Vec<u8>>>>,
    chunk: Vec<u8>,
}

/// Streams one or more FASTA/FASTQ/BAM/CRAM readers or files into a serial [`Counter`]
/// or a [`ParallelInput`] producer, with optional periodic progress callbacks.
pub struct Stream<'a, 'p> {
    counter: CountSink<'a>,
    records: u64,
    bases: u64,
    on_progress: Option<ProgressCallback<'p>>,
    started: Instant,
    last_report: Instant,
    source: Option<PathBuf>,
    /// Threads that decompress a gzip file.
    decoders: usize,
    /// Concurrent file-reading streams sharing the counter.
    readers: usize,
    /// The genome that CRAM files were compressed against.
    reference: Option<Arc<Reference>>,
    small: SmallFiles,
}

impl<'a, 'p> Stream<'a, 'p> {
    /// Create a stream that batches and counts into `counter`.
    pub fn serial(counter: &'a mut Counter) -> Self {
        let k = counter.k();
        let sink = CountSink::Serial(SerialBuffer {
            counter,
            overlap: Vec::new(),
            ends: Vec::new(),
            record_start: 0,
            pending: 0,
            k,
        });
        Self::with_sink(sink, 1)
    }

    /// Create a stream that feeds a [`ParallelInput`] producer.
    pub fn parallel(input: ParallelInput<'a>) -> Self {
        let (decoders, reference) = (input.decoders(), input.reference());
        Self::with_sink(CountSink::Parallel(input), decoders).with_reference(reference)
    }

    fn with_sink(counter: CountSink<'a>, decoders: usize) -> Self {
        let now = Instant::now();
        Self {
            counter,
            records: 0,
            bases: 0,
            on_progress: None,
            started: now,
            last_report: now,
            source: None,
            decoders,
            readers: 1,
            reference: None,
            small: SmallFiles::default(),
        }
    }

    /// Share the decompressing threads with `readers - 1` other streams.
    fn with_readers(mut self, readers: usize) -> Self {
        self.readers = readers.max(1);
        self.decoders = (self.decoders / self.readers).max(1);
        self
    }

    /// Read CRAM files with the genome that they were compressed against.
    pub fn with_reference(mut self, reference: Option<Arc<Reference>>) -> Self {
        self.reference = reference;
        self
    }

    /// Call `on_progress` about once per second while reading input.
    pub fn with_progress(mut self, on_progress: ProgressCallback<'p>) -> Self {
        self.on_progress = Some(on_progress);
        self
    }

    /// Attach a source path label reported in [`Progress::source`].
    pub fn with_source(mut self, source: impl Into<PathBuf>) -> Self {
        self.source = Some(source.into());
        self
    }

    /// Read FASTA, FASTQ, BAM or CRAM input from `reader`, auto-detecting it and
    /// gzip from the content rather than a file extension.
    pub fn add_reader<R: Read + Send + 'static>(&mut self, reader: R) -> io::Result<()> {
        count_reader(reader, self)
    }

    /// Open `path` and read FASTA, FASTQ, BAM or CRAM input from it, auto-detecting
    /// it and gzip from content. Errors are prefixed with `path`, unless they
    /// are of the threads that count, which has nothing to do with the file.
    pub fn add_file(&mut self, path: impl AsRef<Path>) -> io::Result<()> {
        let path = path.as_ref();
        let result = File::open(path).and_then(|file| count_file(file, path, self));
        result.map_err(|error| {
            if let CountSink::Parallel(input) = &self.counter
                && let Err(failure) = input.check()
            {
                return failure.into();
            }
            about(path)(error)
        })
    }

    /// Flush buffered sequence data, finalize any parallel producer, and return
    /// the total records and bases read.
    pub fn finish(mut self) -> io::Result<InputStats> {
        self.flush()?;
        if let CountSink::Parallel(input) = self.counter {
            input.finish()?;
        }
        Ok(InputStats {
            records: self.records,
            bases: self.bases,
        })
    }

    /// [`Self::add_file`] in parts, however small the file is.
    #[cfg(test)]
    pub(crate) fn add_parts(&mut self, path: &Path) -> io::Result<()> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        let left = count_parts(file, length, path, self).map_err(about(path))?;
        assert!(left.is_none(), "the file was not read in parts");
        Ok(())
    }

    /// As if the last progress was long ago.
    #[cfg(test)]
    pub(crate) fn overdue(mut self) -> Self {
        self.last_report -= Duration::from_secs(2);
        self
    }

    #[cfg(test)]
    fn serial_buffer(&self) -> &SerialBuffer<'a> {
        match &self.counter {
            CountSink::Serial(serial) => serial,
            CountSink::Parallel(_) => panic!("expected serial sink"),
        }
    }

    /// Read what follows as of `sample`, if samples are counted apart.
    fn set_sample(&mut self, sample: u32) -> io::Result<()> {
        if let CountSink::Parallel(input) = &mut self.counter {
            input.set_sample(sample)?;
        }
        Ok(())
    }

    fn start_record(&mut self) -> io::Result<()> {
        match &mut self.counter {
            CountSink::Parallel(counter) => counter.start_record(),
            CountSink::Serial(serial) => serial.start_record(),
        }
        self.records += 1;
        Ok(())
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.counter {
            CountSink::Serial(serial) => serial.flush(),
            CountSink::Parallel(_) => Ok(()),
        }
    }

    fn sequence(&mut self, bytes: &[u8]) -> io::Result<()> {
        match &mut self.counter {
            CountSink::Parallel(counter) => counter.add_sequence(bytes)?,
            CountSink::Serial(serial) => serial.push(bytes)?,
        }
        self.bases += bytes.len() as u64;
        self.report()
    }

    /// Call `on_progress`, unless that was less than a second ago.
    fn report(&mut self) -> io::Result<()> {
        if let Some(report) = self.on_progress
            && self.last_report.elapsed() >= Duration::from_secs(1)
        {
            self.flush()?;
            report(Progress {
                source: self.source.as_deref(),
                records: self.records,
                bases: self.bases,
                distinct: match &self.counter {
                    CountSink::Serial(serial) => Some(serial.counter.len()),
                    CountSink::Parallel(_) => None,
                },
                elapsed: self.started.elapsed(),
            })?;
            self.last_report = Instant::now();
        }
        Ok(())
    }
}

fn concurrent_file(path: &Path) -> bool {
    fn descriptor_alias(path: &Path) -> bool {
        path == Path::new("/dev/stdin")
            || path.starts_with("/dev/fd")
            || path.starts_with("/proc/self/fd")
            || path.starts_with("/proc/thread-self/fd")
    }
    if descriptor_alias(path) {
        return false;
    }
    let Ok(resolved) = std::fs::canonicalize(path) else {
        return false;
    };
    // fdescfs can report a regular file while opening it duplicates a shared
    // descriptor offset. Resolve symlinks so these aliases also stay ordered.
    !descriptor_alias(&resolved) && std::fs::metadata(path).is_ok_and(|metadata| metadata.is_file())
}

/// Count FASTA/FASTQ/BAM/CRAM files into parallel producers created by `input`, using
/// up to `readers` concurrent file-reading threads when every path is a regular
/// file.
///
/// Non-regular files (such as FIFOs or descriptor aliases) are read
/// sequentially on the calling thread so an error in one file cannot block on
/// another open pipe.
pub fn count_parallel_files<'a, P: AsRef<Path> + Sync>(
    input: impl Fn() -> ParallelInput<'a> + Sync,
    paths: &[P],
    readers: usize,
    on_progress: Option<ProgressCallback<'_>>,
) -> io::Result<InputStats> {
    count_sample_files(input, paths, |_| 0, readers, on_progress)
}

/// [`count_parallel_files`], where the file at an index is of the sample that
/// `sample_of` says.
pub(crate) fn count_sample_files<'a, P: AsRef<Path> + Sync>(
    input: impl Fn() -> ParallelInput<'a> + Sync,
    paths: &[P],
    sample_of: impl Fn(usize) -> u32 + Sync,
    readers: usize,
    on_progress: Option<ProgressCallback<'_>>,
) -> io::Result<InputStats> {
    if readers == 0 {
        return Err(refused("reader count must be greater than zero"));
    }
    // Blocking devices/FIFOs (including stdin aliases) cannot be interrupted
    // when another file fails. Only regular files use concurrent readers.
    if readers <= 1
        || paths.len() <= 1
        || !paths.iter().all(|path| concurrent_file(path.as_ref()))
    {
        // One that is missing should not be found only after those before it.
        for path in paths.iter().map(AsRef::as_ref) {
            std::fs::metadata(path).map_err(about(path))?;
        }
        let mut stream = Stream { on_progress, ..Stream::parallel(input()) };
        for (index, path) in paths.iter().enumerate() {
            stream.set_sample(sample_of(index))?;
            stream.add_file(path)?;
        }
        return stream.finish();
    }
    let readers = readers.min(paths.len());
    let (next, failed) = (AtomicUsize::new(0), AtomicBool::new(false));
    let read = || {
        // All files of a thread share its batches, which are then full however
        // small the files are.
        let stream = Stream::parallel(input()).with_readers(readers);
        let mut stream = Stream { on_progress, ..stream };
        // (Others go no further than the file that they are at.)
        while !failed.load(Ordering::Relaxed)
            && let index = next.fetch_add(1, Ordering::Relaxed)
            && let Some(path) = paths.get(index)
        {
            let path = path.as_ref();
            stream.set_sample(sample_of(index))?;
            stream = stream.with_source(path);
            stream.add_file(path)?;
        }
        stream.finish()
    };
    let read = || read().inspect_err(|_| failed.store(true, Ordering::Relaxed));
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for index in 1..readers {
            let builder = std::thread::Builder::new().name(format!("reader-{index}"));
            handles.push(builder.spawn_scoped(scope, read)?);
        }
        // This thread is one of them, so that `on_progress` is also called on
        // it: only there can it see that Python was interrupted.
        let mut totals = read()?;
        for handle in handles {
            let stats = handle
                .join()
                .map_err(|_| io::Error::other("input reader failed"))??;
            totals.records += stats.records;
            totals.bases += stats.bases;
        }
        Ok(totals)
    })
}

/// Count a file, decompressing it on several threads if it is large enough.
fn count_file(mut file: File, path: &Path, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    let metadata = file.metadata()?;
    if metadata.is_file() && metadata.len() < SMALL_FILE {
        return count_small_file(&mut file, counting);
    }
    let file = {
        let coop = match &counting.counter {
            CountSink::Parallel(input) => {
                let avail = std::thread::available_parallelism().map_or(0, usize::from);
                let spare = avail.saturating_sub(input.threads());
                let extra = (spare / counting.readers).min(1);
                Some((input.decode_hub(), extra))
            }
            CountSink::Serial(_) => None,
        };
        match decode_in_parallel(file, path, counting.decoders, coop)? {
            Ok((decoded, _guard)) => return count_decoded_pargz(decoded, counting),
            Err(file) => file,
        }
    };
    let file = match count_parts(file, metadata.len(), path, counting)? {
        None => return Ok(()),
        Some(file) => file,
    };
    count_reader(file, counting)
}

/// Plain files smaller than this are read by one thread.
const SMALLEST_IN_PARTS: u64 = if cfg!(test) { 1 } else { 2 << 20 };
/// So are all if fewer threads than this count: it keeps up with them, and is
/// one more than they are.
const FEWEST_THREADS: usize = if cfg!(test) { 1 } else { 3 };

/// Have the threads that count read a large FASTA or FASTQ file that is not
/// compressed, each some parts of it (see [`crate::plain`]). Returns any other
/// file, at its start.
fn count_parts(
    mut file: File,
    length: u64,
    path: &Path,
    counting: &mut Stream<'_, '_>,
) -> io::Result<Option<File>> {
    let CountSink::Parallel(input) = &counting.counter else {
        return Ok(Some(file));
    };
    let (k, threads) = (input.k(), input.threads());
    if threads < FEWEST_THREADS || length < SMALLEST_IN_PARTS || !concurrent_file(path) {
        return Ok(Some(file));
    }
    let mut first = [0];
    file.read_exact(&mut first)?;
    io::Seek::rewind(&mut file)?;
    let format = match first[0] {
        b'>' => plain::Format::Fasta,
        b'@' => plain::Format::Fastq,
        _ => return Ok(Some(file)),
    };
    let plain = Arc::new(plain::Plain::new(file, length, format, k, threads));
    let (records, bases) = (counting.records, counting.bases);
    let mut parts = plain.parts();
    let mut taken = 0;
    let mut parser = plain::Parser::default();
    while let Some(read) = plain.progress() {
        (counting.records, counting.bases) = (records + read.0, bases + read.1);
        if let Err(error) = counting.report() {
            plain.finish();
            return Err(error);
        }
        let CountSink::Parallel(input) = &mut counting.counter else { unreachable!("it was") };
        let Some(part) = parts.next() else {
            if plain.wait(taken) {
                break;
            }
            continue;
        };
        taken += 1;
        if input.is_full() {
            // Rather than wait for them, do some of it here.
            for sequence in part.parse(&mut parser).into_iter().flatten() {
                input.add_record(sequence)?;
            }
        } else {
            input.submit_part(part)?;
        }
    }
    let CountSink::Parallel(input) = &mut counting.counter else { unreachable!("it was") };
    let Some((mut file, end)) = plain.finish() else {
        return Err(input.failed().into());
    };
    // What is left, if anything, is for the parser of streams: it also says
    // what is wrong with it.
    (counting.records, counting.bases) = (records + end.records, bases + end.bases);
    input.start_record();
    input.add_sequence(&end.bases_before)?;
    io::Seek::seek(&mut file, io::SeekFrom::Start(end.offset))?;
    let reader = BufReader::with_capacity(READ_BUFFER_SIZE, file);
    let mut lines = Lines { reader, number: end.lines };
    match (format, end.line) {
        (plain::Format::Fastq, _) => fastq(&mut lines, counting)?,
        (plain::Format::Fasta, line) => {
            match line {
                plain::Line::Start => {}
                plain::Line::Header { named } => lines.rest_of_header(named)?,
                plain::Line::Sequence => {
                    lines.sequence(counting)?;
                }
            }
            fasta(&mut lines, counting)?;
        }
    }
    Ok(None)
}

/// A parallel gzip decoder together with its optional cooperative worker guard.
type ParallelDecoded = (
    Decoded<pargz::ParallelDecoder>,
    Option<crate::parallel::HelperGuard>,
);

/// The decoded bytes of a large gzip file, decompressed on `decoders` threads
/// (or cooperatively on counting workers when `coop` is provided), or else the
/// file, at its start: also if it is BGZF, which is decompressed on as many
/// threads without knowing that it is a file.
fn decode_in_parallel(
    file: File,
    path: &Path,
    decoders: usize,
    coop: Option<(std::sync::Arc<crate::parallel::DecodeHub>, usize)>,
) -> io::Result<Result<ParallelDecoded, File>> {
    // Reads of a descriptor that is shared must move it along, which those of
    // the threads do not.
    if decoders > 1 && concurrent_file(path) {
        let metadata = file.metadata()?;
        let mut start = [0; bgzf::HEADER];
        if metadata.is_file()
            && metadata.len() >= pargz::MIN_FILE
            && pargz::read_full_at(&file, &mut start, 0)? == start.len()
            && start.starts_with(&GZIP)
            && bgzf::member_length(&start).is_none()
        {
            if let Some((hub, extra_threads)) = coop {
                let active = decoders + extra_threads;
                let skip = (active * 3 / 4).max(2);
                let ahead = (active + 1).max(4);
                let (decoder, helper) = pargz::ParallelDecoder::new_cooperative(
                    file,
                    metadata.len(),
                    skip,
                    ahead,
                    extra_threads,
                    hub.wakeup(),
                )?;
                let guard = hub.register(helper);
                return Ok(Ok((Decoded::new(decoder), Some(guard))));
            }
            let decoder = pargz::ParallelDecoder::new(file, metadata.len(), decoders)?;
            return Ok(Ok((Decoded::new(decoder), None)));
        }
        // Looking at the start of the file has moved past it.
        #[cfg(windows)]
        if metadata.is_file() {
            io::Seek::rewind(&mut &file)?;
        }
    }
    Ok(Err(file))
}

/// Count a file that is small, unless it turns out to have grown.
fn count_small_file(file: &mut File, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    let mut small = std::mem::take(&mut counting.small);
    small.bytes.clear();
    let mut limited = Read::take(&mut *file, SMALL_FILE);
    let result = limited.read_to_end(&mut small.bytes).and_then(|read| {
        if read as u64 == SMALL_FILE {
            // Not as small as it was; the rest comes after what was read.
            let read = std::mem::take(&mut small.bytes);
            let rest = file.try_clone()?;
            return count_reader(io::Cursor::new(read).chain(rest), counting);
        }
        if !small.bytes.starts_with(&GZIP) {
            return count(small.bytes.as_slice(), counting);
        }
        let reader = io::Cursor::new(std::mem::take(&mut small.bytes));
        let decoder = match &mut small.decoder {
            Some(decoder) => {
                decoder.reset(reader);
                decoder
            }
            none => none.insert(gzip::GzDecoder::new(reader)),
        };
        small.chunk.resize(DECODED_BUFFER_SIZE, 0);
        let mut decoded = Decoded {
            source: Inline(decoder),
            chunk: std::mem::take(&mut small.chunk),
            unread: 0..0,
        };
        let result = count(&mut decoded, counting);
        small.chunk = decoded.chunk;
        small.bytes = decoded.source.0.take_reader().into_inner();
        result
    });
    counting.small = small;
    result
}

/// How gzip files start.
const GZIP: [u8; 2] = [0x1f, 0x8b];

/// How a stream is compressed.
enum Compression {
    None,
    Gzip,
    Bgzf,
}

/// How a stream is compressed, and the stream. Its bytes say that rather than
/// the extension of a name, including for stdin.
fn sniff<R: Read + Send + 'static>(
    mut reader: R,
) -> io::Result<(Compression, impl Read + Send + 'static)> {
    // Not through a second buffer, which would copy all input twice.
    let mut start = Vec::with_capacity(bgzf::HEADER);
    reader.by_ref().take(GZIP.len() as u64).read_to_end(&mut start)?;
    let mut compression = Compression::None;
    if start == GZIP {
        // All of gzip is longer than this.
        let more = (bgzf::HEADER - GZIP.len()) as u64;
        reader.by_ref().take(more).read_to_end(&mut start)?;
        compression = match bgzf::member_length(&start) {
            Some(_) => Compression::Bgzf,
            None => Compression::Gzip,
        };
    }
    Ok((compression, io::Cursor::new(start).chain(reader)))
}

fn count_reader<R: Read + Send + 'static>(
    reader: R,
    counting: &mut Stream<'_, '_>,
) -> io::Result<()> {
    let (compression, reader) = sniff(reader)?;
    match compression {
        Compression::Bgzf => count(decode_bgzf(reader, counting.decoders)?, counting),
        Compression::Gzip => count(decode_on_a_thread(reader)?, counting),
        Compression::None => {
            count(BufReader::with_capacity(READ_BUFFER_SIZE, reader), counting)
        }
    }
}

/// Decompress BGZF on `decoders` threads while its output is consumed.
fn decode_bgzf<R: Read + Send + 'static>(
    reader: R,
    decoders: usize,
) -> io::Result<Decoded<Members>> {
    let decoder = bgzf::BgzfDecoder::new(reader, decoders)?;
    Ok(Decoded::new(Members::Bgzf(decoder)))
}

/// Decompress `reader` on a thread of its own while its output is consumed.
///
/// Inflating and parsing a single gzip stream are both sequential, but they
/// need not share a thread. Bounded, recycled chunks keep memory constant.
/// Decoder errors arrive after all bytes decoded before them, in stream order.
/// Each chunk holds whatever the input read so far decodes to, so input
/// arriving slowly (such as from a pipe) is parsed as soon as it can be
/// decoded.
///
/// The decoder thread owns its input, which it buffers. When parsing fails,
/// what this returns is dropped without waiting for the thread: a decoder
/// blocked reading a slow pipe would otherwise delay the error. It exits at its
/// next send (or with the process).
fn decode_on_a_thread<R: Read + Send + 'static>(reader: R) -> io::Result<Decoded<DecodingThread>> {
    let (sender, receiver) = crossbeam_channel::bounded(4);
    let (recycle, recycled) = crossbeam_channel::bounded(8);
    let mut decoder = gzip::GzDecoder::new(reader);
    let thread = std::thread::Builder::new()
        .name("decoder".into())
        .spawn(move || decode_chunks(&mut decoder, &sender, &recycled))?;
    Ok(Decoded::new(DecodingThread {
        receiver,
        recycle,
        thread: Some(thread),
    }))
}

/// Send what `decoder` decodes, a chunk at a time, until the end of its
/// stream, an error, or no one takes them any more.
fn decode_chunks<R: Read>(
    decoder: &mut gzip::GzDecoder<R>,
    sender: &crossbeam_channel::Sender<io::Result<(Vec<u8>, usize)>>,
    recycled: &crossbeam_channel::Receiver<Vec<u8>>,
) {
    loop {
        // Buffers keep their full length; the decoded bytes follow the first
        // `gzip::WINDOW`.
        let mut chunk = recycled
            .try_recv()
            .unwrap_or_else(|_| vec![0; DECODED_BUFFER_SIZE]);
        match decoder.read_chunk(&mut chunk) {
            Ok(0) => return, // End of stream: dropping the sender signals EOF.
            Ok(len) => {
                if sender.send(Ok((chunk, len))).is_err() {
                    return; // The parser stopped early.
                }
            }
            Err(error) => {
                let _ = sender.send(Err(error));
                return;
            }
        }
    }
}

/// The text of a FASTA or FASTQ file, or of stdin if `path` is '-', or that of
/// a BAM file as FASTQ; gzip or not, all as its first bytes say. BGZF and large
/// gzip files are decompressed on up to `decoders` threads, and other streams
/// on a thread of their own.
pub(crate) fn decoded(path: &Path, decoders: usize) -> io::Result<Box<dyn BufRead + Send>> {
    let mut decoded = decompressed(path, decoders)?;
    match decoded.fill_buf()?.first() {
        Some(b'B') => Ok(Box::new(bam::Fastq::new(decoded)?)),
        Some(b'C') => Err(invalid(
            "CRAM files can be counted, but not read here yet: 'samtools fastq' writes their reads",
        )),
        _ => Ok(decoded),
    }
}

fn decompressed(path: &Path, decoders: usize) -> io::Result<Box<dyn BufRead + Send>> {
    if path.as_os_str() == "-" {
        return decompressed_stream(io::stdin(), decoders);
    }
    let file = File::open(path)?;
    let file = match decode_in_parallel(file, path, decoders, None)? {
        Ok((decoded, _)) => return Ok(Box::new(decoded)),
        Err(file) => file,
    };
    decompressed_stream(file, decoders)
}

fn decompressed_stream<R: Read + Send + 'static>(
    reader: R,
    decoders: usize,
) -> io::Result<Box<dyn BufRead + Send>> {
    let (compression, reader) = sniff(reader)?;
    Ok(match compression {
        Compression::Bgzf => Box::new(decode_bgzf(reader, decoders)?),
        Compression::Gzip => Box::new(decode_on_a_thread(reader)?),
        Compression::None => Box::new(BufReader::with_capacity(READ_BUFFER_SIZE, reader)),
    })
}

/// Where decoded chunks come from.
trait DecodedSource {
    /// The next chunk and which of its bytes were decoded, none at the end,
    /// in exchange for the chunk before.
    fn next(&mut self, used: Vec<u8>) -> io::Result<(Vec<u8>, Range<usize>)>;
}

/// Decompresses a chunk when it is wanted.
struct Inline<'a>(&'a mut gzip::GzDecoder<io::Cursor<Vec<u8>>>);

impl DecodedSource for Inline<'_> {
    fn next(&mut self, mut used: Vec<u8>) -> io::Result<(Vec<u8>, Range<usize>)> {
        let length = self.0.read_chunk(&mut used)?;
        Ok((used, gzip::WINDOW..gzip::WINDOW + length))
    }
}

/// Decompresses a stream on a thread of its own, for as long as it is read.
struct DecodingThread {
    receiver: crossbeam_channel::Receiver<io::Result<(Vec<u8>, usize)>>,
    recycle: crossbeam_channel::Sender<Vec<u8>>,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl DecodedSource for DecodingThread {
    fn next(&mut self, used: Vec<u8>) -> io::Result<(Vec<u8>, Range<usize>)> {
        // Only full-size buffers are reused for decoding.
        if used.len() == DECODED_BUFFER_SIZE {
            let _ = self.recycle.try_send(used);
        }
        match self.receiver.recv() {
            Ok(chunk) => chunk.map(|(chunk, len)| (chunk, gzip::WINDOW..gzip::WINDOW + len)),
            Err(_) => {
                // The stream ended, unless the decoder failed without saying
                // so, which would leave it cut short.
                if let Some(thread) = self.thread.take()
                    && thread.join().is_err()
                {
                    return Err(io::Error::other("gzip decoder failed"));
                }
                Ok((Vec::new(), 0..0))
            }
        }
    }
}

impl DecodedSource for pargz::ParallelDecoder {
    fn next(&mut self, used: Vec<u8>) -> io::Result<(Vec<u8>, Range<usize>)> {
        self.recycle(used);
        self.next_part()
    }
}

/// Decompresses BGZF, and what follows it if that is something else.
enum Members {
    Bgzf(bgzf::BgzfDecoder),
    Rest(DecodingThread),
}

impl DecodedSource for Members {
    fn next(&mut self, used: Vec<u8>) -> io::Result<(Vec<u8>, Range<usize>)> {
        if let Self::Bgzf(decoder) = self {
            decoder.recycle(used);
            match decoder.next_part()? {
                bgzf::Part::Bytes(bytes, length) => return Ok((bytes, 0..length)),
                bgzf::Part::End => return Ok((Vec::new(), 0..0)),
                bgzf::Part::Rest(rest) => *self = Self::Rest(decode_on_a_thread(rest)?.source),
            }
            return self.next(Vec::new());
        }
        let Self::Rest(decoding) = self else { unreachable!("it is the other") };
        decoding.next(used)
    }
}

/// A `BufRead` view over decoded chunks.
struct Decoded<S> {
    source: S,
    // The current chunk, and which of its bytes are unread.
    chunk: Vec<u8>,
    unread: Range<usize>,
}

impl<S> Decoded<S> {
    fn new(source: S) -> Self {
        Self { source, chunk: Vec::new(), unread: 0..0 }
    }
}

impl<S: DecodedSource> Read for Decoded<S> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let len = available.len().min(buffer.len());
        buffer[..len].copy_from_slice(&available[..len]);
        self.consume(len);
        Ok(len)
    }
}

impl<S: DecodedSource> BufRead for Decoded<S> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.unread.is_empty() {
            let used = std::mem::take(&mut self.chunk);
            self.unread = 0..0;
            (self.chunk, self.unread) = self.source.next(used)?;
        }
        Ok(&self.chunk[self.unread.clone()])
    }

    fn consume(&mut self, amount: usize) {
        self.unread.start = (self.unread.start + amount).min(self.unread.end);
    }
}

/// An error about a line.
fn on_line(line: u64) -> impl Fn(io::Error) -> io::Error {
    move |error| io::Error::new(error.kind(), format!("line {line}: {error}"))
}

struct Lines<R> {
    reader: R,
    number: u64,
}

impl<R: BufRead> Lines<R> {
    fn peek(&mut self) -> io::Result<Option<u8>> {
        Ok(self.reader.fill_buf()?.first().copied())
    }

    fn line(&mut self, mut visit: impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<u64> {
        self.number += 1;
        self.line_inner(&mut visit).map_err(on_line(self.number))
    }

    fn line_inner(&mut self, visit: &mut impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<u64> {
        let mut length = 0_u64;
        // A CR at the end of a buffer might be half of a CRLF. Withhold it
        // until the next fragment, so even a split CRLF is removed correctly.
        let mut pending_cr = false;
        loop {
            let buffer = self.reader.fill_buf()?;
            if buffer.is_empty() {
                return Ok(length);
            }
            let newline = memchr::memchr(b'\n', buffer);
            let end = newline.unwrap_or(buffer.len());
            let mut bytes = &buffer[..end];
            if pending_cr && !bytes.is_empty() {
                visit(b"\r")?;
                length = length
                    .checked_add(1)
                    .ok_or_else(|| invalid("line too long"))?;
            }
            pending_cr = bytes.last() == Some(&b'\r');
            if pending_cr {
                bytes = &bytes[..bytes.len() - 1];
            }
            if !bytes.is_empty() {
                visit(bytes)?;
                length = length
                    .checked_add(bytes.len() as u64)
                    .ok_or_else(|| invalid("line too long"))?;
            }
            self.reader.consume(end + usize::from(newline.is_some()));
            if newline.is_some() {
                return Ok(length);
            }
        }
    }

    /// Read a header, whose '>' or '@' has been peeked at.
    fn header(&mut self) -> io::Result<()> {
        self.reader.consume(1);
        self.rest_of_header(false)
    }

    /// Read on in a header that has had a name already if it is `named`.
    fn rest_of_header(&mut self, mut named: bool) -> io::Result<()> {
        self.line(|bytes| {
            named |= has_name(bytes);
            Ok(())
        })?;
        match named {
            true => Ok(()),
            false => Err(invalid(format!("line {}: missing record name", self.number))),
        }
    }

    fn sequence(&mut self, counting: &mut Stream<'_, '_>) -> io::Result<u64> {
        self.line(|bytes| {
            if !valid_sequence(bytes) {
                return Err(invalid(
                    "invalid sequence byte (expected letters, '.' or '-')",
                ));
            }
            counting.sequence(bytes)
        })
    }

    /// Count consecutive complete, single-line FASTQ records held entirely in
    /// the current buffer, stopping before anything else.
    ///
    /// Only records the general parser would accept identically are taken
    /// here: four newline-terminated lines, a named header, no wrapping, valid
    /// bytes, and matching sequence/quality lengths. A record that straddles
    /// the buffer end, wraps, or is invalid is left unconsumed, so the general
    /// parser handles it and reports any error with the same line number.
    fn fastq_records(&mut self, counting: &mut Stream<'_, '_>) -> io::Result<()> {
        let buffer = self.reader.fill_buf()?;
        let mut consumed = 0;
        let mut records = 0;
        let mut expected_len = 0usize;
        let mut result = Ok(());
        while let Some(record) = parse_simple_fastq_record(buffer, consumed, &mut expected_len) {
            counting.start_record()?;
            if let Err(error) = counting.sequence(record.sequence) {
                result = Err(on_line(self.number + 4 * records + 2)(error));
                break;
            }
            consumed = record.end;
            records += 1;
        }
        self.reader.consume(consumed);
        self.number += 4 * records;
        result
    }

    /// Count consecutive complete FASTA lines held in the current buffer,
    /// stopping before any that the general parser would not accept, or that
    /// goes on after the buffer. The same parser reads that one.
    fn fasta_lines(&mut self, counting: &mut Stream<'_, '_>) -> io::Result<()> {
        let buffer = self.reader.fill_buf()?;
        let mut newlines = Newlines::new(buffer);
        let mut consumed = 0;
        let mut lines = 0;
        let mut result = Ok(());
        while let Some(end) = newlines.next() {
            let line = without_cr(&buffer[consumed..end]);
            if let Some((b'>', name)) = line.split_first() {
                if !has_name(name) {
                    break;
                }
                counting.start_record()?;
            } else if !valid_sequence(line) {
                break;
            } else if let Err(error) = counting.sequence(line) {
                result = Err(on_line(self.number + lines + 1)(error));
                break;
            }
            consumed = end + 1;
            lines += 1;
        }
        self.reader.consume(consumed);
        self.number += lines;
        result
    }
}

/// Alphabetic ambiguity codes and alignment gaps break valid runs in Counter;
/// whitespace and structural punctuation are errors.
#[inline]
pub(crate) fn valid_sequence(bytes: &[u8]) -> bool {
    #[cfg(target_arch = "aarch64")]
    {
        use core::arch::aarch64::*;
        if bytes.len() >= 16 {
            // SAFETY: NEON is baseline on aarch64 and all loads are in bounds.
            unsafe {
                let low_bit = vdupq_n_u8(0x20);
                let a = vdupq_n_u8(b'a');
                let n26 = vdupq_n_u8(26);
                let dot = vdupq_n_u8(b'.');
                let dash = vdupq_n_u8(b'-');
                let mut ok = vdupq_n_u8(0xff);
                let check = |v: uint8x16_t| {
                    let folded = vorrq_u8(v, low_bit);
                    let letter = vcltq_u8(vsubq_u8(folded, a), n26);
                    vorrq_u8(letter, vorrq_u8(vceqq_u8(v, dot), vceqq_u8(v, dash)))
                };
                if bytes.len() >= 64 {
                    let mut ok0 = vdupq_n_u8(0xff);
                    let mut ok1 = vdupq_n_u8(0xff);
                    let mut ok2 = vdupq_n_u8(0xff);
                    let mut ok3 = vdupq_n_u8(0xff);
                    let mut at = 0;
                    while at + 64 <= bytes.len() {
                        let v = vld1q_u8_x4(bytes.as_ptr().add(at));
                        ok0 = vandq_u8(ok0, check(v.0));
                        ok1 = vandq_u8(ok1, check(v.1));
                        ok2 = vandq_u8(ok2, check(v.2));
                        ok3 = vandq_u8(ok3, check(v.3));
                        at += 64;
                    }
                    if at < bytes.len() {
                        let v = vld1q_u8_x4(bytes.as_ptr().add(bytes.len() - 64));
                        ok0 = vandq_u8(ok0, check(v.0));
                        ok1 = vandq_u8(ok1, check(v.1));
                        ok2 = vandq_u8(ok2, check(v.2));
                        ok3 = vandq_u8(ok3, check(v.3));
                    }
                    let all = vandq_u8(vandq_u8(ok0, ok1), vandq_u8(ok2, ok3));
                    return vminvq_u8(all) != 0;
                }
                let mut at = 0;
                while at + 16 <= bytes.len() {
                    ok = vandq_u8(ok, check(vld1q_u8(bytes.as_ptr().add(at))));
                    at += 16;
                }
                if at < bytes.len() {
                    ok = vandq_u8(ok, check(vld1q_u8(bytes.as_ptr().add(bytes.len() - 16))));
                }
                return vminvq_u8(ok) != 0;
            }
        }
    }
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::*;
        if bytes.len() >= 16 {
            // SAFETY: SSE2 is baseline on x86_64 and all loads are in bounds.
            unsafe {
                let low_bit = _mm_set1_epi8(0x20);
                let sub_a = _mm_set1_epi8(b'a' as i8);
                let bias = _mm_set1_epi8(-128_i8);
                let limit = _mm_set1_epi8((26_u8 ^ 0x80) as i8);
                let dot = _mm_set1_epi8(b'.' as i8);
                let dash = _mm_set1_epi8(b'-' as i8);
                let mut ok = _mm_set1_epi8(-1);
                let check = |v: __m128i| {
                    let folded = _mm_or_si128(v, low_bit);
                    let delta = _mm_xor_si128(_mm_sub_epi8(folded, sub_a), bias);
                    let letter = _mm_cmplt_epi8(delta, limit);
                    _mm_or_si128(letter, _mm_or_si128(_mm_cmpeq_epi8(v, dot), _mm_cmpeq_epi8(v, dash)))
                };
                let mut at = 0;
                while at + 16 <= bytes.len() {
                    ok = _mm_and_si128(ok, check(_mm_loadu_si128(bytes.as_ptr().add(at).cast())));
                    at += 16;
                }
                if at < bytes.len() {
                    ok = _mm_and_si128(
                        ok,
                        check(_mm_loadu_si128(bytes.as_ptr().add(bytes.len() - 16).cast())),
                    );
                }
                return _mm_movemask_epi8(ok) == 0xffff;
            }
        }
    }
    bytes.iter().fold(true, |valid, &byte| {
        let folded = byte | 0x20;
        valid & ((folded.wrapping_sub(b'a') < 26) | (byte == b'.') | (byte == b'-'))
    })
}

/// Quality scores are printable ASCII, '!' through '~'.
#[inline]
pub(crate) fn valid_quality(bytes: &[u8]) -> bool {
    #[cfg(target_arch = "aarch64")]
    {
        use core::arch::aarch64::*;
        if bytes.len() >= 16 {
            // SAFETY: NEON is baseline on aarch64 and all loads are in bounds.
            unsafe {
                let bang = vdupq_n_u8(b'!');
                let range = vdupq_n_u8(b'~' - b'!');
                if bytes.len() >= 64 {
                    let mut b0 = vdupq_n_u8(0);
                    let mut b1 = vdupq_n_u8(0);
                    let mut b2 = vdupq_n_u8(0);
                    let mut b3 = vdupq_n_u8(0);
                    let mut at = 0;
                    while at + 64 <= bytes.len() {
                        let v = vld1q_u8_x4(bytes.as_ptr().add(at));
                        b0 = vorrq_u8(b0, vcgtq_u8(vsubq_u8(v.0, bang), range));
                        b1 = vorrq_u8(b1, vcgtq_u8(vsubq_u8(v.1, bang), range));
                        b2 = vorrq_u8(b2, vcgtq_u8(vsubq_u8(v.2, bang), range));
                        b3 = vorrq_u8(b3, vcgtq_u8(vsubq_u8(v.3, bang), range));
                        at += 64;
                    }
                    if at < bytes.len() {
                        let v = vld1q_u8_x4(bytes.as_ptr().add(bytes.len() - 64));
                        b0 = vorrq_u8(b0, vcgtq_u8(vsubq_u8(v.0, bang), range));
                        b1 = vorrq_u8(b1, vcgtq_u8(vsubq_u8(v.1, bang), range));
                        b2 = vorrq_u8(b2, vcgtq_u8(vsubq_u8(v.2, bang), range));
                        b3 = vorrq_u8(b3, vcgtq_u8(vsubq_u8(v.3, bang), range));
                    }
                    let all = vorrq_u8(vorrq_u8(b0, b1), vorrq_u8(b2, b3));
                    return vmaxvq_u8(all) == 0;
                }
                let mut bad = vdupq_n_u8(0);
                let mut at = 0;
                while at + 16 <= bytes.len() {
                    let v = vld1q_u8(bytes.as_ptr().add(at));
                    bad = vorrq_u8(bad, vcgtq_u8(vsubq_u8(v, bang), range));
                    at += 16;
                }
                if at < bytes.len() {
                    let v = vld1q_u8(bytes.as_ptr().add(bytes.len() - 16));
                    bad = vorrq_u8(bad, vcgtq_u8(vsubq_u8(v, bang), range));
                }
                return vmaxvq_u8(bad) == 0;
            }
        }
    }
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::*;
        if bytes.len() >= 16 {
            // SAFETY: SSE2 is baseline on x86_64 and all loads are in bounds.
            unsafe {
                let bang = _mm_set1_epi8(b'!' as i8);
                let bias = _mm_set1_epi8(-128_i8);
                let limit = _mm_set1_epi8(((b'~' - b'!') ^ 0x80) as i8);
                let mut bad = _mm_setzero_si128();
                let mut at = 0;
                while at + 16 <= bytes.len() {
                    let v = _mm_loadu_si128(bytes.as_ptr().add(at).cast());
                    let delta = _mm_xor_si128(_mm_sub_epi8(v, bang), bias);
                    bad = _mm_or_si128(bad, _mm_cmpgt_epi8(delta, limit));
                    at += 16;
                }
                if at < bytes.len() {
                    let v = _mm_loadu_si128(bytes.as_ptr().add(bytes.len() - 16).cast());
                    let delta = _mm_xor_si128(_mm_sub_epi8(v, bang), bias);
                    bad = _mm_or_si128(bad, _mm_cmpgt_epi8(delta, limit));
                }
                return _mm_movemask_epi8(bad) == 0;
            }
        }
    }
    bytes.iter().fold(true, |valid, &byte| {
        valid & (byte.wrapping_sub(b'!') <= b'~' - b'!')
    })
}

/// Whether a header line, after its '>' or '@', names a record.
#[inline]
pub(crate) fn has_name(header: &[u8]) -> bool {
    header.iter().any(|byte| !byte.is_ascii_whitespace())
}

/// Remove one line-ending CR, matching `Lines::line`.
#[inline]
pub(crate) fn without_cr(line: &[u8]) -> &[u8] {
    line.strip_suffix(b"\r").unwrap_or(line)
}

/// The positions of the newlines in some bytes, found 64 bytes at a time.
/// Lines of reads are short: searching for the end of each on its own takes
/// longer than everything else the parser does.
pub(crate) struct Newlines<'a> {
    bytes: &'a [u8],
    /// The block being looked at, and its newlines not yet returned.
    base: usize,
    mask: u64,
}

impl<'a> Newlines<'a> {
    pub(crate) fn new(bytes: &'a [u8]) -> Self {
        let mut newlines = Self {
            bytes,
            base: 0,
            mask: 0,
        };
        newlines.look();
        newlines
    }

    #[inline(always)]
    fn look(&mut self) {
        self.mask = match self.bytes[self.base..].first_chunk() {
            Some(block) => newline_mask(block),
            None => {
                let rest = &self.bytes[self.base..];
                let mut block = [0; 64];
                block[..rest.len()].copy_from_slice(rest);
                newline_mask(&block)
            }
        };
    }

    #[inline(always)]
    pub(crate) fn next(&mut self) -> Option<usize> {
        while self.mask == 0 {
            if self.bytes.len() - self.base <= 64 {
                return None;
            }
            self.base += 64;
            self.look();
        }
        let position = self.base + self.mask.trailing_zeros() as usize;
        self.mask &= self.mask - 1;
        Some(position)
    }
}

/// A bit for each byte that is a newline, the first in the lowest bit.
#[cfg(target_arch = "aarch64")]
#[inline(always)]
fn newline_mask(block: &[u8; 64]) -> u64 {
    use core::arch::aarch64::*;
    // SAFETY: NEON is part of the baseline, and 64 bytes are loaded.
    unsafe {
        let bytes = vld1q_u8_x4(block.as_ptr());
        let newline = vdupq_n_u8(b'\n');
        let bits = vreinterpretq_u8_u64(vdupq_n_u64(0x8040_2010_0804_0201));
        let found = |bytes| vandq_u8(vceqq_u8(bytes, newline), bits);
        let low = vpaddq_u8(found(bytes.0), found(bytes.1));
        let high = vpaddq_u8(found(bytes.2), found(bytes.3));
        let sums = vpaddq_u8(low, high);
        vgetq_lane_u64::<0>(vreinterpretq_u64_u8(vpaddq_u8(sums, sums)))
    }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn newline_mask(block: &[u8; 64]) -> u64 {
    use core::arch::x86_64::*;
    // SAFETY: SSE2 is part of the baseline, and 64 bytes are loaded.
    unsafe {
        let newline = _mm_set1_epi8(b'\n' as i8);
        let found = |index: usize| {
            let bytes = _mm_loadu_si128(block.as_ptr().add(16 * index).cast());
            u64::from(_mm_movemask_epi8(_mm_cmpeq_epi8(bytes, newline)) as u32) << (16 * index)
        };
        found(0) | found(1) | found(2) | found(3)
    }
}

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
#[inline(always)]
fn newline_mask(block: &[u8; 64]) -> u64 {
    block.iter().enumerate().fold(0, |mask, (index, &byte)| {
        mask | u64::from(byte == b'\n') << index
    })
}

/// A complete four-line FASTQ record.
pub(crate) struct FastqRecord<'a> {
    pub(crate) sequence: &'a [u8],
    pub(crate) sequence_start: usize,
    /// Where the next record starts.
    pub(crate) end: usize,
}

/// Split one complete four-line FASTQ record, the one that starts at `start`,
/// from `bytes`, given the newlines from there on. Returns `None` for anything
/// the fast path does not handle.
#[inline]
pub(crate) fn split_fastq_record<'a>(
    bytes: &'a [u8],
    start: usize,
    newlines: &mut Newlines<'_>,
) -> Option<FastqRecord<'a>> {
    if bytes.get(start) != Some(&b'@') {
        return None;
    }
    let header_end = newlines.next()?;
    let sequence_end = newlines.next()?;
    // Anything other than '+' here is a wrapped sequence (or an error).
    if bytes.get(sequence_end + 1) != Some(&b'+') {
        return None;
    }
    let separator_end = newlines.next()?;
    let quality_end = newlines.next()?;
    let header = without_cr(&bytes[start + 1..header_end]);
    let sequence = without_cr(&bytes[header_end + 1..sequence_end]);
    let quality = without_cr(&bytes[separator_end + 1..quality_end]);
    // `valid_sequence` rejects a leading '+', which the general parser would
    // read as the separator of an empty record.
    let accepted = sequence.len() == quality.len()
        && has_name(header)
        && valid_sequence(sequence)
        && valid_quality(quality);
    accepted.then_some(FastqRecord {
        sequence,
        sequence_start: header_end + 1,
        end: quality_end + 1,
    })
}

#[inline(always)]
fn find_header_newline(bytes: &[u8], from: usize) -> Option<usize> {
    if let Some(block) = bytes[from..].first_chunk::<64>() {
        let mask = newline_mask(block);
        if mask != 0 {
            return Some(from + mask.trailing_zeros() as usize);
        }
        return memchr::memchr(b'\n', &bytes[from + 64..]).map(|offset| from + 64 + offset);
    }
    memchr::memchr(b'\n', &bytes[from..]).map(|offset| from + offset)
}

/// Parse one complete, single-line FASTQ record starting at `start`, predicting
/// fixed read length `expected_len` to skip newline scanning over sequence and
/// quality lines. Falls back to scanning newlines for variable-length reads,
/// CRLF, or `+comment` lines, and returns `None` for wrapped or invalid records.
#[inline]
fn parse_simple_fastq_record<'a>(
    bytes: &'a [u8],
    start: usize,
    expected_len: &mut usize,
) -> Option<FastqRecord<'a>> {
    if bytes.get(start) != Some(&b'@') {
        return None;
    }
    let header_end = find_header_newline(bytes, start + 1)?;
    let header_ok = bytes[start + 1] > b' ' && bytes[start + 1] != b'\r';
    let len = *expected_len;
    if len > 0 {
        let seq_start = header_end + 1;
        let seq_end = seq_start + len;
        let qual_start = seq_end + 3;
        let qual_end = qual_start + len;
        if qual_end < bytes.len()
            && bytes[seq_end] == b'\n'
            && bytes[seq_end + 1] == b'+'
            && bytes[seq_end + 2] == b'\n'
            && bytes[qual_end] == b'\n'
        {
            let named = header_ok
                || without_cr(&bytes[start + 1..header_end])
                    .iter()
                    .any(|byte| !byte.is_ascii_whitespace());
            let sequence = &bytes[seq_start..seq_end];
            let quality = &bytes[qual_start..qual_end];
            // Neither valid_sequence nor valid_quality allows '\n' or '\r', so
            // both lines are guaranteed single-line LF-terminated.
            if named && valid_sequence(sequence) && valid_quality(quality) {
                return Some(FastqRecord {
                    sequence,
                    sequence_start: seq_start,
                    end: qual_end + 1,
                });
            }
        }
    }
    let seq_start = header_end + 1;
    let sequence_end = seq_start + memchr::memchr(b'\n', &bytes[seq_start..])?;
    if bytes.get(sequence_end + 1) != Some(&b'+') {
        return None;
    }
    let sep_start = sequence_end + 1;
    let separator_end = sep_start + memchr::memchr(b'\n', &bytes[sep_start..])?;
    let qual_start = separator_end + 1;
    let quality_end = qual_start + memchr::memchr(b'\n', &bytes[qual_start..])?;
    let header = without_cr(&bytes[start + 1..header_end]);
    let sequence = without_cr(&bytes[seq_start..sequence_end]);
    let quality = without_cr(&bytes[qual_start..quality_end]);
    let accepted = sequence.len() == quality.len()
        && (header_ok || header.iter().any(|byte| !byte.is_ascii_whitespace()))
        && valid_sequence(sequence)
        && valid_quality(quality);
    if accepted {
        *expected_len = sequence.len();
        Some(FastqRecord {
            sequence,
            sequence_start: seq_start,
            end: quality_end + 1,
        })
    } else {
        None
    }
}

/// Parse an entire record-aligned slice of simple FASTQ records into `(start, end)`
/// byte offsets relative to `base`, returning `(records, bases)` iff every byte
/// of `slice` was consumed as valid single-line FASTQ records.
pub(crate) fn parse_fastq_spans(
    slice: &[u8],
    base: usize,
    spans: &mut Vec<(usize, usize)>,
    expected_len: &mut usize,
) -> Option<(u64, u64)> {
    spans.clear();
    let mut at = 0;
    let mut records = 0u64;
    let mut bases = 0u64;
    while at < slice.len() {
        let record = parse_simple_fastq_record(slice, at, expected_len)?;
        spans.push((
            base + record.sequence_start,
            base + record.sequence_start + record.sequence.len(),
        ));
        records += 1;
        bases += record.sequence.len() as u64;
        at = record.end;
    }
    Some((records, bases))
}

/// Find a verified FASTQ record boundary near the end of `bytes[start..end]`
/// by scanning backwards at most 4 KiB. Returns `cut` in `(start, end]`.
fn find_fastq_cut(bytes: &[u8], start: usize, end: usize, expected_len: &mut usize) -> Option<usize> {
    let search_start = end.saturating_sub(4096).max(start);
    let mut pos = end;
    while pos > search_start {
        let rel = memchr::memrchr(b'\n', &bytes[search_start..pos])?;
        let candidate = search_start + rel + 1;
        pos = search_start + rel;
        if candidate <= start || candidate >= end || bytes[candidate] != b'@' {
            continue;
        }
        let mut probe_len = *expected_len;
        if let Some(first) = parse_simple_fastq_record(&bytes[..end], candidate, &mut probe_len)
            && (first.end == end || bytes[first.end] == b'@')
        {
            *expected_len = probe_len;
            return Some(candidate);
        }
    }
    None
}

/// Minimum decoded chunk size worth dispatching to a worker thread.
const MIN_WORKER_FASTQ_CHUNK: usize = if cfg!(test) { 4 * 1024 } else { 64 * 1024 };

/// Count a `pargz`-decoded file. When the input is single-line FASTQ and
/// counting is parallel, hand decoded chunks straight to counting workers so
/// parsing, validation, and super-k-mer cutting run in parallel with zero copy.
fn count_decoded_pargz(
    mut decoded: Decoded<pargz::ParallelDecoder>,
    counting: &mut Stream<'_, '_>,
) -> io::Result<()> {
    let mut expected_len = 0usize;
    // Where records are of more lines than four, a chunk could be cut within
    // one that has what looks like another.
    let first = decoded.fill_buf()?;
    if matches!(counting.counter, CountSink::Serial(_))
        || first.first() != Some(&b'@')
        || parse_simple_fastq_record(first, 0, &mut expected_len).is_none()
    {
        return count(decoded, counting);
    }
    let recycler = decoded.source.recycler();
    let tracker = Arc::<crate::parallel::ChunkTracker>::default();
    // Those that this thread has read, and those that workers have besides.
    let (mut records, mut bases) = (counting.records, counting.bases);
    let update = |counting: &mut Stream<'_, '_>, records, bases| {
        counting.records = records + tracker.records.load(Ordering::Relaxed);
        counting.bases = bases + tracker.bases.load(Ordering::Relaxed);
    };
    // How many records this thread had read before the file, and each chunk.
    let mut own = vec![records];
    let mut carry: Vec<u8> = Vec::new();

    loop {
        if tracker.aborted.load(Ordering::Relaxed) {
            break;
        }
        if decoded.fill_buf()?.is_empty() {
            break;
        }
        // Take the current decoded chunk directly without copying.
        let chunk = std::mem::take(&mut decoded.chunk);
        let range = std::mem::replace(&mut decoded.unread, 0..0);
        let mut start = range.start;
        let end = range.end;

        // Finish any trailing incomplete record carried from the previous chunk.
        if !carry.is_empty() {
            let orig_carry = carry.len();
            let peek = (end - start).min(4096);
            carry.extend_from_slice(&chunk[start..start + peek]);
            let mut pos = 0;
            let mut ok = true;
            while pos < orig_carry {
                let Some(rec) = parse_simple_fastq_record(&carry, pos, &mut expected_len) else {
                    ok = false;
                    break;
                };
                if let CountSink::Parallel(input) = &mut counting.counter {
                    input.add_record(rec.sequence)?;
                }
                records += 1;
                bases += rec.sequence.len() as u64;
                pos = rec.end;
            }
            if !ok {
                // Restore what is not counted of `carry`, and `chunk`, and fall
                // back to the general parser.
                carry.truncate(orig_carry);
                carry.drain(..pos);
                decoded.chunk = chunk;
                decoded.unread = range;
                break;
            }
            start += pos - orig_carry;
            carry.clear();
        }

        if end - start >= MIN_WORKER_FASTQ_CHUNK
            && let Some(cut) = find_fastq_cut(&chunk, start, end, &mut expected_len)
        {
            carry.extend_from_slice(&chunk[cut..end]);
            own.push(records);
            tracker.wait_room((counting.decoders + 1).max(2));
            let submitted = if let CountSink::Parallel(input) = &mut counting.counter {
                input.submit_fastq_chunk(chunk, start, cut, recycler.clone(), Arc::clone(&tracker))
            } else {
                unreachable!("checked parallel above")
            };
            if let Err(error) = submitted {
                tracker.wait_all();
                return Err(error.into());
            }
            update(counting, records, bases);
            counting.report()?;
            continue;
        }

        // Small tail chunk or no simple boundary found: fall back cleanly.
        decoded.chunk = chunk;
        decoded.unread = start..end;
        break;
    }

    let parsed = tracker.wait_all();
    update(counting, records, bases);

    // The lines before what is parsed here, for errors to say where they are:
    // four of every record that this thread or a worker has counted.
    let mut number = 0;
    for (parsed, own) in parsed.into_iter().zip(own.windows(2)) {
        number += 4 * (own[1] - own[0]);
        match parsed {
            Parsed::Records(records) => number += 4 * records,
            Parsed::Rejected(bytes, range) => {
                let reader = io::Cursor::new(&bytes[range]);
                let mut lines = Lines { reader, number };
                fastq(&mut lines, counting)?;
                number = lines.number;
                recycler.recycle(bytes);
            }
        }
    }
    number += 4 * (records - own[own.len() - 1]);

    // Parse any remaining carried bytes + unread decoded stream with the exact
    // general FASTQ parser.
    if !carry.is_empty() || !decoded.unread.is_empty() || !decoded.fill_buf()?.is_empty() {
        let chained = io::BufReader::with_capacity(
            READ_BUFFER_SIZE,
            io::Cursor::new(carry).chain(decoded),
        );
        let mut lines = Lines { reader: chained, number };
        fastq(&mut lines, counting)?;
    }
    counting.flush()
}

/// What is wrong with a file that is none of those that are read.
pub(crate) const NO_HEADER: &str = "line 1: expected a FASTA '>' or FASTQ '@' header, BAM or CRAM";

fn count<R: BufRead>(reader: R, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    let mut lines = Lines { reader, number: 0 };
    let result = match lines.peek()? {
        None => Ok(()),
        Some(b'>') => fasta(&mut lines, counting),
        Some(b'@') => fastq(&mut lines, counting),
        Some(b'B') => bam::Reads::new(lines.reader)?.bases(|bases| {
            counting.start_record()?;
            counting.sequence(bases)
        }),
        Some(b'C') => cram(lines.reader, counting),
        _ => Err(invalid(NO_HEADER)),
    };
    result?;
    counting.flush()
}

/// Count a CRAM file, which the threads that count decode, if there are any.
fn cram<R: BufRead>(reader: R, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    let mut containers = cram::Containers::new(reader, counting.reference.clone())?;
    if let CountSink::Serial(_) = &counting.counter {
        let mut decoder = cram::Decoder::default();
        while let Some(container) = containers.next()? {
            container.decode(&mut decoder, |slice| {
                slice.reads().try_for_each(|bases| {
                    counting.start_record()?;
                    counting.sequence(bases)
                })
            })?;
        }
        return Ok(());
    }
    let (records, bases) = (counting.records, counting.bases);
    let progress = Arc::new(cram::Progress::default());
    // What is wrong with a container matters more than what comes after it.
    let mut rest = Ok(());
    while let Some(counted) = progress.counted() {
        (counting.records, counting.bases) = (records + counted.0, bases + counted.1);
        rest = counting.report();
        let CountSink::Parallel(input) = &counting.counter else { unreachable!("it was") };
        let submit = |container| Ok(input.submit_cram(cram::Task::new(container, &progress))?);
        match rest.and_then(|()| containers.next()) {
            Ok(Some(container)) => rest = submit(container),
            Ok(None) => {
                rest = Ok(());
                break;
            }
            Err(error) => rest = Err(error),
        }
        if rest.is_err() {
            break;
        }
    }
    let counted = progress.finish()?;
    (counting.records, counting.bases) = (records + counted.0, bases + counted.1);
    rest
}

fn fasta<R: BufRead>(lines: &mut Lines<R>, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    loop {
        lines.fasta_lines(counting)?;
        let Some(first) = lines.peek()? else {
            return Ok(());
        };
        if first == b'>' {
            lines.header()?;
            counting.start_record()?;
        } else {
            lines.sequence(counting)?;
        }
    }
}

fn fastq<R: BufRead>(lines: &mut Lines<R>, counting: &mut Stream<'_, '_>) -> io::Result<()> {
    loop {
        lines.fastq_records(counting)?;
        let Some(first) = lines.peek()? else { break };
        if first != b'@' {
            return Err(invalid(format!(
                "line {}: expected a FASTQ '@' header",
                lines.number + 1
            )));
        }
        lines.header()?;
        counting.start_record()?;
        let mut sequence_length = 0_u64;
        loop {
            match lines.peek()? {
                Some(b'+') => {
                    // Optional separator text is not stored or interpreted.
                    lines.line(|_| Ok(()))?;
                    break;
                }
                Some(_) => {
                    sequence_length = sequence_length
                        .checked_add(lines.sequence(counting)?)
                        .ok_or_else(|| invalid("sequence too long"))?;
                }
                None => return Err(invalid("unexpected end of FASTQ: missing '+' separator")),
            }
        }
        let mut remaining = sequence_length;
        // Even an empty sequence requires one (empty) quality line.
        loop {
            if lines.peek()?.is_none() {
                return Err(invalid("unexpected end of FASTQ: truncated quality scores"));
            }
            lines.line(|bytes| {
                if !valid_quality(bytes) {
                    return Err(invalid(
                        "quality scores must be printable ASCII ('!' through '~')",
                    ));
                }
                remaining = remaining
                    .checked_sub(bytes.len() as u64)
                    .ok_or_else(|| invalid("more quality scores than sequence bases"))?;
                Ok(())
            })?;
            if remaining == 0 {
                break;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor};

    use crate::{Counter, DiskCounter, ParallelCounter, StrandMode};

    use super::*;
    use crate::testing::{Fails, Random, TempDir, counted, gzip, random_of, table, table_of, written};

    #[test]
    fn all_chunk_boundaries_match_whole_records_for_all_backends() {
        let records: Vec<Vec<u8>> = vec![
            b"AC".to_vec(),
            b"GT".to_vec(),
            Vec::new(),
            b"acgTNacgtACGT.--acg".to_vec(),
            b"ACGTGTCAGATTCGAC".repeat(9),
        ];
        let mut fasta = Vec::new();
        let mut fastq = Vec::new();
        for (index, record) in records.iter().enumerate() {
            fasta.extend_from_slice(format!(">record {index}\r\n").as_bytes());
            fastq.extend_from_slice(format!("@record {index}\r\n").as_bytes());
            for chunk in record.chunks(7) {
                fasta.extend_from_slice(chunk);
                fasta.extend_from_slice(b"\r\n");
                fastq.extend_from_slice(chunk);
                fastq.extend_from_slice(b"\r\n");
            }
            fastq.extend_from_slice(b"+\r\n");
            // Quality wrapping need not match sequence wrapping; '@' and '+'
            // in qualities must not be mistaken for record markers.
            let qualities: Vec<u8> = b"@+!~".iter().copied().cycle().take(record.len()).collect();
            if qualities.is_empty() {
                fastq.extend_from_slice(b"\r\n");
            }
            for chunk in qualities.chunks(11) {
                fastq.extend_from_slice(chunk);
                fastq.extend_from_slice(b"\r\n");
            }
        }
        // Exercise EOF without a newline.
        fastq.truncate(fastq.len() - 2);
        fasta.truncate(fasta.len() - 2);
        for k in [1, 32, 33, 200] {
            for strand in [StrandMode::Canonical, StrandMode::Forward] {
                let expected = counted(&records, k, strand);
                for size in [1, 7, 1024] {
                    for fixture in [&fasta, &fastq] {
                        let mut counter = Counter::new(k, strand).unwrap();
                        let mut counting = Stream::serial(&mut counter);
                        let reader = BufReader::with_capacity(size, Cursor::new(fixture));
                        count(reader, &mut counting).unwrap();
                        assert_eq!(counting.records, records.len() as u64);
                        assert_eq!(counting.bases, records.iter().map(|r| r.len() as u64).sum::<u64>());
                        assert!(counting.serial_buffer().overlap.len() < k);
                        counting.finish().unwrap();
                        assert_eq!(table(&counter), table(&expected), "k={k}, buffer={size}");
                    }
                }
            }
        }
    }

    #[test]
    fn rejects_malformed_inputs_even_with_one_byte_buffers() {
        for fixture in [
            b"ACGT\n".as_slice(),
            b">\nACGT\n",
            b"> \r\nACGT\n",
            b">x\nAC GT\n",
            b">x\nAC\rGT\n",
            b">x\nAC\xffGT\n",
            b"@x\nACGT\n",
            b"@x\nACGT\n+\n!!!\n",
            b"@x\nACGT\n+\n!!!!!\n",
            b"@x\nACGT\n+\n!! !\n",
            b"@x\nACGT\n+\n!!\x7f!\n",
            b"@x\nACGT\n+\n!!!!\nnot a header\n",
            b"@x\n+\n",
            b"@\nACGT\n+\n!!!!\n",
        ] {
            for size in [1, 2, 64] {
                let mut counter = Counter::new(3, StrandMode::Canonical).unwrap();
                let mut counting = Stream::serial(&mut counter);
                let error = count(BufReader::with_capacity(size, fixture), &mut counting)
                    .expect_err(&format!("fixture={fixture:?}"));
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            }
        }
    }

    #[test]
    fn skips_large_headers_and_empty_records() {
        let mut large = b">".to_vec();
        large.extend_from_slice(&vec![b'x'; 200_000]);
        large.extend_from_slice(b"\nACG\n");
        for fixture in [&large[..], b"", b">empty\n", b"@empty\n\n+\n\n"] {
            let mut counter = Counter::new(3, StrandMode::Forward).unwrap();
            let mut counting = Stream::serial(&mut counter);
            count(BufReader::with_capacity(13, fixture), &mut counting).unwrap();
            counting.finish().unwrap();
            let expected: &[_] = if fixture.len() > 1000 { &[(b"ACG".to_vec(), 1)] } else { &[] };
            assert_eq!(counter.counts().collect::<Vec<_>>(), expected);
        }
    }

    #[test]
    fn batched_wrapped_records_preserve_windows_and_reset_at_records() {
        let mut sequence = b"ACGTTGCAGATTCGAC".repeat(10_000);
        for index in [BUFFER_SIZE - 1, BUFFER_SIZE, 2 * BUFFER_SIZE + 5] {
            sequence[index] = b'N';
        }
        let mut fasta = b">large\r\n".to_vec();
        for part in sequence.chunks(77) {
            fasta.extend_from_slice(part);
            fasta.extend_from_slice(b"\r\n");
        }
        fasta.extend_from_slice(b">short\r\nAC\r\n>short2\r\nGT");
        for k in [1, 33, 129] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let expected = counted([sequence.as_slice(), b"AC", b"GT"], k, strand);
                let mut actual = Counter::new(k, strand).unwrap();
                let mut counting = Stream::serial(&mut actual);
                count_reader(Cursor::new(fasta.clone()), &mut counting).unwrap();
                assert_eq!(counting.serial_buffer().pending, 0);
                assert!(counting.serial_buffer().overlap.len() < k);
                assert!(counting.serial_buffer().overlap.capacity() <= 2 * (BUFFER_SIZE + k - 1));
                assert_eq!(counting.records, 3);
                assert_eq!(counting.bases, sequence.len() as u64 + 4);
                counting.finish().unwrap();
                assert_eq!(table(&actual), table(&expected), "k={k}, strand={strand:?}");
            }
        }
    }

    #[test]
    fn counts_generated_large_record_with_bounded_input_storage() {
        let bases = 4 * 1024 * 1024;
        let reader = Cursor::new(b">generated\n")
            .chain(io::repeat(b'A').take(bases))
            .chain(Cursor::new(b"\n"));
        let mut counter = Counter::new(31, StrandMode::Canonical).unwrap();
        let mut counting = Stream::serial(&mut counter);
        count_reader(reader, &mut counting).unwrap();
        assert_eq!(counting.records, 1);
        assert_eq!(counting.bases, bases);
        assert_eq!(counting.serial_buffer().overlap.len(), 30);
        assert!(counting.serial_buffer().overlap.capacity() <= 2 * (BUFFER_SIZE + 30));
        counting.finish().unwrap();
        assert_eq!(
            counter.counts().collect::<Vec<_>>(),
            [(vec![b'A'; 31], bases - 30)]
        );
    }

    #[test]
    fn detects_compression_with_short_reads_and_passes_on_failures() {
        struct SingleByte<R>(R);
        impl<R: Read> Read for SingleByte<R> {
            fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
                let len = buffer.len().min(1);
                self.0.read(&mut buffer[..len])
            }
        }
        let compressed = gzip(b">x\nACGT\n", 1);
        for bytes in [b">x\nACGT\n".as_slice(), compressed.as_slice()] {
            let mut counter = Counter::new(3, StrandMode::Canonical).unwrap();
            let stats = counter
                .add_reader(SingleByte(Cursor::new(bytes.to_vec())))
                .unwrap();
            assert_eq!(stats, InputStats { records: 1, bases: 4 });
            assert_eq!(counter.counts().collect::<Vec<_>>(), [(b"ACG".to_vec(), 2)]);
        }
        let reader = Cursor::new(b">x\nACGT\n").chain(Fails);
        let mut counter = Counter::new(3, StrandMode::Canonical).unwrap();
        let error = counter.add_reader(reader).unwrap_err();
        assert!(error.to_string().contains("injected read failure"));
    }

    /// Workers count chunks of a large gzip file of FASTQ. A read that goes far
    /// past the end of one, and all after it, is left to the parser of streams.
    #[test]
    fn gzipped_fastq_is_read_in_chunks_as_by_one_thread() {
        let directory = TempDir::new();
        let path = directory.join("reads.fq.gz");
        let check = |text: &[u8], at: &str| {
            // (Level 1 would make one block of it, which is not cut.)
            std::fs::write(&path, gzip(text, 6)).unwrap();
            assert!(std::fs::metadata(&path).unwrap().len() >= SMALL_FILE);
            let mut serial = Counter::new(21, StrandMode::Canonical).unwrap();
            let expected = serial.add_reader(Cursor::new(text.to_vec()));
            let parallel = ParallelCounter::new(21, StrandMode::Canonical, 3).unwrap();
            match (expected, parallel.add_files(&[&path], 1)) {
                (Ok(expected), Ok(stats)) => {
                    assert_eq!(stats, expected, "{at}");
                    assert_eq!(table(&parallel.finish().unwrap()), table(&serial), "{at}");
                }
                (Err(expected), Err(error)) => {
                    assert_eq!(error.to_string(), format!("{}: {expected}", path.display()), "{at}");
                }
                (expected, read) => panic!("{at}: {read:?} instead of {expected:?}"),
            }
        };
        // Short reads, with long ones among them or not, and an error somewhere.
        for seed in 1..=6 {
            let mut random = Random(seed);
            let (mut text, mut records) = (Vec::new(), Vec::new());
            while text.len() < 250_000 {
                let long = seed % 2 == 1 && random.below(40) == 0;
                let length = if long { 12_000 } else { 100 };
                let bases = random_of(b"ACGT", length, &mut random.0);
                records.push(text.len());
                text.extend_from_slice(format!("@read {}\n", records.len()).as_bytes());
                text.extend_from_slice(&bases);
                text.extend_from_slice(b"\n+\n");
                text.extend_from_slice(&random_of(b"FFF:,#@+", length, &mut random.0));
                text.push(b'\n');
            }
            check(&text, &format!("seed={seed}"));
            check(&text[..text.len() - 1], &format!("seed={seed}, no line break at the end"));
            let record = records.len() * seed as usize / 7;
            text[records[record]] = b'!';
            check(&text, &format!("seed={seed}, record={record}"));
        }
        // Lines of qualities that look like a record of their own.
        let (mut text, mut state) = (Vec::new(), 9);
        while text.len() < 250_000 {
            text.extend_from_slice(b"@wrapped\n");
            for _ in 0..4 {
                text.extend_from_slice(&random_of(b"ACGT", 60, &mut state));
                text.push(b'\n');
            }
            text.extend_from_slice(b"+\n");
            for first in *b"@A+A" {
                text.push(first);
                text.extend_from_slice(&random_of(b"ACGT", 59, &mut state));
                text.push(b'\n');
            }
        }
        check(&text, "wrapped");
    }

    /// Files of any size, one after the other in one stream, are read alike:
    /// at once by the thread that parses them, or not.
    #[test]
    fn small_and_large_files_are_read_alike_whatever_came_before() {
        let directory = TempDir::new();
        let mut state = 77_u64;
        let mut fasta = |length: usize| {
            let mut bytes = b">r\n".to_vec();
            while bytes.len() < length {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                bytes.push(b"ACGTACGTACGTACGN"[(state >> 40 & 15) as usize]);
                if bytes.len().is_multiple_of(71) {
                    bytes.push(b'\n');
                }
            }
            bytes
        };
        let limit = SMALL_FILE as usize;
        let mut files: Vec<Vec<u8>> = Vec::new();
        for length in [4, 90, limit - 1, limit, limit + 1, 50, 0] {
            files.push(if length == 0 { Vec::new() } else { fasta(length) });
            // Compressed, below the limit and above it once decompressed;
            // and in two members, split within a record.
            let long = fasta(length.max(1) * 2);
            files.push(gzip(&long, 1));
            let mut members = gzip(&long[..long.len() / 3], 1);
            members.extend(gzip(&long[long.len() / 3..], 1));
            files.push(members);
        }
        let paths: Vec<PathBuf> = files
            .iter()
            .enumerate()
            .map(|(index, bytes)| directory.file(&index.to_string(), bytes))
            .collect();
        let k = 17;
        // What the decoding thread and parser make of every file by itself.
        let mut expected = Counter::new(k, StrandMode::Canonical).unwrap();
        for bytes in &files {
            let mut stream = Stream::serial(&mut expected);
            count_reader(Cursor::new(bytes.clone()), &mut stream).unwrap();
            stream.finish().unwrap();
        }
        let mut serial = Counter::new(k, StrandMode::Canonical).unwrap();
        let stats = serial.add_files(&paths).unwrap();
        assert_eq!(table(&serial), table(&expected));
        for readers in [1, 3] {
            let parallel = ParallelCounter::new(k, StrandMode::Canonical, 2).unwrap();
            let read = parallel.add_files(&paths, readers).unwrap();
            assert_eq!(read, stats);
            assert_eq!(table(&parallel.finish().unwrap()), table(&expected));
        }
        let parallel = ParallelCounter::new(k, StrandMode::Canonical, 2).unwrap();
        let error = parallel.add_files(&paths, 0).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        let disk = DiskCounter::new(k, StrandMode::Canonical, 2, 64 << 20, &directory.join("")).unwrap();
        assert_eq!(disk.add_files(&paths, 2).unwrap(), stats);
        let tsv = written(|out| disk.finish().unwrap().write_tsv(out));
        assert_eq!(table_of(&tsv), table(&expected));
        // Damage is found in small files as in others.
        let mut damaged = gzip(&fasta(5000), 1);
        let checksum = damaged.len() - 8;
        damaged[checksum] ^= 1;
        let truncated = gzip(&fasta(5000), 1);
        for bytes in [&damaged[..], &truncated[..truncated.len() - 3], b"ACGT\n"] {
            std::fs::write(&paths[1], bytes).unwrap();
            let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
            let error = counter.add_files(&paths[..2]).unwrap_err().to_string();
            assert!(error.contains(paths[1].to_str().unwrap()), "{error}");
        }
    }
}
