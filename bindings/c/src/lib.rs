//! The C API of merkat, which `include/merkat.h` declares and documents, and
//! `include/merkat.hpp` wraps for C++.
//!
//! Pointers that may be NULL are `Option`s of references. Whatever else a
//! pointer is to be is up to the caller, as with any C library, so the
//! functions here are sound only as far as callers do what the header says.

use std::cell::RefCell;
use std::ffi::{CStr, CString, c_char, c_int, c_void};
use std::fs::File;
use std::io::{self, BufReader};
use std::mem::{MaybeUninit, replace, swap};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::ptr::{null, null_mut};
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

use counting::database::{DatabaseReader, Positioned};
use counting::files::{self, OutputFormat};
use counting::input::{self, Progress, ProgressCallback};
use counting::{
    Action, CountFilter, Counter, Database, DiskCounter, DiskCounts, Dump, Filter, Format,
    Histogram, Limit, Matrix, ParallelCounter, Profile, ReadsSummary, SetOperation, StrandMode,
};

const READ_BUFFER: usize = 64 * 1024;
/// K-mers looked up in a counter at a time.
const QUERIES: usize = 4096;
/// The memory to look the k-mers of reads up in.
const LOOKUP_MEMORY: u64 = 1 << 30;

// ---- Errors ---------------------------------------------------------------

/// A `merkat_status`.
type Status = c_int;
const OK: Status = 0;
const INVALID_ARGUMENT: Status = 1;
const IO_ERROR: Status = 2;
const INVALID_DATA: Status = 3;
const OVERFLOW: Status = 4;
const OUT_OF_MEMORY: Status = 5;
const CANCELLED: Status = 6;
const INTERNAL_ERROR: Status = 7;

struct Failure {
    status: Status,
    message: String,
}

type Result<T> = std::result::Result<T, Failure>;

impl From<counting::Error> for Failure {
    fn from(error: counting::Error) -> Self {
        use counting::Error::*;
        let status = match error {
            InvalidK | IncompatibleCounters | InvalidThreads => INVALID_ARGUMENT,
            CountOverflow => OVERFLOW,
            ReserveFailed => OUT_OF_MEMORY,
            WorkerFailed => INTERNAL_ERROR,
            TemporaryFile => IO_ERROR,
        };
        Self {
            status,
            message: error.to_string(),
        }
    }
}

impl From<io::Error> for Failure {
    fn from(error: io::Error) -> Self {
        let inner = error
            .get_ref()
            .and_then(|inner| inner.downcast_ref::<counting::Error>());
        if let Some(inner) = inner {
            return (*inner).into();
        }
        let status = match error.kind() {
            io::ErrorKind::InvalidInput => INVALID_ARGUMENT,
            io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof => INVALID_DATA,
            io::ErrorKind::OutOfMemory => OUT_OF_MEMORY,
            _ => IO_ERROR,
        };
        Self {
            status,
            message: error.to_string(),
        }
    }
}

fn refuse<T>(message: impl Into<String>) -> Result<T> {
    Err(Failure {
        status: INVALID_ARGUMENT,
        message: message.into(),
    })
}

/// A failure that has to do with the file at `path`.
fn about(path: &Path) -> impl Fn(io::Error) -> Failure + '_ {
    move |error| {
        let Failure { status, message } = error.into();
        Failure {
            status,
            message: format!("{}: {message}", path.display()),
        }
    }
}

thread_local! {
    static MESSAGE: RefCell<CString> = RefCell::default();
}

/// Do what a function is for, and keep what went wrong for
/// `merkat_error_message`.
fn run(body: impl FnOnce() -> Result<()>) -> Status {
    let result = catch_unwind(AssertUnwindSafe(body)).unwrap_or_else(|panic| {
        let text = panic.downcast_ref::<String>().map(String::as_str);
        let text = text.or_else(|| panic.downcast_ref::<&str>().copied());
        let message = format!("a bug in merkat: {}", text.unwrap_or("it panicked"));
        Err(Failure {
            status: INTERNAL_ERROR,
            message,
        })
    });
    let Err(Failure { status, message }) = result else {
        return OK;
    };
    let message = CString::new(message.replace('\0', "\\0")).unwrap_or_default();
    MESSAGE.with(|last| *last.borrow_mut() = message);
    status
}

#[unsafe(no_mangle)]
extern "C" fn merkat_error_message() -> *const c_char {
    MESSAGE.with(|last| last.borrow().as_ptr())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_version() -> *const c_char {
    const VERSION: &str = concat!(env!("CARGO_PKG_VERSION"), "\0");
    VERSION.as_ptr().cast()
}

// ---- Arguments ------------------------------------------------------------

/// Where to write a result, which may not be initialized yet.
type Out<'a, T> = Option<&'a mut MaybeUninit<T>>;

fn need<T>(argument: Option<T>, name: &str) -> Result<T> {
    argument.map_or_else(|| refuse(format!("{name} is NULL")), Ok)
}

fn put<T>(out: Out<'_, T>, value: T) {
    if let Some(out) = out {
        out.write(value);
    }
}

/// Where to put an object that C frees with the function for it.
fn hand_over<T>(out: &mut MaybeUninit<*mut T>, object: T) {
    out.write(Box::into_raw(Box::new(object)));
}

/// Drop what [`hand_over`] gave.
fn free<T>(object: *mut T) {
    if !object.is_null() {
        // SAFETY: it is of `hand_over`, and freed once.
        drop(unsafe { Box::from_raw(object) });
    }
}

/// `number` elements of an array, which may be NULL if there are none.
fn array<'a, T>(data: *const T, number: usize, name: &str) -> Result<&'a [T]> {
    if number == 0 {
        return Ok(&[]);
    }
    if data.is_null() {
        return refuse(format!("{name} is NULL"));
    }
    // SAFETY: the caller has that many there.
    Ok(unsafe { std::slice::from_raw_parts(data, number) })
}

/// An array that a caller has room for `number` elements in.
struct Room<T> {
    data: *mut T,
    number: usize,
}

impl<T: Copy> Room<T> {
    fn new(data: *mut T, number: usize, name: &str) -> Result<Self> {
        match number > 0 && data.is_null() {
            true => refuse(format!("{name} is NULL")),
            false => Ok(Self { data, number }),
        }
    }

    /// Write `values` from element `at` on.
    fn write(&mut self, at: usize, values: &[T]) {
        assert!(
            at <= self.number && values.len() <= self.number - at,
            "there is no room"
        );
        if !values.is_empty() {
            // SAFETY: there is room, as the caller said and was just checked,
            // which nothing else that is used here shares.
            unsafe {
                self.data
                    .add(at)
                    .copy_from_nonoverlapping(values.as_ptr(), values.len())
            };
        }
    }
}

/// The bytes of `number` k-mers of `k` bases.
fn bytes_of(number: usize, k: usize) -> Result<usize> {
    let bytes = number
        .checked_mul(k)
        .filter(|&bytes| bytes <= isize::MAX as usize);
    bytes.map_or_else(|| refuse("that many k-mers do not fit in memory"), Ok)
}

fn bytes<'a>(text: *const c_char, name: &str) -> Result<&'a [u8]> {
    match text.is_null() {
        true => refuse(format!("{name} is NULL")),
        // SAFETY: the caller has a string there.
        false => Ok(unsafe { CStr::from_ptr(text) }.to_bytes()),
    }
}

fn text<'a>(text: *const c_char, name: &str) -> Result<&'a str> {
    std::str::from_utf8(bytes(text, name)?).or_else(|_| refuse(format!("{name} is not UTF-8")))
}

fn path(path: *const c_char, name: &str) -> Result<PathBuf> {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        Ok(std::ffi::OsStr::from_bytes(bytes(path, name)?).into())
    }
    #[cfg(not(unix))]
    Ok(text(path, name)?.into())
}

fn paths(files: *const *const c_char, number: usize) -> Result<Vec<PathBuf>> {
    let files = array(files, number, "paths")?;
    files
        .iter()
        .map(|&file| path(file, "one of paths"))
        .collect()
}

/// Counts from `min` to `max`, which is no limit if it is 0.
fn counts(min: u64, max: u64) -> Result<CountFilter> {
    if max != 0 && max < min {
        return refuse("max_count is less than min_count");
    }
    Ok(CountFilter {
        min_count: min.max(1),
        max_count: (max != 0).then_some(max),
    })
}

/// A `merkat_progress`.
#[repr(C)]
struct ProgressSoFar {
    path: *const c_char,
    records: u64,
    bases: u64,
}

/// `merkat_options`.
#[repr(C)]
struct Options {
    threads: usize,
    memory: u64,
    temp_dir: *const c_char,
    readers: usize,
    progress: Option<extern "C" fn(*const ProgressSoFar, *mut c_void) -> bool>,
    user: *mut c_void,
}

/// What [`Options`] say, with the defaults of what they leave out.
struct Work {
    threads: usize,
    memory: Option<u64>,
    directory: PathBuf,
    readers: usize,
    progress: Option<Callback>,
}

impl Work {
    fn of(options: Option<&Options>) -> Result<Self> {
        let default = Options {
            threads: 0,
            memory: 0,
            temp_dir: null(),
            readers: 0,
            progress: None,
            user: null_mut(),
        };
        let options = options.unwrap_or(&default);
        if options.memory != 0 && options.memory < files::MIN_MEMORY {
            return refuse("memory must be at least 64 MiB (67108864 bytes)");
        }
        Ok(Self {
            threads: threads(options.threads),
            memory: (options.memory != 0).then_some(options.memory),
            directory: match options.temp_dir.is_null() {
                true => std::env::temp_dir(),
                false => path(options.temp_dir, "temp_dir")?,
            },
            readers: if options.readers == 0 {
                2
            } else {
                options.readers
            },
            progress: options.progress.map(|call| Callback {
                call,
                user: options.user,
                cancelled: AtomicBool::new(false),
            }),
        })
    }

    fn memory(&self) -> u64 {
        self.memory.unwrap_or_else(files::default_memory)
    }

    fn lookup_memory(&self) -> u64 {
        self.memory.unwrap_or(LOOKUP_MEMORY)
    }

    /// Do `count` with the callback, if there is one, which may stop it.
    fn reporting<T>(
        &self,
        count: impl FnOnce(Option<ProgressCallback<'_>>) -> io::Result<T>,
    ) -> Result<T> {
        let Some(callback) = &self.progress else {
            return Ok(count(None)?);
        };
        count(Some(&|progress| callback.report(progress))).map_err(|error| {
            match callback.cancelled.load(Relaxed) {
                true => Failure {
                    status: CANCELLED,
                    message: "cancelled".to_owned(),
                },
                false => error.into(),
            }
        })
    }
}

/// As many threads as asked for, or one for every core if that is 0.
fn threads(asked: usize) -> usize {
    if asked == 0 {
        files::all_cores()
    } else {
        asked
    }
}

struct Callback {
    call: extern "C" fn(*const ProgressSoFar, *mut c_void) -> bool,
    user: *mut c_void,
    cancelled: AtomicBool,
}

// SAFETY: the header says that any thread may call it, also at the same time.
unsafe impl Sync for Callback {}

impl Callback {
    fn report(&self, progress: Progress<'_>) -> io::Result<()> {
        let path = progress.source.map(|path| {
            #[cfg(unix)]
            let bytes = std::os::unix::ffi::OsStrExt::as_bytes(path.as_os_str());
            #[cfg(not(unix))]
            let bytes = path.to_string_lossy().into_owned().into_bytes();
            CString::new(bytes).unwrap_or_default()
        });
        let so_far = ProgressSoFar {
            path: path.as_ref().map_or(null(), |path| path.as_ptr()),
            records: progress.records,
            bases: progress.bases,
        };
        if !self.cancelled.load(Relaxed) && (self.call)(&so_far, self.user) {
            return Ok(());
        }
        self.cancelled.store(true, Relaxed);
        // Not `Interrupted`, which reads are tried again after.
        Err(io::Error::other("cancelled"))
    }
}

/// `merkat_output`.
#[repr(C)]
struct OutputOptions {
    format: c_int,
    min_count: u64,
    max_count: u64,
    sorted: bool,
}

/// What [`OutputOptions`] say.
struct Output {
    /// None is that of the extension.
    format: Option<OutputFormat>,
    filter: CountFilter,
    sorted: bool,
}

impl Output {
    fn of(output: Option<&OutputOptions>) -> Result<Self> {
        let Some(output) = output else {
            return Ok(Self {
                format: None,
                filter: CountFilter::default(),
                sorted: false,
            });
        };
        let format = match output.format {
            0 => None,
            1 => Some(OutputFormat::Binary),
            2 => Some(OutputFormat::Tsv),
            3 => Some(OutputFormat::Kmc),
            4 => Some(OutputFormat::Kff),
            5 => Some(OutputFormat::Fastk),
            _ => return refuse("the format is not one of merkat_format"),
        };
        let filter = counts(output.min_count, output.max_count)?;
        Ok(Self {
            format,
            filter,
            sorted: output.sorted,
        })
    }

    /// The format of an output at `path`.
    fn format(&self, path: &Path) -> Result<OutputFormat> {
        let text = || {
            path.extension()
                .is_some_and(|name| name == "tsv" || name == "txt")
        };
        let format = self
            .format
            .or_else(|| Format::of_name(path).map(OutputFormat::from))
            .or_else(|| text().then_some(OutputFormat::Tsv));
        let Some(format) = format else {
            return refuse(format!(
                "{}: say the format, or end the name in one",
                path.display()
            ));
        };
        self.check_sorted(format == OutputFormat::Tsv)?;
        Ok(format)
    }

    fn check_sorted(&self, text: bool) -> Result<()> {
        match self.sorted && !text {
            true => refuse("only text can be sorted: other formats have their own order"),
            false => Ok(()),
        }
    }

    /// Refuse any format but `only`, which the function is for.
    fn check_only(&self, only: OutputFormat, message: &str) -> Result<()> {
        if self.format.is_some_and(|format| format != only) {
            return refuse(message);
        }
        self.check_sorted(only == OutputFormat::Tsv)
    }
}

// ---- Histograms -----------------------------------------------------------

/// A `merkat_histogram_row`.
#[repr(C)]
struct Row {
    count: u64,
    kmers: u64,
}

struct Rows(Vec<Row>);

impl From<&Histogram> for Rows {
    fn from(histogram: &Histogram) -> Self {
        Self(
            histogram
                .rows()
                .iter()
                .map(|&(count, kmers)| Row { count, kmers })
                .collect(),
        )
    }
}

#[unsafe(no_mangle)]
extern "C" fn merkat_histogram_rows(
    histogram: Option<&Rows>,
    number: Out<'_, usize>,
) -> *const Row {
    put(number, histogram.map_or(0, |rows| rows.0.len()));
    histogram.map_or(null(), |rows| rows.0.as_ptr())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_histogram_free(histogram: *mut Rows) {
    free(histogram);
}

// ---- Entries --------------------------------------------------------------

enum Source {
    Packed(Box<dyn Iterator<Item = (u64, u64)>>),
    Counter(Box<dyn Iterator<Item = (Vec<u8>, u64)>>),
    Database(Box<DatabaseReader<BufReader<Positioned<File>>>>),
    /// All were read, or reading failed.
    Done,
}

struct Entries {
    source: Source,
    /// The last k-mer, and a NUL.
    kmer: Vec<u8>,
}

impl Entries {
    fn new(k: usize, source: Source) -> Self {
        Self {
            source,
            kmer: vec![0; k + 1],
        }
    }

    /// Put the next k-mer in `self.kmer`, and return its count.
    #[inline]
    fn advance(&mut self) -> io::Result<Option<u64>> {
        let k = self.kmer.len() - 1;
        let kmer = &mut self.kmer[..k];
        let count = match &mut self.source {
            Source::Packed(entries) => Ok(entries.next().map(|(mut key, count)| {
                for base in kmer.iter_mut().rev() {
                    *base = b"ACGT"[(key & 3) as usize];
                    key >>= 2;
                }
                count
            })),
            Source::Counter(entries) => Ok(entries.next().map(|(key, count)| {
                kmer.copy_from_slice(&key);
                count
            })),
            Source::Database(reader) => reader.next_entry().map(|entry| {
                entry.map(|(key, count)| {
                    kmer.copy_from_slice(key);
                    count
                })
            }),
            Source::Done => Ok(None),
        };
        if !matches!(count, Ok(Some(_))) {
            self.source = Source::Done;
        }
        count
    }
}

#[unsafe(no_mangle)]
extern "C" fn merkat_entries_next(
    entries: Option<&mut Entries>,
    kmer: Out<'_, *const c_char>,
    count: Out<'_, u64>,
) -> Status {
    run(|| {
        let (entries, kmer) = (need(entries, "entries")?, need(kmer, "kmer")?);
        let next = entries.advance()?;
        kmer.write(next.map_or(null(), |_| entries.kmer.as_ptr().cast()));
        put(count, next.unwrap_or(0));
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_entries_read(
    entries: Option<&mut Entries>,
    capacity: usize,
    kmers: *mut u8,
    counts: *mut u64,
    read: Out<'_, usize>,
) -> Status {
    run(|| {
        let (entries, read) = (need(entries, "entries")?, need(read, "read")?);
        if capacity == 0 {
            return refuse("capacity must be at least 1, as none read is the end");
        }
        let k = entries.kmer.len() - 1;
        let mut kmers = Room::new(kmers, bytes_of(capacity, k)?, "kmers")?;
        let mut counts = Room::new(counts, capacity, "counts")?;
        let mut number = 0;
        while number < capacity {
            let Some(count) = entries.advance()? else {
                break;
            };
            kmers.write(number * k, &entries.kmer[..k]);
            counts.write(number, &[count]);
            number += 1;
        }
        read.write(number);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_entries_free(entries: *mut Entries) {
    free(entries);
}

// ---- Counters -------------------------------------------------------------

// Several threads may use one, if none changes it.
const _: () = {
    const fn shared<T: Send + Sync>() {}
    shared::<Counter>();
    shared::<OpenDatabase>();
};

/// A `merkat_input_stats`.
#[repr(C)]
struct InputStats {
    records: u64,
    bases: u64,
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_new(
    k: usize,
    canonical: bool,
    counter: Out<'_, *mut Counter>,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        hand_over(counter, Counter::new(k, StrandMode::of(canonical))?);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_count_files(
    files: *const *const c_char,
    number: usize,
    k: usize,
    canonical: bool,
    options: Option<&Options>,
    counter: Out<'_, *mut Counter>,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        let (files, work) = (paths(files, number)?, Work::of(options)?);
        let strand = StrandMode::of(canonical);
        let counted = work.reporting(|progress| {
            if work.threads == 1 {
                let mut counter = Counter::new(k, strand)?;
                let mut stream = input::Stream::serial(&mut counter);
                if let Some(progress) = progress {
                    stream = stream.with_progress(progress);
                }
                files.iter().try_for_each(|file| stream.add_file(file))?;
                stream.finish()?;
                return Ok(counter);
            }
            let parallel = ParallelCounter::new(k, strand, work.threads)?;
            input::count_parallel_files(|| parallel.input(), &files, work.readers, progress)?;
            Ok(parallel.finish()?)
        })?;
        hand_over(counter, counted);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_read(file: *const c_char, counter: Out<'_, *mut Counter>) -> Status {
    run(|| {
        let (path, counter) = (path(file, "path")?, need(counter, "counter")?);
        let file = File::open(&path).map_err(about(&path))?;
        let file = BufReader::with_capacity(READ_BUFFER, file);
        hand_over(counter, Counter::read_binary(file).map_err(about(&path))?);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_free(counter: *mut Counter) {
    free(counter);
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_add(
    counter: Option<&mut Counter>,
    sequence: *const u8,
    length: usize,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        Ok(counter.add_record(array(sequence, length, "sequence")?)?)
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_add_file(
    counter: Option<&mut Counter>,
    file: *const c_char,
    stats: Out<'_, InputStats>,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        let read = counter.add_file(path(file, "path")?)?;
        put(
            stats,
            InputStats {
                records: read.records,
                bases: read.bases,
            },
        );
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_merge(counter: *mut Counter, other: *mut Counter) -> Status {
    run(|| {
        if counter == other && !counter.is_null() {
            return refuse("a counter cannot be merged into itself");
        }
        // SAFETY: they are two counters, or NULL.
        let (counter, other) = unsafe { (counter.as_mut(), other.as_mut()) };
        let (counter, other) = (need(counter, "counter")?, need(other, "other")?);
        if (counter.k(), counter.strand()) != (other.k(), other.strand()) {
            return Err(counting::Error::IncompatibleCounters.into());
        }
        let mut taken = replace(other, Counter::new(other.k(), other.strand())?);
        // The larger is what the other is added to.
        if taken.len() > counter.len() {
            swap(counter, &mut taken);
        }
        Ok(counter.merge(taken)?)
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_k(counter: Option<&Counter>) -> usize {
    counter.map_or(0, Counter::k)
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_canonical(counter: Option<&Counter>) -> bool {
    counter.is_some_and(|counter| counter.strand().is_canonical())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_len(counter: Option<&Counter>) -> u64 {
    counter.map_or(0, |counter| counter.len() as u64)
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_get(counter: Option<&Counter>, kmer: *const u8, length: usize) -> u64 {
    match (counter, array(kmer, length, "kmer")) {
        (Some(counter), Ok(kmer)) => counter.get(kmer),
        _ => 0,
    }
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_get_many(
    counter: Option<&Counter>,
    kmers: *const u8,
    number: usize,
    counts: *mut u64,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        let k = counter.k();
        let kmers = array(kmers, bytes_of(number, k)?, "kmers")?;
        let mut counts = Room::new(counts, number, "counts")?;
        for (batch, kmers) in kmers.chunks(QUERIES.saturating_mul(k)).enumerate() {
            counts.write(batch * QUERIES, &counter.get_many(kmers.chunks_exact(k)));
        }
        Ok(())
    })
}

/// Refuse packed k-mers of more bases than a word has.
fn check_packed(k: usize) -> Result<()> {
    match k {
        ..=32 => Ok(()),
        _ => refuse("packed k-mers have up to 32 bases"),
    }
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_get_packed(
    counter: Option<&Counter>,
    kmers: *const u64,
    number: usize,
    counts: *mut u64,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        check_packed(counter.k())?;
        let kmers = array(kmers, number, "kmers")?;
        let mut counts = Room::new(counts, number, "counts")?;
        for (batch, kmers) in kmers.chunks(QUERIES).enumerate() {
            let found = counter.get_packed_many(kmers).expect("k is at most 32");
            counts.write(batch * QUERIES, &found);
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_histogram(
    counter: Option<&Counter>,
    histogram: Out<'_, *mut Rows>,
) -> Status {
    run(|| {
        let (counter, histogram) = (need(counter, "counter")?, need(histogram, "histogram")?);
        hand_over(histogram, Rows::from(&counter.histogram()));
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_top(
    counter: Option<&Counter>,
    number: usize,
    kmers: *mut u8,
    counts: *mut u64,
    found: Out<'_, usize>,
) -> Status {
    run(|| {
        let (counter, found) = (need(counter, "counter")?, need(found, "found")?);
        let number = number.min(counter.len());
        let k = counter.k();
        let mut kmers = Room::new(kmers, bytes_of(number, k)?, "kmers")?;
        let mut counts = Room::new(counts, number, "counts")?;
        let top = counter.top_k(number);
        for (at, (kmer, count)) in top.iter().enumerate() {
            kmers.write(at * k, kmer);
            counts.write(at, &[*count]);
        }
        found.write(top.len());
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_entries(
    counter: *const Counter,
    min_count: u64,
    max_count: u64,
    entries: Out<'_, *mut Entries>,
) -> Status {
    run(|| {
        // SAFETY: the caller keeps the counter, as it is, for as long as the
        // entries, which is as long as this lives.
        let counter: Option<&'static Counter> = unsafe { counter.as_ref() };
        let (counter, entries) = (need(counter, "counter")?, need(entries, "entries")?);
        let filter = self::counts(min_count, max_count)?;
        let source = match counter.packed_counts_filtered(filter) {
            Some(packed) => Source::Packed(Box::new(packed)),
            None => Source::Counter(Box::new(counter.counts_filtered(filter))),
        };
        hand_over(entries, Entries::new(counter.k(), source));
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_counter_write(
    counter: Option<&Counter>,
    file: *const c_char,
    output: Option<&OutputOptions>,
    written: Out<'_, u64>,
) -> Status {
    run(|| {
        let counter = need(counter, "counter")?;
        let (path, output) = (path(file, "path")?, Output::of(output)?);
        let (format, filter) = (output.format(&path)?, output.filter);
        if matches!(format, OutputFormat::Kmc | OutputFormat::Kff | OutputFormat::Fastk) {
            return refuse("counters are written as merkat databases, to convert, or as text");
        }
        files::check_output(&[], &path)?;
        let summary = files::write_file(&path, |writer| match (format, output.sorted) {
            (OutputFormat::Binary, _) => counter.write_binary_filtered(filter, writer),
            (_, false) => counter.write_tsv_filtered(filter, writer),
            (_, true) => {
                // To sort the counter itself would use it up.
                let mut database = Vec::new();
                counter.write_binary_filtered(filter, &mut database)?;
                let dump = Dump::new(files::all_cores()).filter(filter).sorted(true);
                dump.write_tsv(&database[..], writer)
            }
        })?;
        put(written, summary.entries);
        Ok(())
    })
}

// ---- Counting within a limit of memory ------------------------------------

/// Count the k-mers of `files` in the memory that `work` says.
fn count_to_disk(files: &[PathBuf], k: usize, canonical: bool, work: &Work) -> Result<DiskCounts> {
    let most = DiskCounter::MAX_K;
    if !(1..=most).contains(&k) {
        return refuse(format!(
            "k is from 1 to {most}, unless counted to a counter"
        ));
    }
    let strand = StrandMode::of(canonical);
    work.reporting(|progress| {
        let memory = work.memory();
        let counter = DiskCounter::new(k, strand, work.threads, memory, &work.directory)?;
        input::count_parallel_files(|| counter.input(), files, work.readers, progress)?;
        // The threads that were reading are free by now.
        let threads = work.threads + work.readers.min(files.len());
        // Without a limit there is room to keep the output in order.
        Ok(counter
            .finish()?
            .with_threads(threads)
            .ordered(work.memory.is_none()))
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_count_files_to(
    files: *const *const c_char,
    number: usize,
    k: usize,
    canonical: bool,
    options: Option<&Options>,
    file: *const c_char,
    output: Option<&OutputOptions>,
    written: Out<'_, u64>,
) -> Status {
    run(|| {
        let (files, work) = (paths(files, number)?, Work::of(options)?);
        let (path, output) = (path(file, "path")?, Output::of(output)?);
        let format = output.format(&path)?;
        if let Some(format) = format.format() {
            format.check(k, StrandMode::of(canonical))?;
        }
        for file in format.files(&path) {
            files::check_output(&files, &file)?;
        }
        let counts = count_to_disk(&files, k, canonical, &work)?;
        let counts = counts.sorted(output.sorted).filter(output.filter);
        let summary = files::write_counts(counts, format, &path, files::create)?;
        put(written, summary.entries);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_count_files_histogram(
    files: *const *const c_char,
    number: usize,
    k: usize,
    canonical: bool,
    options: Option<&Options>,
    histogram: Out<'_, *mut Rows>,
) -> Status {
    run(|| {
        let histogram = need(histogram, "histogram")?;
        let (files, work) = (paths(files, number)?, Work::of(options)?);
        let counts = count_to_disk(&files, k, canonical, &work)?;
        hand_over(histogram, Rows::from(&counts.histogram()?));
        Ok(())
    })
}

// ---- Databases ------------------------------------------------------------

struct OpenDatabase {
    database: Database,
    path: PathBuf,
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_open(
    file: *const c_char,
    threads: usize,
    database: Out<'_, *mut OpenDatabase>,
) -> Status {
    run(|| {
        let (path, database) = (path(file, "path")?, need(database, "database")?);
        let opened = Database::open(&path).map_err(about(&path))?;
        let opened = opened.with_threads(self::threads(threads));
        hand_over(
            database,
            OpenDatabase {
                database: opened,
                path,
            },
        );
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_free(database: *mut OpenDatabase) {
    free(database);
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_k(database: Option<&OpenDatabase>) -> usize {
    database.map_or(0, |open| open.database.k())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_canonical(database: Option<&OpenDatabase>) -> bool {
    database.is_some_and(|open| open.database.header().strand.is_canonical())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_len(database: Option<&OpenDatabase>) -> u64 {
    database.map_or(0, |open| open.database.len())
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_get(
    database: Option<&OpenDatabase>,
    kmer: *const u8,
    length: usize,
    count: Out<'_, u64>,
) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        let (kmer, count) = (array(kmer, length, "kmer")?, need(count, "count")?);
        count.write(database.get(kmer).map_err(about(path))?);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_get_many(
    database: Option<&OpenDatabase>,
    kmers: *const u8,
    number: usize,
    counts: *mut u64,
) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        let k = database.k();
        let kmers = array(kmers, bytes_of(number, k)?, "kmers")?;
        let mut counts = Room::new(counts, number, "counts")?;
        counts.write(
            0,
            &database
                .get_many(kmers.chunks_exact(k))
                .map_err(about(path))?,
        );
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_get_packed(
    database: Option<&OpenDatabase>,
    kmers: *const u64,
    number: usize,
    counts: *mut u64,
) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        check_packed(database.k())?;
        let kmers = array(kmers, number, "kmers")?;
        let mut counts = Room::new(counts, number, "counts")?;
        counts.write(0, &database.get_packed_many(kmers).map_err(about(path))?);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_counts_along(
    database: Option<&OpenDatabase>,
    sequences: *const *const u8,
    lengths: *const usize,
    number: usize,
    counts: *mut u64,
) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        let sequences = array(sequences, number, "sequences")?;
        let lengths = array(lengths, number, "lengths")?;
        let sequences: Vec<&[u8]> = sequences
            .iter()
            .zip(lengths)
            .map(|(&sequence, &length)| array(sequence, length, "one of sequences"))
            .collect::<Result<_>>()?;
        let kmers = lengths
            .iter()
            .map(|length| (length + 1).saturating_sub(database.k()));
        let mut counts = Room::new(counts, kmers.sum(), "counts")?;
        let along = database.counts_along_many(sequences).map_err(about(path))?;
        counts.write(0, along.counts());
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_histogram(
    database: Option<&OpenDatabase>,
    all_counted: bool,
    histogram: Out<'_, *mut Rows>,
) -> Status {
    run(|| {
        let OpenDatabase { database, .. } = need(database, "database")?;
        let histogram = need(histogram, "histogram")?;
        let summary = database.summary();
        let rows = match all_counted {
            true => Rows::from(&summary.histogram),
            false => Rows::from(&summary.histogram.filtered(summary.filter)),
        };
        hand_over(histogram, rows);
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_entries(
    database: Option<&OpenDatabase>,
    entries: Out<'_, *mut Entries>,
) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        let entries = need(entries, "entries")?;
        let source = Source::Database(Box::new(database.reader().map_err(about(path))?));
        hand_over(entries, Entries::new(database.k(), source));
        Ok(())
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_write_tsv(
    database: Option<&OpenDatabase>,
    file: *const c_char,
    prefix: *const c_char,
    output: Option<&OutputOptions>,
    options: Option<&Options>,
) -> Status {
    run(|| {
        let OpenDatabase {
            database,
            path: input,
        } = need(database, "database")?;
        let (path, work) = (path(file, "path")?, Work::of(options)?);
        let output = Output::of(output)?;
        output.check_only(
            OutputFormat::Tsv,
            "this writes text: see merkat_convert for others",
        )?;
        let mut dump = Dump::new(work.threads)
            .filter(output.filter)
            .sorted(output.sorted)
            .memory(work.memory())
            .directory(work.directory);
        if !prefix.is_null() {
            dump = dump.prefix(bytes(prefix, "prefix")?);
        }
        Ok(files::write_dump(database, &dump, input, &path)?)
    })
}

#[unsafe(no_mangle)]
extern "C" fn merkat_database_verify(database: Option<&OpenDatabase>) -> Status {
    run(|| {
        let OpenDatabase { database, path } = need(database, "database")?;
        database.verify().map_err(about(path))
    })
}

// ---- Files ----------------------------------------------------------------

#[unsafe(no_mangle)]
extern "C" fn merkat_convert(
    input: *const c_char,
    file: *const c_char,
    output: Option<&OutputOptions>,
    options: Option<&Options>,
    written: Out<'_, u64>,
) -> Status {
    run(|| {
        let (input, path) = (path(input, "input")?, path(file, "path")?);
        let (output, work) = (Output::of(output)?, Work::of(options)?);
        output.check_sorted(false)?;
        let (convert, format) = files::open_conversion(&input, &path, output.format, "the format")?;
        let inputs = OutputFormat::from(convert.format()).files(&input);
        for file in format.files(&path) {
            files::check_output(&inputs, &file)?;
        }
        let convert = convert
            .threads(work.threads)
            .memory(work.memory())
            .directory(work.directory)
            .filter(output.filter);
        let summary = files::write_converted(&convert, format, &path, files::create)?;
        put(written, summary.entries);
        Ok(())
    })
}

/// A `merkat_operand`.
#[repr(C)]
struct Operand<'a> {
    name: *const c_char,
    database: Option<&'a OpenDatabase>,
    min_count: u64,
    max_count: u64,
}

#[unsafe(no_mangle)]
extern "C" fn merkat_ops(
    expression: *const c_char,
    operands: *const Operand<'_>,
    number: usize,
    count_cap: u64,
    file: *const c_char,
    output: Option<&OutputOptions>,
    options: Option<&Options>,
    histogram: Out<'_, *mut Rows>,
) -> Status {
    run(|| {
        let operands = array(operands, number, "operands")?;
        let (output, work) = (Output::of(output)?, Work::of(options)?);
        let only = "the result is a merkat database: see merkat_convert for others";
        output.check_only(OutputFormat::Binary, only)?;
        let mut operation = SetOperation::parse(text(expression, "expression")?)?
            .threads(work.threads)
            .filter(output.filter)
            .cap((count_cap != 0).then_some(count_cap));
        let mut inputs = Vec::with_capacity(number);
        for operand in operands {
            let name = text(operand.name, "the name of an operand")?;
            let open = need(operand.database, "the database of an operand")?;
            let filter = counts(operand.min_count, operand.max_count)?;
            operation = operation
                .input(name, &open.database)?
                .input_filter(name, filter)?;
            inputs.push(open.path.clone());
        }
        let summary = if file.is_null() {
            operation.summary()?
        } else {
            let path = path(file, "path")?;
            files::check_output(&inputs, &path)?;
            files::write_file(&path, |writer| operation.write_binary(writer))?
        };
        if let Some(histogram) = histogram {
            hand_over(histogram, Rows::from(&summary.histogram));
        }
        Ok(())
    })
}

/// A `merkat_reads_summary`.
#[repr(C)]
struct Reads {
    reads: u64,
    bases: u64,
    kmers: u64,
    found: u64,
    written: u64,
    written_bases: u64,
    masked: u64,
}

impl From<ReadsSummary> for Reads {
    fn from(summary: ReadsSummary) -> Self {
        let ReadsSummary {
            reads,
            bases,
            kmers,
            found,
            written,
            written_bases,
            masked,
        } = summary;
        Self {
            reads,
            bases,
            kmers,
            found,
            written,
            written_bases,
            masked,
        }
    }
}

#[unsafe(no_mangle)]
extern "C" fn merkat_profile(
    database: Option<&OpenDatabase>,
    files: *const *const c_char,
    number: usize,
    file: *const c_char,
    options: Option<&Options>,
    summary: Out<'_, Reads>,
) -> Status {
    run(|| {
        let OpenDatabase {
            database,
            path: input,
        } = need(database, "database")?;
        let (files, path) = (paths(files, number)?, path(file, "path")?);
        let work = Work::of(options)?;
        files::check_output(&[&files[..], std::slice::from_ref(input)].concat(), &path)?;
        let profile = Profile::new(database)
            .threads(work.threads)
            .memory(work.lookup_memory())
            .gzip(files::gzip_level(&path));
        let read = files::write_file(&path, |writer| profile.write_tsv(&files, writer))?;
        put(summary, read.into());
        Ok(())
    })
}

/// A `merkat_limit`.
#[repr(C)]
struct KmerLimit {
    kind: c_int,
    value: f64,
}

impl KmerLimit {
    fn limit(&self, name: &str) -> Result<Option<Limit>> {
        let value = self.value;
        match self.kind {
            0 => Ok(None),
            1 if value >= 0.0 && value.fract() == 0.0 => Ok(Some(Limit::Kmers(value as u64))),
            1 => refuse(format!("{name} is a whole number of k-mers")),
            2 if (0.0..=1.0).contains(&value) => Ok(Some(Limit::Share(value))),
            2 => refuse(format!("{name} as a share is from 0 to 1")),
            _ => refuse(format!(
                "the kind of {name} is not one of merkat_limit_kind"
            )),
        }
    }
}

/// `merkat_filter`.
#[repr(C)]
struct FilterOptions {
    min_count: u64,
    max_count: u64,
    action: c_int,
    min_kmers: KmerLimit,
    max_kmers: KmerLimit,
}

#[unsafe(no_mangle)]
extern "C" fn merkat_filter_reads(
    database: Option<&OpenDatabase>,
    files: *const *const c_char,
    number: usize,
    filter: Option<&FilterOptions>,
    first: *const c_char,
    second: *const c_char,
    options: Option<&Options>,
    summary: Out<'_, Reads>,
) -> Status {
    run(|| {
        let OpenDatabase {
            database,
            path: input,
        } = need(database, "database")?;
        let (files, work) = (paths(files, number)?, Work::of(options)?);
        let none = || KmerLimit {
            kind: 0,
            value: 0.0,
        };
        let default = FilterOptions {
            min_count: 0,
            max_count: 0,
            action: 0,
            min_kmers: none(),
            max_kmers: none(),
        };
        let wanted = filter.unwrap_or(&default);
        let (trim, mask) = match wanted.action {
            0 => (false, false),
            1 => (true, false),
            2 => (false, true),
            _ => return refuse("the action is not one of merkat_action"),
        };
        let least = wanted.min_kmers.limit("min_kmers")?;
        let most = wanted.max_kmers.limit("max_kmers")?;
        let filter = Filter::new(database)
            .threads(work.threads)
            .memory(work.lookup_memory())
            .found(counts(wanted.min_count, wanted.max_count)?)
            .action(Action::of(trim, mask, least, most)?);
        let first = path(first, "first")?;
        let second = match second.is_null() {
            true => None,
            false => Some(path(second, "second")?),
        };
        let read = files::write_reads(filter, input, &files, &first, second.as_deref())?;
        put(summary, read.into());
        Ok(())
    })
}

/// `merkat_matrix`.
#[repr(C)]
struct MatrixOptions {
    min_count: u64,
    min_samples: usize,
    max_samples: usize,
    presence: bool,
}

#[unsafe(no_mangle)]
extern "C" fn merkat_write_matrix(
    databases: *const Option<&OpenDatabase>,
    names: *const *const c_char,
    number: usize,
    matrix: Option<&MatrixOptions>,
    file: *const c_char,
    options: Option<&Options>,
    rows: Out<'_, u64>,
    kmers: Out<'_, u64>,
) -> Status {
    run(|| {
        let databases = array(databases, number, "databases")?;
        let databases: Vec<&OpenDatabase> = databases
            .iter()
            .map(|&database| need(database, "one of databases"))
            .collect::<Result<_>>()?;
        let names = match names.is_null() {
            true => None,
            false => Some(array(names, number, "names")?),
        };
        let (path, work) = (path(file, "path")?, Work::of(options)?);
        let default = MatrixOptions {
            min_count: 0,
            min_samples: 0,
            max_samples: 0,
            presence: false,
        };
        let wanted = matrix.unwrap_or(&default);
        if wanted.max_samples != 0 && wanted.max_samples < wanted.min_samples {
            return refuse("max_samples is less than min_samples");
        }
        let mut matrix = Matrix::new()
            .threads(work.threads)
            .min_count(wanted.min_count)
            .min_samples(wanted.min_samples)
            .max_samples(if wanted.max_samples == 0 {
                usize::MAX
            } else {
                wanted.max_samples
            })
            .presence(wanted.presence);
        for (column, open) in databases.iter().enumerate() {
            let name = match names {
                Some(names) => text(names[column], "one of names")?.to_owned(),
                None => {
                    let name = open.path.file_stem().unwrap_or(open.path.as_os_str());
                    name.to_string_lossy().into_owned()
                }
            };
            matrix = matrix.sample(name, &open.database)?;
        }
        let inputs: Vec<PathBuf> = databases.iter().map(|open| open.path.clone()).collect();
        files::check_output(&inputs, &path)?;
        let numpy = path.extension().is_some_and(|extension| extension == "npy");
        let summary = files::write_file(&path, |writer| match numpy {
            true => matrix.write_npy(writer),
            false => matrix.write_tsv(writer),
        })?;
        put(rows, summary.rows);
        put(kmers, summary.kmers);
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    /// The names that follow `before` in `text` and have a `(` after them.
    fn functions<'a>(text: &'a str, before: &str) -> BTreeSet<&'a str> {
        let named = text.match_indices(before).filter_map(|(at, _)| {
            let name = &text[at + before.len()..];
            let name = &name[..name.find('(')?];
            let known = name.starts_with("merkat_");
            (known
                && name
                    .bytes()
                    .all(|byte| byte == b'_' || byte.is_ascii_lowercase()))
            .then_some(name)
        });
        named.collect()
    }

    #[test]
    fn the_header_declares_every_function() {
        let mut declared = functions(include_str!("../include/merkat.h"), "\nmerkat_status ");
        for returned in ["void ", "size_t ", "uint64_t ", "bool ", "const char *"] {
            let returned = format!("\n{returned}");
            declared.extend(functions(include_str!("../include/merkat.h"), &returned));
        }
        declared.extend(functions(
            include_str!("../include/merkat.h"),
            "\nconst merkat_histogram_row *",
        ));
        let defined = functions(include_str!("lib.rs"), "\nextern \"C\" fn ");
        assert!(defined.len() > 30);
        assert_eq!(declared, defined);
    }
}
