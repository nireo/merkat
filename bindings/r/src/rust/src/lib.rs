use std::cell::RefCell;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use extendr_api::prelude::*;
use extendr_api::robj::{AsTypedSlice, ToVectorValue};
use merkat::database::{DatabaseReader, Positioned};
use merkat::{
    Action, Convert, CountFilter, Counter, Database, DiskCounter, Dump, Filter, Format,
    Histogram, Limit, Matrix, MatrixLayout, ParallelCounter, Profile, ReadsSummary,
    SetOperation, StrandMode, Summary, kmc_paths,
};

type Result<T> = std::result::Result<T, String>;

const IO_BUFFER_SIZE: usize = 64 * 1024;
const MIN_DISK_MEMORY: u64 = 64 << 20;
/// The gzip level of outputs whose names end in '.gz', as `merkat` writes.
const GZIP_LEVEL: u32 = 4;

struct RCounter(RefCell<Counter>);

/// A database, until it is closed.
struct RDatabase(RefCell<Option<OpenDatabase>>);

struct OpenDatabase {
    database: Database,
    path: PathBuf,
    threads: usize,
    /// Reads what `merkat_database_read` has not returned yet, once it has been
    /// called.
    reader: Option<DatabaseReader<BufReader<Positioned<File>>>>,
}

fn r_err(msg: impl ToString) -> String {
    msg.to_string()
}

fn strand_mode(canonical: bool) -> StrandMode {
    if canonical {
        StrandMode::Canonical
    } else {
        StrandMode::Forward
    }
}

fn parse_u64_arg(value: f64, name: &str, min: u64) -> Result<u64> {
    if !value.is_finite() || value.fract() != 0.0 || value < min as f64 {
        return Err(r_err(format!(
            "{name} must be a finite integer >= {min}"
        )));
    }
    if value > (1_u64 << 53) as f64 && value > u64::MAX as f64 {
        return Err(r_err(format!("{name} exceeds u64::MAX")));
    }
    Ok(value as u64)
}

fn parse_usize_arg(value: f64, name: &str, min: usize) -> Result<usize> {
    let n = parse_u64_arg(value, name, min as u64)?;
    usize::try_from(n).map_err(|_| r_err(format!("{name} does not fit usize")))
}

fn parse_filter(min_count: f64, max_count: Nullable<f64>) -> Result<CountFilter> {
    let min_count = parse_u64_arg(min_count, "min_count", 0)?;
    let max_count = match max_count {
        Nullable::Null => None,
        Nullable::NotNull(v) => Some(parse_u64_arg(v, "max_count", 0)?),
    };
    Ok(CountFilter {
        min_count,
        max_count,
    })
}

fn parse_paths(paths: Strings) -> Result<Vec<PathBuf>> {
    let mut out = Vec::with_capacity(paths.len());
    for item in paths.iter() {
        let s: &str = item.as_ref();
        if item.is_na() || s.is_empty() {
            return Err(r_err("paths must not contain NA or empty strings"));
        }
        out.push(PathBuf::from(s));
    }
    Ok(out)
}

fn parse_path(path: &str, name: &str) -> Result<PathBuf> {
    if path.is_empty() {
        return Err(r_err(format!("{name} must not be empty")));
    }
    Ok(PathBuf::from(path))
}

fn parse_memory_size(memory: Robj) -> Result<u64> {
    if let Some(s) = memory.as_str() {
        let digits = s.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        let shift = match s[digits.len()..].to_ascii_uppercase().as_str() {
            "" | "B" => 0,
            "K" | "KB" | "KIB" => 10,
            "M" | "MB" | "MIB" => 20,
            "G" | "GB" | "GIB" => 30,
            "T" | "TB" | "TIB" => 40,
            _ => {
                return Err(r_err(
                    "memory must be a byte count or size string such as '4G' or '500M'",
                ));
            }
        };
        let size = digits
            .parse::<u64>()
            .ok()
            .and_then(|n| n.checked_mul(1 << shift))
            .filter(|&n| n >= MIN_DISK_MEMORY)
            .ok_or_else(|| r_err("memory must be at least 64M, such as '4G' or '500M'"))?;
        return Ok(size);
    }
    if let Some(v) = memory.as_real() {
        return parse_u64_arg(v, "memory", MIN_DISK_MEMORY);
    }
    if let Some(v) = memory.as_integer() {
        if v < 0 {
            return Err(r_err("memory must be at least 64 MiB"));
        }
        return parse_u64_arg(v as f64, "memory", MIN_DISK_MEMORY);
    }
    Err(r_err(
        "memory must be a numeric byte count or size string such as '4G' or '500M'",
    ))
}

/// `threads`, or every core if it is `NULL`, as `merkat count` takes.
fn parse_threads(threads: Nullable<f64>) -> Result<usize> {
    match threads {
        Nullable::NotNull(threads) => parse_usize_arg(threads, "threads", 1),
        Nullable::Null => Ok(std::thread::available_parallelism().map_or(1, usize::from)),
    }
}

/// The bytes of `memory`, or three quarters of the machine's if it is
/// `NULL`, as `merkat count` takes.
fn parse_memory_or_default(memory: Robj) -> Result<u64> {
    if memory.is_null() {
        return Ok((merkat::total_memory() / 4 * 3).max(MIN_DISK_MEMORY));
    }
    parse_memory_size(memory)
}

/// What an output is written as: a merkat database, text, a KMC database or a
/// KFF file.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OutputFormat {
    Binary,
    Tsv,
    Kmc,
    Kff,
}

impl OutputFormat {
    fn parse(format: &str) -> Result<Self> {
        match format {
            "binary" | "merkat" => Ok(Self::Binary),
            "tsv" => Ok(Self::Tsv),
            "kmc" => Ok(Self::Kmc),
            "kff" => Ok(Self::Kff),
            _ => Err(r_err("format must be 'binary', 'tsv', 'kmc' or 'kff'")),
        }
    }

    /// The files that an output at `path` is: two for a KMC database, named
    /// by `path` with `.kmc_pre` and `.kmc_suf` (less either extension).
    fn files(self, path: &Path) -> Vec<PathBuf> {
        match self {
            Self::Kmc => {
                let (prefixes, suffixes) = kmc_paths(path);
                vec![prefixes, suffixes]
            }
            _ => vec![path.to_owned()],
        }
    }
}

/// Write the file at `path`, or both of a KMC database, as `write` does.
fn write_files(
    format: OutputFormat,
    path: &Path,
    write: impl FnOnce(&mut dyn Write, Option<&mut dyn Write>) -> std::io::Result<Summary>,
) -> std::io::Result<Summary> {
    let create = |path: &Path| -> std::io::Result<BufWriter<File>> {
        Ok(BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(path)?))
    };
    let files = format.files(path);
    let mut first = create(&files[0])?;
    let summary = match files.get(1) {
        Some(second) => {
            let mut second = create(second)?;
            let summary = write(&mut first, Some(&mut second))?;
            second.flush()?;
            summary
        }
        None => write(&mut first, None)?,
    };
    first.flush()?;
    Ok(summary)
}

fn check_output_path(inputs: &[PathBuf], output: &Path) -> Result<()> {
    if let Some(parent) = output.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::metadata(parent).map_err(r_err)?;
    }
    let output_canonical = match std::fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(r_err(error)),
    };
    for input in inputs {
        if let Ok(input_canonical) = std::fs::canonicalize(input)
            && input_canonical == output_canonical
        {
            return Err(r_err("output must not be an input file"));
        }
    }
    Ok(())
}

fn wrap_counter(counter: Counter) -> Robj {
    let mut ptr = ExternalPtr::new(RCounter(RefCell::new(counter)));
    ptr.set_class(["merkat_counter"])
        .expect("setting S3 class on ExternalPtr");
    ptr.into_robj()
}

fn borrow_counter(obj: &Robj) -> Result<&ExternalPtr<RCounter>> {
    <&ExternalPtr<RCounter>>::try_from(obj)
        .map_err(|_| r_err("expected a merkat_counter object"))
}

fn wrap_database(database: OpenDatabase) -> Robj {
    let mut ptr = ExternalPtr::new(RDatabase(RefCell::new(Some(database))));
    ptr.set_class(["merkat_database"])
        .expect("setting S3 class on ExternalPtr");
    ptr.into_robj()
}

fn borrow_database(obj: &Robj) -> Result<&ExternalPtr<RDatabase>> {
    <&ExternalPtr<RDatabase>>::try_from(obj)
        .map_err(|_| r_err("expected a merkat_database object"))
}

/// What `work` makes of an open database.
fn with_database<T>(
    obj: &Robj,
    work: impl FnOnce(&mut OpenDatabase) -> Result<T>,
) -> Result<T> {
    let mut guard = borrow_database(obj)?.0.try_borrow_mut().map_err(r_err)?;
    let database = guard.as_mut().ok_or_else(|| r_err("database is closed"))?;
    work(database)
}

#[extendr]
fn rust_merkat_counter(k: f64, canonical: bool, capacity: f64) -> Result<Robj> {
    let k = parse_usize_arg(k, "k", 1)?;
    let capacity = parse_usize_arg(capacity, "capacity", 0)?;
    let counter = Counter::with_capacity(k, strand_mode(canonical), capacity).map_err(r_err)?;
    Ok(wrap_counter(counter))
}

#[extendr]
fn rust_merkat_k(counter: Robj) -> Result<i32> {
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    i32::try_from(guard.k()).map_err(|_| r_err("k exceeds R integer range"))
}

#[extendr]
fn rust_merkat_is_canonical(counter: Robj) -> Result<bool> {
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    Ok(guard.strand() == StrandMode::Canonical)
}

#[extendr]
fn rust_merkat_len(counter: Robj) -> Result<f64> {
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    Ok(guard.len() as f64)
}

#[extendr]
fn rust_merkat_add_records(counter: Robj, records: Strings) -> Result<()> {
    let ptr = borrow_counter(&counter)?;
    let mut guard = ptr.0.try_borrow_mut().map_err(r_err)?;
    let slices = records
        .iter()
        .filter(|s| !s.is_na())
        .map(|s| s.as_bytes());
    guard.add_records(slices).map_err(r_err)
}

#[extendr]
fn rust_merkat_add_files(counter: Robj, paths: Strings) -> Result<Doubles> {
    let paths = parse_paths(paths)?;
    let ptr = borrow_counter(&counter)?;
    let mut guard = ptr.0.try_borrow_mut().map_err(r_err)?;
    let stats = guard.add_files(&paths).map_err(r_err)?;
    let mut out = Doubles::from_values([stats.records as f64, stats.bases as f64]);
    out.set_names(["records", "bases"]).map_err(r_err)?;
    Ok(out)
}

#[extendr]
fn rust_merkat_merge(target: Robj, source: Robj) -> Result<()> {
    let target_ptr = borrow_counter(&target)?;
    let source_ptr = borrow_counter(&source)?;
    if std::ptr::eq(
        target_ptr.try_addr().map_err(r_err)?,
        source_ptr.try_addr().map_err(r_err)?,
    ) {
        return Err(r_err("cannot merge a merkat_counter into itself"));
    }
    let mut target_guard = target_ptr.0.try_borrow_mut().map_err(r_err)?;
    let mut source_guard = source_ptr.0.try_borrow_mut().map_err(r_err)?;
    if target_guard.k() != source_guard.k() || target_guard.strand() != source_guard.strand() {
        return Err(r_err(merkat::Error::IncompatibleCounters));
    }
    let replacement = Counter::new(source_guard.k(), source_guard.strand()).map_err(r_err)?;
    let mut taken = std::mem::replace(&mut *source_guard, replacement);
    if taken.len() > target_guard.len() {
        std::mem::swap(&mut *target_guard, &mut taken);
    }
    target_guard.merge(taken).map_err(r_err)
}

#[extendr]
fn rust_merkat_count_files(
    paths: Strings,
    k: f64,
    canonical: bool,
    threads: Nullable<f64>,
    readers: f64,
    capacity: f64,
) -> Result<Robj> {
    let k = parse_usize_arg(k, "k", 1)?;
    let threads = parse_threads(threads)?;
    let readers = parse_usize_arg(readers, "readers", 1)?;
    let capacity = parse_usize_arg(capacity, "capacity", 0)?;
    let paths = parse_paths(paths)?;
    let strand = strand_mode(canonical);
    let counter = if threads == 1 {
        let mut c = Counter::with_capacity(k, strand, capacity).map_err(r_err)?;
        c.add_files(&paths).map_err(r_err)?;
        c
    } else {
        let parallel = ParallelCounter::with_capacity(k, strand, threads, capacity).map_err(r_err)?;
        parallel.add_files(&paths, readers).map_err(r_err)?;
        parallel.finish().map_err(r_err)?
    };
    Ok(wrap_counter(counter))
}

#[extendr]
fn rust_merkat_count_records(
    records: Strings,
    k: f64,
    canonical: bool,
    threads: Nullable<f64>,
    capacity: f64,
) -> Result<Robj> {
    let k = parse_usize_arg(k, "k", 1)?;
    let threads = parse_threads(threads)?;
    let capacity = parse_usize_arg(capacity, "capacity", 0)?;
    let strand = strand_mode(canonical);
    let counter = if threads == 1 {
        let mut c = Counter::with_capacity(k, strand, capacity).map_err(r_err)?;
        let slices = records
            .iter()
            .filter(|s| !s.is_na())
            .map(|s| s.as_bytes());
        c.add_records(slices).map_err(r_err)?;
        c
    } else {
        let mut parallel =
            ParallelCounter::with_capacity(k, strand, threads, capacity).map_err(r_err)?;
        for s in records.iter() {
            if !s.is_na() {
                parallel.add_record(s.as_bytes()).map_err(r_err)?;
            }
        }
        parallel.finish().map_err(r_err)?
    };
    Ok(wrap_counter(counter))
}

#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_count_files_to_disk(
    paths: Strings,
    output: &str,
    k: f64,
    memory: Robj,
    canonical: bool,
    threads: Nullable<f64>,
    readers: f64,
    temp_dir: Nullable<String>,
    format: &str,
    sorted: bool,
    min_count: f64,
    max_count: Nullable<f64>,
) -> Result<f64> {
    let filter = parse_filter(min_count, max_count)?;
    let k = parse_usize_arg(k, "k", 1)?;
    if k > DiskCounter::MAX_K {
        return Err(r_err(format!(
            "merkat_count_files_to_disk supports k from 1 to {}",
            DiskCounter::MAX_K
        )));
    }
    let threads = parse_threads(threads)?;
    let readers = parse_usize_arg(readers, "readers", 1)?;
    let format = OutputFormat::parse(format)?;
    if sorted && format != OutputFormat::Tsv {
        return Err(r_err(match format {
            OutputFormat::Kmc => "KMC databases are sorted: leave out sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out sorted",
            _ => "databases are not sorted; use merkat_database_write_tsv(..., sorted = TRUE)",
        }));
    }
    let ordered = memory.is_null();
    let memory_bytes = parse_memory_or_default(memory)?;
    let paths = parse_paths(paths)?;
    let output = parse_path(output, "output")?;
    for file in format.files(&output) {
        check_output_path(&paths, &file)?;
    }
    let directory = match temp_dir {
        Nullable::Null => std::env::temp_dir(),
        Nullable::NotNull(dir) => parse_path(&dir, "temp_dir")?,
    };
    let strand = strand_mode(canonical);

    let counter = DiskCounter::new(k, strand, threads, memory_bytes, &directory).map_err(r_err)?;
    counter.add_files(&paths, readers).map_err(r_err)?;
    let bins = counter
        .finish()
        .map_err(r_err)?
        .with_threads(threads + readers.min(paths.len()))
        .sorted(sorted)
        .filter(filter)
        // Without a limit there is room to keep the output in order.
        .ordered(ordered);
    let summary = write_files(format, &output, |writer, suffixes| match format {
        OutputFormat::Binary => bins.write_binary(writer),
        OutputFormat::Tsv => bins.write_tsv(writer),
        OutputFormat::Kmc => bins.write_kmc(writer, suffixes.expect("two files")),
        OutputFormat::Kff => bins.write_kff(writer),
    })
    .map_err(r_err)?;
    Ok(summary.entries as f64)
}

#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_count_files_histogram(
    paths: Strings,
    k: f64,
    memory: Robj,
    canonical: bool,
    threads: Nullable<f64>,
    readers: f64,
    temp_dir: Nullable<String>,
) -> Result<List> {
    let k = parse_usize_arg(k, "k", 1)?;
    if k > DiskCounter::MAX_K {
        return Err(r_err(format!(
            "merkat_count_files_histogram supports k from 1 to {}",
            DiskCounter::MAX_K
        )));
    }
    let threads = parse_threads(threads)?;
    let readers = parse_usize_arg(readers, "readers", 1)?;
    let memory_bytes = parse_memory_or_default(memory)?;
    let paths = parse_paths(paths)?;
    let directory = match temp_dir {
        Nullable::Null => std::env::temp_dir(),
        Nullable::NotNull(dir) => parse_path(&dir, "temp_dir")?,
    };
    let strand = strand_mode(canonical);
    let counter = DiskCounter::new(k, strand, threads, memory_bytes, &directory).map_err(r_err)?;
    counter.add_files(&paths, readers).map_err(r_err)?;
    let bins = counter
        .finish()
        .map_err(r_err)?
        .with_threads(threads + readers.min(paths.len()));
    Ok(spectrum(&bins.histogram().map_err(r_err)?))
}

#[extendr]
fn rust_merkat_get(counter: Robj, kmers: Strings) -> Result<Doubles> {
    let mut out = Doubles::new(kmers.len());
    // They are looked up together, which is faster than one at a time.
    let mut indices = Vec::with_capacity(kmers.len());
    let mut present: Vec<&[u8]> = Vec::with_capacity(kmers.len());
    for (index, kmer) in kmers.iter().enumerate() {
        if kmer.is_na() {
            out.set_elt(index, Rfloat::na());
        } else {
            indices.push(index);
            present.push(kmer.as_bytes());
        }
    }
    let counts = if counter.inherits("merkat_database") {
        with_database(&counter, |open| {
            open.database.get_many(present).map_err(r_err)
        })?
    } else {
        let guard = borrow_counter(&counter)?.0.try_borrow().map_err(r_err)?;
        guard.get_many(present)
    };
    for (index, count) in indices.into_iter().zip(counts) {
        out.set_elt(index, Rfloat::from(count as f64));
    }
    Ok(out)
}

#[extendr]
fn rust_merkat_histogram(counter: Robj) -> Result<List> {
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    Ok(spectrum(&guard.histogram()))
}

/// The rows of a histogram, as columns.
fn spectrum(histogram: &Histogram) -> List {
    let rows = histogram.rows();
    let mut counts = Doubles::new(rows.len());
    let mut freqs = Doubles::new(rows.len());
    for (i, &(count, kmers)) in rows.iter().enumerate() {
        counts.set_elt(i, Rfloat::from(count as f64));
        freqs.set_elt(i, Rfloat::from(kmers as f64));
    }
    list!(count = counts, frequency = freqs)
}

#[extendr]
fn rust_merkat_top_k(counter: Robj, n: f64) -> Result<List> {
    let n = parse_usize_arg(n, "n", 0)?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    let entries = guard.top_k(n);
    let mut kmers = Strings::new(entries.len());
    let mut counts = Doubles::new(entries.len());
    for (i, (kmer, count)) in entries.into_iter().enumerate() {
        let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
        kmers.set_elt(i, Rstr::from(s));
        counts.set_elt(i, Rfloat::from(count as f64));
    }
    Ok(list!(kmer = kmers, count = counts))
}

#[extendr]
fn rust_merkat_count_filtered(
    counter: Robj,
    min_count: f64,
    max_count: Nullable<f64>,
) -> Result<f64> {
    let filter = parse_filter(min_count, max_count)?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    Ok(guard.len_filtered(filter) as f64)
}

#[extendr]
fn rust_merkat_to_list(counter: Robj, min_count: f64, max_count: Nullable<f64>) -> Result<List> {
    let filter = parse_filter(min_count, max_count)?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    let n = guard.len_filtered(filter);
    let mut kmers = Strings::new(n);
    let mut counts = Doubles::new(n);
    for (i, (kmer, count)) in guard.counts_filtered(filter).enumerate() {
        let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
        kmers.set_elt(i, Rstr::from(s));
        counts.set_elt(i, Rfloat::from(count as f64));
    }
    Ok(list!(kmer = kmers, count = counts))
}

#[extendr]
fn rust_merkat_write_tsv(
    counter: Robj,
    path: &str,
    min_count: f64,
    max_count: Nullable<f64>,
) -> Result<()> {
    let filter = parse_filter(min_count, max_count)?;
    let path = parse_path(path, "path")?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(&path).map_err(r_err)?);
    guard
        .write_tsv_filtered(filter, &mut writer)
        .map_err(r_err)?;
    writer.flush().map_err(r_err)
}

#[extendr]
fn rust_merkat_write_binary(
    counter: Robj,
    path: &str,
    min_count: f64,
    max_count: Nullable<f64>,
) -> Result<()> {
    let filter = parse_filter(min_count, max_count)?;
    let path = parse_path(path, "path")?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(&path).map_err(r_err)?);
    guard
        .write_binary_filtered(filter, &mut writer)
        .map_err(r_err)?;
    writer.flush().map_err(r_err)
}

#[extendr]
fn rust_merkat_read_binary(path: &str) -> Result<Robj> {
    let path = parse_path(path, "path")?;
    let file = File::open(&path).map_err(r_err)?;
    let counter =
        Counter::read_binary(BufReader::with_capacity(IO_BUFFER_SIZE, file)).map_err(r_err)?;
    Ok(wrap_counter(counter))
}

#[extendr]
fn rust_merkat_open_database(path: &str, threads: Nullable<f64>) -> Result<Robj> {
    let path = parse_path(path, "path")?;
    let threads = parse_threads(threads)?;
    let database = Database::open(&path).map_err(r_err)?.with_threads(threads);
    Ok(wrap_database(OpenDatabase {
        database,
        path,
        threads,
        reader: None,
    }))
}

#[extendr]
fn rust_merkat_database_histogram(db: Robj, all_counted: bool) -> Result<List> {
    with_database(&db, |open| {
        let summary = open.database.summary();
        Ok(if all_counted {
            spectrum(&summary.histogram)
        } else {
            spectrum(&summary.histogram.filtered(summary.filter))
        })
    })
}

#[extendr]
fn rust_merkat_database_header(db: Robj) -> Result<List> {
    with_database(&db, |open| {
        let database = &open.database;
        let k = i32::try_from(database.k()).map_err(|_| r_err("k exceeds R integer range"))?;
        let filter = database.summary().filter;
        Ok(list!(
            k = k,
            canonical = database.header().strand == StrandMode::Canonical,
            entries = database.len() as f64,
            min_count = filter.min_count as f64,
            max_count = filter.max_count.map_or(f64::INFINITY, |count| count as f64)
        ))
    })
}

#[extendr]
fn rust_merkat_database_counts_along(db: Robj, sequence: &str) -> Result<Doubles> {
    with_database(&db, |open| {
        let counts = open.database.counts_along(sequence.as_bytes()).map_err(r_err)?;
        Ok(Doubles::from_values(counts.into_iter().map(|count| count as f64)))
    })
}

/// The counts of all k-mers of every sequence, a vector for each.
#[extendr]
fn rust_merkat_database_counts_along_many(db: Robj, sequences: Strings) -> Result<List> {
    if sequences.iter().any(|sequence| sequence.is_na()) {
        return Err(r_err("sequences must not be NA"));
    }
    with_database(&db, |open| {
        let sequences = sequences.iter().map(|sequence| sequence.as_bytes());
        let along = open.database.counts_along_many(sequences).map_err(r_err)?;
        let counts = along.iter().map(|counts| {
            Doubles::from_values(counts.iter().map(|&count| count as f64))
        });
        Ok(List::from_values(counts))
    })
}

/// What `work` makes of the database `db`: a merkat_database, or the path of
/// one, which is opened for it.
fn with_any_database<T>(db: &Robj, work: impl FnOnce(&Database, &Path) -> Result<T>) -> Result<T> {
    if let Some(path) = db.as_str() {
        let path = parse_path(path, "database")?;
        let database = Database::open(&path)
            .map_err(|error| r_err(format!("{}: {error}", path.display())))?;
        return work(&database, &path);
    }
    with_database(db, |open| work(&open.database, &open.path))
}

/// What was read and written, by name.
fn reads_summary(summary: ReadsSummary) -> List {
    list!(
        reads = summary.reads as f64,
        bases = summary.bases as f64,
        kmers = summary.kmers as f64,
        found = summary.found as f64,
        written = summary.written as f64,
        written_bases = summary.written_bases as f64,
        masked = summary.masked as f64
    )
}

/// The gzip level of an output: compressed if its name ends in '.gz'.
fn gzip_level(path: &Path) -> Option<u32> {
    path.extension()
        .is_some_and(|extension| extension == "gz")
        .then_some(GZIP_LEVEL)
}

/// A file created for writing reads to.
fn reads_output(path: &Path) -> Result<BufWriter<File>> {
    let file = File::create(path).map_err(|error| r_err(format!("{}: {error}", path.display())))?;
    Ok(BufWriter::with_capacity(IO_BUFFER_SIZE, file))
}

/// The memory to look up k-mers in, or 1 GiB if it is `NULL`.
fn parse_lookup_memory(memory: Robj) -> Result<u64> {
    match memory.is_null() {
        true => Ok(1 << 30),
        false => parse_memory_size(memory),
    }
}

/// Write a line for every read of `inputs`: its name and the counts of its
/// k-mers in `db`.
#[extendr]
fn rust_merkat_profile(
    db: Robj,
    inputs: Strings,
    output: &str,
    threads: Nullable<f64>,
    memory: Robj,
) -> Result<List> {
    let threads = parse_threads(threads)?;
    let memory = parse_lookup_memory(memory)?;
    let inputs = parse_paths(inputs)?;
    let output = parse_path(output, "output")?;
    with_any_database(&db, |database, path| {
        check_output_path(&[&inputs[..], &[path.to_owned()]].concat(), &output)?;
        let profile = Profile::new(database)
            .threads(threads)
            .memory(memory)
            .gzip(gzip_level(&output));
        let mut writer = reads_output(&output)?;
        let summary = profile.write_tsv(&inputs, &mut writer).map_err(r_err)?;
        writer.flush().map_err(r_err)?;
        Ok(reads_summary(summary))
    })
}

/// A limit of a number of k-mers, or of a share of them, but not both.
fn parse_limit(kmers: Nullable<f64>, share: Nullable<f64>, name: &str) -> Result<Option<Limit>> {
    match (kmers, share) {
        (Nullable::NotNull(_), Nullable::NotNull(_)) => Err(r_err(format!(
            "give {name}_kmers or {name}_share, not both"
        ))),
        (Nullable::NotNull(kmers), _) => {
            Ok(Some(Limit::Kmers(parse_u64_arg(kmers, &format!("{name}_kmers"), 0)?)))
        }
        (_, Nullable::NotNull(share)) if !(0.0..=1.0).contains(&share) => Err(r_err(format!(
            "{name}_share must be from 0 to 1"
        ))),
        (_, Nullable::NotNull(share)) => Ok(Some(Limit::Share(share))),
        _ => Ok(None),
    }
}

/// Write the reads of `inputs` that their k-mers in `db` say to keep, or
/// trimmed or masked by them; with `paired_output`, of pairs of inputs.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_filter(
    db: Robj,
    inputs: Strings,
    output: &str,
    paired_output: Nullable<&str>,
    min_count: f64,
    max_count: Nullable<f64>,
    min_kmers: Nullable<f64>,
    max_kmers: Nullable<f64>,
    min_share: Nullable<f64>,
    max_share: Nullable<f64>,
    trim: bool,
    mask: bool,
    threads: Nullable<f64>,
    memory: Robj,
) -> Result<List> {
    let threads = parse_threads(threads)?;
    let memory = parse_lookup_memory(memory)?;
    let found = parse_filter(min_count, max_count)?;
    if found.min_count == 0 || found.max_count.is_some_and(|most| most < found.min_count) {
        return Err(r_err("min_count must be at least 1, and max_count at least min_count"));
    }
    let least = parse_limit(min_kmers, min_share, "min")?;
    let most = parse_limit(max_kmers, max_share, "max")?;
    let action = match (trim, mask) {
        (true, true) => return Err(r_err("trim or mask, not both")),
        _ if (trim || mask) && (least.is_some() || most.is_some()) => {
            return Err(r_err("limits on k-mers are of keeping reads, not of trim or mask"));
        }
        (true, false) => Action::Trim,
        (false, true) => Action::Mask,
        (false, false) => Action::Keep {
            min: least.unwrap_or(Limit::Kmers(u64::from(most.is_none()))),
            max: most.unwrap_or(Limit::Share(1.0)),
        },
    };
    let inputs = parse_paths(inputs)?;
    let output = parse_path(output, "output")?;
    let second = match paired_output {
        Nullable::NotNull(second) => Some(parse_path(second, "paired_output")?),
        Nullable::Null => None,
    };
    with_any_database(&db, |database, path| {
        let all = [&inputs[..], &[path.to_owned()]].concat();
        let filter = Filter::new(database)
            .threads(threads)
            .memory(memory)
            .gzip(gzip_level(&output))
            .found(found)
            .action(action);
        check_output_path(&all, &output)?;
        let summary = match &second {
            None => {
                let mut writer = reads_output(&output)?;
                let summary = filter.write(&inputs, &mut writer).map_err(r_err)?;
                writer.flush().map_err(r_err)?;
                summary
            }
            Some(second) => {
                check_output_path(&all, second)?;
                if inputs.len() % 2 != 0 {
                    return Err(r_err(
                        "with paired_output, give the inputs in pairs: the first reads and the second",
                    ));
                }
                if gzip_level(&output) != gzip_level(second) {
                    return Err(r_err(
                        "compress both outputs, with names that end in '.gz', or neither",
                    ));
                }
                if output == *second {
                    return Err(r_err("output and paired_output must differ"));
                }
                let pairs: Vec<_> = inputs.chunks(2).map(|pair| (&pair[0], &pair[1])).collect();
                let (mut first, mut second) = (reads_output(&output)?, reads_output(second)?);
                let summary = filter.write_pairs(&pairs, &mut first, &mut second).map_err(r_err)?;
                first.flush().map_err(r_err)?;
                second.flush().map_err(r_err)?;
                summary
            }
        };
        Ok(reads_summary(summary))
    })
}

#[extendr]
fn rust_merkat_database_read(db: Robj, n: f64) -> Result<List> {
    let n = parse_usize_arg(n, "n", 0)?;
    let entries = with_database(&db, |open| {
        let reader = match &mut open.reader {
            Some(reader) => reader,
            none => none.insert(open.database.reader().map_err(r_err)?),
        };
        let mut entries: Vec<(Vec<u8>, u64)> = Vec::new();
        while entries.len() < n {
            // (After the last there are none, however often it is asked.)
            let Some((kmer, count)) = reader.next_entry().map_err(r_err)? else {
                break;
            };
            entries.push((kmer.to_vec(), count));
        }
        Ok(entries)
    })?;
    let mut kmers = Strings::new(entries.len());
    let mut counts = Doubles::new(entries.len());
    for (i, (kmer, count)) in entries.into_iter().enumerate() {
        let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
        kmers.set_elt(i, Rstr::from(s));
        counts.set_elt(i, Rfloat::from(count as f64));
    }
    Ok(list!(kmer = kmers, count = counts))
}

#[extendr]
fn rust_merkat_database_rewind(db: Robj) -> Result<()> {
    with_database(&db, |open| {
        open.reader = None;
        Ok(())
    })
}

#[extendr]
fn rust_merkat_database_write_tsv(
    db: Robj,
    path: &str,
    min_count: f64,
    max_count: Nullable<f64>,
    sorted: bool,
    prefix: Nullable<&str>,
) -> Result<()> {
    let filter = parse_filter(min_count, max_count)?;
    let path = parse_path(path, "path")?;
    let prefix = match prefix {
        Nullable::NotNull(prefix) => prefix,
        Nullable::Null => "",
    };
    with_database(&db, |open| {
        check_output_path(std::slice::from_ref(&open.path), &path)?;
        let (bases, k) = (prefix.len(), open.database.k());
        if bases > k {
            return Err(r_err(format!("the prefix has {bases} bases, more than k = {k}")));
        }
        if !prefix.bytes().all(|base| b"ACGTacgt".contains(&base)) {
            return Err(r_err("the prefix must be of A, C, G and T"));
        }
        let file = File::create(&path).map_err(r_err)?;
        let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
        Dump::new(open.threads)
            .filter(filter)
            .prefix(prefix.as_bytes())
            .sorted(sorted)
            .write_file_tsv(open.database.file(), &mut writer)
            .map_err(r_err)?;
        writer.flush().map_err(r_err)
    })
}

#[extendr]
fn rust_merkat_database_verify(db: Robj) -> Result<()> {
    with_database(&db, |open| open.database.verify().map_err(r_err))
}

#[extendr]
fn rust_merkat_database_is_open(db: Robj) -> Result<bool> {
    let guard = borrow_database(&db)?.0.try_borrow().map_err(r_err)?;
    Ok(guard.is_some())
}

#[extendr]
fn rust_merkat_database_close(db: Robj) -> Result<()> {
    *borrow_database(&db)?.0.try_borrow_mut().map_err(r_err)? = None;
    Ok(())
}

/// Make the union, intersection or difference of the databases at `paths`,
/// named `names`, as `expression` says, write it to `output` if there is one,
/// and return its spectrum.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_ops(
    expression: &str,
    names: Strings,
    paths: Strings,
    output: Nullable<&str>,
    threads: Nullable<f64>,
    min_count: f64,
    max_count: Nullable<f64>,
    input_min_count: Doubles,
    input_max_count: Doubles,
    count_cap: Nullable<f64>,
) -> Result<List> {
    let threads = parse_threads(threads)?;
    let filter = parse_filter(min_count, max_count)?;
    let paths = parse_paths(paths)?;
    let cap = match count_cap {
        Nullable::NotNull(cap) => Some(parse_u64_arg(cap, "count_cap", 1)?),
        Nullable::Null => None,
    };
    let mut operation = SetOperation::parse(expression)
        .map_err(r_err)?
        .threads(threads)
        .filter(filter)
        .cap(cap);
    // A limit of each input, NA for none.
    let limit = |value: Rfloat, what: &str| match Option::<f64>::from(value) {
        None => Ok(None),
        Some(value) => parse_u64_arg(value, what, 0).map(Some),
    };
    let limits = input_min_count.iter().zip(input_max_count.iter());
    for (name, (least, most)) in names.iter().zip(limits) {
        let least = limit(least, "input_min_count")?.unwrap_or(1);
        let most = limit(most, "input_max_count")?;
        let filter = CountFilter { min_count: least, max_count: most };
        if !name.is_na() && operation.names().iter().any(|known| known == name.as_ref()) {
            operation = operation.input_filter(name.as_ref(), filter).map_err(r_err)?;
        }
    }
    let databases = paths
        .iter()
        .map(|path| Database::open(path).map_err(|error| r_err(format!("{}: {error}", path.display()))))
        .collect::<Result<Vec<_>>>()?;
    for (name, database) in names.iter().zip(&databases) {
        if name.is_na() {
            return Err(r_err("database names must not be NA"));
        }
        operation = operation.input(name.as_ref(), database).map_err(r_err)?;
    }
    let summary = match output {
        Nullable::NotNull(output) => {
            let output = parse_path(output, "output")?;
            check_output_path(&paths, &output)?;
            let file = File::create(&output).map_err(r_err)?;
            let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
            let summary = operation.write_binary(&mut writer).map_err(r_err)?;
            writer.flush().map_err(r_err)?;
            summary
        }
        Nullable::Null => operation.summary().map_err(r_err)?,
    };
    Ok(spectrum(&summary.histogram))
}

/// Make a count matrix of the databases at `paths`, one for each sample,
/// named `names`. Write it to `output` if there is one, as `format` or its
/// extension says, and return how many rows it has and how many k-mers all
/// samples have; else return it, a row for each k-mer, named by it if
/// `kmers`, and a column for each sample: of integers, or of doubles if a
/// count is too large for them, or of logicals with `presence`.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_matrix(
    names: Strings,
    paths: Strings,
    output: Nullable<&str>,
    format: Nullable<String>,
    min_count: f64,
    min_samples: f64,
    max_samples: Nullable<f64>,
    presence: bool,
    kmers: bool,
    threads: Nullable<f64>,
) -> Result<Robj> {
    let threads = parse_threads(threads)?;
    let paths = parse_paths(paths)?;
    let min_count = parse_u64_arg(min_count, "min_count", 1)?;
    let min_samples = parse_usize_arg(min_samples, "min_samples", 1)?;
    let max_samples = match max_samples {
        Nullable::NotNull(most) => parse_usize_arg(most, "max_samples", 1)?,
        Nullable::Null => usize::MAX,
    };
    if max_samples < min_samples {
        return Err(r_err("max_samples is less than min_samples"));
    }
    let databases = paths
        .iter()
        .map(|path| Database::open(path).map_err(|error| r_err(format!("{}: {error}", path.display()))))
        .collect::<Result<Vec<_>>>()?;
    let mut matrix = Matrix::new()
        .threads(threads)
        .min_count(min_count)
        .min_samples(min_samples)
        .max_samples(max_samples)
        .presence(presence)
        // In fewer bytes, where the k-mers are not wanted.
        .packed(!kmers);
    for (name, database) in names.iter().zip(&databases) {
        if name.is_na() {
            return Err(r_err("sample names must not be NA"));
        }
        matrix = matrix.sample(name.as_ref(), database).map_err(r_err)?;
    }
    let Nullable::NotNull(output) = output else {
        if let Nullable::NotNull(_) = format {
            return Err(r_err("format is that of an output"));
        }
        let layout = matrix.layout().map_err(r_err)?;
        let mut rows = Vec::new();
        matrix.write_rows(&mut rows).map_err(r_err)?;
        return Ok(matrix_of(&rows, layout, kmers, names));
    };
    let output = parse_path(output, "output")?;
    check_output_path(&paths, &output)?;
    let npy = match format {
        Nullable::NotNull(format) if format == "npy" => true,
        Nullable::NotNull(format) if format == "tsv" => false,
        Nullable::NotNull(_) => return Err(r_err("format is 'tsv' or 'npy'")),
        Nullable::Null => output.extension().is_some_and(|extension| extension == "npy"),
    };
    let file = File::create(&output).map_err(r_err)?;
    let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
    let summary = match npy {
        true => matrix.write_npy(&mut writer),
        false => matrix.write_tsv(&mut writer),
    };
    let summary = summary.map_err(r_err)?;
    writer.flush().map_err(r_err)?;
    let mut made = Doubles::from_values([summary.rows as f64, summary.kmers as f64]);
    made.set_names(["rows", "kmers"]).map_err(r_err)?;
    Ok(made.into())
}

/// An R matrix of `rows`, stored as `layout` says: a row for each, named by
/// its k-mer if `kmers`, and a column for each sample, named by `names`.
fn matrix_of(rows: &[u8], layout: MatrixLayout, kmers: bool, names: Strings) -> Robj {
    let kmer_bytes = layout.kmer_bytes;
    let n = rows.len() / layout.row_bytes();
    let row_names = match kmers {
        true => {
            let mut kmers = Strings::new(n);
            for (index, row) in rows.chunks_exact(layout.row_bytes()).enumerate() {
                let kmer = std::str::from_utf8(&row[..kmer_bytes]).expect("k-mers are ASCII");
                kmers.set_elt(index, Rstr::from(kmer));
            }
            Robj::from(kmers)
        }
        false => Robj::from(()),
    };
    let dimnames = List::from_values([row_names, Robj::from(names)]);
    let bytes = layout.count_bytes;
    let count = |cells: &[u8], sample: usize| {
        let mut word = [0; 8];
        word[..bytes].copy_from_slice(&cells[sample * bytes..][..bytes]);
        u64::from_le_bytes(word)
    };
    if bytes == 0 {
        return columns(rows, layout, dimnames, |bits, sample| {
            Rbool::from(bits[sample / 8] >> (7 - sample % 8) & 1 == 1)
        });
    }
    let large = bytes > 2
        && (rows.chunks_exact(layout.row_bytes()))
            .any(|row| (0..layout.samples).any(|sample| count(&row[kmer_bytes..], sample) > i32::MAX as u64));
    match large {
        false => columns(rows, layout, dimnames, |cells, sample| count(cells, sample) as i32),
        true => columns(rows, layout, dimnames, |cells, sample| count(cells, sample) as f64),
    }
}

/// An R matrix of what `cell` makes of the cells of each sample in `rows`,
/// column by column, as R stores them, with `dimnames`.
fn columns<T>(
    rows: &[u8],
    layout: MatrixLayout,
    dimnames: List,
    cell: impl Fn(&[u8], usize) -> T,
) -> Robj
where
    T: ToVectorValue,
    Robj: for<'a> AsTypedSlice<'a, T>,
    RMatrix<T>: Into<Robj>,
{
    let n = rows.len() / layout.row_bytes();
    let mut matrix = RMatrix::<T>::new(n, layout.samples);
    let data = matrix.data_mut();
    for (index, row) in rows.chunks_exact(layout.row_bytes()).enumerate() {
        for sample in 0..layout.samples {
            data[sample * n + index] = cell(&row[layout.kmer_bytes..], sample);
        }
    }
    matrix.set_dimnames(dimnames);
    matrix.into()
}

/// Convert a merkat database, KMC database or KFF file to another of them,
/// and return the number of k-mers written.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rust_merkat_convert(
    input: &str,
    output: &str,
    to: Nullable<String>,
    threads: Nullable<f64>,
    memory: Robj,
    temp_dir: Nullable<String>,
    min_count: f64,
    max_count: Nullable<f64>,
) -> Result<f64> {
    let filter = parse_filter(min_count, max_count)?;
    let threads = parse_threads(threads)?;
    let input = parse_path(input, "input")?;
    let output = parse_path(output, "output")?;
    let format = match to {
        Nullable::NotNull(to) => OutputFormat::parse(&to)?,
        Nullable::Null => match Format::of_name(&output) {
            Some(Format::Merkat) => OutputFormat::Binary,
            Some(Format::Kmc) => OutputFormat::Kmc,
            Some(Format::Kff) => OutputFormat::Kff,
            None => {
                return Err(r_err(
                    "say what to convert to with `to`, or by the output's extension",
                ));
            }
        },
    };
    if format == OutputFormat::Tsv {
        return Err(r_err(
            "merkat_convert writes 'merkat', 'kmc' or 'kff'; merkat_database_write_tsv writes text",
        ));
    }
    let memory = parse_memory_or_default(memory)?;
    let directory = match temp_dir {
        Nullable::Null => std::env::temp_dir(),
        Nullable::NotNull(dir) => parse_path(&dir, "temp_dir")?,
    };
    let convert = Convert::open(&input).map_err(r_err)?;
    let same = matches!(
        (convert.format(), format),
        (Format::Merkat, OutputFormat::Binary)
            | (Format::Kmc, OutputFormat::Kmc)
            | (Format::Kff, OutputFormat::Kff)
    );
    if same {
        return Err(r_err("the input is of that format already"));
    }
    if format == OutputFormat::Kmc {
        Format::Kmc.check_k(convert.k()).map_err(r_err)?;
    }
    let inputs = match convert.format() {
        Format::Kmc => OutputFormat::Kmc.files(&input),
        _ => vec![input.clone()],
    };
    for file in format.files(&output) {
        check_output_path(&inputs, &file)?;
    }
    let convert = convert
        .threads(threads)
        .memory(memory)
        .directory(directory)
        .filter(filter);
    let summary = write_files(format, &output, |writer, suffixes| match format {
        OutputFormat::Kmc => convert.write_kmc(writer, suffixes.expect("two files")),
        OutputFormat::Kff => convert.write_kff(writer),
        _ => convert.write_merkat(writer),
    })
    .map_err(r_err)?;
    Ok(summary.entries as f64)
}

extendr_module! {
    mod merkat;
    fn rust_merkat_counter;
    fn rust_merkat_k;
    fn rust_merkat_is_canonical;
    fn rust_merkat_len;
    fn rust_merkat_add_records;
    fn rust_merkat_add_files;
    fn rust_merkat_merge;
    fn rust_merkat_count_files;
    fn rust_merkat_count_records;
    fn rust_merkat_count_files_to_disk;
    fn rust_merkat_count_files_histogram;
    fn rust_merkat_get;
    fn rust_merkat_histogram;
    fn rust_merkat_top_k;
    fn rust_merkat_count_filtered;
    fn rust_merkat_to_list;
    fn rust_merkat_write_tsv;
    fn rust_merkat_write_binary;
    fn rust_merkat_read_binary;
    fn rust_merkat_open_database;
    fn rust_merkat_database_header;
    fn rust_merkat_database_histogram;
    fn rust_merkat_database_counts_along;
    fn rust_merkat_database_counts_along_many;
    fn rust_merkat_profile;
    fn rust_merkat_filter;
    fn rust_merkat_database_read;
    fn rust_merkat_database_rewind;
    fn rust_merkat_database_write_tsv;
    fn rust_merkat_database_verify;
    fn rust_merkat_database_is_open;
    fn rust_merkat_database_close;
    fn rust_merkat_ops;
    fn rust_merkat_convert;
    fn rust_merkat_matrix;
}
