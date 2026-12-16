use std::cell::RefCell;
use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use extendr_api::prelude::*;
use extendr_api::robj::{AsTypedSlice, ToVectorValue};
use merkat::database::{DatabaseReader, Positioned};
use merkat::files::{self, OutputFormat, about};
use merkat::{
    Action, CountFilter, Counter, Database, DiskCounter, DiskCounts, Dump, Filter, Histogram,
    Limit, Matrix, MatrixLayout, ParallelCounter, Profile, ReadsSummary, SetOperation, StrandMode,
};

type Result<T> = std::result::Result<T, String>;

const IO_BUFFER_SIZE: usize = 64 * 1024;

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

/// What `parse` makes of `value`, unless it is `NULL`.
fn parse_some<T, U>(value: Nullable<T>, parse: impl FnOnce(T) -> Result<U>) -> Result<Option<U>> {
    match value {
        Nullable::NotNull(value) => parse(value).map(Some),
        Nullable::Null => Ok(None),
    }
}

fn parse_filter(min_count: f64, max_count: Nullable<f64>) -> Result<CountFilter> {
    let min_count = parse_u64_arg(min_count, "min_count", 0)?;
    let max_count = parse_some(max_count, |most| parse_u64_arg(most, "max_count", 0))?;
    Ok(CountFilter { min_count, max_count })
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

/// The directory for temporary files, or the system's if it is `NULL`.
fn parse_directory(directory: Nullable<String>) -> Result<PathBuf> {
    let directory = parse_some(directory, |path| parse_path(&path, "temp_dir"))?;
    Ok(directory.unwrap_or_else(std::env::temp_dir))
}

fn parse_memory_size(memory: Robj) -> Result<u64> {
    if let Some(size) = memory.as_str() {
        return files::parse_size(size).map_err(|error| format!("memory: {error}"));
    }
    if let Some(v) = memory.as_real() {
        return parse_u64_arg(v, "memory", files::MIN_MEMORY);
    }
    if let Some(v) = memory.as_integer() {
        if v < 0 {
            return Err(r_err("memory must be at least 64 MiB"));
        }
        return parse_u64_arg(v as f64, "memory", files::MIN_MEMORY);
    }
    Err(r_err(
        "memory must be a numeric byte count or size string such as '4G' or '500M'",
    ))
}

/// `threads`, or every core if it is `NULL`, as `merkat count` takes.
fn parse_threads(threads: Nullable<f64>) -> Result<usize> {
    let threads = parse_some(threads, |threads| parse_usize_arg(threads, "threads", 1))?;
    Ok(threads.unwrap_or_else(files::all_cores))
}

/// The bytes of `memory`, or three quarters of the machine's if it is
/// `NULL`, as `merkat count` takes.
fn parse_memory_or_default(memory: Robj) -> Result<u64> {
    match memory.is_null() {
        true => Ok(files::default_memory()),
        false => parse_memory_size(memory),
    }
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
    let counter = Counter::with_capacity(k, StrandMode::of(canonical), capacity).map_err(r_err)?;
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
    Ok(guard.strand().is_canonical())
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
    let strand = StrandMode::of(canonical);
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
    let strand = StrandMode::of(canonical);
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

/// Count the k-mers of `paths` for `function`, within `memory`.
#[allow(clippy::too_many_arguments)]
fn count_to_disk(
    function: &str,
    paths: &[PathBuf],
    k: usize,
    memory: Robj,
    canonical: bool,
    threads: Nullable<f64>,
    readers: f64,
    temp_dir: Nullable<String>,
) -> Result<DiskCounts> {
    if k > DiskCounter::MAX_K {
        let most = DiskCounter::MAX_K;
        return Err(format!("{function} supports k from 1 to {most}"));
    }
    let threads = parse_threads(threads)?;
    let readers = parse_usize_arg(readers, "readers", 1)?;
    let memory = parse_memory_or_default(memory)?;
    let directory = parse_directory(temp_dir)?;
    let strand = StrandMode::of(canonical);
    let counter = DiskCounter::new(k, strand, threads, memory, &directory).map_err(r_err)?;
    counter.add_files(paths, readers).map_err(r_err)?;
    let counts = counter.finish().map_err(r_err)?;
    Ok(counts.with_threads(threads + readers.min(paths.len())))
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
    let format = OutputFormat::parse(format).map_err(r_err)?;
    if sorted && format != OutputFormat::Tsv {
        return Err(r_err(match format {
            OutputFormat::Kmc => "KMC databases are sorted: leave out sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out sorted",
            OutputFormat::Fastk => "FastK tables are sorted: leave out sorted",
            _ => "databases are not sorted; use merkat_database_write_tsv(..., sorted = TRUE)",
        }));
    }
    if let Some(format) = format.format() {
        format.check(k, StrandMode::of(canonical)).map_err(r_err)?;
    }
    let ordered = memory.is_null();
    let paths = parse_paths(paths)?;
    let output = parse_path(output, "output")?;
    for file in format.files(&output) {
        files::check_output(&paths, &file).map_err(r_err)?;
    }
    let name = "merkat_count_files_to_disk";
    let counts = count_to_disk(name, &paths, k, memory, canonical, threads, readers, temp_dir)?
        .sorted(sorted)
        .filter(filter)
        // Without a limit there is room to keep the output in order.
        .ordered(ordered);
    let summary = files::write_counts(counts, format, &output, files::create).map_err(r_err)?;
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
    let paths = parse_paths(paths)?;
    let name = "merkat_count_files_histogram";
    let counts = count_to_disk(name, &paths, k, memory, canonical, threads, readers, temp_dir)?;
    Ok(spectrum(&counts.histogram().map_err(r_err)?))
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

/// K-mers and their counts, `n` of them, as columns.
fn entries<K: AsRef<[u8]>>(n: usize, entries: impl IntoIterator<Item = (K, u64)>) -> List {
    let mut kmers = Strings::new(n);
    let mut counts = Doubles::new(n);
    for (i, (kmer, count)) in entries.into_iter().enumerate() {
        let kmer = std::str::from_utf8(kmer.as_ref()).expect("k-mers are ASCII");
        kmers.set_elt(i, Rstr::from(kmer));
        counts.set_elt(i, Rfloat::from(count as f64));
    }
    list!(kmer = kmers, count = counts)
}

#[extendr]
fn rust_merkat_top_k(counter: Robj, n: f64) -> Result<List> {
    let n = parse_usize_arg(n, "n", 0)?;
    let ptr = borrow_counter(&counter)?;
    let guard = ptr.0.try_borrow().map_err(r_err)?;
    let top = guard.top_k(n);
    Ok(entries(top.len(), top))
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
    Ok(entries(guard.len_filtered(filter), guard.counts_filtered(filter)))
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
    let written = files::write_file(&path, |file| guard.write_tsv_filtered(filter, file));
    written.map(drop).map_err(r_err)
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
    let written = files::write_file(&path, |file| guard.write_binary_filtered(filter, file));
    written.map(drop).map_err(r_err)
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
            canonical = database.header().strand.is_canonical(),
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

fn open_database(path: &Path) -> Result<Database> {
    Database::open(path).map_err(about(path)).map_err(r_err)
}

/// What `work` makes of the database `db`: a merkat_database, or the path of
/// one, which is opened for it.
fn with_any_database<T>(db: &Robj, work: impl FnOnce(&Database, &Path) -> Result<T>) -> Result<T> {
    if let Some(path) = db.as_str() {
        let path = parse_path(path, "database")?;
        return work(&open_database(&path)?, &path);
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
        let inputs_and_database = [&inputs[..], &[path.to_owned()]].concat();
        files::check_output(&inputs_and_database, &output).map_err(r_err)?;
        let profile = Profile::new(database)
            .threads(threads)
            .memory(memory)
            .gzip(files::gzip_level(&output));
        let summary = files::write_file(&output, |writer| profile.write_tsv(&inputs, writer));
        Ok(reads_summary(summary.map_err(r_err)?))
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
    let action = Action::of(trim, mask, least, most).map_err(r_err)?;
    let inputs = parse_paths(inputs)?;
    let output = parse_path(output, "output")?;
    let second = parse_some(paired_output, |path| parse_path(path, "paired_output"))?;
    with_any_database(&db, |database, path| {
        let filter = Filter::new(database)
            .threads(threads)
            .memory(memory)
            .found(found)
            .action(action);
        files::write_reads(filter, path, &inputs, &output, second.as_deref())
            .map(reads_summary)
            .map_err(r_err)
    })
}

#[extendr]
fn rust_merkat_database_read(db: Robj, n: f64) -> Result<List> {
    let n = parse_usize_arg(n, "n", 0)?;
    let read = with_database(&db, |open| {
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
    Ok(entries(read.len(), read))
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
    let prefix = parse_some(prefix, Ok)?.unwrap_or_default();
    with_database(&db, |open| {
        let dump = Dump::new(open.threads)
            .filter(filter)
            .prefix(prefix.as_bytes())
            .sorted(sorted);
        files::write_dump(&open.database, &dump, &open.path, &path).map_err(r_err)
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
    let cap = parse_some(count_cap, |cap| parse_u64_arg(cap, "count_cap", 1))?;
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
    let databases: Vec<_> = paths.iter().map(|path| open_database(path)).collect::<Result<_>>()?;
    for (name, database) in names.iter().zip(&databases) {
        if name.is_na() {
            return Err(r_err("database names must not be NA"));
        }
        operation = operation.input(name.as_ref(), database).map_err(r_err)?;
    }
    let summary = match output {
        Nullable::NotNull(output) => {
            let output = parse_path(output, "output")?;
            files::check_output(&paths, &output).map_err(r_err)?;
            files::write_file(&output, |file| operation.write_binary(file)).map_err(r_err)?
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
    let most = parse_some(max_samples, |most| parse_usize_arg(most, "max_samples", 1))?;
    let max_samples = most.unwrap_or(usize::MAX);
    if max_samples < min_samples {
        return Err(r_err("max_samples is less than min_samples"));
    }
    let databases: Vec<_> = paths.iter().map(|path| open_database(path)).collect::<Result<_>>()?;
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
    files::check_output(&paths, &output).map_err(r_err)?;
    let npy = match format {
        Nullable::NotNull(format) if format == "npy" => true,
        Nullable::NotNull(format) if format == "tsv" => false,
        Nullable::NotNull(_) => return Err(r_err("format is 'tsv' or 'npy'")),
        Nullable::Null => output.extension().is_some_and(|extension| extension == "npy"),
    };
    let summary = files::write_file(&output, |writer| match npy {
        true => matrix.write_npy(writer),
        false => matrix.write_tsv(writer),
    });
    let summary = summary.map_err(r_err)?;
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

/// Convert a merkat database, KMC database, KFF file or FastK table to another,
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
    let to = parse_some(to, |to| OutputFormat::parse(&to).map_err(r_err))?;
    let (convert, format) = files::open_conversion(&input, &output, to, "`to`").map_err(r_err)?;
    let inputs = OutputFormat::from(convert.format()).files(&input);
    for file in format.files(&output) {
        files::check_output(&inputs, &file).map_err(r_err)?;
    }
    let convert = convert
        .threads(threads)
        .memory(parse_memory_or_default(memory)?)
        .directory(parse_directory(temp_dir)?)
        .filter(filter);
    let summary = files::write_converted(&convert, format, &output, files::create);
    Ok(summary.map_err(r_err)?.entries as f64)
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
