mod output;
mod summary;

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use merkat::database::{DatabaseInfo, Summary};
use merkat::input::{self, InputStats, Progress};
use merkat::{
    Convert, CountFilter, Database, DiskCounter, Dump, Format, Histogram, ParallelCounter,
    ParallelInput, SetOperation, StrandMode, kmc_paths,
};
use output::OutputFile;

const BUFFER_SIZE: usize = 64 * 1024;

#[derive(Parser)]
#[command(
    version,
    about = "Exact DNA k-mer counting with streaming FASTA/FASTQ input"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Count k-mers of FASTA or FASTQ files
    Count(CountArgs),
    /// Write a merkat database as TSV; errors may leave partial output
    Dump(DumpArgs),
    /// Write the counts of some k-mers in a merkat database, which is neither
    /// loaded nor has to fit in memory
    Query(QueryArgs),
    /// Write how many k-mers of a merkat database were seen how many times
    Histogram(HistogramArgs),
    /// Make a database of the union, intersection or difference of others,
    /// which are read through once and not loaded
    Ops(OpsArgs),
    /// Convert between merkat databases, KMC databases and KFF files
    Convert(ConvertArgs),
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum FormatArg {
    Merkat,
    Kmc,
    Kff,
}

impl From<FormatArg> for Format {
    fn from(format: FormatArg) -> Self {
        match format {
            FormatArg::Merkat => Format::Merkat,
            FormatArg::Kmc => Format::Kmc,
            FormatArg::Kff => Format::Kff,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    Tsv,
    Binary,
    /// A KMC database, of two files: '.kmc_pre' and '.kmc_suf'
    Kmc,
    /// A KFF file
    Kff,
}

/// Which k-mers to write, by how often they were seen.
#[derive(Args)]
struct FilterArgs {
    /// Write only k-mers seen at least this many times
    #[arg(long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u64).range(1..))]
    min_count: u64,
    /// Write only k-mers seen at most this many times
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    max_count: Option<u64>,
}

impl FilterArgs {
    fn filter(&self) -> CountFilter {
        CountFilter {
            min_count: self.min_count,
            max_count: self.max_count,
        }
    }
}

/// What to do the work with.
#[derive(Args)]
struct ResourceArgs {
    /// Counting workers; input readers run separately [default: all cores]
    #[arg(short = 't', long, value_parser = parse_threads, default_value_t = all_cores(),
          hide_default_value = true)]
    threads: usize,
    /// Work within about this much memory, such as 4G or 500M, and keep what
    /// does not fit in temporary files: for k <= 32 when counting or sorting a
    /// dump, for any k when converting [default: three quarters of the
    /// machine's memory]
    #[arg(short = 'm', long, value_name = "SIZE", value_parser = parse_size)]
    memory: Option<u64>,
    /// Directory for temporary files, where they are needed [default: the
    /// system's]
    #[arg(long, value_name = "DIR")]
    temp_dir: Option<PathBuf>,
}

impl ResourceArgs {
    fn memory(&self) -> u64 {
        self.memory
            .unwrap_or_else(|| (merkat::total_memory() / 4 * 3).max(MIN_MEMORY))
    }

    fn directory(&self) -> PathBuf {
        self.temp_dir.clone().unwrap_or_else(std::env::temp_dir)
    }
}

#[derive(Args)]
struct CountArgs {
    /// K-mer length (greater than zero)
    #[arg(short = 'k', long)]
    k: usize,
    /// Count forward strands separately instead of canonicalizing
    #[arg(long)]
    forward: bool,
    #[command(flatten)]
    resources: ResourceArgs,
    /// Concurrent input-file readers (bounded by input count)
    #[arg(long, default_value_t = 2, value_parser = parse_threads)]
    readers: usize,
    /// Write k-mers in alphabetical order. Sorting takes one more pass over
    /// the distinct k-mers, and a second temporary file of 8 bytes each if
    /// they do not fit in memory
    #[arg(long)]
    sorted: bool,
    #[command(flatten)]
    filter: FilterArgs,
    /// Write how many k-mers were seen how many times to this file ('-' means
    /// stdout), of all k-mers, including those that the limits on their counts
    /// leave out. Without --output, no k-mers are written
    #[arg(long, value_name = "FILE")]
    histogram: Option<PathBuf>,
    /// Write what was counted, and how, to this file as JSON ('-' means stdout)
    #[arg(long, value_name = "FILE")]
    summary: Option<PathBuf>,
    /// Print the wall time of each phase on stderr
    #[arg(long)]
    timings: bool,
    /// Output encoding (binary files can be exported with 'merkat dump'). KMC
    /// databases, and KFF files of k <= 32, hold counts of up to 4294967295,
    /// and larger ones as that
    #[arg(long = "format", value_enum, default_value = "tsv")]
    format: OutputFormat,
    /// Output file; '-' means stdout [default: - unless there is a --histogram].
    /// For a KMC database, what the names of its two files start with
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Report periodic progress and a final summary on stderr
    #[arg(long)]
    progress: bool,
    /// FASTA/FASTQ files, optionally gzip-compressed; '-' means stdin, and
    /// '@FILE' the files that FILE lists, one per line
    #[arg(value_name = "INPUT", default_value = "-")]
    inputs: Vec<PathBuf>,
}

#[derive(Args)]
struct DumpArgs {
    /// Database file; '-' means stdin
    #[arg(default_value = "-")]
    input: PathBuf,
    /// TSV output file; '-' means stdout
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    #[command(flatten)]
    filter: FilterArgs,
    /// Write k-mers in alphabetical order, sorting them if the database is
    /// not sorted
    #[arg(long)]
    sorted: bool,
    #[command(flatten)]
    resources: ResourceArgs,
}

#[derive(Args)]
struct QueryArgs {
    /// Database file
    database: PathBuf,
    /// K-mers to look up [default: those of --file]
    #[arg(value_name = "KMER")]
    kmers: Vec<String>,
    /// File with a k-mer at the start of every line; '-' means stdin
    #[arg(short, long, default_value = "-", conflicts_with = "kmers")]
    file: PathBuf,
    /// TSV output file, with a count of 0 for k-mers that are not in the
    /// database; '-' means stdout
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Threads [default: all cores]
    #[arg(short = 't', long, value_parser = parse_threads, default_value_t = all_cores(),
          hide_default_value = true)]
    threads: usize,
    /// Look up as many k-mers at a time as about this much memory is enough
    /// for. More is faster if the database does not fit in memory
    #[arg(short = 'm', long, value_name = "SIZE", value_parser = parse_size, default_value = "1G")]
    memory: u64,
}

#[derive(Args)]
struct HistogramArgs {
    /// Database file; '-' means stdin
    #[arg(default_value = "-")]
    input: PathBuf,
    /// Output file; '-' means stdout
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Leave out smaller counts
    #[arg(long, value_name = "N", default_value_t = 1)]
    min_count: u64,
    /// Leave out larger counts
    #[arg(long, value_name = "N")]
    max_count: Option<u64>,
    /// Include the k-mers that were counted but, by the limits on their
    /// counts, are not in the database
    #[arg(long)]
    all: bool,
    /// Write a row for every count, also where there is no k-mer
    #[arg(long)]
    full: bool,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat ops 'a * b' a=x.merkat b=y.merkat -o both.merkat
  merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=z.merkat -o out.merkat
  merkat ops 'a +[max] b' a=x.merkat b=y.merkat --histogram -")]
struct OpsArgs {
    /// What to make of the databases, by their names. 'a + b' has the k-mers
    /// of either, 'a * b' those of both, 'a - b' those of a that b does not
    /// have, and 'a ~ b' those of a with the counts in b subtracted, if more
    /// is left. '*' goes first, the others from left to right, and parentheses
    /// group. After '+' or '*', a rule in brackets says how the count of a
    /// k-mer of both sides is made: sum (the default of '+'), min (that of
    /// '*'), max, left, right, or for '*' also diff, the left less the right,
    /// if more is left; '+[max]', for instance
    expression: String,
    /// Databases, each as NAME=FILE
    #[arg(value_name = "NAME=FILE", required = true)]
    databases: Vec<String>,
    /// Output database; '-' means stdout
    #[arg(short, long)]
    output: Option<PathBuf>,
    #[command(flatten)]
    filter: FilterArgs,
    /// Write how many k-mers of the result have which count to this file
    /// ('-' means stdout), of all of them, including those that the limits on
    /// counts leave out
    #[arg(long, value_name = "FILE")]
    histogram: Option<PathBuf>,
    /// Threads [default: all cores]
    #[arg(short = 't', long, value_parser = parse_threads, default_value_t = all_cores(),
          hide_default_value = true)]
    threads: usize,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat convert counts.kmc_pre -o counts.merkat
  merkat convert counts.merkat -o counts.kff
  merkat convert counts.kff -o counts --to kmc")]
struct ConvertArgs {
    /// A merkat database, a KMC database (either of its files, or what their
    /// names start with) or a KFF file, as its first bytes say
    input: PathBuf,
    /// Output file; for a KMC database, what the names of its two files start
    /// with
    #[arg(short, long)]
    output: PathBuf,
    /// What to convert to [default: what the extension of the output says:
    /// .merkat, .kmc_pre or .kmc_suf, or .kff]
    #[arg(long, value_enum)]
    to: Option<FormatArg>,
    #[command(flatten)]
    filter: FilterArgs,
    #[command(flatten)]
    resources: ResourceArgs,
}

fn all_cores() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

fn parse_threads(value: &str) -> Result<usize, String> {
    value
        .parse::<usize>()
        .ok()
        .filter(|&n| n > 0 && n <= usize::MAX / 2)
        .ok_or_else(|| "threads must be a positive, representable worker count".to_owned())
}

/// Parse a byte count with an optional K, M, G or T suffix (powers of 1024).
fn parse_size(value: &str) -> Result<u64, String> {
    let digits = value.trim_end_matches(|c: char| c.is_ascii_alphabetic());
    let shift = match value[digits.len()..].to_ascii_uppercase().as_str() {
        "" | "B" => 0,
        "K" | "KB" | "KIB" => 10,
        "M" | "MB" | "MIB" => 20,
        "G" | "GB" | "GIB" => 30,
        "T" | "TB" | "TIB" => 40,
        _ => return Err("expected a size such as 4G or 500M".to_owned()),
    };
    digits
        .parse::<u64>()
        .ok()
        .and_then(|size| size.checked_mul(1 << shift))
        .filter(|&size| size >= MIN_MEMORY)
        .ok_or_else(|| "expected a size of at least 64M, such as 4G or 500M".to_owned())
}

/// The smallest --memory accepted: below it, fixed buffers dominate.
const MIN_MEMORY: u64 = 64 << 20;

fn report_progress(progress: Progress<'_>) -> io::Result<()> {
    let mut stderr = io::stderr().lock();
    if let Some(source) = progress.source {
        write!(stderr, "{}: ", source.display())?;
    }
    writeln!(
        stderr,
        "{} records, {} bases submitted, {:.1}s elapsed",
        progress.records,
        progress.bases,
        progress.elapsed.as_secs_f64(),
    )
}

fn count_files<'a>(
    input: impl Fn() -> ParallelInput<'a> + Sync,
    inputs: &[PathBuf],
    readers: usize,
    progress: bool,
) -> io::Result<InputStats> {
    let on_progress: Option<input::ProgressCallback<'_>> = progress.then_some(&report_progress);
    if inputs.iter().any(|path| path.as_os_str() == "-") {
        let mut stream = input::Stream::parallel(input());
        if let Some(report) = on_progress {
            stream = stream.with_progress(report);
        }
        for path in inputs {
            if path.as_os_str() == "-" {
                stream
                    .add_reader(io::stdin())
                    .map_err(|error| io::Error::new(error.kind(), format!("-: {error}")))?;
            } else {
                stream.add_file(path)?;
            }
        }
        return stream.finish();
    }
    input::count_parallel_files(input, inputs, readers, on_progress)
}

fn run(cli: Cli) -> io::Result<()> {
    match cli.command {
        Command::Count(args) => count(args),
        Command::Dump(args) => dump(args),
        Command::Query(args) => query(args),
        Command::Histogram(args) => histogram(args),
        Command::Ops(args) => ops(args),
        Command::Convert(args) => convert(args),
    }
}

fn is_stdio(path: &Path) -> bool {
    path.as_os_str() == "-"
}

/// Refuse to write to any of the inputs, or to one file twice.
fn check_outputs(inputs: &[PathBuf], outputs: &[&Path]) -> io::Result<()> {
    if outputs.iter().filter(|path| is_stdio(path)).count() > 1 {
        return Err(io::Error::other("stdout ('-') may only be written to once"));
    }
    // Files that exist by what they are; those that do not are created only
    // if they are named, so their names tell them apart. Devices may repeat.
    let mut files = Vec::new();
    for &output in outputs.iter().filter(|path| !is_stdio(path)) {
        let path = match std::fs::canonicalize(output) {
            Ok(path) => path,
            Err(error) if error.kind() == io::ErrorKind::NotFound => output.to_owned(),
            Err(error) => return Err(about(output)(error)),
        };
        if path.is_file() || !path.exists() {
            if files.contains(&path) {
                return Err(io::Error::other("outputs must not be the same file"));
            }
            files.push(path);
        }
    }
    if !files.iter().any(|path| path.exists()) {
        return Ok(());
    }
    for path in inputs.iter().filter(|path| !is_stdio(path)) {
        let input = std::fs::canonicalize(path).map_err(about(path))?;
        if files.contains(&input) {
            return Err(io::Error::other("output must not be an input file"));
        }
    }
    Ok(())
}

/// Write a KMC database, of which `stem` names the files, as `write` does.
fn write_kmc(
    stem: &Path,
    write: impl FnOnce(&mut dyn Write, &mut dyn Write) -> io::Result<Summary>,
) -> io::Result<Summary> {
    let (prefixes, suffixes) = kmc_paths(stem);
    let (mut prefixes, mut suffixes) = (LazyOutput::new(&prefixes), LazyOutput::new(&suffixes));
    let summary = write(&mut prefixes, &mut suffixes)?;
    prefixes.flush()?;
    suffixes.flush()?;
    Ok(summary)
}

fn output_writer(output: &Path) -> io::Result<Box<dyn Write>> {
    if is_stdio(output) {
        let stdout = io::stdout().lock();
        return Ok(Box::new(BufWriter::with_capacity(BUFFER_SIZE, stdout)));
    }
    let file = File::create(output).map_err(about(output))?;
    Ok(Box::new(OutputFile::new(file)))
}

/// An error about the file at `path`.
fn about(path: &Path) -> impl Fn(io::Error) -> io::Error + '_ {
    move |error| io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}

/// A file that can be read in any order, or only from start to end.
enum Source {
    File(File),
    Stream(Box<dyn Read + Send>),
}

fn open(path: &Path) -> io::Result<Source> {
    if is_stdio(path) {
        return Ok(Source::Stream(Box::new(io::stdin())));
    }
    let file = File::open(path).map_err(about(path))?;
    Ok(if file.metadata().map_err(about(path))?.is_file() {
        Source::File(file)
    } else {
        Source::Stream(Box::new(file))
    })
}

/// The database in a file, which it must be in to be read in any order: `why`
/// says so otherwise.
fn open_database(path: &Path, why: &str) -> io::Result<Database> {
    let Source::File(file) = open(path)? else {
        return Err(about(path)(io::Error::other(why)));
    };
    Database::of_file(file).map_err(about(path))
}

fn dump(args: DumpArgs) -> io::Result<()> {
    check_outputs(std::slice::from_ref(&args.input), &[&args.output])?;
    let dump = Dump::new(args.resources.threads)
        .filter(args.filter.filter())
        .sorted(args.sorted)
        .memory(args.resources.memory())
        .directory(args.resources.directory());
    let mut writer = LazyOutput::new(&args.output);
    let written = match open(&args.input)? {
        Source::File(file) => dump.write_file_tsv(&file, &mut writer),
        Source::Stream(reader) => dump.write_tsv(reader, &mut writer),
    };
    written.map_err(about(&args.input))?;
    writer.flush()
}

fn query(args: QueryArgs) -> io::Result<()> {
    let mut inputs = vec![args.database.clone()];
    if args.kmers.is_empty() {
        inputs.push(args.file.clone());
    }
    check_outputs(&inputs, &[&args.output])?;
    let why = "k-mers can only be looked up in a file";
    let database = open_database(&args.database, why)?.with_threads(args.threads);
    let mut writer = LazyOutput::new(&args.output);
    if args.kmers.is_empty() {
        let kmers: Box<dyn Read + Send> = match open(&args.file)? {
            Source::File(file) => Box::new(file),
            Source::Stream(reader) => reader,
        };
        database.write_counts(kmers, &mut writer, args.memory)?;
    } else {
        let (k, wrong) = (database.k(), |kmer: &&String| kmer.len() != database.k());
        if let Some(kmer) = args.kmers.iter().find(wrong) {
            return Err(io::Error::other(format!(
                "{kmer}: expected a k-mer of length {k}"
            )));
        }
        let counts = database.get_many(args.kmers.iter().map(|kmer| kmer.as_bytes()));
        for (kmer, count) in args
            .kmers
            .iter()
            .zip(counts.map_err(about(&args.database))?)
        {
            writeln!(writer, "{kmer}\t{count}")?;
        }
    }
    writer.flush()
}

/// An output that is opened when something is written to it: errors found
/// before that leave what is there untouched.
struct LazyOutput<'a> {
    path: &'a Path,
    writer: Option<Box<dyn Write>>,
}

impl<'a> LazyOutput<'a> {
    fn new(path: &'a Path) -> Self {
        Self { path, writer: None }
    }

    fn open(&mut self) -> io::Result<&mut Box<dyn Write>> {
        if self.writer.is_none() {
            self.writer = Some(output_writer(self.path)?);
        }
        Ok(self.writer.as_mut().expect("it has just been opened"))
    }
}

impl Write for LazyOutput<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.open()?.write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.open()?.flush()
    }
}

fn histogram(args: HistogramArgs) -> io::Result<()> {
    check_outputs(std::slice::from_ref(&args.input), &[&args.output])?;
    let info = match open(&args.input)? {
        Source::File(mut file) => DatabaseInfo::read(&mut file),
        Source::Stream(reader) => DatabaseInfo::read_through(reader),
    };
    let Summary {
        filter, histogram, ..
    } = info.map_err(about(&args.input))?.summary;
    let rows = CountFilter {
        min_count: args.min_count,
        max_count: args.max_count,
    };
    let histogram = if args.all {
        histogram
    } else {
        histogram.filtered(filter)
    };
    write_histogram(&histogram.filtered(rows), args.full.then_some(rows), &args.output)
}

fn ops(args: OpsArgs) -> io::Result<()> {
    if args.output.is_none() && args.histogram.is_none() {
        return Err(io::Error::other("nothing to write: give --output or --histogram"));
    }
    let mut named: Vec<(&str, PathBuf)> = Vec::with_capacity(args.databases.len());
    for given in &args.databases {
        let Some((name, path)) = given.split_once('=') else {
            return Err(io::Error::other(format!("expected NAME=FILE, not '{given}'")));
        };
        if named.iter().any(|(other, _)| *other == name) {
            return Err(io::Error::other(format!("'{name}' is given twice")));
        }
        named.push((name, PathBuf::from(path)));
    }
    let paths: Vec<PathBuf> = named.iter().map(|(_, path)| path.clone()).collect();
    let outputs = [&args.output, &args.histogram];
    let outputs: Vec<&Path> = outputs.into_iter().flatten().map(PathBuf::as_path).collect();
    check_outputs(&paths, &outputs)?;
    let mut operation = SetOperation::parse(&args.expression)?
        .threads(args.threads)
        .filter(args.filter.filter());
    let mut databases = Vec::with_capacity(named.len());
    for (_, path) in &named {
        let why = "databases are read in any order, so must be files";
        databases.push(open_database(path, why)?);
    }
    for ((name, _), database) in named.iter().zip(&databases) {
        operation = operation.input(name, database)?;
    }
    let summary = match &args.output {
        Some(output) => {
            let mut writer = LazyOutput::new(output);
            let summary = operation.write_binary(&mut writer)?;
            writer.flush()?;
            summary
        }
        None => operation.summary()?,
    };
    if let Some(path) = &args.histogram {
        write_histogram(&summary.histogram, None, path)?;
    }
    Ok(())
}

fn convert(args: ConvertArgs) -> io::Result<()> {
    let to = match args.to {
        Some(format) => Format::from(format),
        None => Format::of_name(&args.output).ok_or_else(|| {
            io::Error::other("say what to convert to with --to, or by the output's extension")
        })?,
    };
    if is_stdio(&args.input) {
        return Err(io::Error::other("only a file can be converted, not '-'"));
    }
    let convert = Convert::open(&args.input)
        .map_err(about(&args.input))?
        .threads(args.resources.threads)
        .memory(args.resources.memory())
        .directory(args.resources.directory())
        .filter(args.filter.filter());
    if convert.format() == to {
        return Err(io::Error::other("the input is of that format already"));
    }
    if to == Format::Kmc && is_stdio(&args.output) {
        return Err(io::Error::other(
            "a KMC database is two files: name them with --output, not '-'",
        ));
    }
    let inputs = match convert.format() {
        Format::Kmc => {
            let (prefixes, suffixes) = kmc_paths(&args.input);
            vec![prefixes, suffixes]
        }
        _ => vec![args.input.clone()],
    };
    let outputs = match to {
        Format::Kmc => {
            let (prefixes, suffixes) = kmc_paths(&args.output);
            vec![prefixes, suffixes]
        }
        _ => vec![args.output.clone()],
    };
    let named: Vec<&Path> = outputs.iter().map(PathBuf::as_path).collect();
    check_outputs(&inputs, &named)?;
    let written = match to {
        Format::Merkat | Format::Kff => {
            let mut writer = LazyOutput::new(&args.output);
            let written = match to {
                Format::Merkat => convert.write_merkat(&mut writer),
                _ => convert.write_kff(&mut writer),
            };
            written.and_then(|_| writer.flush())
        }
        Format::Kmc => {
            let (mut prefixes, mut suffixes) =
                (LazyOutput::new(&outputs[0]), LazyOutput::new(&outputs[1]));
            let written = convert.write_kmc(&mut prefixes, &mut suffixes);
            written.and_then(|_| prefixes.flush().and(suffixes.flush()))
        }
    };
    written.map_err(about(&args.input))
}

fn write_histogram(
    histogram: &Histogram,
    full: Option<CountFilter>,
    output: &Path,
) -> io::Result<()> {
    let mut writer = output_writer(output)?;
    match full {
        Some(rows) => histogram.write_full_tsv(rows, &mut writer)?,
        None => histogram.write_tsv(&mut writer)?,
    }
    writer.flush()
}

/// The inputs, with those of the lists among them.
fn expand_lists(inputs: Vec<PathBuf>) -> io::Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for input in inputs {
        let Some(list) = input.to_str().and_then(|name| name.strip_prefix('@')) else {
            files.push(input);
            continue;
        };
        let reader: Box<dyn Read> = if list == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(list).map_err(about(Path::new(list)))?)
        };
        for line in BufReader::new(reader).lines() {
            let line = line.map_err(about(Path::new(list)))?;
            let line = line.trim_end_matches('\r');
            if !line.is_empty() {
                files.push(PathBuf::from(line));
            }
        }
    }
    Ok(files)
}

fn count(mut args: CountArgs) -> io::Result<()> {
    args.inputs = expand_lists(std::mem::take(&mut args.inputs))?;
    if args.inputs.iter().filter(|path| is_stdio(path)).count() > 1 {
        return Err(io::Error::other("stdin ('-') may only be specified once"));
    }
    if args.sorted && args.format != OutputFormat::Tsv {
        return Err(io::Error::other(match args.format {
            OutputFormat::Kmc => "KMC databases are sorted: leave out --sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out --sorted",
            _ => "databases are not sorted; use 'merkat dump --sorted' to write one so",
        }));
    }
    if args.output.is_none() && args.histogram.is_none() {
        args.output = Some(PathBuf::from("-"));
    }
    let kmc = match (&args.output, args.format) {
        (Some(output), OutputFormat::Kmc) if is_stdio(output) => {
            return Err(io::Error::other(
                "a KMC database is two files: name them with --output, not '-'",
            ));
        }
        (Some(output), OutputFormat::Kmc) => {
            Format::Kmc.check_k(args.k)?;
            let (prefixes, suffixes) = kmc_paths(output);
            vec![prefixes, suffixes]
        }
        _ => Vec::new(),
    };
    let outputs = match kmc.is_empty() {
        true => [&args.output, &args.histogram, &args.summary],
        false => [&None, &args.histogram, &args.summary],
    };
    let mut outputs: Vec<&Path> = outputs.into_iter().flatten().map(PathBuf::as_path).collect();
    outputs.extend(kmc.iter().map(PathBuf::as_path));
    // Open outputs only after all input has been read and validated.
    check_outputs(&args.inputs, &outputs)?;
    let started = Instant::now();
    let counted = if args.k <= 32 {
        count_by_sorting(&args)?
    } else {
        count_in_tables(&args)?
    };
    if let Some(path) = &args.histogram {
        write_histogram(&counted.summary.histogram, None, path)?;
    }
    let elapsed = started.elapsed().as_secs_f64();
    if let Some(path) = &args.summary {
        let mut writer = output_writer(path)?;
        summary::write(&args, &counted, elapsed, &mut writer)?;
        writer.flush()?;
    }
    let InputStats { records, bases } = counted.input;
    let distinct = counted.summary.histogram.distinct();
    if args.progress {
        writeln!(
            io::stderr().lock(),
            "{records} records, {bases} bases, {distinct} distinct k-mers, {elapsed:.1}s elapsed",
        )?;
    }
    if args.timings {
        let mut timings = String::from("timings:");
        for (phase, seconds) in &counted.phases {
            timings += &format!(" {phase}={seconds:.6}s");
        }
        writeln!(
            io::stderr().lock(),
            "{timings} total={elapsed:.6}s kmers={} distinct={distinct} temporary_bytes={}",
            counted.summary.histogram.total(),
            counted.temporary_bytes,
        )?;
    }
    Ok(())
}

impl CountArgs {
    fn strand(&self) -> StrandMode {
        if self.forward {
            StrandMode::Forward
        } else {
            StrandMode::Canonical
        }
    }
}

/// What was read and counted, and how long that took.
struct Counted {
    input: InputStats,
    summary: Summary,
    phases: Vec<(&'static str, f64)>,
    temporary_bytes: u64,
}

/// k <= 32: input is split into bins, which are counted one at a time.
fn count_by_sorting(args: &CountArgs) -> io::Result<Counted> {
    let started = Instant::now();
    let threads = args.resources.threads;
    let counter = DiskCounter::new(
        args.k,
        args.strand(),
        threads,
        args.resources.memory(),
        &args.resources.directory(),
    )?;
    let input = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    // The reader threads are done; give their cores to counting, unless there
    // should be just one thread.
    let idle = if threads > 1 {
        args.readers.min(args.inputs.len())
    } else {
        0
    };
    let filter = args.filter.filter();
    let bins = counter
        .finish()?
        .with_threads(threads + idle)
        .sorted(args.sorted)
        .filter(filter)
        // Without a limit there is room to keep the output in order.
        .ordered(args.resources.memory.is_none());
    let splitting = started.elapsed();
    let temporary_bytes = bins.temporary_bytes();
    let summary = match (&args.output, args.format) {
        (None, _) => Summary::of(bins.histogram()?, filter),
        (Some(output), OutputFormat::Kmc) => {
            write_kmc(output, |prefixes, suffixes| bins.write_kmc(prefixes, suffixes))?
        }
        (Some(output), format) => {
            let mut writer = output_writer(output)?;
            let summary = match format {
                OutputFormat::Tsv => bins.write_tsv(&mut writer)?,
                OutputFormat::Binary => bins.write_binary(&mut writer)?,
                _ => bins.write_kff(&mut writer)?,
            };
            writer.flush()?;
            summary
        }
    };
    let counting = started.elapsed() - splitting;
    Ok(Counted {
        input,
        summary,
        phases: vec![
            ("splitting", splitting.as_secs_f64()),
            ("counting_and_output", counting.as_secs_f64()),
        ],
        temporary_bytes,
    })
}

/// k > 32: every distinct k-mer is held in hash tables.
fn count_in_tables(args: &CountArgs) -> io::Result<Counted> {
    if args.resources.memory.is_some() {
        return Err(io::Error::other("--memory supports k from 1 to 32"));
    }
    let counter = ParallelCounter::new(args.k, args.strand(), args.resources.threads)
        .map_err(io::Error::other)?;
    let input = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    let (counter, phases) = counter.finish_with_stats().map_err(io::Error::other)?;
    let output_started = Instant::now();
    let filter = args.filter.filter();
    let convert = |counter| {
        let resources = &args.resources;
        Convert::from(counter)
            .threads(resources.threads)
            .memory(resources.memory())
            .directory(resources.directory())
            .filter(filter)
    };
    let summary = match &args.output {
        None => counter.summary(filter),
        Some(output) if args.format == OutputFormat::Kmc => {
            let convert = convert(counter);
            write_kmc(output, |prefixes, suffixes| convert.write_kmc(prefixes, suffixes))?
        }
        Some(output) => {
            let mut writer = output_writer(output)?;
            let summary = match (args.format, args.sorted) {
                (OutputFormat::Tsv, false) => counter.write_tsv_filtered(filter, &mut writer)?,
                (OutputFormat::Tsv, true) => counter.write_tsv_sorted(filter, &mut writer)?,
                (OutputFormat::Binary, _) => counter.write_binary_filtered(filter, &mut writer)?,
                _ => convert(counter).write_kff(&mut writer)?,
            };
            writer.flush()?;
            summary
        }
    };
    Ok(Counted {
        input,
        summary,
        phases: vec![
            ("counting", phases.counting.as_secs_f64()),
            ("finishing", phases.finishing.as_secs_f64()),
            ("output", output_started.elapsed().as_secs_f64()),
        ],
        temporary_bytes: 0,
    })
}

/// Print the instruction-set extensions this binary was compiled to use that
/// the processor running it lacks, and return whether there were any.
///
/// A build with `-C target-cpu=native` on one cluster node type uses
/// instructions another may not have (AVX-512 on Intel nodes, none on AMD
/// Zen 3), and would otherwise die with an illegal instruction. The processor
/// is asked with CPUID directly: `is_x86_feature_detected!` answers `true`
/// at compile time for every feature the build enables. Nothing here should
/// be vectorized, since it runs before it is known which vectors exist.
///
/// Linux only: Rosetta 2 on macOS executes AVX2 but does not report it.
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[inline(never)]
fn report_missing_cpu_features() -> bool {
    use core::arch::x86_64::__cpuid_count;
    // Leaves beyond the processor's maximum are not asked; their features
    // read as absent.
    let max = __cpuid_count(0, 0).eax;
    let max_extended = __cpuid_count(0x8000_0000, 0).eax;
    let leaf1 = __cpuid_count(1, 0).ecx;
    let leaf7 = if max >= 7 { __cpuid_count(7, 0).ebx } else { 0 };
    let extended = if max_extended >= 0x8000_0001 {
        __cpuid_count(0x8000_0001, 0).ecx
    } else {
        0
    };
    let features: [(&str, bool, bool); 16] = [
        ("sse3", cfg!(target_feature = "sse3"), leaf1 & 1 != 0),
        ("ssse3", cfg!(target_feature = "ssse3"), leaf1 >> 9 & 1 != 0),
        ("fma", cfg!(target_feature = "fma"), leaf1 >> 12 & 1 != 0),
        ("sse4.1", cfg!(target_feature = "sse4.1"), leaf1 >> 19 & 1 != 0),
        ("sse4.2", cfg!(target_feature = "sse4.2"), leaf1 >> 20 & 1 != 0),
        ("movbe", cfg!(target_feature = "movbe"), leaf1 >> 22 & 1 != 0),
        ("popcnt", cfg!(target_feature = "popcnt"), leaf1 >> 23 & 1 != 0),
        ("avx", cfg!(target_feature = "avx"), leaf1 >> 28 & 1 != 0),
        ("lzcnt", cfg!(target_feature = "lzcnt"), extended >> 5 & 1 != 0),
        ("bmi1", cfg!(target_feature = "bmi1"), leaf7 >> 3 & 1 != 0),
        ("avx2", cfg!(target_feature = "avx2"), leaf7 >> 5 & 1 != 0),
        ("bmi2", cfg!(target_feature = "bmi2"), leaf7 >> 8 & 1 != 0),
        ("avx512f", cfg!(target_feature = "avx512f"), leaf7 >> 16 & 1 != 0),
        ("avx512dq", cfg!(target_feature = "avx512dq"), leaf7 >> 17 & 1 != 0),
        ("avx512bw", cfg!(target_feature = "avx512bw"), leaf7 >> 30 & 1 != 0),
        ("avx512vl", cfg!(target_feature = "avx512vl"), leaf7 >> 31 & 1 != 0),
    ];
    let mut any = false;
    for (name, used, present) in features {
        if used && !present {
            if !any {
                eprint!("merkat: this build uses instructions this processor lacks:");
            }
            eprint!(" {name}");
            any = true;
        }
    }
    if any {
        eprintln!(
            "\nmerkat: rebuild on this machine with RUSTFLAGS=\"-C target-cpu=native\" \
             (or for a lower level, such as x86-64-v3)"
        );
    }
    any
}

fn main() -> ExitCode {
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    if report_missing_cpu_features() {
        return ExitCode::FAILURE;
    }
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("merkat: {error}");
            ExitCode::FAILURE
        }
    }
}
