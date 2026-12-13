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
    Action, Convert, CountFilter, Counter, Database, DiskCounter, Dump, Filter, Format, Histogram,
    Limit, Matrix, PanelCounter, ParallelCounter, ParallelInput, Profile, ReadsSummary,
    SetOperation, StrandMode, kmc_paths,
};
use output::OutputFile;

const BUFFER_SIZE: usize = 64 * 1024;
/// The level of gzip of reads and profiles that are written compressed.
const GZIP_LEVEL: u32 = 4;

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
    /// Say what a merkat database, KMC database or KFF file holds: its k, its
    /// k-mers and their counts
    Info(InfoArgs),
    /// Make a database of the union, intersection or difference of others,
    /// which are read through once and not loaded
    Ops(OpsArgs),
    /// Convert between merkat databases, KMC databases and KFF files
    Convert(ConvertArgs),
    /// Make a count matrix of databases, one for each sample: a row for every
    /// k-mer that enough of them have, with its count in each. They are read
    /// through once and not loaded
    Matrix(MatrixArgs),
    /// Write the count of every k-mer of every read in a merkat database, which
    /// is neither loaded nor has to fit in memory
    Profile(ProfileArgs),
    /// Write the reads that their k-mers in a merkat database say to keep, or
    /// trim or mask them by those
    Filter(ReadFilterArgs),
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
    /// Write only k-mers seen at least this many times [default: 1]
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    min_count: Option<u64>,
    /// Write only k-mers seen at most this many times
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    max_count: Option<u64>,
}

impl FilterArgs {
    fn filter(&self) -> CountFilter {
        CountFilter {
            min_count: self.min_count.unwrap_or(1),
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
    /// does not fit in temporary files: for k <= 256 when counting, for any k
    /// when sorting a dump or converting [default: three quarters of the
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

    /// A conversion on these threads, within this memory.
    fn convert(&self, convert: Convert) -> Convert {
        convert
            .threads(self.threads)
            .memory(self.memory())
            .directory(self.directory())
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
    /// Count only the k-mers of this database, a panel of k-mers of up to 256
    /// bases counted with the same -k and --forward: nothing else is kept, in
    /// memory or in temporary files. As TSV, the k-mers of the panel that
    /// were not seen are written too, with a count of 0, unless --min-count
    /// leaves them out; other formats have only those that were seen
    #[arg(long, value_name = "DATABASE")]
    only: Option<PathBuf>,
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
    /// databases, and KFF files of k <= 256, hold counts of up to 4294967295,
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
    /// Write only k-mers that start with these bases, as they are written:
    /// canonical k-mers are the smaller of a k-mer and its reverse complement
    #[arg(long, value_name = "BASES")]
    prefix: Option<String>,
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
#[command(after_help = "A line for each of these, a name and a value, separated by a tab:

  format     merkat and its version, kmc or kff
  k          the length of the k-mers
  canonical  whether a k-mer and its reverse complement are one
  kmers      how many k-mers there are
  total      the sum of their counts
  unique     how many have a count of 1
  largest    the largest count
  min_count  the least count that was written, and max_count the largest
             (- if none), of the k-mers that were counted
  counted    how many k-mers were counted, and counted_total the sum of their
             counts, including those that were not written

KMC databases and KFF files have only format, k, canonical and kmers.")]
struct InfoArgs {
    /// A merkat database ('-' means stdin), KMC database (by either of its
    /// files, or what their names start with) or KFF file
    #[arg(default_value = "-")]
    input: PathBuf,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat ops 'a * b' a=x.merkat b=y.merkat -o both.merkat
  merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=z.merkat -o out.merkat
  merkat ops 'a +[max] b' a=x.merkat b=y.merkat --histogram -
  merkat ops 'a - b' a=x.merkat b=y.merkat --input-min-count b=2 --count-cap 255 -o out.merkat")]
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
    /// Take only the k-mers of a database whose counts are at least N, as
    /// NAME=N, or N for every database that is not named so
    #[arg(long, value_name = "[NAME=]N")]
    input_min_count: Vec<String>,
    /// Take only the k-mers of a database whose counts are at most N, as
    /// NAME=N, or N for every database that is not named so
    #[arg(long, value_name = "[NAME=]N")]
    input_max_count: Vec<String>,
    /// Write larger counts of the result as N, before --min-count and
    /// --max-count see them
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    count_cap: Option<u64>,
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

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum MatrixFormat {
    /// Tab-separated: a header of 'kmer' and the names of the samples, then a
    /// row for each k-mer
    Tsv,
    /// NumPy: one structured array, of fields 'kmer' and 'counts' (or
    /// 'presence'), which numpy.load(path, mmap_mode="r") maps without
    /// reading it
    Npy,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat matrix *.merkat -o matrix.tsv
  merkat matrix *.merkat -o matrix.npy --min-count 2 --min-samples 5
  merkat matrix a=x.merkat b=y.merkat --presence -o presence.npy

Rows are in the same order for all databases of the same k, but not sorted.")]
struct MatrixArgs {
    /// Databases, one for each sample, in the order of the columns: FILE, of
    /// a sample named after the file without its extension, or NAME=FILE
    #[arg(value_name = "[NAME=]FILE", required = true)]
    databases: Vec<String>,
    /// Output file; '-' means stdout
    #[arg(short, long)]
    output: PathBuf,
    /// tsv or npy [default: what the extension of the output says, or tsv]
    #[arg(long, value_enum)]
    format: Option<MatrixFormat>,
    /// A sample has a k-mer if its count is at least this; its cell is 0
    /// otherwise
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u64).range(1..))]
    min_count: u64,
    /// Write only k-mers that at least this many samples have
    #[arg(long, default_value_t = 1, value_parser = parse_samples)]
    min_samples: usize,
    /// Write only k-mers that at most this many samples have [default: all]
    #[arg(long, value_parser = parse_samples)]
    max_samples: Option<usize>,
    /// Cells are 1 where a sample has the k-mer and 0 where it does not; in
    /// npy, eight samples a byte (numpy.unpackbits)
    #[arg(long)]
    presence: bool,
    /// In npy, k-mers of up to 32 bases are 64-bit numbers of two bits a base
    /// (A = 0, C = 1, G = 2, T = 3), the first the most significant, rather
    /// than their bases
    #[arg(long)]
    packed: bool,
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

/// How reads are looked up in a database.
#[derive(Args)]
struct LookupArgs {
    /// Threads; reading, decompressing and writing have their own besides
    /// [default: all cores]
    #[arg(short = 't', long, value_parser = parse_threads, default_value_t = all_cores(),
          hide_default_value = true)]
    threads: usize,
    /// Look up as many k-mers at a time as about this much memory is enough
    /// for. More is faster if the database does not fit in memory
    #[arg(short = 'm', long, value_name = "SIZE", value_parser = parse_size, default_value = "1G")]
    memory: u64,
    /// Report a summary on stderr at the end
    #[arg(long)]
    progress: bool,
}

impl LookupArgs {
    /// Say on stderr what was read, found and written, if asked to.
    fn report(&self, summary: &ReadsSummary, started: Instant, filtered: bool) -> io::Result<()> {
        if !self.progress {
            return Ok(());
        }
        let ReadsSummary {
            reads,
            bases,
            kmers,
            found,
            written,
            masked,
            ..
        } = *summary;
        let mut line = format!("{reads} reads, {bases} bases, {found} of {kmers} k-mers found");
        if filtered {
            line += &format!(", {written} reads written, {masked} bases masked");
        }
        let elapsed = started.elapsed().as_secs_f64();
        writeln!(io::stderr().lock(), "{line}, {elapsed:.1}s elapsed")
    }
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat profile counts.merkat reads.fastq.gz -o profile.tsv
  merkat profile counts.merkat contigs.fasta -o profile.tsv.gz

Every line is of a read: its name, the first word of its header, and then the
count of each of its k-mers from the first on, separated by tabs. K-mers with
other bases than A, C, G and T have a count of 0.")]
struct ProfileArgs {
    /// Database file
    database: PathBuf,
    /// FASTA/FASTQ files, optionally gzip-compressed; '-' means stdin, and
    /// '@FILE' the files that FILE lists, one per line
    #[arg(value_name = "INPUT", default_value = "-")]
    inputs: Vec<PathBuf>,
    /// Output file; '-' means stdout. It is compressed with gzip if its name
    /// ends in '.gz'
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    #[command(flatten)]
    lookup: LookupArgs,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat filter human.merkat reads.fastq.gz --max-kmers 0 -o clean.fastq.gz
  merkat filter target.merkat r1.fq.gz r2.fq.gz --min-kmers 0.5 -o out1.fq.gz -p out2.fq.gz
  merkat filter reads.merkat reads.fastq.gz --min-count 3 --trim -o trimmed.fastq

A k-mer is found if its count in the database is from --min-count to
--max-count. Reads are kept, without --trim or --mask, if from --min-kmers to
--max-kmers of their k-mers are found; the two reads of a pair count as one, and
are kept or left out together. Reads are written in their format, as they were
read if they are kept whole.")]
struct ReadFilterArgs {
    /// Database file
    database: PathBuf,
    /// FASTA/FASTQ files, optionally gzip-compressed; '-' means stdin, and
    /// '@FILE' the files that FILE lists, one per line. With --paired-output,
    /// pairs of files, the first reads and the second
    #[arg(value_name = "INPUT", default_value = "-")]
    inputs: Vec<PathBuf>,
    /// Output file of the reads, or of the first reads of pairs; '-' means
    /// stdout. It is compressed with gzip if its name ends in '.gz'
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Output file of the second reads of pairs, whose inputs are then pairs of
    /// files
    #[arg(short = 'p', long, value_name = "FILE")]
    paired_output: Option<PathBuf>,
    /// A k-mer is found if its count in the database is at least this
    #[arg(long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u64).range(1..))]
    min_count: u64,
    /// A k-mer is found if its count in the database is at most this
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    max_count: Option<u64>,
    /// Keep the reads of which at least this many k-mers are found, or this
    /// share of them, such as 0.5 [default: 1, or 0 with --max-kmers]
    #[arg(long, value_name = "N", value_parser = parse_limit)]
    min_kmers: Option<Limit>,
    /// Keep the reads of which at most this many k-mers are found, or this
    /// share of them, such as 0.1
    #[arg(long, value_name = "N", value_parser = parse_limit)]
    max_kmers: Option<Limit>,
    /// Rather, cut every read short where its first k-mer that is not found
    /// starts, and leave it out if that is its first
    #[arg(long, conflicts_with_all = ["min_kmers", "max_kmers", "mask"])]
    trim: bool,
    /// Rather, write N for every base of every k-mer that is not found, and
    /// keep every read
    #[arg(long, conflicts_with_all = ["min_kmers", "max_kmers"])]
    mask: bool,
    #[command(flatten)]
    lookup: LookupArgs,
}

/// A number of k-mers, or with a decimal point a share of them.
fn parse_limit(value: &str) -> Result<Limit, String> {
    let wrong = || "expected a number of k-mers, or a share of them such as 0.5".to_owned();
    if !value.contains('.') {
        return value.parse().map(Limit::Kmers).map_err(|_| wrong());
    }
    let share = value.parse::<f64>().map_err(|_| wrong())?;
    match (0.0..=1.0).contains(&share) {
        true => Ok(Limit::Share(share)),
        false => Err("expected a share from 0.0 to 1.0".to_owned()),
    }
}

fn all_cores() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

fn parse_samples(value: &str) -> Result<usize, String> {
    value
        .parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| "expected a number of samples, at least 1".to_owned())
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
        Command::Info(args) => info(args),
        Command::Ops(args) => ops(args),
        Command::Convert(args) => convert(args),
        Command::Matrix(args) => matrix(args),
        Command::Profile(args) => profile(args),
        Command::Filter(args) => filter_reads(args),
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

/// The files that `path` names: itself, or the two of a KMC database, which
/// cannot be stdout.
fn files(path: &Path, kmc: bool) -> io::Result<Vec<PathBuf>> {
    if !kmc {
        return Ok(vec![path.to_owned()]);
    }
    if is_stdio(path) {
        return Err(io::Error::other(
            "a KMC database is two files: name them with --output, not '-'",
        ));
    }
    let (prefixes, suffixes) = kmc_paths(path);
    Ok(vec![prefixes, suffixes])
}

/// Write the file at `path` as `write` does, creating it only once something
/// is written or all of it has been.
fn write_to<T>(
    path: &Path,
    write: impl FnOnce(&mut LazyOutput<'_>) -> io::Result<T>,
) -> io::Result<T> {
    let mut writer = LazyOutput::new(path);
    let written = write(&mut writer)?;
    writer.flush()?;
    Ok(written)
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

fn output_writer(output: &Path) -> io::Result<Box<dyn Write + Send>> {
    if is_stdio(output) {
        return Ok(Box::new(BufWriter::with_capacity(BUFFER_SIZE, io::stdout())));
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

/// What the merkat database at `path` says of itself.
fn database_info(path: &Path) -> io::Result<DatabaseInfo> {
    let info = match open(path)? {
        Source::File(mut file) => DatabaseInfo::read(&mut file),
        Source::Stream(reader) => DatabaseInfo::read_through(reader),
    };
    info.map_err(about(path))
}

fn dump(args: DumpArgs) -> io::Result<()> {
    check_outputs(std::slice::from_ref(&args.input), &[&args.output])?;
    let dump = Dump::new(args.resources.threads)
        .filter(args.filter.filter())
        .prefix(args.prefix.as_deref().unwrap_or_default().as_bytes())
        .sorted(args.sorted)
        .memory(args.resources.memory())
        .directory(args.resources.directory());
    write_to(&args.output, |writer| {
        let written = match open(&args.input)? {
            Source::File(file) => dump.write_file_tsv(&file, writer),
            Source::Stream(reader) => dump.write_tsv(reader, writer),
        };
        written.map(drop).map_err(about(&args.input))
    })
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

/// The inputs of reads, with those of the lists among them, and the database
/// first: those that the outputs must not be.
fn read_inputs(database: &Path, inputs: Vec<PathBuf>) -> io::Result<(Vec<PathBuf>, Vec<PathBuf>)> {
    let inputs = expand_lists(inputs)?;
    let mut all = vec![database.to_owned()];
    all.extend_from_slice(&inputs);
    Ok((inputs, all))
}

/// The level of gzip that an output is written in, if any.
fn gzip_level(path: &Path) -> Option<u32> {
    let compressed = path.extension().is_some_and(|extension| extension == "gz");
    compressed.then_some(GZIP_LEVEL)
}

fn profile(args: ProfileArgs) -> io::Result<()> {
    let started = Instant::now();
    let (inputs, all) = read_inputs(&args.database, args.inputs)?;
    check_outputs(&all, &[&args.output])?;
    let why = "k-mers can only be looked up in a file";
    let database = open_database(&args.database, why)?;
    let profile = Profile::new(&database)
        .threads(args.lookup.threads)
        .memory(args.lookup.memory)
        .gzip(gzip_level(&args.output));
    let summary = write_to(&args.output, |writer| profile.write_tsv(&inputs, writer))?;
    args.lookup.report(&summary, started, false)
}

fn filter_reads(args: ReadFilterArgs) -> io::Result<()> {
    let started = Instant::now();
    let (inputs, all) = read_inputs(&args.database, args.inputs)?;
    let outputs = [Some(&args.output), args.paired_output.as_ref()];
    let outputs: Vec<&Path> = outputs
        .into_iter()
        .flatten()
        .map(PathBuf::as_path)
        .collect();
    check_outputs(&all, &outputs)?;
    if let Some(second) = &args.paired_output {
        if inputs.len() % 2 != 0 {
            return Err(io::Error::other(
                "with --paired-output, give the inputs in pairs: the first reads and the second",
            ));
        }
        if gzip_level(&args.output) != gzip_level(second) {
            return Err(io::Error::other(
                "compress both outputs, with names that end in '.gz', or neither",
            ));
        }
    }
    let why = "k-mers can only be looked up in a file";
    let database = open_database(&args.database, why)?;
    let action = match (args.trim, args.mask) {
        (true, _) => Action::Trim,
        (_, true) => Action::Mask,
        _ => {
            let least = Limit::Kmers(u64::from(args.max_kmers.is_none()));
            Action::Keep {
                min: args.min_kmers.unwrap_or(least),
                max: args.max_kmers.unwrap_or(Limit::Share(1.0)),
            }
        }
    };
    let filter = Filter::new(&database)
        .threads(args.lookup.threads)
        .memory(args.lookup.memory)
        .gzip(gzip_level(&args.output))
        .found(CountFilter {
            min_count: args.min_count,
            max_count: args.max_count,
        })
        .action(action);
    let summary = write_to(&args.output, |first| match &args.paired_output {
        None => filter.write(&inputs, first),
        Some(path) => {
            let pairs: Vec<_> = inputs.chunks(2).map(|pair| (&pair[0], &pair[1])).collect();
            write_to(path, |second| filter.write_pairs(&pairs, first, second))
        }
    })?;
    args.lookup.report(&summary, started, true)
}

/// An output that is opened when something is written to it: errors found
/// before that leave what is there untouched.
struct LazyOutput<'a> {
    path: &'a Path,
    writer: Option<Box<dyn Write + Send>>,
}

impl<'a> LazyOutput<'a> {
    fn new(path: &'a Path) -> Self {
        Self { path, writer: None }
    }

    fn open(&mut self) -> io::Result<&mut Box<dyn Write + Send>> {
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

    fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.open()?.write_all(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.open()?.flush()
    }
}

fn histogram(args: HistogramArgs) -> io::Result<()> {
    check_outputs(std::slice::from_ref(&args.input), &[&args.output])?;
    let Summary {
        filter, histogram, ..
    } = database_info(&args.input)?.summary;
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

fn info(args: InfoArgs) -> io::Result<()> {
    let path = &args.input;
    let format = match is_stdio(path) {
        true => Format::Merkat,
        false => Format::of(path).map_err(about(path))?,
    };
    let mut lines: Vec<(&str, String)> = Vec::new();
    if format == Format::Merkat {
        let DatabaseInfo { header, summary } = database_info(path)?;
        let kept = summary.histogram.filtered(summary.filter);
        let unique = kept.rows().first().filter(|&&(count, _)| count == 1);
        let limit = summary.filter.max_count.map_or("-".to_owned(), |most| most.to_string());
        lines.extend([
            ("format", format!("merkat {}", merkat::database::VERSION)),
            ("k", header.k.to_string()),
            ("canonical", (header.strand == StrandMode::Canonical).to_string()),
            ("kmers", summary.entries.to_string()),
            ("total", kept.total().to_string()),
            ("unique", unique.map_or(0, |&(_, kmers)| kmers).to_string()),
            ("largest", kept.max_count().to_string()),
            ("min_count", summary.filter.min_count.to_string()),
            ("max_count", limit),
            ("counted", summary.histogram.distinct().to_string()),
            ("counted_total", summary.histogram.total().to_string()),
        ]);
    } else {
        let convert = Convert::open(path).map_err(about(path))?;
        let name = if format == Format::Kmc { "kmc" } else { "kff" };
        lines.extend([
            ("format", name.to_owned()),
            ("k", convert.k().to_string()),
            ("canonical", (convert.strand() == StrandMode::Canonical).to_string()),
        ]);
        if let Some(kmers) = convert.kmers() {
            lines.push(("kmers", kmers.to_string()));
        }
    }
    let mut writer = io::stdout().lock();
    for (name, value) in lines {
        writeln!(writer, "{name}\t{value}")?;
    }
    writer.flush()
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
        .filter(args.filter.filter())
        .cap(args.count_cap);
    let names: Vec<&str> = named.iter().map(|&(name, _)| name).collect();
    let least = input_limits(&args.input_min_count, &names, "--input-min-count")?;
    let most = input_limits(&args.input_max_count, &names, "--input-max-count")?;
    for ((name, least), most) in names.iter().zip(least).zip(most) {
        let filter = CountFilter {
            min_count: least.unwrap_or(1),
            max_count: most,
        };
        if operation.names().iter().any(|known| known == name) {
            operation = operation.input_filter(name, filter)?;
        }
    }
    let mut databases = Vec::with_capacity(named.len());
    for (_, path) in &named {
        let why = "databases are read in any order, so must be files";
        databases.push(open_database(path, why)?);
    }
    for ((name, _), database) in named.iter().zip(&databases) {
        operation = operation.input(name, database)?;
    }
    let summary = match &args.output {
        Some(output) => write_to(output, |writer| operation.write_binary(writer))?,
        None => operation.summary()?,
    };
    if let Some(path) = &args.histogram {
        write_histogram(&summary.histogram, None, path)?;
    }
    Ok(())
}

/// The limit of every input of `names` that `given` says, as NAME=N or N for
/// those that are not named.
fn input_limits(given: &[String], names: &[&str], flag: &str) -> io::Result<Vec<Option<u64>>> {
    let (mut all, mut each) = (None, vec![None; names.len()]);
    for given in given {
        let (name, number) = match given.split_once('=') {
            Some((name, number)) => (Some(name), number),
            None => (None, given.as_str()),
        };
        let Ok(number) = number.parse::<u64>() else {
            return Err(io::Error::other(format!("{flag} {given}: expected [NAME=]N")));
        };
        match name {
            None => all = Some(number),
            Some(name) => match names.iter().position(|&known| known == name) {
                Some(index) => each[index] = Some(number),
                None => {
                    let message = format!("{flag} {given}: no database is named '{name}'");
                    return Err(io::Error::other(message));
                }
            },
        }
    }
    Ok(each.into_iter().map(|own| own.or(all)).collect())
}

fn matrix(args: MatrixArgs) -> io::Result<()> {
    let mut samples: Vec<(String, PathBuf)> = Vec::with_capacity(args.databases.len());
    for given in &args.databases {
        let (name, path) = match given.split_once('=') {
            Some((name, path)) if !Path::new(given).exists() => (name.to_owned(), PathBuf::from(path)),
            _ => {
                let path = PathBuf::from(given);
                let name = path.file_stem().unwrap_or(path.as_os_str());
                (name.to_string_lossy().into_owned(), path)
            }
        };
        samples.push((name, path));
    }
    if let Some(most) = args.max_samples
        && most < args.min_samples
    {
        return Err(io::Error::other("--max-samples is less than --min-samples"));
    }
    let format = args.format.unwrap_or_else(|| {
        let npy = args.output.extension().is_some_and(|extension| extension == "npy");
        if npy { MatrixFormat::Npy } else { MatrixFormat::Tsv }
    });
    if format == MatrixFormat::Npy && is_stdio(&args.output) {
        return Err(io::Error::other("npy is written to a file, not '-'"));
    }
    let paths: Vec<PathBuf> = samples.iter().map(|(_, path)| path.clone()).collect();
    check_outputs(&paths, &[&args.output])?;
    allow_open_files(samples.len());
    let mut databases = Vec::with_capacity(samples.len());
    for (_, path) in &samples {
        let why = "databases are read in any order, so must be files";
        databases.push(open_database(path, why)?);
    }
    let mut matrix = Matrix::new()
        .threads(args.threads)
        .min_count(args.min_count)
        .min_samples(args.min_samples)
        .max_samples(args.max_samples.unwrap_or(usize::MAX))
        .presence(args.presence)
        .packed(args.packed);
    for ((name, _), database) in samples.iter().zip(&databases) {
        matrix = matrix.sample(name, database)?;
    }
    match format {
        MatrixFormat::Tsv => write_to(&args.output, |writer| matrix.write_tsv(writer)).map(drop),
        MatrixFormat::Npy => {
            // Written from start to end, then the header again, which has
            // the number of rows.
            let layout = matrix.layout()?;
            let mut writer = output_writer(&args.output)?;
            writer.write_all(&layout.npy_header(0))?;
            let summary = matrix.write_rows(&mut writer)?;
            writer.flush()?;
            drop(writer);
            let file = std::fs::OpenOptions::new().write(true).open(&args.output);
            let mut file = file.map_err(about(&args.output))?;
            file.write_all(&layout.npy_header(summary.rows))
                .map_err(about(&args.output))
        }
    }
}

/// Let this process have a file open for each of `databases`, and some more,
/// where the system allows that.
fn allow_open_files(databases: usize) {
    #[cfg(unix)]
    {
        let wanted = databases.saturating_add(64) as libc::rlim_t;
        let mut limit = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        // SAFETY: `limit` is a valid rlimit to be written to.
        if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut limit) } != 0 {
            return;
        }
        if limit.rlim_cur < wanted {
            limit.rlim_cur = wanted.min(limit.rlim_max);
            // SAFETY: as above; a refusal leaves the limit as it was.
            unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &limit) };
        }
    }
    #[cfg(not(unix))]
    let _ = databases;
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
    let convert = Convert::open(&args.input).map_err(about(&args.input))?;
    let convert = args.resources.convert(convert).filter(args.filter.filter());
    if convert.format() == to {
        return Err(io::Error::other("the input is of that format already"));
    }
    let inputs = files(&args.input, convert.format() == Format::Kmc)?;
    let outputs = files(&args.output, to == Format::Kmc)?;
    let outputs: Vec<&Path> = outputs.iter().map(PathBuf::as_path).collect();
    check_outputs(&inputs, &outputs)?;
    let written = match to {
        Format::Merkat => write_to(&args.output, |writer| convert.write_merkat(writer)),
        Format::Kmc => write_kmc(&args.output, |prefixes, suffixes| convert.write_kmc(prefixes, suffixes)),
        Format::Kff => write_to(&args.output, |writer| convert.write_kff(writer)),
    };
    written.map(drop).map_err(about(&args.input))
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

/// The inputs, with those of the lists among them; stdin may be one of them
/// only once.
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
    if files.iter().filter(|path| is_stdio(path)).count() > 1 {
        return Err(io::Error::other("stdin ('-') may only be specified once"));
    }
    Ok(files)
}

fn count(mut args: CountArgs) -> io::Result<()> {
    args.inputs = expand_lists(std::mem::take(&mut args.inputs))?;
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
    let kmc = args.format == OutputFormat::Kmc;
    let written = match &args.output {
        Some(output) if kmc => {
            Format::Kmc.check_k(args.k)?;
            files(output, true)?
        }
        output => output.iter().cloned().collect(),
    };
    let others = [&args.histogram, &args.summary].into_iter().flatten();
    let outputs: Vec<&Path> = written.iter().chain(others).map(PathBuf::as_path).collect();
    // Open outputs only after all input has been read and validated.
    let read: Vec<PathBuf> = args.inputs.iter().chain(&args.only).cloned().collect();
    check_outputs(&read, &outputs)?;
    let started = Instant::now();
    let counted = if let Some(panel) = &args.only {
        count_only(&args, panel)?
    } else if args.k <= DiskCounter::MAX_K {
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
    if distinct == 0 {
        let k = args.k;
        let warning = match records {
            0 => "the input has no records".to_owned(),
            _ if args.only.is_some() => "the input has no k-mer of the panel".to_owned(),
            1 => format!(
                "the input has no k-mer: its one record has no {k} bases in a row of only A, C, \
                 G and T"
            ),
            _ => format!(
                "the input has no k-mer: none of its {records} records has {k} bases in a row \
                 of only A, C, G and T"
            ),
        };
        writeln!(io::stderr().lock(), "merkat: warning: {warning}")?;
    }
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

/// k <= `DiskCounter::MAX_K`: input is split into bins, which are counted one
/// at a time.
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
        (Some(output), format) => write_to(output, |writer| match format {
            OutputFormat::Tsv => bins.write_tsv(writer),
            OutputFormat::Binary => bins.write_binary(writer),
            _ => bins.write_kff(writer),
        })?,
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

/// Longer k: every distinct k-mer is held in hash tables.
fn count_in_tables(args: &CountArgs) -> io::Result<Counted> {
    if args.resources.memory.is_some() {
        let most = DiskCounter::MAX_K;
        return Err(io::Error::other(format!("--memory supports k from 1 to {most}")));
    }
    let counter = ParallelCounter::new(args.k, args.strand(), args.resources.threads)
        .map_err(io::Error::other)?;
    let input = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    let (counter, phases) = counter.finish_with_stats().map_err(io::Error::other)?;
    let output_started = Instant::now();
    let summary = write_counter(args, counter)?;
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

/// Only the k-mers of a panel are counted, in the memory that it takes.
fn count_only(args: &CountArgs, panel: &Path) -> io::Result<Counted> {
    if args.resources.memory.is_some() {
        return Err(io::Error::other("--only keeps the panel in memory, and nothing else: leave out --memory"));
    }
    let started = Instant::now();
    let file = File::open(panel)
        .map_err(|error| io::Error::new(error.kind(), format!("{}: {error}", panel.display())))?;
    let counter = PanelCounter::new(&file, args.resources.threads)
        .map_err(|error| io::Error::new(error.kind(), format!("{}: {error}", panel.display())))?;
    if counter.k() != args.k || counter.strand() != args.strand() {
        let strand = |strand| match strand {
            StrandMode::Canonical => "canonical",
            StrandMode::Forward => "forward (--forward)",
        };
        return Err(io::Error::other(format!(
            "{}: the panel has {} k-mers of {} bases, and the reads would be counted as {} \
             k-mers of {}: count both the same way",
            panel.display(),
            strand(counter.strand()),
            counter.k(),
            strand(args.strand()),
            args.k,
        )));
    }
    let loading = started.elapsed();
    let input = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    let counting = started.elapsed() - loading;
    // Rows of the k-mers that were not seen are of a count below one.
    let filter = CountFilter {
        min_count: args.filter.min_count.unwrap_or(0),
        max_count: args.filter.max_count,
    };
    let rows = args.format == OutputFormat::Tsv && filter.matches(0);
    let (finishing, output_started, summary);
    match &args.output {
        Some(output) if rows => {
            let counts = counter.finish_with_unseen()?;
            finishing = started.elapsed() - loading - counting;
            output_started = Instant::now();
            summary = write_to(output, |writer| match args.sorted {
                false => counts.write_tsv(filter, writer),
                true => counts.write_tsv_sorted(filter, writer),
            })?;
        }
        _ => {
            let counter = counter.finish()?;
            finishing = started.elapsed() - loading - counting;
            output_started = Instant::now();
            summary = write_counter(args, counter)?;
        }
    }
    Ok(Counted {
        input,
        summary,
        phases: vec![
            ("loading", loading.as_secs_f64()),
            ("counting", counting.as_secs_f64()),
            ("finishing", finishing.as_secs_f64()),
            ("output", output_started.elapsed().as_secs_f64()),
        ],
        temporary_bytes: 0,
    })
}

/// Write the k-mers of a counter as the arguments say.
fn write_counter(args: &CountArgs, counter: Counter) -> io::Result<Summary> {
    let filter = args.filter.filter();
    let convert = |counter| args.resources.convert(Convert::from(counter)).filter(filter);
    let summary = match &args.output {
        None => counter.summary(filter),
        Some(output) if args.format == OutputFormat::Kmc => {
            let convert = convert(counter);
            write_kmc(output, |prefixes, suffixes| convert.write_kmc(prefixes, suffixes))?
        }
        Some(output) => write_to(output, |writer| match (args.format, args.sorted) {
            (OutputFormat::Tsv, false) => counter.write_tsv_filtered(filter, writer),
            (OutputFormat::Tsv, true) => counter.write_tsv_sorted(filter, writer),
            (OutputFormat::Binary, _) => counter.write_binary_filtered(filter, writer),
            _ => convert(counter).write_kff(writer),
        })?,
    };
    Ok(summary)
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
/// Not on macOS: Rosetta 2 executes AVX2 but does not report it.
#[cfg(all(target_arch = "x86_64", not(target_os = "macos")))]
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
    #[cfg(all(target_arch = "x86_64", not(target_os = "macos")))]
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
