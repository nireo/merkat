mod output;
mod summary;

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;
use std::thread::JoinHandle;
use std::time::Instant;

use clap::builder::{PossibleValuesParser, TypedValueParser};
use clap::{Args, Parser, Subcommand, ValueEnum};
use merkat::database::{DatabaseInfo, Summary};
use merkat::files::{self, OutputFormat, about, all_cores, gzip_level, parse_size};
use merkat::input::{self, InputStats, Progress};
use merkat::{
    Action, Convert, CountFilter, Counter, Database, DiskCounter, Dump, Filter, Format, Histogram,
    Limit, Matrix, MatrixCounter, PanelCounter, ParallelCounter,
    ParallelInput, Profile, ReadsSummary, Reference, SetOperation, StrandMode,
};
use output::OutputFile;

const BUFFER_SIZE: usize = 64 * 1024;

#[derive(Parser)]
#[command(
    version,
    about = "Exact DNA k-mer counting with streaming FASTA/FASTQ/BAM/CRAM input"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Count k-mers of FASTA, FASTQ, BAM or CRAM files
    Count(CountArgs),
    /// Write a merkat database as TSV; errors may leave partial output
    Dump(DumpArgs),
    /// Write the counts of some k-mers in a merkat database, which is neither
    /// loaded nor has to fit in memory
    Query(QueryArgs),
    /// Write how many k-mers of a merkat database were seen how many times
    Histogram(HistogramArgs),
    /// Say what a merkat database, KMC database, KFF file or FastK table holds:
    /// its k, its k-mers and their counts
    Info(InfoArgs),
    /// Make a database of the union, intersection or difference of others,
    /// which are read through once and not loaded
    Ops(OpsArgs),
    /// Convert between merkat databases, KMC databases, KFF files and FastK
    /// tables
    Convert(ConvertArgs),
    /// Count the pairs of k-mers that differ at one base into the .smu file
    /// that Smudgeplot plots, as its 'hetmers' does
    Hetmers(HetmersArgs),
    /// Make a count matrix of databases, one for each sample, or with -k of
    /// sequences: a row for every k-mer that enough of them have, with its
    /// count in each. Databases are read through once and not loaded
    Matrix(MatrixArgs),
    /// Write the count of every k-mer of every read in a merkat database, which
    /// is neither loaded nor has to fit in memory
    Profile(ProfileArgs),
    /// Write the reads that their k-mers in a merkat database say to keep, or
    /// trim or mask them by those
    Filter(ReadFilterArgs),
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
    fn filter(&self) -> io::Result<CountFilter> {
        limits(self.min_count, self.max_count)
    }
}

/// Counts from `least`, or else one, to `most`.
fn limits(least: Option<u64>, most: Option<u64>) -> io::Result<CountFilter> {
    let min_count = least.unwrap_or(1);
    match most {
        Some(most) if most < min_count => Err(io::Error::other(format!(
            "no count is at least {min_count} and at most {most}"
        ))),
        max_count => Ok(CountFilter { min_count, max_count }),
    }
}

#[derive(Args)]
struct ThreadsArgs {
    /// Threads [default: all cores]
    #[arg(short = 't', long, value_parser = parse_threads, default_value_t = all_cores(),
          hide_default_value = true)]
    threads: usize,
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
        self.memory.unwrap_or_else(files::default_memory)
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
    /// Count only the k-mers of this panel: a database of k-mers of up to 256
    /// bases counted with the same -k and --forward, or a FASTA or FASTQ file
    /// whose k-mers are the panel. Nothing else is kept, in memory or in
    /// temporary files. As TSV, the k-mers of the panel that were not seen
    /// are written too, with a count of 0, unless --min-count leaves them
    /// out; other formats have only those that were seen
    #[arg(long, value_name = "PANEL")]
    only: Option<PathBuf>,
    /// Write a row for every sequence of the --only file rather than for
    /// every k-mer: its name, how many k-mers it has, how many were found,
    /// and the least, median and mean of their counts; then the same of its
    /// unique k-mers, those in one place of all the sequences
    #[arg(long, requires = "only")]
    per_sequence: bool,
    /// Genome that CRAM files were compressed against, a FASTA file that is not
    /// compressed itself. Its index (.fai) is used if it is beside it. Another
    /// genome than theirs is an error
    #[arg(long, value_name = "FASTA")]
    reference: Option<PathBuf>,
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
    /// and larger ones as that. FastK tables hold canonical k-mers of 5 bases
    /// or more, and counts of up to 32767
    #[arg(long = "format", value_enum, default_value = "tsv")]
    format: OutputFormat,
    /// Output file; '-' means stdout [default: - unless there is a --histogram].
    /// For a KMC database, what the names of its two files start with; for a
    /// FastK table, its stub, with '.ktab' or without
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Report periodic progress and a final summary on stderr
    #[arg(long)]
    progress: bool,
    /// FASTA/FASTQ files, optionally gzip-compressed, or BAM or CRAM files; '-'
    /// means stdin, and '@FILE' the files that FILE lists, one per line. Of BAM
    /// and CRAM files, secondary and supplementary alignments are left out, so
    /// that every read is counted once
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
    #[command(flatten)]
    threads: ThreadsArgs,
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

  format     merkat and its version, kmc, kff or fastk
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

KMC databases, KFF files and FastK tables have only format, k, canonical and
kmers.")]
struct InfoArgs {
    /// A merkat database ('-' means stdin), KMC database (by either of its
    /// files, or what their names start with), KFF file or FastK table (by
    /// its stub, with '.ktab' or without)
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
    #[command(flatten)]
    threads: ThreadsArgs,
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
  merkat matrix -k 31 genomes/*.fa.gz -o matrix.tsv
  merkat matrix -k 31 a=a_1.fq.gz a=a_2.fq.gz b=b.fq.gz -o matrix.tsv

Rows are in the same order for all databases of the same k, but not sorted.
With -k, samples are counted together, with no databases: much faster for
samples that have most in common, such as genomes of a species.")]
struct MatrixArgs {
    /// Databases, one for each sample, in the order of the columns: FILE, of
    /// a sample named after the file without its extension, or NAME=FILE. With
    /// -k, FASTA, FASTQ, BAM or CRAM files, of which several may have the same NAME
    /// and are one sample; '@FILE' stands for those that FILE lists, one per
    /// line
    #[arg(value_name = "[NAME=]FILE", required = true)]
    inputs: Vec<String>,
    /// Count the k-mers of this length of sequences, rather than take the
    /// counts of databases
    #[arg(short = 'k', long)]
    k: Option<usize>,
    /// With -k, count forward strands separately instead of canonicalizing
    #[arg(long, requires = "k")]
    forward: bool,
    /// With -k, concurrent input-file readers (bounded by input count)
    #[arg(long, default_value_t = 2, value_parser = parse_threads, requires = "k")]
    readers: usize,
    /// With -k, genome that CRAM files were compressed against, a FASTA file
    /// that is not compressed itself
    #[arg(long, value_name = "FASTA", requires = "k")]
    reference: Option<PathBuf>,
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
    /// With -k, bytes of a count in npy: 1, 2, 4 or 8. Larger counts than fit
    /// are written as the largest that does. (Databases say what their largest
    /// count is, so as few as hold that are used.) [default: 4]
    #[arg(long, value_name = "N", requires = "k", value_parser = PossibleValuesParser::new(["1", "2", "4", "8"])
          .map(|bytes| bytes.parse::<usize>().expect("one of those")))]
    count_bytes: Option<usize>,
    #[command(flatten)]
    resources: ResourceArgs,
}

#[derive(Args)]
#[command(after_help = "Examples:
  merkat convert counts.kmc_pre -o counts.merkat
  merkat convert counts.merkat -o counts.kff
  merkat convert counts.kff -o counts --to kmc
  merkat convert counts.merkat -o counts.ktab")]
struct ConvertArgs {
    /// A merkat database, a KMC database (either of its files, or what their
    /// names start with) or a KFF file, as its first bytes say, or a FastK
    /// table (by its stub, '.ktab', or that less '.ktab')
    input: PathBuf,
    /// Output file; for a KMC database, what the names of its two files start
    /// with; for a FastK table, its stub, with '.ktab' or without
    #[arg(short, long)]
    output: PathBuf,
    /// What to convert to [default: what the extension of the output says:
    /// .merkat, .kmc_pre or .kmc_suf, .kff, or .ktab]. FastK tables hold counts
    /// of up to 32767, and KMC databases of up to 4294967295; larger ones are
    /// written as that
    #[arg(long, value_parser = PossibleValuesParser::new(["merkat", "kmc", "kff", "fastk"])
          .try_map(|name| OutputFormat::parse(&name)))]
    to: Option<OutputFormat>,
    #[command(flatten)]
    filter: FilterArgs,
    #[command(flatten)]
    resources: ResourceArgs,
}

#[derive(Args)]
#[command(after_help = "Pairs of canonical k-mers that are the same but at one base, of counts that
add up to 1000 or less, are counted if neither k-mer is in another pair: by
both counts, a row of the smaller, the larger, and how many pairs have them.
A pair counts twice, once for each strand, as Smudgeplot's own does.

Examples:
  merkat count -k 31 reads.fastq.gz --format fastk -o counts.ktab
  merkat hetmers counts.ktab -L 12 -o counts.smu
  smudgeplot all counts.smu -o counts")]
struct HetmersArgs {
    /// A merkat database, KMC database, KFF file or FastK table, of canonical
    /// k-mers of up to 64 bases
    input: PathBuf,
    /// Leave out k-mers seen fewer times than this, as errors: Smudgeplot's -L
    #[arg(short = 'L', long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    min_count: u64,
    /// Output file ('-' means stdout)
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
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
    /// for. More is faster for a large database, all of which is read each time
    /// [default: 1G, or twice as much as the database takes, but no more than a
    /// quarter of the machine's memory]
    #[arg(short = 'm', long, value_name = "SIZE", value_parser = parse_size)]
    memory: Option<u64>,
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
    /// FASTA/FASTQ files, optionally gzip-compressed, or BAM files; '-' means
    /// stdin, and '@FILE' the files that FILE lists, one per line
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
read if they are kept whole. Those of BAM files are written as FASTQ, each once
and as it was sequenced, like 'samtools fastq' does.")]
struct ReadFilterArgs {
    /// Database file
    database: PathBuf,
    /// FASTA/FASTQ files, optionally gzip-compressed, or BAM files; '-' means
    /// stdin, and '@FILE' the files that FILE lists, one per line. With
    /// --paired-output, pairs of files, the first reads and the second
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
                stream.add_reader(io::stdin()).map_err(about(path))?;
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
        Command::Hetmers(args) => hetmers(args),
        Command::Matrix(args) => matrix(args),
        Command::Profile(args) => profile(args),
        Command::Filter(args) => filter_reads(args),
    }
}

fn warn(warning: &str) -> io::Result<()> {
    writeln!(io::stderr().lock(), "merkat: warning: {warning}")
}

/// A thread that warns of BAM, CRAM and other BGZF files that were probably cut
/// short. It ends before this is dropped.
struct Ends(Option<JoinHandle<()>>);

/// Look at the ends of `inputs` while they are read, as there may be thousands.
/// (What else is wrong with a file is said when it is read.)
fn check_ends(inputs: &[PathBuf]) -> io::Result<Ends> {
    let inputs = inputs.to_vec();
    let check = move || {
        for path in inputs.iter().filter(|path| files::lacks_end(path).unwrap_or(false)) {
            let path = path.display();
            let _ = warn(&format!("{path}: has no end marker, so it may have been cut short"));
        }
    };
    let thread = std::thread::Builder::new().name("ends".into()).spawn(check)?;
    Ok(Ends(Some(thread)))
}

impl Drop for Ends {
    fn drop(&mut self) {
        let _ = self.0.take().map(JoinHandle::join);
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
    let files = |path: &&Path| !is_stdio(path);
    let inputs: Vec<PathBuf> = inputs.iter().filter(|path| files(&path.as_path())).cloned().collect();
    let outputs: Vec<&Path> = outputs.iter().copied().filter(files).collect();
    files::check_outputs(&inputs, &outputs)
}

/// The files that an output at `path` is, which are not stdout if it is two.
fn output_files(path: &Path, format: OutputFormat) -> io::Result<Vec<PathBuf>> {
    if is_stdio(path) {
        let what = match format {
            OutputFormat::Kmc => "a KMC database",
            OutputFormat::Fastk => "a FastK table",
            _ => return Ok(format.files(path)),
        };
        return Err(io::Error::other(format!("{what} is two files: name them with --output, not '-'")));
    }
    Ok(format.files(path))
}

/// Write the file at `path` as `write` does, creating it only once something
/// is written or all of it has been.
fn write_to<T>(
    path: &Path,
    write: impl FnOnce(&mut LazyOutput) -> io::Result<T>,
) -> io::Result<T> {
    let mut writer = lazy_output(path)?;
    let written = write(&mut writer)?;
    writer.flush()?;
    Ok(written)
}

fn output_writer(output: &Path) -> io::Result<Box<dyn Destination>> {
    if is_stdio(output) {
        return Ok(Box::new(Stdout(BufWriter::with_capacity(BUFFER_SIZE, io::stdout()))));
    }
    let file = File::create(output).map_err(about(output))?;
    Ok(Box::new(OutputFile::new(file)))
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

fn open_to_look_up(path: &Path) -> io::Result<Database> {
    open_database(path, "k-mers can only be looked up in a file")
}

fn open_databases(paths: &[PathBuf]) -> io::Result<Vec<Database>> {
    allow_open_files(paths.len());
    let why = "databases are read in any order, so must be files";
    paths.iter().map(|path| open_database(path, why)).collect()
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
        .filter(args.filter.filter()?)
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
    let database = open_to_look_up(&args.database)?.with_threads(args.threads.threads);
    let mut writer = lazy_output(&args.output)?;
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

fn profile(args: ProfileArgs) -> io::Result<()> {
    let started = Instant::now();
    let (inputs, all) = read_inputs(&args.database, args.inputs)?;
    check_outputs(&all, &[&args.output])?;
    let _ends = check_ends(&inputs)?;
    let database = open_to_look_up(&args.database)?;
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
        files::check_pairs(&inputs, &args.output, second)?;
    }
    let found = limits(Some(args.min_count), args.max_count)?;
    let _ends = check_ends(&inputs)?;
    let database = open_to_look_up(&args.database)?;
    let action = Action::of(args.trim, args.mask, args.min_kmers, args.max_kmers)?;
    let filter = Filter::new(&database)
        .threads(args.lookup.threads)
        .memory(args.lookup.memory)
        .gzip(gzip_level(&args.output))
        .found(found)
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

/// An output that is opened when something is written to it.
type LazyOutput = files::Lazy<Box<dyn Destination>>;

fn lazy_output(path: &Path) -> io::Result<LazyOutput> {
    Ok(files::Lazy::new(path, output_writer))
}

/// What an output is written to: a file, or stdout, in which there is no
/// going back.
trait Destination: Write + Seek + Send {}

impl<T: Write + Seek + Send> Destination for T {}

struct Stdout(BufWriter<io::Stdout>);

impl Write for Stdout {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

impl Seek for Stdout {
    fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "stdout cannot be written out of order"))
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
            ("canonical", header.strand.is_canonical().to_string()),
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
        lines.extend([
            ("format", format.name().to_owned()),
            ("k", convert.k().to_string()),
            ("canonical", convert.strand().is_canonical().to_string()),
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
        .threads(args.threads.threads)
        .filter(args.filter.filter()?)
        .cap(args.count_cap);
    let names: Vec<&str> = named.iter().map(|&(name, _)| name).collect();
    let least = input_limits(&args.input_min_count, &names, "--input-min-count")?;
    let most = input_limits(&args.input_max_count, &names, "--input-max-count")?;
    for ((name, least), most) in names.iter().zip(least).zip(most) {
        let filter = limits(least, most)?;
        if operation.names().iter().any(|known| known == name) {
            operation = operation.input_filter(name, filter)?;
        }
    }
    let databases = open_databases(&paths)?;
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

/// A sample of a matrix: its name, whether that was given, and its file.
struct SampleFile {
    name: String,
    named: bool,
    path: PathBuf,
}

/// The samples that `given` names, as [NAME=]FILE. Of `sequences`, an extension
/// of compressed files is not part of the name, as that of the others is not.
fn sample_files(given: &[String], sequences: bool) -> Vec<SampleFile> {
    let of_path = |path: PathBuf| {
        let uncompressed = match path.extension() {
            Some(extension) if sequences && extension == "gz" => path.with_extension(""),
            _ => path.clone(),
        };
        let name = uncompressed.file_stem().unwrap_or(path.as_os_str());
        SampleFile { name: name.to_string_lossy().into_owned(), named: false, path }
    };
    let file = |given: &String| match given.split_once('=') {
        Some((name, path)) if !Path::new(given).exists() => {
            SampleFile { name: name.to_owned(), named: true, path: PathBuf::from(path) }
        }
        _ => of_path(PathBuf::from(given)),
    };
    given.iter().map(file).collect()
}

fn matrix(args: MatrixArgs) -> io::Result<()> {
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
    if let Some(k) = args.k {
        return matrix_of_sequences(&args, k, format);
    }
    if args.resources.memory.is_some() || args.resources.temp_dir.is_some() {
        return Err(io::Error::other(
            "a matrix of databases takes little memory: --memory and --temp-dir are for sequences, with -k",
        ));
    }
    let samples = sample_files(&args.inputs, false);
    let paths: Vec<PathBuf> = samples.iter().map(|sample| sample.path.clone()).collect();
    check_outputs(&paths, &[&args.output])?;
    let databases = open_databases(&paths)?;
    let mut matrix = Matrix::new()
        .threads(args.resources.threads)
        .min_count(args.min_count)
        .min_samples(args.min_samples)
        .max_samples(args.max_samples.unwrap_or(usize::MAX))
        .presence(args.presence)
        .packed(args.packed);
    for (sample, database) in samples.iter().zip(&databases) {
        matrix = matrix.sample(&sample.name, database)?;
    }
    match format {
        MatrixFormat::Tsv => write_to(&args.output, |writer| matrix.write_tsv(writer)),
        MatrixFormat::Npy => write_to(&args.output, |writer| matrix.write_npy(writer)),
    }
    .map(drop)
}

/// The matrix of samples that are counted together.
fn matrix_of_sequences(args: &MatrixArgs, k: usize, format: MatrixFormat) -> io::Result<()> {
    let most = DiskCounter::MAX_K;
    if k > most {
        return Err(io::Error::other(format!("a matrix of sequences has k from 1 to {most}")));
    }
    // Lists are of inputs as they are given here, so names and all.
    let given = expand_lists(args.inputs.iter().map(PathBuf::from).collect())?;
    let given: Vec<String> = given.iter().map(|given| given.to_string_lossy().into_owned()).collect();
    let files = sample_files(&given, true);
    if files.is_empty() {
        return Err(io::Error::other("no samples"));
    }
    let paths: Vec<PathBuf> = files.iter().map(|file| file.path.clone()).collect();
    if paths.iter().any(|path| is_stdio(path)) {
        return Err(io::Error::other("samples are read from files, not '-'"));
    }
    let all: Vec<PathBuf> = paths.iter().chain(&args.reference).cloned().collect();
    check_outputs(&all, &[&args.output])?;
    let reference = Genome::open(args.reference.as_deref())?;
    for path in paths.iter().filter(|path| path.is_file()) {
        if Format::of(path).is_ok() {
            let message = "expected sequences, not a database: leave out -k for a matrix of databases";
            return Err(about(path)(io::Error::other(message)));
        }
    }
    let _ends = check_ends(&paths)?;
    let resources = &args.resources;
    let strand = StrandMode::of(!args.forward);
    let (threads, directory) = (resources.threads, resources.directory());
    let counter = MatrixCounter::new(k, strand, threads, resources.memory(), &directory)?;
    let mut counter = counter.with_reference(reference.0);
    // The number of each named sample, as those may have several files.
    let mut known = HashMap::new();
    let mut inputs = Vec::with_capacity(files.len());
    for SampleFile { name, named, path } in files {
        let sample = match known.get(&name) {
            Some(&sample) if named => sample,
            _ => counter.sample(&name)?,
        };
        if named {
            known.insert(name, sample);
        }
        inputs.push((sample, path));
    }
    counter.add_files(&inputs, args.readers)?;
    // As in `count_by_sorting`.
    let idle = if threads > 1 { args.readers.min(inputs.len()) } else { 0 };
    let counts = counter
        .finish()?
        .threads(threads + idle)
        .ordered(resources.memory.is_none())
        .min_count(args.min_count)
        .min_samples(args.min_samples)
        .max_samples(args.max_samples.unwrap_or(usize::MAX))
        .presence(args.presence)
        .packed(args.packed)
        .count_bytes(args.count_bytes.unwrap_or(4))?;
    match format {
        MatrixFormat::Tsv => write_to(&args.output, |writer| counts.write_tsv(writer)),
        MatrixFormat::Npy => write_to(&args.output, |writer| counts.write_npy(writer)),
    }
    .map(drop)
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
    if is_stdio(&args.input) {
        return Err(io::Error::other("only a file can be converted, not '-'"));
    }
    let (convert, to) = files::open_conversion(&args.input, &args.output, args.to, "--to")?;
    let convert = args.resources.convert(convert).filter(args.filter.filter()?);
    let inputs = OutputFormat::from(convert.format()).files(&args.input);
    let outputs = output_files(&args.output, to)?;
    let outputs: Vec<&Path> = outputs.iter().map(PathBuf::as_path).collect();
    check_outputs(&inputs, &outputs)?;
    let summary =
        files::write_converted(&convert, to, &args.output, lazy_output).map_err(about(&args.input))?;
    to.capped(&summary, true).map_or(Ok(()), |warning| warn(&warning))
}

fn hetmers(args: HetmersArgs) -> io::Result<()> {
    if is_stdio(&args.input) {
        return Err(io::Error::other("pairs are found in a file, not '-'"));
    }
    let convert = Convert::open(&args.input).map_err(about(&args.input))?;
    let inputs = OutputFormat::from(convert.format()).files(&args.input);
    check_outputs(&inputs, &[args.output.as_path()])?;
    let convert = args
        .resources
        .convert(convert)
        .filter(CountFilter::at_least(args.min_count));
    let hetmers = convert.hetmers().map_err(about(&args.input))?;
    write_to(&args.output, |output| hetmers.write_smu(output)).map(drop)
}

fn write_histogram(
    histogram: &Histogram,
    full: Option<CountFilter>,
    output: &Path,
) -> io::Result<()> {
    write_to(output, |writer| match full {
        Some(rows) => histogram.write_full_tsv(rows, writer),
        None => histogram.write_tsv(writer),
    })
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
            OutputFormat::Fastk => "FastK tables are sorted: leave out --sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out --sorted",
            _ => "databases are not sorted; use 'merkat dump --sorted' to write one so",
        }));
    }
    let limited = args.filter.min_count.is_some() || args.filter.max_count.is_some();
    if args.per_sequence && (args.format != OutputFormat::Tsv || args.sorted || limited) {
        return Err(io::Error::other(
            "--per-sequence writes a row for every sequence, as TSV: leave out --format, \
             --sorted, --min-count and --max-count",
        ));
    }
    if args.output.is_none() && args.histogram.is_none() {
        args.output = Some(PathBuf::from("-"));
    }
    args.format.check(args.k, args.strand())?;
    args.filter.filter()?;
    let written = match &args.output {
        Some(output) => output_files(output, args.format)?,
        None => Vec::new(),
    };
    let others = [&args.histogram, &args.summary].into_iter().flatten();
    let outputs: Vec<&Path> = written.iter().chain(others).map(PathBuf::as_path).collect();
    // Open outputs only after all input has been read and validated.
    let read: Vec<PathBuf> = args.inputs.iter().chain(&args.only).cloned().collect();
    let all: Vec<PathBuf> = read.iter().chain(&args.reference).cloned().collect();
    check_outputs(&all, &outputs)?;
    let reference = Genome::open(args.reference.as_deref())?;
    let _ends = check_ends(&read)?;
    let started = Instant::now();
    let counted = if let Some(panel) = &args.only {
        count_only(&args, panel, &reference)
    } else if args.k <= DiskCounter::MAX_K {
        count_by_sorting(&args, &reference)
    } else {
        count_in_tables(&args, &reference)
    };
    let counted = counted.map_err(|error| match error.kind() {
        // That is no failure in itself, but what else was wanted is not known.
        io::ErrorKind::BrokenPipe if args.histogram.is_some() || args.summary.is_some() => {
            io::Error::other("stdout was closed early, so there is no histogram or summary")
        }
        _ => error,
    })?;
    if let Some(path) = &args.histogram {
        write_histogram(&counted.summary.histogram, None, path)?;
    }
    let elapsed = started.elapsed().as_secs_f64();
    if let Some(path) = &args.summary {
        write_to(path, |writer| summary::write(&args, &counted, elapsed, writer))?;
    }
    let InputStats { records, bases } = counted.input;
    let converted = args.only.is_some() || args.k > DiskCounter::MAX_K;
    if args.output.is_some()
        && let Some(warning) = args.format.capped(&counted.summary, converted)
    {
        warn(&warning)?;
    }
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
        warn(&warning)?;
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
        StrandMode::of(!self.forward)
    }
}

/// The reference that CRAM files are read with, if there is one.
struct Genome(Option<Arc<Reference>>);

impl Genome {
    fn open(path: Option<&Path>) -> io::Result<Self> {
        Ok(Self(path.map(Reference::open).transpose()?.map(Arc::new)))
    }

    fn input<'a>(&self, input: ParallelInput<'a>) -> ParallelInput<'a> {
        input.with_reference(self.0.clone())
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
fn count_by_sorting(args: &CountArgs, reference: &Genome) -> io::Result<Counted> {
    let started = Instant::now();
    let threads = args.resources.threads;
    let counter = DiskCounter::new(
        args.k,
        args.strand(),
        threads,
        args.resources.memory(),
        &args.resources.directory(),
    )?;
    let input = count_files(|| reference.input(counter.input()), &args.inputs, args.readers, args.progress)
        .map_err(|error| counter.why(error))?;
    // The reader threads are done; give their cores to counting, unless there
    // should be just one thread.
    let idle = if threads > 1 {
        args.readers.min(args.inputs.len())
    } else {
        0
    };
    let filter = args.filter.filter()?;
    let bins = counter
        .finish()?
        .with_threads(threads + idle)
        .sorted(args.sorted)
        .filter(filter)
        // Without a limit there is room to keep the output in order.
        .ordered(args.resources.memory.is_none());
    let splitting = started.elapsed();
    let temporary_bytes = bins.temporary_bytes();
    let summary = match &args.output {
        None => Summary::of(bins.histogram()?, filter),
        Some(output) => files::write_counts(bins, args.format, output, lazy_output)?,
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
fn count_in_tables(args: &CountArgs, reference: &Genome) -> io::Result<Counted> {
    if args.resources.memory.is_some() {
        let most = DiskCounter::MAX_K;
        return Err(io::Error::other(format!("--memory supports k from 1 to {most}")));
    }
    let counter = ParallelCounter::new(args.k, args.strand(), args.resources.threads)?;
    let input = count_files(|| reference.input(counter.input()), &args.inputs, args.readers, args.progress)?;
    let (counter, phases) = counter.finish_with_stats()?;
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
fn count_only(args: &CountArgs, panel: &Path, reference: &Genome) -> io::Result<Counted> {
    if args.resources.memory.is_some() {
        return Err(io::Error::other("--only keeps the panel in memory, and nothing else: leave out --memory"));
    }
    let started = Instant::now();
    let threads = args.resources.threads;
    let refuse = |message: &str| Err(io::Error::other(format!("{}: {message}", panel.display())));
    let counter = match Format::of(panel) {
        Ok(Format::Merkat) if args.per_sequence => {
            return refuse("--per-sequence needs the sequences of the panel, not a database of it");
        }
        Ok(Format::Merkat) => {
            let file = File::open(panel).map_err(about(panel))?;
            PanelCounter::new(&file, threads).map_err(about(panel))?
        }
        Ok(_) => return refuse("a panel is a merkat database or sequences: convert it first"),
        Err(_) => {
            let directory = args.resources.directory();
            PanelCounter::of_sequences_in(panel, args.k, args.strand(), threads, &directory)?
        }
    };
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
    let input = count_files(|| reference.input(counter.input()), &args.inputs, args.readers, args.progress)?;
    let counting = started.elapsed() - loading;
    // Rows of the k-mers that were not seen are of a count below one.
    let filter = CountFilter {
        min_count: args.filter.min_count.unwrap_or(0),
        max_count: args.filter.max_count,
    };
    let rows = args.format == OutputFormat::Tsv && filter.matches(0);
    let (finishing, output_started, summary);
    match &args.output {
        _ if args.per_sequence => {
            finishing = started.elapsed() - loading - counting;
            output_started = Instant::now();
            summary = match &args.output {
                Some(output) => write_to(output, |writer| counter.write_per_sequence(writer))?,
                None => counter.write_per_sequence(io::sink())?,
            };
        }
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
    let filter = args.filter.filter()?;
    let Some(output) = &args.output else {
        return Ok(counter.summary(filter));
    };
    if matches!(args.format, OutputFormat::Kmc | OutputFormat::Kff | OutputFormat::Fastk) {
        let convert = args.resources.convert(Convert::from(counter)).filter(filter);
        return files::write_converted(&convert, args.format, output, lazy_output);
    }
    write_to(output, |writer| match (args.format, args.sorted) {
        (OutputFormat::Binary, _) => counter.write_binary_filtered(filter, writer),
        (_, false) => counter.write_tsv_filtered(filter, writer),
        (_, true) => counter.write_tsv_sorted(filter, writer),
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
