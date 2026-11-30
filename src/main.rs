mod output;

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand, ValueEnum};
use kbolt::database::DatabaseReader;
use kbolt::input::{self, InputStats, Progress};
use kbolt::{DiskCounter, ParallelCounter, ParallelInput, StrandMode, TemporaryFile};
use output::OutputFile;

const BUFFER_SIZE: usize = 64 * 1024;
const COPY_SIZE: usize = 1024 * 1024;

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
    /// Count k-mers; the distinct-k-mer table remains in memory
    Count(CountArgs),
    /// Stream a kbolt binary database as TSV; errors may leave partial output
    Dump {
        /// Binary database file; '-' means stdin
        #[arg(default_value = "-")]
        input: PathBuf,
        /// TSV output file; '-' means stdout
        #[arg(short, long, default_value = "-")]
        output: PathBuf,
    },
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    Tsv,
    Binary,
}

#[derive(Args)]
struct CountArgs {
    /// K-mer length (greater than zero)
    #[arg(short = 'k', long)]
    k: usize,
    /// Count forward strands separately instead of canonicalizing
    #[arg(long)]
    forward: bool,
    /// Counting workers; input readers run separately
    #[arg(short = 't', long, default_value_t = 1, value_parser = parse_threads)]
    threads: usize,
    /// Concurrent input-file readers (bounded by input count)
    #[arg(long, default_value_t = 2, value_parser = parse_threads)]
    readers: usize,
    /// Count within about this much memory, such as 4G or 500M, and keep what
    /// does not fit in a temporary file (k <= 32) [default: three quarters of
    /// the machine's memory]
    #[arg(short = 'm', long, value_name = "SIZE", value_parser = parse_size)]
    memory: Option<u64>,
    /// Directory for temporary files, where they are needed [default: the
    /// system's]
    #[arg(long, value_name = "DIR")]
    temp_dir: Option<PathBuf>,
    /// Write k-mers in alphabetical order. Sorting takes one more pass over
    /// the distinct k-mers, and a second temporary file of 8 bytes each if
    /// they do not fit in memory
    #[arg(long)]
    sorted: bool,
    /// Write only k-mers seen at least this many times
    #[arg(long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u64).range(1..))]
    min_count: u64,
    /// Print the wall time of each phase on stderr
    #[arg(long)]
    timings: bool,
    /// Output encoding (binary files can be exported with 'kbolt dump')
    #[arg(long = "format", value_enum, default_value = "tsv")]
    format: OutputFormat,
    /// Output file; '-' means stdout
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Report periodic progress and a final summary on stderr
    #[arg(long)]
    progress: bool,
    /// FASTA/FASTQ files, optionally gzip-compressed; '-' means stdin
    #[arg(value_name = "INPUT", default_value = "-")]
    inputs: Vec<PathBuf>,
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
        Command::Dump { input, output } => dump(input, output),
    }
}

fn check_output(inputs: &[PathBuf], output: &Path) -> io::Result<()> {
    if output.as_os_str() == "-" {
        return Ok(());
    }
    let output_path = match std::fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error),
    };
    for path in inputs {
        if path.as_os_str() != "-"
            && std::fs::canonicalize(path).map_err(|error| {
                io::Error::new(error.kind(), format!("{}: {error}", path.display()))
            })? == output_path
        {
            return Err(io::Error::other("output must not be an input file"));
        }
    }
    Ok(())
}

fn output_writer(output: &Path) -> io::Result<Box<dyn Write>> {
    Ok(if output.as_os_str() == "-" {
        Box::new(BufWriter::with_capacity(BUFFER_SIZE, io::stdout().lock()))
    } else {
        Box::new(OutputFile::new(File::create(output)?))
    })
}

fn dump(input: PathBuf, output: PathBuf) -> io::Result<()> {
    check_output(std::slice::from_ref(&input), &output)?;
    let with_input = |error: io::Error| {
        io::Error::new(error.kind(), format!("{}: {error}", input.display()))
    };
    let source: Box<dyn Read> = if input.as_os_str() == "-" {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(&input).map_err(with_input)?)
    };
    let reader =
        DatabaseReader::new(BufReader::with_capacity(BUFFER_SIZE, source)).map_err(with_input)?;
    let mut writer = output_writer(&output).map_err(|error| {
        io::Error::new(error.kind(), format!("{}: {error}", output.display()))
    })?;
    reader.write_tsv(&mut writer).map_err(with_input)?;
    writer.flush()
}

fn count(args: CountArgs) -> io::Result<()> {
    if args.inputs.iter().filter(|path| path.as_os_str() == "-").count() > 1 {
        return Err(io::Error::other("stdin ('-') may only be specified once"));
    }
    // Open output only after all input has been read and validated.
    check_output(&args.inputs, &args.output)?;
    let started = Instant::now();
    let (InputStats { records, bases }, distinct, timings) = if args.k <= 32 {
        count_by_sorting(&args)?
    } else {
        count_in_tables(&args)?
    };
    let elapsed = started.elapsed().as_secs_f64();
    if args.progress {
        writeln!(
            io::stderr().lock(),
            "{records} records, {bases} bases, {distinct} distinct k-mers, {elapsed:.1}s elapsed",
        )?;
    }
    if args.timings {
        writeln!(
            io::stderr().lock(),
            "timings: {timings} total={elapsed:.6}s distinct={distinct}"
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

/// What was read, the number of distinct k-mers, and how long that took.
type Counted = io::Result<(InputStats, u64, String)>;

/// k <= 32: input is split into bins, which are counted one at a time.
fn count_by_sorting(args: &CountArgs) -> Counted {
    let started = Instant::now();
    let memory = args
        .memory
        .unwrap_or_else(|| (kbolt::total_memory() / 4 * 3).max(MIN_MEMORY));
    let directory = args.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let counter = DiskCounter::new(args.k, args.strand(), args.threads, memory, &directory)?;
    let stats = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    // The reader threads are done; give their cores to counting, unless there
    // should be just one thread.
    let idle = if args.threads > 1 {
        args.readers.min(args.inputs.len())
    } else {
        0
    };
    let bins = counter
        .finish()?
        .with_threads(args.threads + idle)
        .sorted(args.sorted)
        .min_count(args.min_count)
        // Without a limit there is room to keep the output in order.
        .ordered(args.memory.is_none());
    let splitting = started.elapsed();
    let (kmers, temporary) = (bins.kmers(), bins.temporary_bytes());
    let to_stdout = args.output.as_os_str() == "-";
    let distinct = match args.format {
        OutputFormat::Tsv => {
            let mut writer = output_writer(&args.output)?;
            let distinct = bins.write_tsv(&mut writer)?;
            writer.flush()?;
            distinct
        }
        OutputFormat::Binary if to_stdout => {
            // The header, which holds the number of entries, is written last.
            let file = TemporaryFile::create(&directory)?;
            let mut writer = OutputFile::new(file.try_clone()?);
            let distinct = bins.write_binary(&mut writer)?;
            writer.flush()?;
            (&*file).rewind()?;
            let mut reader = BufReader::with_capacity(COPY_SIZE, &*file);
            let mut stdout = io::stdout().lock();
            io::copy(&mut reader, &mut stdout)?;
            stdout.flush()?;
            distinct
        }
        OutputFormat::Binary => {
            let mut writer = OutputFile::new(File::create(&args.output)?);
            let distinct = bins.write_binary(&mut writer)?;
            writer.flush()?;
            distinct
        }
    };
    let timings = format!(
        "splitting={:.6}s counting_and_output={:.6}s kmers={kmers} temporary_bytes={temporary}",
        splitting.as_secs_f64(),
        (started.elapsed() - splitting).as_secs_f64(),
    );
    Ok((stats, distinct, timings))
}

/// k > 32: every distinct k-mer is held in hash tables.
fn count_in_tables(args: &CountArgs) -> Counted {
    if args.memory.is_some() {
        return Err(io::Error::other("--memory supports k from 1 to 32"));
    }
    if args.min_count > 1 && args.sorted {
        return Err(io::Error::other(
            "--min-count with --sorted supports k from 1 to 32",
        ));
    }
    let counter = ParallelCounter::new(args.k, args.strand(), args.threads)
        .map_err(io::Error::other)?;
    let stats = count_files(|| counter.input(), &args.inputs, args.readers, args.progress)?;
    let (counter, phases) = counter.finish_with_stats().map_err(io::Error::other)?;
    let output_started = Instant::now();
    let filter = kbolt::CountFilter::at_least(args.min_count);
    let distinct = counter.len_filtered(filter) as u64;
    let mut writer = output_writer(&args.output)?;
    match (args.format, args.sorted) {
        (OutputFormat::Tsv, false) => counter.write_tsv_filtered(filter, &mut writer)?,
        (OutputFormat::Tsv, true) => counter.write_tsv_sorted(&mut writer)?,
        (OutputFormat::Binary, false) => counter.write_binary_filtered(filter, &mut writer)?,
        (OutputFormat::Binary, true) => counter.write_binary_sorted(&mut writer)?,
    }
    writer.flush()?;
    let timings = format!(
        "counting={:.6}s finishing={:.6}s output={:.6}s",
        phases.counting.as_secs_f64(),
        phases.finishing.as_secs_f64(),
        output_started.elapsed().as_secs_f64(),
    );
    Ok((stats, distinct, timings))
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
                eprint!("kbolt: this build uses instructions this processor lacks:");
            }
            eprint!(" {name}");
            any = true;
        }
    }
    if any {
        eprintln!(
            "\nkbolt: rebuild on this machine with RUSTFLAGS=\"-C target-cpu=native\" \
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
            eprintln!("kbolt: {error}");
            ExitCode::FAILURE
        }
    }
}
