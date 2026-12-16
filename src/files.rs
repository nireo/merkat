//! What the command and the bindings to other languages share about the files
//! they read and write, and the resources they work with. Not a public API.

use std::fs::File;
use std::io::{self, BufWriter, Seek, Write};
use std::path::{Path, PathBuf};

use crate::{
    Convert, Database, DiskCounts, Dump, Filter, Format, ReadsSummary, StrandMode, Summary, fastk_paths,
    kmc_paths, refused,
};

/// The smallest memory limit accepted: below it, fixed buffers dominate.
pub const MIN_MEMORY: u64 = 64 << 20;
const BUFFER_SIZE: usize = 64 * 1024;
/// The gzip level of outputs whose names end in '.gz'.
const GZIP_LEVEL: u32 = 4;

/// An error about the file at `path`.
pub fn about(path: &Path) -> impl Fn(io::Error) -> io::Error + '_ {
    move |error| io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}

pub fn all_cores() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

/// Three quarters of the machine's memory.
pub fn default_memory() -> u64 {
    (crate::total_memory() / 4 * 3).max(MIN_MEMORY)
}

/// Parse a byte count with an optional K, M, G or T suffix (powers of 1024).
pub fn parse_size(value: &str) -> Result<u64, String> {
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

/// The gzip level of an output: compressed if its name ends in '.gz'.
pub fn gzip_level(path: &Path) -> Option<u32> {
    let compressed = path.extension().is_some_and(|extension| extension == "gz");
    compressed.then_some(GZIP_LEVEL)
}

/// What an output is written as.
#[derive(Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum OutputFormat {
    Tsv,
    Binary,
    /// A KMC database, of two files: '.kmc_pre' and '.kmc_suf'
    Kmc,
    /// A KFF file
    Kff,
    /// A FastK table, of a stub '.ktab' and a hidden part beside it
    Fastk,
}

impl From<Format> for OutputFormat {
    fn from(format: Format) -> Self {
        match format {
            Format::Merkat => Self::Binary,
            Format::Kmc => Self::Kmc,
            Format::Kff => Self::Kff,
            Format::Fastk => Self::Fastk,
        }
    }
}

impl OutputFormat {
    pub fn parse(name: &str) -> io::Result<Self> {
        match name {
            "binary" | "merkat" => Ok(Self::Binary),
            "tsv" => Ok(Self::Tsv),
            "kmc" => Ok(Self::Kmc),
            "kff" => Ok(Self::Kff),
            "fastk" => Ok(Self::Fastk),
            _ => Err(refused("format must be 'binary', 'tsv', 'kmc', 'kff' or 'fastk'")),
        }
    }

    /// The files that an output at `path` is: two for a KMC database, named
    /// by `path` with `.kmc_pre` and `.kmc_suf` (less either extension), and
    /// two for a FastK table, its stub and its part (see [`fastk_paths`]).
    pub fn files(self, path: &Path) -> Vec<PathBuf> {
        match self {
            Self::Kmc => <[PathBuf; 2]>::from(kmc_paths(path)).into(),
            Self::Fastk => <[PathBuf; 2]>::from(fastk_paths(path, 1)).into(),
            _ => vec![path.to_owned()],
        }
    }

    /// The format of files, as merkat reads them, if it reads them.
    pub fn format(self) -> Option<Format> {
        match self {
            Self::Tsv => None,
            Self::Binary => Some(Format::Merkat),
            Self::Kmc => Some(Format::Kmc),
            Self::Kff => Some(Format::Kff),
            Self::Fastk => Some(Format::Fastk),
        }
    }

    /// Refuse k-mers of `k` bases, of that strand, if files of this format
    /// cannot hold them (see [`Format::check`]); text holds any.
    pub fn check(self, k: usize, strand: StrandMode) -> io::Result<()> {
        self.format().map_or(Ok(()), |format| format.check(k, strand))
    }

    /// Write the files of an output at `path`, each made by `create`, as
    /// `write` does: the second is for the suffixes of a KMC database, or the
    /// part of a FastK table.
    fn write<W: Write + Seek>(
        self,
        path: &Path,
        create: impl Fn(&Path) -> io::Result<W>,
        write: impl FnOnce(&mut W, Option<&mut W>) -> io::Result<Summary>,
    ) -> io::Result<Summary> {
        let files = self.files(path);
        let mut first = create(&files[0])?;
        let mut second = files.get(1).map(|path| create(path)).transpose()?;
        let summary = write(&mut first, second.as_mut())?;
        first.flush()?;
        second.map_or(Ok(()), |mut second| second.flush())?;
        Ok(summary)
    }
}

const TWO_FILES: &str = "KMC databases and FastK tables are two files";

/// Write what was counted to `path`, in files that `create` makes.
pub fn write_counts<W: Write + Seek>(
    counts: DiskCounts,
    format: OutputFormat,
    path: &Path,
    create: impl Fn(&Path) -> io::Result<W>,
) -> io::Result<Summary> {
    format.write(path, create, |writer, suffixes| match format {
        OutputFormat::Tsv => counts.write_tsv(writer),
        OutputFormat::Binary => counts.write_binary(writer),
        OutputFormat::Kmc => counts.write_kmc(writer, suffixes.expect(TWO_FILES)),
        OutputFormat::Kff => counts.write_kff(writer),
        OutputFormat::Fastk => counts.write_fastk(writer, suffixes.expect(TWO_FILES)),
    })
}

/// Write a conversion to `path`, in files that `create` makes.
pub fn write_converted<W: Write + Seek>(
    convert: &Convert,
    format: OutputFormat,
    path: &Path,
    create: impl Fn(&Path) -> io::Result<W>,
) -> io::Result<Summary> {
    format.write(path, create, |writer, suffixes| match format {
        OutputFormat::Tsv => unreachable!("`open_conversion` refuses text"),
        OutputFormat::Binary => convert.write_merkat(writer),
        OutputFormat::Kmc => convert.write_kmc(writer, suffixes.expect(TWO_FILES)),
        OutputFormat::Kff => convert.write_kff(writer),
        OutputFormat::Fastk => convert.write_fastk(writer, suffixes.expect(TWO_FILES)),
    })
}

/// Open the file at `input` to convert it to one at `output`, of the format
/// `to`, which `option` gives, or else that of its extension.
pub fn open_conversion(
    input: &Path,
    output: &Path,
    to: Option<OutputFormat>,
    option: &str,
) -> io::Result<(Convert, OutputFormat)> {
    let to = to.or_else(|| Format::of_name(output).map(OutputFormat::from));
    let to = to.ok_or_else(|| {
        refused(format!("say what to convert to with {option}, or by the output's extension"))
    })?;
    if to == OutputFormat::Tsv {
        return Err(refused(
            "a conversion is to the format 'merkat', 'kmc', 'kff' or 'fastk', not to text",
        ));
    }
    let convert = Convert::open(input).map_err(about(input))?;
    if to == convert.format().into() {
        return Err(refused("the input is of that format already"));
    }
    to.check(convert.k(), convert.strand()).map_err(about(input))?;
    Ok((convert, to))
}

/// Create the file at `path`.
pub fn create(path: &Path) -> io::Result<BufWriter<File>> {
    let file = File::create(path).map_err(about(path))?;
    Ok(BufWriter::with_capacity(BUFFER_SIZE, file))
}

/// Write the file at `path` as `write` does.
pub fn write_file<T>(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<File>) -> io::Result<T>,
) -> io::Result<T> {
    let mut writer = create(path)?;
    let written = write(&mut writer)?;
    writer.flush()?;
    Ok(written)
}

/// Refuse to write to any of the inputs, or where there is no directory.
pub fn check_output(inputs: &[PathBuf], output: &Path) -> io::Result<()> {
    if let Some(parent) = output.parent().filter(|path| !path.as_os_str().is_empty()) {
        std::fs::metadata(parent).map_err(about(parent))?;
    }
    let output = match std::fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(about(output)(error)),
    };
    let same = |input: &PathBuf| std::fs::canonicalize(input).is_ok_and(|input| input == output);
    match inputs.iter().any(same) {
        true => Err(refused("output must not be an input file")),
        false => Ok(()),
    }
}

/// Write the k-mers of `database`, which is at `input`, to `output` as text.
pub fn write_dump(database: &Database, dump: &Dump, input: &Path, output: &Path) -> io::Result<()> {
    check_output(&[input.to_owned()], output)?;
    dump.check_prefix(database.header())?;
    write_file(output, |writer| dump.write_file_tsv(database.file(), writer)).map(drop)
}

/// Refuse inputs and outputs of pairs of reads that are not in pairs.
pub fn check_pairs(inputs: &[PathBuf], first: &Path, second: &Path) -> io::Result<()> {
    if !inputs.len().is_multiple_of(2) {
        return Err(refused(
            "give the inputs in pairs, an even number of files: the first reads and the second",
        ));
    }
    if gzip_level(first) != gzip_level(second) {
        return Err(refused("compress both outputs, with names that end in '.gz', or neither"));
    }
    Ok(())
}

/// Write the reads of `inputs` that `filter` keeps by the database at
/// `database` to `first`, or if there is a `second`, those of pairs to both.
pub fn write_reads(
    filter: Filter<'_>,
    database: &Path,
    inputs: &[PathBuf],
    first: &Path,
    second: Option<&Path>,
) -> io::Result<ReadsSummary> {
    let all = [inputs, &[database.to_owned()]].concat();
    check_output(&all, first)?;
    let filter = filter.gzip(gzip_level(first));
    let Some(second) = second else {
        return write_file(first, |writer| filter.write(inputs, writer));
    };
    check_output(&all, second)?;
    check_pairs(inputs, first, second)?;
    if first == second {
        return Err(refused("the two outputs must differ"));
    }
    let pairs: Vec<_> = inputs.chunks(2).map(|pair| (&pair[0], &pair[1])).collect();
    write_file(first, |first| {
        write_file(second, |second| filter.write_pairs(&pairs, first, second))
    })
}
