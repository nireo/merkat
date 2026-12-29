//! What the command and the bindings to other languages share about the files
//! they read and write, and the resources they work with. Not a public API.

use std::fs::File;
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use crate::{bgzf, cram};
use crate::pargz::read_full_at;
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
#[derive(Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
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
            "tsv" => Ok(Self::Tsv),
            "binary" | "merkat" => Ok(Self::Binary),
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

    /// What to say if some of the counts written were too large for this format
    /// and were capped. KFF has room for all that are `converted`, whose
    /// largest is known before any is written.
    pub fn capped(self, summary: &Summary, converted: bool) -> Option<String> {
        let (files, most) = match self {
            Self::Kmc => ("KMC databases", u32::MAX.into()),
            Self::Kff if !converted => ("KFF files", u32::MAX.into()),
            Self::Fastk => ("FastK tables", 32_767),
            Self::Tsv | Self::Binary | Self::Kff => return None,
        };
        let larger = summary.histogram.filtered(summary.filter);
        let larger: u64 = larger.rows().iter().filter(|row| row.0 > most).map(|row| row.1).sum();
        let all = summary.entries;
        (larger > 0).then(|| {
            format!("{files} hold counts of up to {most}: {larger} of {all} k-mers had larger ones, written as that")
        })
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

/// An output that is created when something is written to it, or all of it has
/// been: errors found before that leave what is there untouched.
pub struct Lazy<W> {
    path: PathBuf,
    create: fn(&Path) -> io::Result<W>,
    writer: Option<W>,
}

impl<W> Lazy<W> {
    /// An output at `path` that `create` makes.
    pub fn new(path: &Path, create: fn(&Path) -> io::Result<W>) -> Self {
        Self { path: path.to_owned(), create, writer: None }
    }

    fn open(&mut self) -> io::Result<&mut W> {
        if self.writer.is_none() {
            self.writer = Some((self.create)(&self.path)?);
        }
        Ok(self.writer.as_mut().expect("it has just been opened"))
    }
}

impl<W: Write> Write for Lazy<W> {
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

impl<W: Seek> Seek for Lazy<W> {
    fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
        self.open()?.seek(position)
    }
}

/// The file at `path`, to be written.
pub fn create(path: &Path) -> io::Result<Lazy<BufWriter<File>>> {
    Ok(Lazy::new(path, |path| {
        let file = File::create(path).map_err(about(path))?;
        Ok(BufWriter::with_capacity(BUFFER_SIZE, file))
    }))
}

/// Write the file at `path` as `write` does.
pub fn write_file<T>(
    path: &Path,
    write: impl FnOnce(&mut Lazy<BufWriter<File>>) -> io::Result<T>,
) -> io::Result<T> {
    let mut writer = create(path)?;
    let written = write(&mut writer)?;
    writer.flush()?;
    Ok(written)
}

/// Whether the file at `path` is BGZF, as BAM files are, or CRAM, but does not
/// end with the empty block or container that such files do. It was probably cut
/// short then, which nothing else says if that was between two of them. What is no regular file,
/// such as a pipe, is not looked at, and where another reads is left as it is.
pub fn lacks_end(path: &Path) -> io::Result<bool> {
    if !std::fs::metadata(path)?.is_file() {
        return Ok(false);
    }
    let file = File::open(path)?;
    let mut start = [0; bgzf::HEADER];
    let read = read_full_at(&file, &mut start, 0)?;
    let length = file.metadata()?.len();
    let last = |end: &mut [u8]| read_full_at(&file, end, length.saturating_sub(end.len() as u64));
    if start.starts_with(&cram::MAGIC) {
        let mut end = cram::END;
        last(&mut end)?;
        return Ok(end != cram::END);
    }
    if read < start.len() || bgzf::member_length(&start).is_none() {
        return Ok(false);
    }
    let mut end = [0; bgzf::EMPTY];
    last(&mut end)?;
    Ok(!bgzf::is_empty_member(&end))
}

/// Whether a file that is there has both names.
fn same_file(a: &Path, b: &Path) -> bool {
    #[cfg(unix)]
    let of = |path: &Path| {
        use std::os::unix::fs::MetadataExt;
        std::fs::metadata(path).map(|file| (file.dev(), file.ino()))
    };
    #[cfg(not(unix))]
    let of = |path: &Path| std::fs::canonicalize(path);
    of(a).is_ok_and(|file| of(b).is_ok_and(|other| other == file))
}

/// [`check_outputs`] of one.
pub fn check_output(inputs: &[PathBuf], output: &Path) -> io::Result<()> {
    check_outputs(inputs, &[output])
}

/// Refuse to write to any of the inputs, to one file twice, or where there is
/// no directory.
pub fn check_outputs(inputs: &[PathBuf], outputs: &[&Path]) -> io::Result<()> {
    let twice = || Err(refused("outputs must not be the same file"));
    let mut names = Vec::new();
    for (index, output) in outputs.iter().enumerate() {
        match std::fs::metadata(output) {
            Ok(file) if file.is_dir() => {
                return Err(about(output)(io::ErrorKind::IsADirectory.into()));
            }
            // A device, which may repeat.
            Ok(file) if !file.is_file() => {}
            Ok(_) => {
                if outputs[..index].iter().any(|other| same_file(other, output)) {
                    return twice();
                }
                if inputs.iter().any(|input| same_file(input, output)) {
                    return Err(refused("output must not be an input file"));
                }
            }
            // It is created only if it is named, so that its name in its
            // directory tells it from others.
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                let parent = output.parent().filter(|path| !path.as_os_str().is_empty());
                let parent = parent.unwrap_or(Path::new("."));
                let directory = std::fs::canonicalize(parent).map_err(about(parent))?;
                let name = directory.join(output.file_name().unwrap_or_default());
                if names.contains(&name) {
                    return twice();
                }
                names.push(name);
            }
            Err(error) => return Err(about(output)(error)),
        }
    }
    Ok(())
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::TempDir;

    #[test]
    fn bgzf_files_without_their_last_block_are_known() {
        let directory = TempDir::new();
        let whole = bgzf::tests::bgzip(b">a\nACGT\n>b\nACGT\n", 9, 6);
        let gzip = crate::testing::gzip(b">a\nACGT\n", 6);
        let cut = whole.len() - bgzf::EMPTY;
        for (bytes, lacks) in [
            (&whole[..], false),
            (&whole[..cut], true),
            (&whole[..cut - 1], true),
            (&whole[..bgzf::HEADER], true),
            (&whole[cut..], false),
            (&gzip, false),
            (b">a\nACGT\n", false),
            (b"", false),
        ] {
            let path = directory.file("file", bytes);
            assert_eq!(lacks_end(&path).unwrap(), lacks, "{bytes:?}");
        }
        assert!(!lacks_end(&directory.join("")).unwrap());
    }

    #[test]
    fn outputs_are_made_once_something_is_written() {
        let directory = TempDir::new();
        let path = directory.file("output", b"keep me");
        let failed = write_file(&path, |_| Err::<(), _>(io::Error::other("no such k-mer")));
        assert!(failed.is_err());
        assert_eq!(std::fs::read(&path).unwrap(), b"keep me");
        write_file(&path, |file| file.write_all(b"new")).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"new");
        write_file(&path, |_| Ok(())).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"");
    }
}
