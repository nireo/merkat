//! Converting databases to and from KMC's databases and KFF files.
//!
//! A conversion reads its input in chunks of k-mers with their counts, on all
//! threads at once, the k-mers as numbers of one or more words (`words`), and
//! writes:
//!
//! - a merkat database, of k-mers sorted by value: a bin at a time, in memory
//!   or with a temporary file (`crate::sorted`), as `merkat dump --sorted`
//!   sorts k-mers;
//! - a KMC database, of k-mers sorted the same way by themselves;
//! - a KFF file, of a section for every chunk, sorted by itself, which is all
//!   that KMC needs of a KFF file.

mod counted;
mod kff;
mod kmc;
#[cfg(test)]
mod tests;
mod words;

pub(crate) use kff::{KffFile, Sections};
pub(crate) use kmc::KmcWriter;

use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::block::SLACK;
use crate::database::{
    Binning, DatabaseHeader, DatabaseWriter, Decoded, Group, Keys, PART_HEADER, PartHeader,
    Positioned, Records, Section, SectionWriter, Summary, invalid,
};
use crate::histogram::{Tallies, Tally};
use crate::sink::{Output, write_ordered};
use crate::sorted::{Batch, LongBatch, LongSorter, Sorted, Sorter};
use crate::{CountFilter, Database, StrandMode};
use words::{LongKeys, words_of};

/// The kinds of files of k-mers that are converted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// A merkat database.
    Merkat,
    /// A KMC database: two files, `.kmc_pre` and `.kmc_suf`.
    Kmc,
    /// A KFF file.
    Kff,
}

impl Format {
    /// The format of a file, by its first bytes. A KMC database may be named
    /// by either of its files or by what their names start with.
    pub fn of(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let file = match File::open(path) {
            Ok(file) => file,
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                return match kmc_paths(path).0.exists() {
                    true => Ok(Self::Kmc),
                    false => Err(error),
                };
            }
            Err(error) => return Err(error),
        };
        let mut start = Vec::with_capacity(8);
        file.take(8).read_to_end(&mut start)?;
        match start.as_slice() {
            [b'M', b'E', b'R', b'K', b'A', b'T', ..] => Ok(Self::Merkat),
            [b'K', b'F', b'F', ..] => Ok(Self::Kff),
            [b'K', b'M', b'C', b'P' | b'S', ..] => Ok(Self::Kmc),
            _ => Err(invalid("not a merkat database, KMC database or KFF file")),
        }
    }

    /// The format that the extension of a name says, if it says one.
    pub fn of_name(path: impl AsRef<Path>) -> Option<Self> {
        match path.as_ref().extension()?.to_str()? {
            "merkat" => Some(Self::Merkat),
            "kmc_pre" | "kmc_suf" => Some(Self::Kmc),
            "kff" => Some(Self::Kff),
            _ => None,
        }
    }

    /// Refuse k-mers of `k` bases if files of this format cannot hold them:
    /// KMC holds up to 256.
    pub fn check_k(self, k: usize) -> io::Result<()> {
        match self {
            Self::Kmc if k > kmc::MAX_K => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "KMC holds k-mers of up to 256 bases",
            )),
            _ => Ok(()),
        }
    }
}

/// The files of the KMC database that `path` names: itself less the extension
/// of one, with `.kmc_pre` and with `.kmc_suf`.
pub fn kmc_paths(path: impl AsRef<Path>) -> (PathBuf, PathBuf) {
    let path = path.as_ref();
    let stem = match path.extension().and_then(|extension| extension.to_str()) {
        Some("kmc_pre" | "kmc_suf") => path.with_extension(""),
        _ => path.to_owned(),
    };
    let named = |extension: &str| {
        let mut name = stem.clone().into_os_string();
        name.push(extension);
        PathBuf::from(name)
    };
    (named(".kmc_pre"), named(".kmc_suf"))
}

/// Converts a merkat database, KMC database or KFF file into another of
/// those, on several threads, with k-mers whose counts match a filter.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use std::fs::File;
/// use std::io::BufWriter;
/// use merkat::Convert;
/// let convert = Convert::open("counts")?; // counts.kmc_pre and counts.kmc_suf
/// convert.write_merkat(BufWriter::new(File::create("counts.merkat")?))?;
/// # Ok(())
/// # }
/// ```
pub struct Convert {
    source: Box<dyn Source>,
    format: Format,
    threads: usize,
    memory: u64,
    directory: PathBuf,
    filter: CountFilter,
}

impl Convert {
    /// Open a file to convert, of a format found from its first bytes (see
    /// [`Format::of`]). Little of it is read until it is written as another.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let format = Format::of(path)?;
        let source: Box<dyn Source> = match format {
            Format::Merkat => Box::new(Merkat::new(Database::open(path)?)),
            Format::Kmc => {
                let (prefixes, suffixes) = kmc_paths(path);
                Box::new(kmc::Kmc::open(&prefixes, &suffixes)?)
            }
            Format::Kff => Box::new(kff::Kff::open(path)?),
        };
        Ok(Self {
            source,
            format,
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            memory: crate::total_memory() / 4 * 3,
            directory: std::env::temp_dir(),
            filter: CountFilter::default(),
        })
    }

    /// The format of what is converted.
    pub fn format(&self) -> Format {
        self.format
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.source.about().k
    }

    /// Whether the k-mers are canonical (a k-mer and its reverse complement
    /// are one) or of one strand.
    pub fn strand(&self) -> StrandMode {
        self.source.about().strand
    }

    /// Work on up to `threads` threads, at least one [default: all cores].
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    /// The bytes of memory to sort in [default: three quarters of the
    /// machine's]. What does not fit waits in a temporary file, of 8 bytes
    /// a k-mer for k <= 32, and more for longer k-mers.
    pub fn memory(mut self, memory: u64) -> Self {
        self.memory = memory;
        self
    }

    /// Where temporary files go, rather than where the system has them.
    pub fn directory(mut self, directory: impl Into<PathBuf>) -> Self {
        self.directory = directory.into();
        self
    }

    /// Write only k-mers whose counts match `filter`. The histogram of the
    /// summary has all.
    pub fn filter(mut self, filter: CountFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Write a merkat database, and return its summary. Does not flush;
    /// failures may leave partial output.
    pub fn write_merkat(&self, mut writer: impl Write) -> io::Result<Summary> {
        let about = self.source.about();
        let header = DatabaseHeader {
            k: about.k,
            strand: about.strand,
            binning: Binning::Value,
            bins: 1,
        };
        match header.keys() {
            Keys::Packed => self.packed_database(about, header, &mut writer),
            _ => self.long_database(about, header, &mut writer),
        }
    }

    /// Write a KMC database, of the first version, to its two files: that of
    /// prefixes (`.kmc_pre`) and that of suffixes (`.kmc_suf`). Counts above
    /// 4294967295, which KMC does not hold, are written as that. Does not
    /// flush; failures may leave partial output.
    pub fn write_kmc(&self, mut prefixes: impl Write, mut suffixes: impl Write) -> io::Result<Summary> {
        kmc::write(self, &mut prefixes, &mut suffixes)
    }

    /// Write a KFF file. Does not flush; failures may leave partial output.
    pub fn write_kff(&self, mut writer: impl Write) -> io::Result<Summary> {
        kff::write(self, &mut writer)
    }

    /// Whether `records` records of `bytes` each are sorted in memory: if they
    /// fit half of it, twice over.
    fn in_memory(&self, records: u64, bytes: u64) -> bool {
        records.saturating_mul(2 * bytes) <= self.memory / 2
    }

    /// A sorter of `records` records of keys of `bits` bits, for k <= 32.
    fn sorter(&self, bits: u32, records: u64) -> io::Result<Sorter> {
        if self.in_memory(records, 8) {
            Ok(Sorter::in_memory(bits, records))
        } else {
            Sorter::on_disk(bits, records, self.memory, self.threads, &self.directory)
        }
    }

    /// A sorter of `records` records of `width` words, of which the first has
    /// `first_bits`, for longer k.
    fn long_sorter(&self, width: usize, first_bits: u32, records: u64) -> io::Result<LongSorter> {
        if self.in_memory(records, 8 * width as u64) {
            Ok(LongSorter::in_memory(width, first_bits, records))
        } else {
            let (memory, threads) = (self.memory, self.threads);
            LongSorter::on_disk(width, first_bits, records, memory, threads, &self.directory)
        }
    }

    /// Sort the k-mers of k <= 32 by `key` with `sorter`, and write each
    /// bucket, in order, as `encode` makes of its pieces. Returns the summary
    /// of the k-mers.
    fn sort_packed(
        &self,
        sorter: Sorter,
        key: impl Fn(u64) -> u64 + Sync,
        writer: &mut dyn Write,
        encode: impl Fn(&mut Pieces<'_, '_>, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<Summary> {
        let source = &*self.source;
        let batches = each_chunk(source, self.threads, Batch::default, |batch, chunk| {
            let records = chunk.keys.iter().zip(&chunk.counts);
            records
                .into_iter()
                .try_for_each(|(&kmer, &count)| sorter.push(batch, key(kmer), count))
        })?;
        for mut batch in batches {
            sorter.flush(&mut batch)?;
        }
        let tallies = Tallies::default();
        let pool = Mutex::new(Vec::new());
        sorter.write(self.threads, writer, |entries, output| {
            let mut records: Records = pool.lock().map_err(poisoned)?.pop().unwrap_or_default();
            let mut tally = tallies.take();
            let mut pieces = Pieces {
                entries,
                last: None,
                records: &mut records,
                tally: &mut tally,
                filter: self.filter,
            };
            let result = encode(&mut pieces, output);
            tallies.put(tally);
            pool.lock().map_err(poisoned)?.push(records);
            result
        })?;
        Ok(Summary::of(tallies.finish(), self.filter))
    }

    /// Sort the k-mers of k > 32 with `sorter`, as the records that `record`
    /// makes of their words, all but the count, with bytes to work in. Write
    /// each bucket, in order, as `encode` makes of its number and the records
    /// whose counts match the filter, of which those of the same key are made
    /// one. Returns the summary of those.
    fn sort_long(
        &self,
        sorter: LongSorter,
        record: impl Fn(&[u64], &mut [u64], &mut Vec<u8>) + Sync,
        writer: &mut dyn Write,
        encode: impl Fn(usize, &[u64], &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<Summary> {
        let (source, sorter) = (&*self.source, &sorter);
        let n = words_of(source.about().k);
        let width = sorter.width();
        let state = || (LongBatch::default(), vec![0; width], Vec::new());
        let batches = each_chunk(source, self.threads, state, |(batch, buffer, bytes), chunk| {
            for (words, &count) in chunk.keys.chunks_exact(n).zip(&chunk.counts) {
                record(words, &mut buffer[..width - 1], bytes);
                buffer[width - 1] = count;
                sorter.push(batch, buffer)?;
            }
            Ok(())
        })?;
        for (mut batch, ..) in batches {
            sorter.flush(&mut batch)?;
        }
        let tallies = Tallies::default();
        sorter.write(self.threads, writer, |bucket, records, output| {
            let mut tally = tallies.take();
            for record in records.chunks_exact(width) {
                tally.add(record[width - 1], 1);
            }
            tallies.put(tally);
            let kept = keep_records(records, width, self.filter);
            encode(bucket, &records[..kept * width], output)
        })?;
        Ok(Summary::of(tallies.finish(), self.filter))
    }

    /// Leave out the records whose counts do not match the filter.
    /// A database of k <= 32: k-mers are sorted by value, and each bucket of the
    /// sorter is a bin.
    fn packed_database(
        &self,
        about: About,
        header: DatabaseHeader,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let (bits, mixer) = (header.value_bits(), header.mixer());
        let sorter = self.sorter(bits, about.kmers)?;
        let header = DatabaseHeader {
            bins: sorter.buckets() as u32,
            ..header
        };
        let mut database = DatabaseWriter::new(writer, header)?;
        let bin_bits = header.bin_bits();
        let mix = |key| mixer.mix(key);
        let summary = self.sort_packed(sorter, mix, &mut database, |pieces, output| {
            let Some(records) = pieces.next() else {
                return Ok(());
            };
            let bin = records.values[0].checked_shr(bin_bits).unwrap_or(0) as u32;
            let mut sections = SectionWriter::new(Group::of_bin(&header, bin), None);
            sections.add(&records.values, &records.counts, &[], output)?;
            while let Some(records) = pieces.next() {
                sections.add(&records.values, &records.counts, &[], output)?;
            }
            sections.finish(output).map(drop)
        })?;
        database.finish(&summary)?;
        Ok(summary)
    }

    /// A database of longer k: k-mers are sorted by value, and then what their
    /// keys have beside it, and each bucket of the sorter is a bin.
    fn long_database(
        &self,
        about: About,
        header: DatabaseHeader,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let keys = LongKeys::new(about.k, header.keys(), header.extra());
        let width = 2 + keys.extra_words();
        let sorter = self.long_sorter(width, 64, about.kmers)?;
        let header = DatabaseHeader {
            bins: 1 << sorter.bucket_bits(),
            ..header
        };
        let mut database = DatabaseWriter::new(writer, header)?;
        let pool = Mutex::new(Vec::new());
        let record = |words: &[u64], record: &mut [u64], bytes: &mut Vec<u8>| {
            keys.record(words, record, bytes);
        };
        let summary = self.sort_long(sorter, record, &mut database, |bin, records, output| {
            if records.is_empty() {
                return Ok(());
            }
            let mut part: Records = pool.lock().map_err(poisoned)?.pop().unwrap_or_default();
            part.clear();
            for record in records.chunks_exact(width) {
                part.values.push(record[0]);
                part.counts.push(record[width - 1]);
                keys.push_extra(&record[..width - 1], &mut part.extra);
            }
            let mut sections = SectionWriter::new(Group::of_bin(&header, bin as u32), None);
            let result = sections
                .add(&part.values, &part.counts, &part.extra, output)
                .and_then(|()| sections.finish(output).map(drop));
            pool.lock().map_err(poisoned)?.push(part);
            result
        })?;
        database.finish(&summary)?;
        Ok(summary)
    }
}

/// Keep the records of `width` words whose counts, their last words, match
/// `filter`, and return how many there are.
fn keep_records(records: &mut [u64], width: usize, filter: CountFilter) -> usize {
    let total = records.len() / width;
    if filter.is_all() {
        return total;
    }
    let mut kept = 0;
    for index in 0..total {
        if filter.matches(records[index * width + width - 1]) {
            if kept != index {
                records.copy_within(index * width..(index + 1) * width, kept * width);
            }
            kept += 1;
        }
    }
    kept
}

fn poisoned<T>(_: T) -> io::Error {
    io::Error::other("a conversion thread failed")
}

/// What a source of k-mers holds.
#[derive(Clone, Copy, Debug)]
struct About {
    k: usize,
    strand: StrandMode,
    /// How many k-mers there are, at most.
    kmers: u64,
    /// The largest count there may be.
    most: u64,
    /// Whether no k-mer comes twice, and whether those of every chunk come in
    /// order.
    unique: bool,
    ordered: bool,
}

/// A file of k-mers, read in chunks that do not depend on each other.
trait Source: Send + Sync {
    fn about(&self) -> About;

    fn chunks(&self) -> usize;

    /// Make `chunk` the k-mers of the chunk with that number.
    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()>;
}

/// K-mers and their counts.
#[derive(Default)]
struct Chunk {
    /// The k-mers, as numbers of [`words_of`] words each (see `words`).
    keys: Vec<u64>,
    counts: Vec<u64>,
    /// What a source reads with, and what a writer sorts in.
    bytes: Vec<u8>,
    records: Vec<u64>,
    decoded: Option<Box<Decoded>>,
}

impl Chunk {
    fn clear(&mut self) {
        self.keys.clear();
        self.counts.clear();
    }
}

/// Read every chunk of `source` on up to `threads` threads, each visiting the
/// chunks it reads with a state of its own, and return the states.
fn each_chunk<T: Send>(
    source: &dyn Source,
    threads: usize,
    state: impl Fn() -> T + Sync,
    visit: impl Fn(&mut T, &Chunk) -> io::Result<()> + Sync,
) -> io::Result<Vec<T>> {
    let chunks = source.chunks();
    let next = AtomicUsize::new(0);
    let (state, visit, next) = (&state, &visit, &next);
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads.min(chunks).max(1))
            .map(|_| {
                scope.spawn(move || -> io::Result<T> {
                    let (mut own, mut chunk) = (state(), Chunk::default());
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        if index >= chunks {
                            return Ok(own);
                        }
                        let read = source.read(index, &mut chunk);
                        if let Err(error) = read.and_then(|()| visit(&mut own, &chunk)) {
                            // Others stop at their next chunk.
                            next.store(chunks, Ordering::Relaxed);
                            return Err(error);
                        }
                    }
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|worker| worker.join().map_err(poisoned)?)
            .collect()
    })
}

/// Write what `encode` makes of every chunk of `source`, in their order, on up
/// to `threads` threads.
fn write_chunks(
    source: &dyn Source,
    threads: usize,
    writer: &mut dyn Write,
    encode: impl Fn(usize, &mut Chunk, &mut Output<'_>) -> io::Result<()> + Sync,
) -> io::Result<()> {
    let pool = Mutex::new(Vec::new());
    write_ordered(threads, source.chunks(), writer, |index, output| {
        let mut chunk = pool.lock().map_err(poisoned)?.pop().unwrap_or_default();
        let read = source.read(index, &mut chunk);
        let result = read.and_then(|()| encode(index, &mut chunk, output));
        pool.lock().map_err(poisoned)?.push(chunk);
        result
    })
}

/// A merkat database, read a section at a time.
struct Merkat {
    database: Database,
    /// The sections that have records.
    sections: Vec<usize>,
    /// How keys of k > 32 are made of their values.
    keys: Option<LongKeys>,
}

impl Merkat {
    fn new(database: Database) -> Self {
        let sections = (0..database.sections())
            .filter(|&index| database.section(index).1 > 0)
            .collect();
        let header = database.header();
        let keys = (header.keys() != Keys::Packed)
            .then(|| LongKeys::new(header.k, header.keys(), header.extra()));
        Self {
            database,
            sections,
            keys,
        }
    }
}

impl Source for Merkat {
    fn about(&self) -> About {
        let (header, summary) = (self.database.header(), self.database.summary());
        About {
            k: header.k,
            strand: header.strand,
            kmers: summary.entries,
            most: summary.histogram.filtered(summary.filter).max_count(),
            unique: true,
            ordered: false,
        }
    }

    fn chunks(&self) -> usize {
        self.sections.len()
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        chunk.clear();
        let header = self.database.header();
        let (at, bytes) = self.database.section(self.sections[index]);
        let length = PART_HEADER + bytes as usize;
        if chunk.bytes.len() < length + SLACK {
            chunk.bytes.resize(length + SLACK, 0);
        }
        let start = at.checked_sub(PART_HEADER as u64).ok_or_else(|| invalid("damaged database"))?;
        Positioned::read_exact_at(self.database.file(), &mut chunk.bytes[..length], start)?;
        let part = PartHeader::read(chunk.bytes[..PART_HEADER].try_into().unwrap())?;
        part.check(&chunk.bytes[PART_HEADER..length])?;
        let mut section = Section::new(&header, part, &chunk.bytes[PART_HEADER..])?;
        let decoded = chunk.decoded.get_or_insert_with(Decoded::new);
        let (size, mixer) = (header.extra(), header.mixer());
        while let Some((block, base)) = section.next()? {
            let n = decoded.decode(&block, base)?;
            chunk.counts.extend_from_slice(&decoded.counts[..n]);
            let values = &decoded.values[..n];
            match &self.keys {
                None => chunk.keys.extend(values.iter().map(|&value| mixer.unmix(value))),
                Some(keys) => {
                    for (&value, extra) in values.iter().zip(block.extra().chunks_exact(size)) {
                        keys.push_words(value, extra, &mut chunk.keys);
                    }
                }
            }
        }
        Ok(())
    }
}

/// Records of a bucket of k <= 32 are read a piece of up to this many at a
/// time; in tests, few, so that k-mers of one key and filters meet the ends
/// of pieces.
const PIECE: usize = if cfg!(test) { 3 } else { 1 << 14 };

/// The k-mers of a sorted bucket of k <= 32, a piece at a time: so that no
/// bucket, which may be several times the size of others, is copied whole.
/// Those of one key are made one, and the counts of all are tallied, but only
/// those that match the filter are read.
pub(crate) struct Pieces<'a, 'b> {
    entries: Sorted<'a>,
    /// The last k-mer of the bucket so far, to which another of it is added.
    last: Option<(u64, u64)>,
    records: &'b mut Records,
    tally: &'b mut Tally,
    filter: CountFilter,
}

impl Pieces<'_, '_> {
    /// The next piece, of at least one k-mer, unless the bucket has no more.
    pub(crate) fn next(&mut self) -> Option<&Records> {
        loop {
            let records = &mut *self.records;
            records.clear();
            let mut ended = true;
            for (key, count) in self.entries.by_ref() {
                match &mut self.last {
                    Some((last, sum)) if *last == key => *sum = sum.saturating_add(count),
                    last => {
                        if let Some((key, count)) = last.replace((key, count)) {
                            records.values.push(key);
                            records.counts.push(count);
                            if records.len() == PIECE {
                                ended = false;
                                break;
                            }
                        }
                    }
                }
            }
            if ended {
                let (key, count) = self.last.take()?;
                records.values.push(key);
                records.counts.push(count);
            }
            self.tally.add_all(&records.counts);
            if !self.filter.is_all() {
                let mut kept = 0;
                for index in 0..records.len() {
                    let count = records.counts[index];
                    if self.filter.matches(count) {
                        records.values[kept] = records.values[index];
                        records.counts[kept] = count;
                        kept += 1;
                    }
                }
                records.values.truncate(kept);
                records.counts.truncate(kept);
            }
            if !records.values.is_empty() {
                return Some(&*self.records);
            }
        }
    }
}

/// Bytes that hold numbers up to `most`, at least one.
fn bytes_for(most: u64) -> usize {
    (u64::BITS - most.leading_zeros()).div_ceil(8).max(1) as usize
}
