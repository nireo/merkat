//! Count matrices of databases, one for each sample: for every k-mer that
//! enough samples have, a row of its count in each ([`Matrix`]).
//!
//! The databases are read as set operations read them (`crate::setops`): bin
//! by bin, on several threads, a range of values at a time, and none is
//! loaded. The records of the samples in a range are merged into rows either
//! by taking the least of their next keys over and over, or in buckets by
//! their values, whichever takes fewer steps for rows of as many records as
//! those of the range before ([`Merge`]). Rows are in the order of the
//! values, which is the same for all databases of the same k.
//!
//! `counted` makes the same matrices of sequences, with no databases.

use std::io::{self, Seek, SeekFrom, Write};
use std::marker::PhantomData;

use crate::histogram::Pool;
use crate::database::{Decoded, Keys, Records, unpack_bases};
use crate::setops::{Plan, Sorting};
use crate::sink::{MAX_CELL, Output, push_cell, write_ordered_sized};
use crate::table::Mixer;
use crate::table_wide::{HighKey, unmix_lo};
use crate::{Database, decode_packed32, refused, invalid};

/// Which rows a matrix has, and what is written of them.
#[derive(Clone, Copy, Debug)]
struct Choices {
    limits: Limits,
    presence: bool,
    packed: bool,
}

impl Default for Choices {
    fn default() -> Self {
        Self {
            limits: Limits {
                min_count: 1,
                least: 1,
                most: usize::MAX,
            },
            presence: false,
            packed: false,
        }
    }
}

/// The methods of a matrix that make its [`Choices`].
macro_rules! choices {
    () => {
        /// A sample has a k-mer if its count is at least this [default: 1].
        pub fn min_count(mut self, count: u64) -> Self {
            self.choices.limits.min_count = count.max(1);
            self
        }

        /// Rows are of k-mers that at least this many samples have, at least
        /// one [default: 1].
        pub fn min_samples(mut self, samples: usize) -> Self {
            self.choices.limits.least = samples.max(1);
            self
        }

        /// Rows are of k-mers that at most this many samples have [default:
        /// all].
        pub fn max_samples(mut self, samples: usize) -> Self {
            self.choices.limits.most = samples;
            self
        }

        /// Cells say only whether a sample has a k-mer: 1 or 0 [default:
        /// false].
        pub fn presence(mut self, presence: bool) -> Self {
            self.choices.presence = presence;
            self
        }

        /// In binary, k-mers of up to 32 bases are their keys, of 8 bytes,
        /// rather than their bases (see [`MatrixLayout::packed`]) [default:
        /// false].
        pub fn packed(mut self, packed: bool) -> Self {
            self.choices.packed = packed;
            self
        }
    };
}

mod counted;

pub use counted::{MatrixCounter, MatrixCounts};

/// A count matrix of databases, one for each sample: a row for every k-mer
/// that enough of them have, with its count in each, in one pass over the
/// databases, on several threads, none of which is loaded.
///
/// A sample has a k-mer if its count is at least [`Self::min_count`]; its
/// cell is zero otherwise. Rows are those of k-mers that from
/// [`Self::min_samples`] to [`Self::max_samples`] samples have, in an order
/// that is the same for all databases of the same k, but not sorted.
///
/// The databases must have the same k, and both or neither canonical k-mers.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::{Database, Matrix};
/// let (a, b) = (Database::open("a.merkat")?, Database::open("b.merkat")?);
/// let out = std::fs::File::create("matrix.tsv")?;
/// let summary = Matrix::new()
///     .sample("a", &a)?
///     .sample("b", &b)?
///     .min_count(2)
///     .write_tsv(std::io::BufWriter::new(out))?;
/// println!("{} k-mers, {} rows", summary.kmers, summary.rows);
/// # Ok(())
/// # }
/// ```
#[derive(Clone)]
pub struct Matrix<'a> {
    names: Vec<String>,
    inputs: Vec<&'a Database>,
    threads: usize,
    choices: Choices,
}

impl std::fmt::Debug for Matrix<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Matrix")
            .field("names", &self.names)
            .field("threads", &self.threads)
            .field("choices", &self.choices)
            .finish_non_exhaustive()
    }
}

/// What a count matrix has.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MatrixSummary {
    /// Rows: the k-mers that enough samples have.
    pub rows: u64,
    /// Distinct k-mers of all samples together, in rows or not.
    pub kmers: u64,
}

/// How [`Matrix::write_rows`] and [`Matrix::write_npy`] store a row: the
/// k-mer, then a cell for every sample, with nothing between them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MatrixLayout {
    /// k of the k-mers.
    pub k: usize,
    /// Samples, which are columns.
    pub samples: usize,
    /// Whether k-mers are their keys, of 8 bytes, little-endian: the base-4
    /// numbers of their bases (A = 0, C = 1, G = 2, T = 3), the first most
    /// significant, as [`Database::get_packed`] takes them. Only k-mers of up
    /// to 32 bases may be; others are their bases in ASCII.
    pub packed: bool,
    /// Bytes of the k-mer: 8 if it is packed, else k.
    pub kmer_bytes: usize,
    /// Bytes of a count, little-endian: 1, 2, 4 or 8, as few as hold the
    /// largest count of any sample. Zero if cells say only whether a sample
    /// has a k-mer: then they are bits, eight a byte, the first sample in
    /// the highest bit of the first byte (as `numpy.packbits` has them).
    pub count_bytes: usize,
}

impl MatrixLayout {
    /// Bytes of the cells of a row.
    pub fn cells_bytes(&self) -> usize {
        match self.count_bytes {
            0 => self.samples.div_ceil(8),
            bytes => bytes * self.samples,
        }
    }

    /// Bytes of a row.
    pub fn row_bytes(&self) -> usize {
        self.kmer_bytes + self.cells_bytes()
    }

    /// The NumPy description of a row: a structured dtype with fields `kmer`
    /// and `counts`, or `presence` for bits.
    pub fn numpy_descr(&self) -> String {
        let kmer = match self.packed {
            true => "'<u8'".to_owned(),
            false => format!("'|S{}'", self.k),
        };
        let cells = match self.count_bytes {
            0 => format!("('presence', '|u1', ({},))", self.cells_bytes()),
            1 => format!("('counts', '|u1', ({},))", self.samples),
            bytes => format!("('counts', '<u{bytes}', ({},))", self.samples),
        };
        format!("[('kmer', {kmer}), {cells}]")
    }

    /// The header of a `.npy` file of `rows` rows (format version 1.0). It
    /// has room for the most rows there may be, so that one with the number
    /// of rows, which is known at the end, can be written over one written
    /// first.
    pub fn npy_header(&self, rows: u64) -> Vec<u8> {
        npy_header(&self.numpy_descr(), rows)
    }
}

impl Default for Matrix<'_> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> Matrix<'a> {
    /// A matrix of no samples yet.
    pub fn new() -> Self {
        Self {
            names: Vec::new(),
            inputs: Vec::new(),
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            choices: Choices::default(),
        }
    }

    /// Add a sample, the next column, named `name`, which is all that the
    /// header of TSV says of it: it may have no tab or line break, and no
    /// other sample may have it.
    pub fn sample(mut self, name: impl Into<String>, database: &'a Database) -> io::Result<Self> {
        add_name(&mut self.names, name.into())?;
        self.inputs.push(database);
        Ok(self)
    }

    /// The names of the samples, in order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Work on up to `threads` threads, at least one [default: all cores].
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    choices!();

    /// How rows are stored in binary.
    pub fn layout(&self) -> io::Result<MatrixLayout> {
        self.plan().map(|plan| self.layout_of(&plan))
    }

    /// Write the matrix as TSV: a header of `kmer` and the names of the
    /// samples, then for every row its k-mer and its cells. Does not flush;
    /// failures may leave partial output.
    pub fn write_tsv(&self, mut writer: impl Write) -> io::Result<MatrixSummary> {
        let plan = self.plan()?;
        writer.write_all(&tsv_header(&self.names))?;
        self.run(&plan, None, &mut writer)
    }

    /// Write the rows of the matrix in binary, as [`Self::layout`] says, and
    /// nothing else. Does not flush; failures may leave partial output.
    pub fn write_rows(&self, mut writer: impl Write) -> io::Result<MatrixSummary> {
        let plan = self.plan()?;
        let layout = self.layout_of(&plan);
        self.run(&plan, Some(layout), &mut writer)
    }

    /// Write the matrix as a NumPy `.npy` file of one structured array, of a
    /// row for each k-mer (see [`MatrixLayout::numpy_descr`]): `kmer`, and
    /// `counts`, which is a row of counts, or `presence`, of bits.
    /// `numpy.load(path, mmap_mode="r")` maps it without reading it. The
    /// header, which has the number of rows, is written again at the end.
    /// Does not flush; failures may leave partial output.
    pub fn write_npy<W: Write + Seek>(&self, mut writer: W) -> io::Result<MatrixSummary> {
        let plan = self.plan()?;
        let layout = self.layout_of(&plan);
        write_npy_with(&mut writer, layout, |writer| self.run(&plan, Some(layout), writer))
    }

    fn plan(&self) -> io::Result<Plan<'a>> {
        Plan::new(self.inputs.clone(), &self.names)
    }

    fn layout_of(&self, plan: &Plan<'_>) -> MatrixLayout {
        let k = plan.header.k;
        let most = (self.inputs.iter())
            .map(|input| {
                let summary = input.summary();
                summary.histogram.filtered(summary.filter).max_count()
            })
            .max()
            .unwrap_or(0);
        let count_bytes = match most {
            _ if self.choices.presence => 0,
            0..=0xff => 1,
            0x100..=0xffff => 2,
            0x1_0000..=0xffff_ffff => 4,
            _ => 8,
        };
        let packed = self.choices.packed && k <= 32;
        MatrixLayout {
            k,
            samples: self.inputs.len(),
            packed,
            kmer_bytes: if packed { 8 } else { k },
            count_bytes,
        }
    }

    /// Make every row, as TSV or in binary as `layout` says, and write it.
    fn run(
        &self,
        plan: &Plan<'_>,
        layout: Option<MatrixLayout>,
        writer: &mut dyn Write,
    ) -> io::Result<MatrixSummary> {
        let k = plan.header.k;
        match plan.header.keys() {
            Keys::Packed => {
                let key = Packed {
                    k,
                    mixer: plan.header.mixer(),
                };
                self.run_with(plan, layout, &key, writer)
            }
            Keys::Wide => match k {
                ..=40 => self.run_with(plan, layout, &Wide::<u16>::new(k), writer),
                41..=48 => self.run_with(plan, layout, &Wide::<u32>::new(k), writer),
                49..=64 => self.run_with(plan, layout, &Wide::<u64>::new(k), writer),
                65..=96 => self.run_with(plan, layout, &Wide::<[u64; 2]>::new(k), writer),
                _ => self.run_with(plan, layout, &Wide::<[u64; 3]>::new(k), writer),
            },
            Keys::Whole => self.run_with(plan, layout, &Whole { k }, writer),
        }
    }

    fn run_with<K: Key>(
        &self,
        plan: &Plan<'_>,
        layout: Option<MatrixLayout>,
        key: &K,
        writer: &mut dyn Write,
    ) -> io::Result<MatrixSummary> {
        let encoder = Encoder {
            key,
            k: plan.header.k,
            samples: self.inputs.len(),
            presence: self.choices.presence,
            layout,
            capped: false,
        };
        let scratches = Pool::<Scratch>::default();
        let bins = plan.header.bins as usize;
        let bytes = plan.bytes()? / bins as u64;
        write_ordered_sized(self.threads, bins, bytes, writer, |bin, output| {
            scratches.with(|scratch| self.bin(plan, bin as u32, &encoder, scratch, output))
        })?;
        let mut summary = MatrixSummary::default();
        for scratch in scratches.gather() {
            summary.rows += scratch.rows;
            summary.kmers += scratch.kmers;
        }
        Ok(summary)
    }

    /// Make the rows of a bin, a range of values at a time.
    fn bin<K: Key>(
        &self,
        plan: &Plan<'_>,
        bin: u32,
        encoder: &Encoder<'_, K>,
        scratch: &mut Scratch,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let Some(mut slices) = plan.slices(bin, self.threads) else {
            return Ok(());
        };
        let (keys, size) = (plan.header.keys(), plan.header.extra());
        let limits = self.choices.limits;
        let Scratch {
            decoded,
            sorting,
            inputs,
            merge,
            rows,
            kmers,
        } = scratch;
        while let Some(from) = slices.next(inputs, decoded, sorting)? {
            let bits = slices.bits;
            *kmers += merge.rows(inputs, from, bits, keys, size, limits, |value, extra, cells| {
                *rows += 1;
                encoder.row(value, extra, cells, output.buffer())?;
                output.added()
            })?;
        }
        Ok(())
    }
}

/// Add the name of a sample to `names`, if it may be.
fn add_name(names: &mut Vec<String>, name: String) -> io::Result<()> {
    if name.contains(['\t', '\n', '\r']) {
        return Err(refused(format!("a sample's name may have no tab or line break: {name:?}")));
    }
    if names.contains(&name) {
        return Err(refused(format!("two samples are named '{name}'")));
    }
    names.push(name);
    Ok(())
}

/// The first line of a matrix as TSV.
fn tsv_header(names: &[String]) -> Vec<u8> {
    let mut header = b"kmer".to_vec();
    for name in names {
        header.push(b'\t');
        header.extend_from_slice(name.as_bytes());
    }
    header.push(b'\n');
    header
}

/// Write a `.npy` file of the rows that `rows` writes, and then its header
/// again, with their number. Until then it does not start as such files do, so
/// that one that is not complete is not taken for one without rows.
fn write_npy_with<W: Write + Seek>(
    writer: &mut W,
    layout: MatrixLayout,
    rows: impl FnOnce(&mut W) -> io::Result<MatrixSummary>,
) -> io::Result<MatrixSummary> {
    let start = writer.stream_position()?;
    let mut header = layout.npy_header(0);
    header[..NPY_MAGIC.len()].fill(0);
    writer.write_all(&header)?;
    let summary = rows(writer)?;
    let end = writer.stream_position()?;
    writer.seek(SeekFrom::Start(start))?;
    writer.write_all(&layout.npy_header(summary.rows))?;
    writer.seek(SeekFrom::Start(end))?;
    Ok(summary)
}

/// What a thread makes rows with, and how many it made.
#[derive(Default)]
struct Scratch {
    decoded: Box<Decoded>,
    sorting: Sorting,
    inputs: Vec<Records>,
    merge: Merge,
    rows: u64,
    kmers: u64,
}

/// Rows of at most so many samples may be made by taking the least of their
/// next keys, over and over.
const LANES: usize = 64;

/// Which cells are counts, and which rows are kept: those of k-mers that from
/// `least` to `most` samples have, with a count of at least `min_count`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Limits {
    pub(crate) min_count: u64,
    least: usize,
    most: usize,
}

impl Limits {
    #[inline(always)]
    pub(crate) fn keep(&self, present: usize) -> bool {
        (self.least..=self.most).contains(&present)
    }
}

/// How many lanes rows of `samples` samples are made with, if not too many.
fn lanes_of(samples: usize) -> Option<usize> {
    (samples <= LANES).then(|| samples.next_power_of_two().max(8))
}

/// How the records of the samples are put together into rows.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// Take the least of the next keys of the samples, over and over.
    Lanes,
    /// Put the records into buckets by their values.
    Buckets,
}

/// A record of a sample in a range: its value, and where it is.
#[derive(Clone, Copy, Default)]
struct Entry {
    value: u64,
    sample: u32,
    index: u32,
}

/// Records with values of more bits than this are put in the same bucket by
/// their top bits.
const MAX_BUCKET_BITS: u32 = 22;

/// Finds the records of each k-mer of all samples in a range.
#[derive(Default)]
struct Merge {
    entries: Vec<Entry>,
    /// Where each bucket starts, and then where it ends.
    ends: Vec<u32>,
    /// The count of each sample in a row, zero if it has none.
    cells: Vec<u64>,
    /// The samples of the row with cells that are not zero.
    present: Vec<u32>,
    /// How many records the k-mers had on average in the range before, or
    /// zero.
    records_per_kmer: f64,
}

impl Merge {
    /// Call `row` for every k-mer of `inputs`, the records of the samples in
    /// a range of `2^bits` values from `from` on, that `limits` keep: with its
    /// value, the bytes beside it, and the count of each sample, zero if it is
    /// less than the least kept. Returns the number of k-mers, kept or not.
    #[allow(clippy::too_many_arguments)]
    fn rows(
        &mut self,
        inputs: &[Records],
        from: u64,
        bits: u32,
        keys: Keys,
        size: usize,
        limits: Limits,
        row: impl FnMut(u64, &[u8], &[u64]) -> io::Result<()>,
    ) -> io::Result<u64> {
        // Lanes cost a step for every lane of every row, and buckets about
        // four for every record, beyond what both cost: lanes take fewer if
        // rows have at least a quarter as many records as there are lanes.
        // How many they have is guessed from the range before; buckets go
        // first.
        let way = match lanes_of(inputs.len()) {
            Some(lanes) if lanes as f64 <= 4.0 * self.records_per_kmer => Way::Lanes,
            _ => Way::Buckets,
        };
        let kmers = self.rows_by(way, inputs, from, bits, keys, size, limits, row)?;
        if kmers > 0 {
            let records: usize = inputs.iter().map(Records::len).sum();
            self.records_per_kmer = records as f64 / kmers as f64;
        }
        Ok(kmers)
    }

    /// The same, the given way.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn rows_by(
        &mut self,
        way: Way,
        inputs: &[Records],
        from: u64,
        bits: u32,
        keys: Keys,
        size: usize,
        limits: Limits,
        row: impl FnMut(u64, &[u8], &[u64]) -> io::Result<()>,
    ) -> io::Result<u64> {
        macro_rules! lanes {
            ($packed:literal) => {
                match lanes_of(inputs.len()) {
                    Some(8) => lanes::<$packed, 8>(inputs, keys, size, limits, row),
                    Some(16) => lanes::<$packed, 16>(inputs, keys, size, limits, row),
                    Some(32) => lanes::<$packed, 32>(inputs, keys, size, limits, row),
                    _ => lanes::<$packed, LANES>(inputs, keys, size, limits, row),
                }
            };
        }
        match (way, size == 0) {
            (Way::Lanes, true) => lanes!(true),
            (Way::Lanes, false) => lanes!(false),
            (Way::Buckets, true) => self.buckets::<true>(inputs, from, bits, keys, 0, limits, row),
            (Way::Buckets, false) => self.buckets::<false>(inputs, from, bits, keys, size, limits, row),
        }
    }

    /// Make rows from buckets, where with `PACKED` keys are their values
    /// alone.
    ///
    /// Values spread evenly, so their top bits put the records into buckets of
    /// a k-mer or so each, in the order of the values. Each sample's records
    /// are in that order too, so those of a bucket are in the order of the
    /// samples, and so the records of each k-mer are together, in the order
    /// of the samples, unless their bucket has another k-mer that some of the
    /// samples share: then the bucket is sorted.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn buckets<const PACKED: bool>(
        &mut self,
        inputs: &[Records],
        from: u64,
        bits: u32,
        keys: Keys,
        size: usize,
        limits: Limits,
        mut row: impl FnMut(u64, &[u8], &[u64]) -> io::Result<()>,
    ) -> io::Result<u64> {
        let n: usize = inputs.iter().map(Records::len).sum();
        if n == 0 {
            return Ok(0);
        }
        assert!(n <= u32::MAX as usize, "a range has fewer records");
        // About eight buckets for each k-mer of the sample with the most, as
        // all have at least that many, and at least one bit, so that the shift
        // is less than 64.
        let most = inputs.iter().map(Records::len).max().unwrap_or(0);
        let bucket_bits = (8 * most).next_power_of_two().trailing_zeros();
        let bucket_bits = bucket_bits.clamp(1, MAX_BUCKET_BITS).min(bits);
        let shift = bits - bucket_bits;
        let bucket = |value: u64| ((value - from) >> shift) as usize;
        let ends = &mut self.ends;
        ends.clear();
        ends.resize(1 << bucket_bits, 0);
        for input in inputs {
            for &value in &input.values {
                ends[bucket(value)] += 1;
            }
        }
        let mut total = 0;
        for end in ends.iter_mut() {
            (*end, total) = (total, total + *end);
        }
        if self.entries.len() < n {
            self.entries.resize(n, Entry::default());
        }
        let entries = &mut self.entries[..n];
        for (sample, input) in inputs.iter().enumerate() {
            for (index, &value) in input.values.iter().enumerate() {
                let cursor = &mut ends[bucket(value)];
                entries[*cursor as usize] = Entry {
                    value,
                    sample: sample as u32,
                    index: index as u32,
                };
                *cursor += 1;
            }
        }
        // Each bucket now ends where the next starts.
        let extra = |entry: &Entry| -> &[u8] {
            if PACKED {
                return &[];
            }
            let extra = &inputs[entry.sample as usize].extra;
            &extra[entry.index as usize * size..][..size]
        };
        let less = |a: &Entry, b: &Entry| {
            a.value < b.value
                || !PACKED && a.value == b.value && compare_extra(keys, extra(a), extra(b)).is_lt()
        };
        let same = |a: &Entry, b: &Entry| a.value == b.value && (PACKED || extra(a) == extra(b));
        // Values ascend from bucket to bucket, so a key less than the one
        // before it is in a bucket of several that is out of order.
        let mut at = 1;
        while at < n {
            if !less(&entries[at], &entries[at - 1]) {
                at += 1;
                continue;
            }
            let bucket = bucket(entries[at].value);
            let start = if bucket == 0 { 0 } else { ends[bucket - 1] as usize };
            let end = ends[bucket] as usize;
            insertion_sort(&mut entries[start..end], less);
            at = end;
        }
        let (cells, present) = (&mut self.cells, &mut self.present);
        cells.clear();
        cells.resize(inputs.len(), 0);
        let mut kmers = 0;
        let mut at = 0;
        while at < n {
            let first = entries[at];
            present.clear();
            loop {
                let Entry { sample, index, .. } = entries[at];
                let count = inputs[sample as usize].counts[index as usize];
                if count >= limits.min_count {
                    cells[sample as usize] = count;
                    present.push(sample);
                }
                at += 1;
                if at == n || !same(&first, &entries[at]) {
                    break;
                }
            }
            kmers += 1;
            if limits.keep(present.len()) {
                row(first.value, extra(&first), cells)?;
            }
            for &sample in present.iter() {
                cells[sample as usize] = 0;
            }
        }
        Ok(kmers)
    }
}

/// Make rows of at most `L` samples, which is at most 64, by taking the
/// least of their next keys over and over; with `PACKED` keys are their
/// values alone.
#[inline(always)]
fn lanes<const PACKED: bool, const L: usize>(
    inputs: &[Records],
    keys: Keys,
    size: usize,
    limits: Limits,
    mut row: impl FnMut(u64, &[u8], &[u64]) -> io::Result<()>,
) -> io::Result<u64> {
    // Where a sample without records reads its value and count.
    static NONE: [u64; 1] = [u64::MAX];
    assert!(inputs.len() <= L && L <= 64);
    // The values and counts of each sample's records, where its next is, and
    // where its last; its next value. A value may be `u64::MAX`, which is
    // also that of a sample with no more records, so those with records left
    // are a mask of their own.
    let mut values = [NONE.as_ptr(); L];
    let mut counts = [NONE.as_ptr(); L];
    let mut at = [0usize; L];
    let mut last = [0usize; L];
    let mut heads = [u64::MAX; L];
    let mut left = 0u64;
    for (sample, input) in inputs.iter().enumerate() {
        assert_eq!(input.counts.len(), input.len());
        if let Some(&head) = input.values.first() {
            values[sample] = input.values.as_ptr();
            counts[sample] = input.counts.as_ptr();
            last[sample] = input.len() - 1;
            heads[sample] = head;
            left |= 1 << sample;
        }
    }
    let key = |sample: usize, at: &[usize; L]| -> &[u8] {
        if PACKED {
            return &[];
        }
        &inputs[sample].extra[at[sample] * size..][..size]
    };
    let mut cells;
    let mut kmers = 0;
    while left != 0 {
        let least = least_of(heads);
        let mut mask = 0;
        for (sample, &head) in heads.iter().enumerate() {
            mask |= u64::from(head == least) << sample;
        }
        mask &= left;
        if !PACKED && mask & (mask - 1) != 0 {
            mask = least_keys(mask, |sample| key(sample, &at), keys);
        }
        let extra = key(mask.trailing_zeros() as usize, &at);
        cells = [0; L];
        let mut present = 0;
        let mut each = mask;
        while each != 0 {
            let sample = each.trailing_zeros() as usize;
            each &= each - 1;
            let index = at[sample];
            let more = index < last[sample];
            // SAFETY: `index` is at most `last[sample]`, the last record of
            // the sample, and so is the one after it if there is more.
            let (count, next) = unsafe {
                (
                    *counts[sample].add(index),
                    *values[sample].add(index + usize::from(more)),
                )
            };
            let kept = count >= limits.min_count;
            cells[sample] = if kept { count } else { 0 };
            present += usize::from(kept);
            at[sample] = index + usize::from(more);
            heads[sample] = if more { next } else { u64::MAX };
            left &= !(u64::from(!more) << sample);
        }
        kmers += 1;
        if limits.keep(present) {
            row(least, extra, &cells[..inputs.len()])?;
        }
    }
    Ok(kmers)
}

/// The least of `values`, in pairs, so that each step waits on fewer before
/// it.
#[inline(always)]
fn least_of<const L: usize>(mut values: [u64; L]) -> u64 {
    let mut width = L;
    while width > 1 {
        width /= 2;
        for at in 0..width {
            values[at] = values[at].min(values[at + width]);
        }
    }
    values[0]
}

/// Of samples in `mask`, which have keys of the same value, those with the
/// least, of which `key` gives the bytes beside the value.
fn least_keys<'k>(mask: u64, key: impl Fn(usize) -> &'k [u8], keys: Keys) -> u64 {
    let mut least = mask.trailing_zeros() as usize;
    let mut kept = 1 << least;
    let mut each = mask & (mask - 1);
    while each != 0 {
        let sample = each.trailing_zeros() as usize;
        each &= each - 1;
        match compare_extra(keys, key(sample), key(least)) {
            std::cmp::Ordering::Less => (least, kept) = (sample, 1 << sample),
            std::cmp::Ordering::Equal => kept |= 1 << sample,
            std::cmp::Ordering::Greater => {}
        }
    }
    kept
}

/// How the bytes beside two equal values compare, as in a database.
fn compare_extra(keys: Keys, a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    match keys {
        Keys::Packed => std::cmp::Ordering::Equal,
        Keys::Wide => a.iter().rev().cmp(b.iter().rev()),
        Keys::Whole => a.cmp(b),
    }
}

/// Sort a few entries, keeping those that are not `less` in their order.
fn insertion_sort(entries: &mut [Entry], less: impl Fn(&Entry, &Entry) -> bool) {
    for index in 1..entries.len() {
        let entry = entries[index];
        let mut at = index;
        while at > 0 && less(&entry, &entries[at - 1]) {
            entries[at] = entries[at - 1];
            at -= 1;
        }
        entries[at] = entry;
    }
}

/// How the k-mer of a row is written.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Form {
    /// Its bases, after which up to 32 more bytes may be written over.
    Text,
    /// Its bases, and nothing more.
    Bases,
    /// Its key, of 8 bytes, little-endian, for k <= 32.
    Packed,
}

/// Writes the k-mers of rows.
trait Key: Sync {
    /// Write the k-mer of the record with this value and these bytes beside
    /// it at `at`, in `form`. Returns how many bytes it has.
    ///
    /// # Safety
    /// `k + 32` bytes must be writable at `at` for text, and for the others
    /// those of the k-mer.
    unsafe fn write(&self, value: u64, extra: &[u8], at: *mut u8, form: Form) -> usize;
}

/// k <= 32: the key is the value unmixed.
struct Packed {
    k: usize,
    mixer: Mixer,
}

impl Key for Packed {
    #[inline(always)]
    unsafe fn write(&self, value: u64, _: &[u8], at: *mut u8, form: Form) -> usize {
        let key = self.mixer.unmix(value);
        // SAFETY: guaranteed by the caller, as `k <= 32`.
        unsafe {
            match form {
                Form::Packed => {
                    at.cast::<[u8; 8]>().write_unaligned(key.to_le_bytes());
                    return 8;
                }
                Form::Text => at
                    .cast::<[u8; 32]>()
                    .write_unaligned(decode_packed32(key, self.k)),
                Form::Bases => {
                    let bases = decode_packed32(key, self.k);
                    std::ptr::copy_nonoverlapping(bases.as_ptr(), at, self.k);
                }
            }
        }
        self.k
    }
}

/// k from 33 to 128: the bits above the lowest 64 are beside the value.
struct Wide<H> {
    k: usize,
    high: PhantomData<H>,
}

impl<H: HighKey> Wide<H> {
    fn new(k: usize) -> Self {
        assert!(H::holds(k));
        Self {
            k,
            high: PhantomData,
        }
    }
}

impl<H: HighKey> Key for Wide<H> {
    #[inline(always)]
    unsafe fn write(&self, value: u64, extra: &[u8], at: *mut u8, form: Form) -> usize {
        debug_assert!(form != Form::Packed);
        let hi = H::from_extra(extra);
        // SAFETY: `H` holds keys of `k` bases (see `new`), and the caller
        // guarantees the room.
        unsafe { hi.write_dna(unmix_lo(hi, value), self.k, at) };
        self.k
    }
}

/// Longer k: the whole key is beside the value.
struct Whole {
    k: usize,
}

impl Key for Whole {
    #[inline(always)]
    unsafe fn write(&self, _: u64, extra: &[u8], at: *mut u8, form: Form) -> usize {
        debug_assert!(form != Form::Packed);
        // SAFETY: the caller guarantees the room, and the bytes are written
        // before they are read.
        let bases = unsafe { std::slice::from_raw_parts_mut(at, self.k) };
        unpack_bases(extra, bases);
        self.k
    }
}

/// Encodes rows, as TSV or in binary.
struct Encoder<'k, K: ?Sized> {
    key: &'k K,
    k: usize,
    samples: usize,
    presence: bool,
    /// How to store rows in binary; TSV if there is none.
    layout: Option<MatrixLayout>,
    /// Whether counts too large for that are written as the largest that is
    /// not, rather than being an error.
    capped: bool,
}

impl<K: Key + ?Sized> Encoder<'_, K> {
    /// Append the row of the k-mer of this value and these bytes beside it,
    /// with the count of each sample, zero for those without it.
    #[inline(always)]
    fn row(&self, value: u64, extra: &[u8], cells: &[u64], buffer: &mut Vec<u8>) -> io::Result<()> {
        match self.layout {
            None => {
                self.tsv(value, extra, cells, buffer);
                Ok(())
            }
            Some(layout) => self.binary(layout, value, extra, cells, buffer),
        }
    }

    #[inline(always)]
    fn tsv(&self, value: u64, extra: &[u8], cells: &[u64], buffer: &mut Vec<u8>) {
        buffer.reserve(self.k + 32 + self.samples * MAX_CELL + 1);
        let start = buffer.len();
        // SAFETY: there is room for the k-mer and what is written past it,
        // and for the longest cell of every sample, each of which writes no
        // further than that, and for the line break; every byte up to the new
        // length is written.
        unsafe {
            let first = buffer.as_mut_ptr().add(start);
            let mut at = first.add(self.key.write(value, extra, first, Form::Text));
            for &cell in cells {
                let cell = if self.presence { u64::from(cell != 0) } else { cell };
                at = at.add(push_cell(at, cell));
            }
            at.write(b'\n');
            at = at.add(1);
            buffer.set_len(start + at.offset_from(first) as usize);
        }
    }

    #[inline(always)]
    fn binary(
        &self,
        layout: MatrixLayout,
        value: u64,
        extra: &[u8],
        cells: &[u64],
        buffer: &mut Vec<u8>,
    ) -> io::Result<()> {
        let start = buffer.len();
        buffer.resize(start + layout.row_bytes(), 0);
        let form = if layout.packed { Form::Packed } else { Form::Bases };
        // SAFETY: the room was just made, and in binary no more is written.
        unsafe { self.key.write(value, extra, buffer.as_mut_ptr().add(start), form) };
        let bytes = &mut buffer[start + layout.kmer_bytes..];
        match layout.count_bytes {
            0 => {
                for (byte, cells) in bytes.iter_mut().zip(cells.chunks(8)) {
                    for (bit, &cell) in cells.iter().enumerate() {
                        *byte |= u8::from(cell != 0) << (7 - bit);
                    }
                }
            }
            1 => put_counts::<1>(bytes, cells, self.capped)?,
            2 => put_counts::<2>(bytes, cells, self.capped)?,
            4 => put_counts::<4>(bytes, cells, self.capped)?,
            _ => put_counts::<8>(bytes, cells, self.capped)?,
        }
        Ok(())
    }
}

/// Put `cells` in `bytes`, `BYTES` bytes each, the largest if they are above it
/// and `capped`.
#[inline(always)]
fn put_counts<const BYTES: usize>(bytes: &mut [u8], cells: &[u64], capped: bool) -> io::Result<()> {
    let most = u64::MAX >> (64 - 8 * BYTES);
    if cells.iter().fold(0, |all, &cell| all | cell) > most {
        if !capped {
            return Err(invalid("a count above what its database's histogram has"));
        }
        for (bytes, &cell) in bytes.chunks_exact_mut(BYTES).zip(cells) {
            bytes.copy_from_slice(&cell.min(most).to_le_bytes()[..BYTES]);
        }
        return Ok(());
    }
    for (bytes, &cell) in bytes.chunks_exact_mut(BYTES).zip(cells) {
        bytes.copy_from_slice(&cell.to_le_bytes()[..BYTES]);
    }
    Ok(())
}

/// How `.npy` files of format version 1.0 start.
const NPY_MAGIC: &[u8; 8] = b"\x93NUMPY\x01\x00";

/// The header of a `.npy` file (format version 1.0) of `rows` rows of
/// `descr`. It has the room of the most rows there may be, so that one
/// written again at the end has the same length.
fn npy_header(descr: &str, rows: u64) -> Vec<u8> {
    let shape = format!("({rows},)");
    let mut dict = format!("{{'descr': {descr}, 'fortran_order': False, 'shape': {shape:<24}, }}");
    // The data starts at a multiple of 64 bytes, after a line break.
    let length = (10 + dict.len() + 1).next_multiple_of(64) - 10;
    while dict.len() + 1 < length {
        dict.push(' ');
    }
    dict.push('\n');
    let length = u16::try_from(length).expect("the description of a row is short");
    let mut header = NPY_MAGIC.to_vec();
    header.extend_from_slice(&length.to_le_bytes());
    header.extend_from_slice(dict.as_bytes());
    header
}

#[cfg(test)]
mod tests;
