//! Count matrices of sequences, of which all samples are counted in one pass:
//! no database is written, and what samples have in common is counted once (see
//! `crate::disk::samples`).

use std::io::{self, Seek, Write};
use std::path::Path;
use std::sync::Arc;

use super::{
    Choices, Encoder, Key, MatrixLayout, MatrixSummary, Packed, Whole, Wide, add_name, tsv_header,
    write_npy_with,
};
use crate::disk::{DiskCounter, DiskCounts};
use crate::input::{InputStats, count_sample_files};
use crate::table::{Mixer, SEED, key_bits};
use crate::{ParallelInput, Reference, StrandMode, refused};

/// Counts the k-mers of several samples at once, each on its own, for a matrix
/// of their counts: the same as [`Matrix`](super::Matrix) makes of a database
/// of each, but faster the more the samples have in common, as genomes of a
/// species do.
///
/// Memory stays near the limit given, as of a [`DiskCounter`], with the rest of
/// the input in a temporary file. K-mers have up to 256 bases.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::{MatrixCounter, StrandMode};
/// let temporary = std::env::temp_dir();
/// let mut counter = MatrixCounter::new(31, StrandMode::Canonical, 8, 8 << 30, &temporary)?;
/// let (a, b) = (counter.sample("a")?, counter.sample("b")?);
/// counter.add_files(&[(a, "a.fa"), (b, "b_1.fq.gz"), (b, "b_2.fq.gz")], 2)?;
/// let out = std::fs::File::create("matrix.tsv")?;
/// let summary = counter.finish()?.min_count(2).write_tsv(std::io::BufWriter::new(out))?;
/// println!("{} k-mers, {} rows", summary.kmers, summary.rows);
/// # Ok(())
/// # }
/// ```
pub struct MatrixCounter {
    counter: DiskCounter,
    names: Vec<String>,
    reference: Option<Arc<Reference>>,
}

impl MatrixCounter {
    /// Start `threads` workers splitting input into bins, in memory and then
    /// in a temporary file under `directory`, to be counted within about
    /// `memory` bytes.
    pub fn new(
        k: usize,
        strand: StrandMode,
        threads: usize,
        memory: u64,
        directory: &Path,
    ) -> io::Result<Self> {
        Ok(Self {
            counter: DiskCounter::start(k, strand, threads, memory, directory, true)?,
            names: Vec::new(),
            reference: None,
        })
    }

    /// Read CRAM files with the genome that they were compressed against.
    pub fn with_reference(mut self, reference: Option<Arc<Reference>>) -> Self {
        self.reference = reference;
        self
    }

    /// Add a sample, the next column, and return its number. It is named as
    /// [`Matrix::sample`](super::Matrix::sample) says.
    pub fn sample(&mut self, name: impl Into<String>) -> io::Result<usize> {
        u32::try_from(self.names.len()).map_err(|_| refused("too many samples"))?;
        add_name(&mut self.names, name.into())?;
        Ok(self.names.len() - 1)
    }

    /// The names of the samples, in order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    fn check(&self, sample: usize) -> io::Result<u32> {
        match self.names.get(sample) {
            Some(_) => Ok(sample as u32),
            None => Err(refused(format!("there is no sample {sample}"))),
        }
    }

    /// A producer of input of a sample; see
    /// [`ParallelCounter::input`](crate::ParallelCounter::input).
    pub fn input(&self, sample: usize) -> io::Result<ParallelInput<'_>> {
        let sample = self.check(sample)?;
        let mut input = self.counter.input().with_reference(self.reference.clone());
        input.set_sample(sample)?;
        Ok(input)
    }

    /// Stream FASTA, FASTQ, BAM or CRAM records from files, each of the sample of
    /// the number beside it, using up to `readers` threads that read files at
    /// once, and detecting gzip compression from content. A sample may have
    /// any number of files.
    pub fn add_files<P: AsRef<Path> + Sync>(
        &self,
        files: &[(usize, P)],
        readers: usize,
    ) -> io::Result<InputStats> {
        for (sample, _) in files {
            self.check(*sample)?;
        }
        let paths: Vec<&Path> = files.iter().map(|(_, path)| path.as_ref()).collect();
        let input = || self.counter.input().with_reference(self.reference.clone());
        count_sample_files(input, &paths, |index| files[index].0 as u32, readers, None)
            .map_err(|error| self.counter.why(error))
    }

    /// Wait for all submitted input to be split into bins.
    pub fn finish(self) -> io::Result<MatrixCounts> {
        if self.names.is_empty() {
            return Err(refused("no samples"));
        }
        Ok(MatrixCounts {
            counts: self.counter.finish()?,
            names: self.names,
            choices: Choices::default(),
            count_bytes: 4,
        })
    }
}

/// Samples split into bins, ready to be counted and written as a matrix.
///
/// A sample has a k-mer if its count is at least [`Self::min_count`]; its cell
/// is zero otherwise. Rows are those of k-mers that from [`Self::min_samples`]
/// to [`Self::max_samples`] samples have, in no particular order unless it is
/// asked for.
pub struct MatrixCounts {
    counts: DiskCounts,
    names: Vec<String>,
    choices: Choices,
    count_bytes: usize,
}

impl MatrixCounts {
    /// Count on `threads` threads (at least one) instead of as many as split
    /// the input.
    pub fn threads(mut self, threads: usize) -> Self {
        self.counts = self.counts.with_threads(threads);
        self
    }

    /// Write rows in an order that depends on nothing but the input and the
    /// memory, which is that of [`Matrix`](super::Matrix) unless there is
    /// little of it. Rows that are made before their turn wait in memory.
    pub fn ordered(mut self, ordered: bool) -> Self {
        self.counts = self.counts.ordered(ordered);
        self
    }

    choices!();

    /// Bytes of a count in binary, 1, 2, 4 or 8 [default: 4]. Counts that are
    /// too large for that are written as the largest that is not: what the
    /// largest is, is not known before all rows are written.
    pub fn count_bytes(mut self, bytes: usize) -> io::Result<Self> {
        if !matches!(bytes, 1 | 2 | 4 | 8) {
            return Err(refused("counts have 1, 2, 4 or 8 bytes"));
        }
        self.count_bytes = bytes;
        Ok(self)
    }

    /// The names of the samples, in order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Bytes written to the temporary file.
    pub fn temporary_bytes(&self) -> u64 {
        self.counts.temporary_bytes()
    }

    /// How rows are stored in binary.
    pub fn layout(&self) -> MatrixLayout {
        self.choices.layout(self.counts.k, self.names.len(), self.count_bytes)
    }

    /// Write the matrix as TSV, as [`Matrix::write_tsv`](super::Matrix::write_tsv)
    /// does.
    pub fn write_tsv(self, mut writer: impl Write) -> io::Result<MatrixSummary> {
        writer.write_all(&tsv_header(&self.names))?;
        self.run(None, &mut writer)
    }

    /// Write the rows of the matrix in binary, as [`Self::layout`] says, and
    /// nothing else. Does not flush; failures may leave partial output.
    pub fn write_rows(self, mut writer: impl Write) -> io::Result<MatrixSummary> {
        let layout = self.layout();
        self.run(Some(layout), &mut writer)
    }

    /// Write the matrix as a NumPy `.npy` file, as
    /// [`Matrix::write_npy`](super::Matrix::write_npy) does.
    pub fn write_npy<W: Write + Seek>(self, mut writer: W) -> io::Result<MatrixSummary> {
        let layout = self.layout();
        write_npy_with(&mut writer, layout, |writer| self.run(Some(layout), writer))
    }

    fn run(&self, layout: Option<MatrixLayout>, writer: &mut dyn Write) -> io::Result<MatrixSummary> {
        let k = self.counts.k;
        let key: Box<dyn Key> = match k {
            ..=32 => Box::new(Packed { k, mixer: Mixer::new(key_bits(k), SEED) }),
            33..=40 => Box::new(Wide::<u16>::new(k)),
            41..=48 => Box::new(Wide::<u32>::new(k)),
            49..=64 => Box::new(Wide::<u64>::new(k)),
            65..=96 => Box::new(Wide::<[u64; 2]>::new(k)),
            97..=128 => Box::new(Wide::<[u64; 3]>::new(k)),
            _ => Box::new(Whole { k }),
        };
        let encoder = Encoder {
            key: &*key,
            k,
            samples: self.names.len(),
            presence: self.choices.presence,
            layout,
            capped: true,
        };
        self.counts.write_samples(writer, self.names.len(), self.choices.limits, &|value, extra, cells, output| {
            encoder.row(value, extra, cells, output.buffer())
        })
    }
}
