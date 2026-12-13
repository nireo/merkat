use std::collections::HashMap;
use std::fmt;
use std::hash::BuildHasher;
use std::io::{self, Read, Write};
use std::path::Path;
use std::sync::{Mutex, MutexGuard, PoisonError};

mod block;
mod convert;
pub mod database;
mod disk;
mod dump;
#[doc(hidden)]
pub mod files;
mod gzip;
mod histogram;
pub mod input;
mod lookup;
mod matrix;
mod memory;
mod panel;
mod parallel;
#[cfg(any(unix, windows))]
mod pargz;
mod query;
mod reads;
mod routes;
mod setops;
mod sink;
mod sortcount;
mod sorted;
mod superkmer;
mod table;
mod table_wide;

pub use convert::{Convert, Format, kmc_paths};
pub use database::Summary;
#[doc(hidden)]
pub use disk::bypass_cache;
pub use disk::{DiskCounter, DiskCounts};
pub use dump::Dump;
pub use histogram::Histogram;
use histogram::Tally;
pub use input::InputStats;
pub use lookup::{CountsAlong, Database};
pub use matrix::{Matrix, MatrixLayout, MatrixSummary};
pub use panel::{PanelCounter, PanelCounts};
#[doc(hidden)]
pub use memory::total_memory;
pub use parallel::{ParallelCounter, ParallelInput, ParallelStats};
pub use query::CountFilter;
pub use reads::{Action, Filter, Limit, Profile, ReadsSummary};
pub use setops::SetOperation;
use sink::{Output, push_wide_row};
use table::PackedCounts;
use table_wide::{HighKey, PackedCountsWide};

/// Partition bits for packed (k <= 32) tables. Partitions bound growth pauses
/// and leave count bits in each compact slot; see `table`.
const PACKED_PARTITION_BITS: u32 = 10;

const DNA_BASES: [u8; 256] = {
    let mut codes = [u8::MAX; 256];
    codes[b'A' as usize] = 0;
    codes[b'a' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'c' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'g' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes[b't' as usize] = 3;
    codes
};

/// Whether reverse-complement pairs share a count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandMode {
    /// Use the lexicographically smaller of a k-mer and its reverse complement.
    Canonical,
    /// Count the observed sequence without combining reverse complements.
    Forward,
}

impl StrandMode {
    #[doc(hidden)]
    pub fn of(canonical: bool) -> Self {
        if canonical { Self::Canonical } else { Self::Forward }
    }

    #[doc(hidden)]
    pub fn is_canonical(self) -> bool {
        self == Self::Canonical
    }
}

/// An error of data that is not what it must be.
#[cold]
#[inline(never)]
pub(crate) fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// An error of what was asked for.
#[cold]
pub(crate) fn refused(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

/// What a mutex guards, also after a thread that held it panicked: the panic is
/// reported when that thread is joined.
fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    InvalidK,
    CountOverflow,
    ReserveFailed,
    IncompatibleCounters,
    InvalidThreads,
    WorkerFailed,
    /// Writing the temporary file of a [`DiskCounter`] failed; its `finish`
    /// reports the underlying I/O error.
    TemporaryFile,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidK => f.write_str("k must be greater than zero"),
            Self::CountOverflow => f.write_str("k-mer count exceeds u64::MAX"),
            Self::ReserveFailed => f.write_str("unable to reserve k-mer table capacity"),
            Self::IncompatibleCounters => {
                f.write_str("counters must have the same k and strand mode")
            }
            Self::InvalidThreads => {
                f.write_str("worker count must be greater than zero and representable")
            }
            Self::WorkerFailed => f.write_str("unable to start or complete a counting worker"),
            Self::TemporaryFile => f.write_str("unable to write the temporary bin file"),
        }
    }
}

impl std::error::Error for Error {}

impl From<Error> for io::Error {
    #[cold]
    fn from(error: Error) -> Self {
        Self::other(error)
    }
}

impl From<std::collections::TryReserveError> for Error {
    fn from(_: std::collections::TryReserveError) -> Self {
        Self::ReserveFailed
    }
}

pub(crate) enum WideCounts {
    /// k = 33..=40: 10 bytes/slot.
    W80(PackedCountsWide<u16>),
    /// k = 41..=48: 12 bytes/slot.
    W96(PackedCountsWide<u32>),
    /// k = 49..=64: 16 bytes/slot.
    W128(PackedCountsWide<u64>),
    /// k = 65..=96: 24 bytes/slot.
    W192(PackedCountsWide<[u64; 2]>),
    /// k = 97..=128: 32 bytes/slot.
    W256(PackedCountsWide<[u64; 3]>),
    /// k = 129..=160: 40 bytes/slot.
    W320(PackedCountsWide<[u64; 4]>),
    /// k = 161..=192: 48 bytes/slot.
    W384(PackedCountsWide<[u64; 5]>),
    /// k = 193..=224: 56 bytes/slot.
    W448(PackedCountsWide<[u64; 6]>),
    /// k = 225..=256: 64 bytes/slot.
    W512(PackedCountsWide<[u64; 7]>),
}

/// Run `$body` on the tables of whichever width `$value` holds, as `$var`.
/// `$words`, if it is named, is how many 64-bit words their keys have.
macro_rules! dispatch_wide {
    ($value:expr, $var:ident => $body:expr) => {
        $crate::dispatch_wide!($value, $var, _WORDS => $body)
    };
    ($value:expr, $var:ident, $words:ident => $body:expr) => {
        $crate::dispatch_wide!(@each $value, $var, $words, $body,
            W80 2, W96 2, W128 2, W192 3, W256 4, W320 5, W384 6, W448 7, W512 8)
    };
    (@each $value:expr, $var:ident, $words:ident, $body:expr, $($width:ident $count:literal),*) => {
        match $value {
            $($crate::WideCounts::$width($var) => {
                const $words: usize = $count;
                $body
            })*
        }
    };
}
pub(crate) use dispatch_wide;

/// The [`WideCounts`] of k-mers of `$k` bases, of the tables `$tables`. In
/// that, `$keys` and `$words` name how such k-mers are counted: they are the
/// parameters of `sortcount::Updates`.
macro_rules! wide_of {
    ($k:expr, $tables:expr) => {
        $crate::wide_of!($k, _Keys, _WORDS => $tables)
    };
    ($k:expr, $keys:ident, $words:ident => $tables:expr) => {
        $crate::wide_of!(@each $k, $keys, $words, $tables,
            33..=40 => W80 2 2 4,
            41..=48 => W96 2 2 4,
            49..=64 => W128 2 2 4,
            65..=96 => W192 3 3 5,
            97..=128 => W256 4 4 6,
            129..=160 => W320 5 6 7,
            161..=192 => W384 6 7 8,
            193..=224 => W448 7 8 9,
            225..=256 => W512 8 9 10)
    };
    (@each $k:expr, $keys:ident, $words:ident, $tables:expr,
        $($range:pat => $width:ident $n:literal $w:literal $r:literal),*) => {
        match $k {
            $($range => {
                type $keys = $crate::sortcount::Shape<$n, $w>;
                const $words: usize = $r;
                $crate::WideCounts::$width($tables)
            })*
            k => unreachable!("wide tables hold k from 33 to 256, not {k}"),
        }
    };
}
pub(crate) use wide_of;

/// The longest k-mers counted in wide tables; longer ones are byte strings.
pub(crate) const MAX_WIDE_K: usize = 256;

impl WideCounts {
    fn with_capacity(
        k: usize,
        partition_bits: u32,
        capacity: usize,
        load: table::Load,
    ) -> Result<Self, Error> {
        let tables = wide_of!(k, PackedCountsWide::with_capacity(partition_bits, capacity, load)?);
        Ok(tables)
    }

    pub(crate) fn table_count(&self) -> usize {
        dispatch_wide!(self, c => c.tables().len())
    }

    fn len(&self) -> usize {
        dispatch_wide!(self, c => c.len())
    }

    /// Tallies the k-mers of the tables `partitions`, and writes the rows of
    /// those that `filter` lets through.
    ///
    /// The loop is a function for each width of key, and is compiled here: in
    /// the nine arms of its caller it is a third slower for 49 to 64 bases,
    /// and as a function next to that caller a twentieth.
    fn push_rows(
        &self,
        partitions: std::ops::Range<usize>,
        k: usize,
        filter: CountFilter,
        tally: &mut Tally,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        fn push<H: HighKey>(
            counts: &PackedCountsWide<H>,
            partitions: std::ops::Range<usize>,
            k: usize,
            filter: CountFilter,
            tally: &mut Tally,
            output: &mut Output<'_>,
        ) -> io::Result<()> {
            for partition in partitions {
                for (l_rem, h, count) in counts.tables()[partition].iter() {
                    tally.add(count, 1);
                    if filter.matches(count) {
                        let (hi, lo) = counts.key(partition, l_rem, h);
                        push_wide_row(hi, lo, k, count, output)?;
                    }
                }
            }
            Ok(())
        }
        dispatch_wide!(self, c => push(c, partitions, k, filter, tally, output))
    }

    fn add_records<'a>(
        &mut self,
        records: impl IntoIterator<Item = &'a [u8]>,
        k: usize,
        strand: StrandMode,
    ) -> Result<(), Error> {
        dispatch_wide!(self, c, WORDS => {
            let mut adder = c.adder();
            for record in records {
                if record.len() >= k {
                    visit_words::<WORDS, _>(record, k, strand, |hi, lo| adder.push(hi, lo))?;
                }
            }
            adder.finish()
        })
    }

    fn merge(&mut self, other: &Self) -> Result<(), Error> {
        macro_rules! merge {
            ($($width:ident)*) => {
                match (self, other) {
                    $((Self::$width(target), Self::$width(source)) => source
                        .entries()
                        .try_for_each(|((hi, lo), delta)| target.add_key(hi, lo, delta)),)*
                    _ => unreachable!("matching k selects matching wide representation"),
                }
            };
        }
        merge!(W80 W96 W128 W192 W256 W320 W384 W448 W512)
    }

    #[cfg(test)]
    fn set_counts(&mut self, count: u64) {
        dispatch_wide!(self, c => c.tables_mut().iter_mut().for_each(|t| t.set_counts(count)));
    }
}

pub(crate) type ByteMap = HashMap<Vec<u8>, u64, foldhash::fast::RandomState>;

/// Byte-string count storage for k > 256, optionally partitioned across multiple
/// maps (always a power-of-two count) when produced by `ParallelCounter`.
pub(crate) struct ByteCounts {
    pub(crate) maps: Vec<ByteMap>,
    hash: foldhash::fast::RandomState,
}

impl ByteCounts {
    fn with_capacity(capacity: usize) -> Result<Self, Error> {
        let mut map = HashMap::default();
        map.try_reserve(capacity)?;
        Ok(Self {
            maps: vec![map],
            hash: foldhash::fast::RandomState::default(),
        })
    }

    pub(crate) fn from_maps(maps: Vec<ByteMap>, hash: foldhash::fast::RandomState) -> Self {
        debug_assert!(maps.len().is_power_of_two());
        Self { maps, hash }
    }

    /// Which map has `key`; one map needs no hash.
    fn index(&self, key: &[u8]) -> usize {
        if self.maps.len() == 1 {
            0
        } else {
            self.hash.hash_one(key) as usize & (self.maps.len() - 1)
        }
    }

    pub(crate) fn map(&self, key: &[u8]) -> &ByteMap {
        &self.maps[self.index(key)]
    }

    fn map_mut(&mut self, key: &[u8]) -> &mut ByteMap {
        let index = self.index(key);
        &mut self.maps[index]
    }

    fn len(&self) -> usize {
        self.maps.iter().map(HashMap::len).sum()
    }

    fn add_record(&mut self, sequence: &[u8], k: usize, strand: StrandMode) -> Result<(), Error> {
        visit_bytes(sequence, k, strand, |key| {
            add_delta(self.map_mut(key), key, 1)
        })
    }

    fn merge(&mut self, other: Self) -> Result<(), Error> {
        for (key, delta) in other.maps.into_iter().flatten() {
            add_delta(self.map_mut(&key), key, delta)?;
        }
        Ok(())
    }

    pub(crate) fn insert_new(&mut self, key: &[u8], count: u64) -> Result<bool, Error> {
        let map = self.map_mut(key);
        if map.contains_key(key) {
            return Ok(false);
        }
        map.try_reserve(1)?;
        map.insert(key.to_vec(), count);
        Ok(true)
    }

    #[cfg(test)]
    fn set_counts(&mut self, count: u64) {
        for map in &mut self.maps {
            map.values_mut().for_each(|value| *value = count);
        }
    }
}

// Keep the representation private so wider packed keys can be added without
// changing the public output format.
pub(crate) enum Counts {
    /// k <= 32: compact, self-partitioned 64-bit tables.
    Packed(PackedCounts),
    /// 33 <= k <= 256: compact, self-partitioned wide tables.
    Wide(WideCounts),
    /// k > 256: byte-string hash maps, single or partitioned.
    Bytes(ByteCounts),
}

/// An exact, in-memory DNA k-mer counter.
///
/// Output keys are uppercase ASCII DNA sequences; counts accumulate across records.
/// Rolling 2-bit keys use compact partitioned tables for k <= 256 (8 bytes per
/// slot for k <= 32; 10, 12, 16, 24 or 32 bytes for k up to 40, 48, 64, 96 and
/// 128; then 8 bytes more for each further 32 bases). Larger k uses byte-string
/// storage, with no maximum other than practical memory limits. Neither table family is intended to
/// resist adaptive collision attacks.
pub struct Counter {
    counts: Counts,
    // Threads that may encode independent partitions during output. Results
    // from `ParallelCounter` inherit its worker count; other counters use one.
    output_threads: usize,
    strand: StrandMode,
    k: usize,
}

/// Bytes an output encoder buffers before handing a chunk to the writer.
const OUTPUT_CHUNK: usize = 1024 * 1024;
impl Counter {
    /// Create an empty counter. Reject k = 0 with `Error::InvalidK`.
    pub fn new(k: usize, strand: StrandMode) -> Result<Self, Error> {
        Self::with_capacity(k, strand, 0)
    }

    /// Create an empty counter with space for at least `capacity` distinct k-mers.
    ///
    /// This is an allocation hint, not a limit; the table grows as needed.
    /// Reject k = 0 with `Error::InvalidK`. Return `Error::ReserveFailed` if the
    /// requested capacity overflows or the allocation fails.
    pub fn with_capacity(k: usize, strand: StrandMode, capacity: usize) -> Result<Self, Error> {
        if k == 0 {
            return Err(Error::InvalidK);
        }

        let counts = if k <= 32 {
            Counts::Packed(PackedCounts::with_capacity(
                k,
                PACKED_PARTITION_BITS,
                capacity,
            )?)
        } else if k <= MAX_WIDE_K {
            Counts::Wide(WideCounts::with_capacity(
                k,
                PACKED_PARTITION_BITS,
                capacity,
                table::Load::Sparse,
            )?)
        } else {
            Counts::Bytes(ByteCounts::with_capacity(capacity)?)
        };
        Ok(Self::from_counts(k, strand, counts, 1))
    }

    /// Count windows within one complete read or FASTA record.
    ///
    /// A/C/G/T are case-insensitive. Any other byte breaks a valid run.
    /// Windows never cross record boundaries. Short or empty records add nothing.
    /// Return `Error::CountOverflow` instead of wrapping an overflowing count.
    /// On overflow, earlier windows in this call remain counted.
    pub fn add_record(&mut self, sequence: &[u8]) -> Result<(), Error> {
        self.add_records(std::iter::once(sequence))
    }

    /// Count several complete records, exactly as calling [`Counter::add_record`]
    /// for each in order would.
    ///
    /// Batching short records (such as reads) lets the counter overlap memory
    /// accesses across record boundaries. Windows never cross records. On
    /// overflow, earlier windows, including those in earlier records, remain
    /// counted, and later windows and records are not counted.
    pub fn add_records<'a>(
        &mut self,
        records: impl IntoIterator<Item = &'a [u8]>,
    ) -> Result<(), Error> {
        let (k, strand) = (self.k, self.strand);
        match &mut self.counts {
            Counts::Packed(counts) => {
                let mut adder = counts.adder();
                for record in records {
                    if record.len() >= k {
                        visit_packed(record, k, strand, |key| adder.push(key))?;
                    }
                }
                adder.finish()
            }
            Counts::Wide(counts) => counts.add_records(records, k, strand),
            Counts::Bytes(counts) => {
                for record in records {
                    if record.len() >= k {
                        counts.add_record(record, k, strand)?;
                    }
                }
                Ok(())
            }
        }
    }

    /// Consume another counter with the same k and strand mode, adding its counts.
    /// Keys remain packed; no DNA decoding or per-key allocation is needed for k <= 256.
    /// On overflow, earlier entries may have been merged; the overflowing count is unchanged.
    pub fn merge(&mut self, other: Self) -> Result<(), Error> {
        if self.k != other.k || self.strand != other.strand {
            return Err(Error::IncompatibleCounters);
        }
        match (&mut self.counts, other.counts) {
            (Counts::Packed(target), Counts::Packed(source)) => {
                // Keys are routed by this counter's own mixer and partitions.
                for (key, delta) in source.entries() {
                    target.add_key(key, delta)?;
                }
                Ok(())
            }
            (Counts::Wide(target), Counts::Wide(source)) => target.merge(&source),
            (Counts::Bytes(target), Counts::Bytes(source)) => target.merge(source),
            _ => unreachable!("matching k selects matching representations"),
        }
    }

    pub(crate) fn from_counts(
        k: usize,
        strand: StrandMode,
        counts: Counts,
        output_threads: usize,
    ) -> Self {
        Self {
            counts,
            output_threads: output_threads.max(1),
            strand,
            k,
        }
    }
    /// Return the k-mer length of this counter.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Return the strand mode of this counter.
    pub fn strand(&self) -> StrandMode {
        self.strand
    }

    /// Return the number of distinct k-mers counted so far.
    pub fn len(&self) -> usize {
        match &self.counts {
            Counts::Packed(counts) => counts.len(),
            Counts::Wide(counts) => counts.len(),
            Counts::Bytes(counts) => counts.len(),
        }
    }

    /// Return whether no valid k-mers have been counted.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Stream FASTA or FASTQ records from `reader`, auto-detecting gzip
    /// compression from content, and add their k-mers to this counter.
    pub fn add_reader(&mut self, reader: impl Read + Send + 'static) -> io::Result<InputStats> {
        let mut stream = input::Stream::serial(self);
        stream.add_reader(reader)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from the file at `path`, auto-detecting
    /// gzip compression from content, and add their k-mers to this counter.
    pub fn add_file(&mut self, path: impl AsRef<Path>) -> io::Result<InputStats> {
        let mut stream = input::Stream::serial(self);
        stream.add_file(path)?;
        stream.finish()
    }

    /// Stream FASTA or FASTQ records from each file in `paths` in order,
    /// auto-detecting gzip compression from content, and add their k-mers to
    /// this counter.
    pub fn add_files<P: AsRef<Path>>(
        &mut self,
        paths: impl IntoIterator<Item = P>,
    ) -> io::Result<InputStats> {
        let mut stream = input::Stream::serial(self);
        for path in paths {
            stream.add_file(path)?;
        }
        stream.finish()
    }

    /// Write headerless `KMER<TAB>COUNT` rows. For k <= 32 they come in the
    /// order of the k-mers' hashes, the same in every run and for any number
    /// of threads; otherwise in unspecified order.
    ///
    /// Reuses stack buffers for packed keys and decimal counts; larger keys are
    /// borrowed from the table. No per-row heap allocation is needed. Wrap files
    /// or stdout in a [`io::BufWriter`] to batch writes. This method does not flush
    /// the writer; write failures may leave partial output.
    pub fn write_tsv(&self, writer: impl Write) -> io::Result<Summary> {
        self.write_tsv_filtered(CountFilter::default(), writer)
    }

    /// Iterate over distinct uppercase DNA keys and their counts, in unspecified order.
    ///
    /// Each yielded key is an owned byte vector. Packed keys are decoded lazily;
    /// collecting or formatting output is separate from counting.
    ///
    /// ```
    /// use merkat::{Counter, StrandMode};
    /// use std::collections::HashMap;
    ///
    /// let mut counter = Counter::new(3, StrandMode::Canonical).unwrap();
    /// counter.add_record(b"ACGT").unwrap();
    /// let counts: HashMap<Vec<u8>, u64> = counter.counts().collect();
    /// assert_eq!(counts[b"ACG".as_slice()], 2);
    /// ```
    pub fn counts(&self) -> impl Iterator<Item = (Vec<u8>, u64)> + '_ {
        self.counts_filtered(CountFilter::default())
    }
}
/// Decode the k <= 32 bases of a packed key into the first k bytes of the
/// result; the remaining bytes are unspecified.
#[inline(always)]
fn decode_packed32(key: u64, k: usize) -> [u8; 32] {
    debug_assert!((1..=32).contains(&k));
    // Left-align the key: the first base occupies the top two bits, so the
    // big-endian bytes hold four bases each, in order.
    let aligned = key << (64 - 2 * k);
    #[cfg(target_arch = "aarch64")]
    // SAFETY: NEON is mandatory on aarch64; all loads and stores are in bounds.
    unsafe {
        use core::arch::aarch64::*;
        const LOW: [u8; 16] = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3];
        const HIGH: [u8; 16] = [4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7];
        const SHIFTS: [i8; 16] = [-6, -4, -2, 0, -6, -4, -2, 0, -6, -4, -2, 0, -6, -4, -2, 0];
        let bytes = vcreate_u8(aligned.swap_bytes());
        let bytes = vcombine_u8(bytes, bytes);
        let shifts = vld1q_s8(SHIFTS.as_ptr());
        let mask = vdupq_n_u8(3);
        let letters = vld1q_u8(b"ACGTACGTACGTACGT".as_ptr());
        let expand = |indices: [u8; 16]| {
            let replicated = vqtbl1q_u8(bytes, vld1q_u8(indices.as_ptr()));
            let codes = vandq_u8(vshlq_u8(replicated, shifts), mask);
            vqtbl1q_u8(letters, codes)
        };
        let mut dna = [0; 32];
        vst1q_u8(dna.as_mut_ptr(), expand(LOW));
        vst1q_u8(dna.as_mut_ptr().add(16), expand(HIGH));
        dna
    }
    #[cfg(target_arch = "x86_64")]
    // SAFETY: SSE2 is part of the x86-64 baseline; the stores are in bounds.
    unsafe {
        use core::arch::x86_64::*;
        // Byte i holds bases 4i..4i + 4, the first in its top two bits.
        let bytes = _mm_cvtsi64_si128(aligned.swap_bytes() as i64);
        let two_bits = _mm_set1_epi8(3);
        // The four bases of every byte, as codes. A 16-bit shift moves bits
        // between neighbouring bytes, but never into the two bits kept.
        let first = _mm_and_si128(_mm_srli_epi16::<6>(bytes), two_bits);
        let second = _mm_and_si128(_mm_srli_epi16::<4>(bytes), two_bits);
        let third = _mm_and_si128(_mm_srli_epi16::<2>(bytes), two_bits);
        let fourth = _mm_and_si128(bytes, two_bits);
        // Interleave them back into base order.
        let leading = _mm_unpacklo_epi8(first, second);
        let trailing = _mm_unpacklo_epi8(third, fourth);
        // A, C, G and T are 65, 67, 71 and 84: 65 + 2 * code, plus 2 from G
        // on, plus 11 more for T.
        let letters = |codes| {
            let from_g = _mm_and_si128(_mm_cmpgt_epi8(codes, _mm_set1_epi8(1)), _mm_set1_epi8(2));
            let only_t = _mm_and_si128(_mm_cmpeq_epi8(codes, two_bits), _mm_set1_epi8(11));
            let ascii = _mm_add_epi8(_mm_set1_epi8(b'A' as i8), _mm_add_epi8(codes, codes));
            _mm_add_epi8(ascii, _mm_add_epi8(from_g, only_t))
        };
        let mut dna = [0; 32];
        _mm_storeu_si128(
            dna.as_mut_ptr().cast(),
            letters(_mm_unpacklo_epi16(leading, trailing)),
        );
        _mm_storeu_si128(
            dna.as_mut_ptr().add(16).cast(),
            letters(_mm_unpackhi_epi16(leading, trailing)),
        );
        dna
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        let mut dna = [0; 32];
        decode_packed_into(aligned, &mut dna);
        dna
    }
}

// Specialize by strand once per record, leaving no reverse-complement work in
// the forward-only loop. Callers guarantee 1 <= k <= 32.
fn visit_packed(
    sequence: &[u8],
    k: usize,
    strand: StrandMode,
    emit: impl FnMut(u64) -> Result<(), Error>,
) -> Result<(), Error> {
    match strand {
        StrandMode::Forward => visit_packed_record::<false>(sequence, k, emit),
        StrandMode::Canonical => visit_packed_record::<true>(sequence, k, emit),
    }
}

fn visit_packed_record<const CANONICAL: bool>(
    sequence: &[u8],
    k: usize,
    mut emit: impl FnMut(u64) -> Result<(), Error>,
) -> Result<(), Error> {
    // Right-shifting an all-ones mask also handles k = 32 without a shift by 64.
    let mask = u64::MAX >> (64 - 2 * k);
    let high_shift = 2 * (k - 1);
    let (mut forward, mut reverse) = (0_u64, 0_u64);
    let mut valid_run = 0;

    for &byte in sequence {
        let base = DNA_BASES[byte as usize];
        if base == u8::MAX {
            forward = 0;
            reverse = 0;
            valid_run = 0;
            continue;
        }
        let base = u64::from(base);
        forward = ((forward << 2) | base) & mask;
        if CANONICAL {
            reverse = (reverse >> 2) | ((base ^ 3) << high_shift);
        }
        valid_run = (valid_run + 1).min(k);
        if valid_run < k {
            continue;
        }

        // A=0, C=1, G=2, T=3 makes numeric and lexicographic order agree.
        let key = if CANONICAL {
            forward.min(reverse)
        } else {
            forward
        };
        emit(key)?;
    }
    Ok(())
}

/// Call `emit` with the k-mers of a record of `32 (T - 1) + 1` to `32 T`
/// bases, 33 to 256, as the high part of their words and the lowest.
fn visit_words<const T: usize, H: HighKey>(
    sequence: &[u8],
    k: usize,
    strand: StrandMode,
    mut emit: impl FnMut(H, u64) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut words = |words: &[u64; T]| {
        let (high, lo) = H::of_words(words);
        emit(high, lo)
    };
    match strand {
        StrandMode::Forward => visit_words_record::<T, false>(sequence, k, &mut words),
        StrandMode::Canonical => visit_words_record::<T, true>(sequence, k, &mut words),
    }
}

/// [`visit_words`] of `T` words, the lowest first.
fn visit_words_record<const T: usize, const CANONICAL: bool>(
    sequence: &[u8],
    k: usize,
    mut emit: impl FnMut(&[u64; T]) -> Result<(), Error>,
) -> Result<(), Error> {
    // The highest word holds 2..=64 bits.
    let top_bits = 2 * k - 64 * (T - 1);
    let top_mask = u64::MAX >> (64 - top_bits);
    let top_shift = top_bits - 2;
    let (mut forward, mut reverse) = ([0_u64; T], [0_u64; T]);
    let mut valid_run = 0;

    for &byte in sequence {
        let base = DNA_BASES[byte as usize];
        if base == u8::MAX {
            (forward, reverse) = ([0; T], [0; T]);
            valid_run = 0;
            continue;
        }
        let base = u64::from(base);
        for word in (1..T).rev() {
            forward[word] = (forward[word] << 2) | (forward[word - 1] >> 62);
        }
        forward[T - 1] &= top_mask;
        forward[0] = (forward[0] << 2) | base;
        if CANONICAL {
            for word in 0..T - 1 {
                reverse[word] = (reverse[word] >> 2) | (reverse[word + 1] << 62);
            }
            reverse[T - 1] = (reverse[T - 1] >> 2) | ((base ^ 3) << top_shift);
        }
        valid_run = (valid_run + 1).min(k);
        if valid_run < k {
            continue;
        }
        // A=0, C=1, G=2, T=3 makes numeric and lexicographic order agree.
        // Which strand is smaller is as good as random, so it is found and
        // chosen without a branch: the highest words that differ decide.
        let mut smaller = false;
        if CANONICAL {
            for word in 0..T {
                smaller = std::hint::select_unpredictable(
                    reverse[word] == forward[word],
                    smaller,
                    reverse[word] < forward[word],
                );
            }
        }
        emit(std::hint::select_unpredictable(smaller, &reverse, &forward))?;
    }
    Ok(())
}

fn decode_packed(key: u64, k: usize) -> Vec<u8> {
    decode_packed32(key, k)[..k].to_vec()
}

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
fn decode_packed_into(mut key: u64, dna: &mut [u8]) {
    for base in dna.iter_mut().rev() {
        *base = b"ACGT"[(key & 3) as usize];
        key >>= 2;
    }
}

// On its own, so that the loop over the bases of a k-mer has all registers.
#[inline(never)]
fn visit_bytes(
    sequence: &[u8],
    k: usize,
    strand: StrandMode,
    mut emit: impl FnMut(&[u8]) -> Result<(), Error>,
) -> Result<(), Error> {
    if sequence.len() < k {
        return Ok(());
    }
    let mut normalized = Vec::with_capacity(sequence.len());
    let mut reverse_complement = if strand.is_canonical() {
        vec![0; k]
    } else {
        Vec::new()
    };

    for &byte in sequence {
        let base = DNA_BASES[byte as usize];
        if base == u8::MAX {
            normalized.clear();
            continue;
        }
        normalized.push(b"ACGT"[base as usize]);
        if normalized.len() < k {
            continue;
        }
        let kmer = &normalized[normalized.len() - k..];
        let key = if strand.is_canonical() {
            for (complement, &b) in reverse_complement.iter_mut().zip(kmer.iter().rev()) {
                // Without a table, so that it is vectorized: C and G have the
                // second bit set, and A and T do not.
                *complement = b ^ if b & 2 == 0 { b'A' ^ b'T' } else { b'C' ^ b'G' };
            }
            kmer.min(reverse_complement.as_slice())
        } else {
            kmer
        };
        emit(key)?;
    }
    Ok(())
}

/// Add `delta` to the count of `key`, which is copied only if it is new.
fn add_delta(
    map: &mut ByteMap,
    key: impl AsRef<[u8]> + Into<Vec<u8>>,
    delta: u64,
) -> Result<(), Error> {
    if let Some(count) = map.get_mut(key.as_ref()) {
        *count = count.checked_add(delta).ok_or(Error::CountOverflow)?;
    } else {
        map.try_reserve(1)?;
        map.insert(key.into(), delta);
    }
    Ok(())
}

/// The next of the numbers that tests make their data of, after `state`,
/// which must not be zero.
#[cfg(test)]
pub(crate) fn random(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

/// Replace every stored count; tests use this to construct overflow cases.
#[cfg(test)]
impl Counts {
    fn set_counts(&mut self, count: u64) {
        match self {
            Counts::Packed(counts) => counts
                .tables_mut()
                .iter_mut()
                .for_each(|table| table.set_counts(count)),
            Counts::Wide(counts) => counts.set_counts(count),
            Counts::Bytes(counts) => counts.set_counts(count),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Representative k values covering every backend width and boundary.
    const TEST_KS: &[usize] = &[1, 4, 32, 33, 41, 64, 65, 129];

    fn assert_counts(counter: &Counter, expected: &[(&str, u64)]) {
        let expected: HashMap<Vec<u8>, u64> = expected
            .iter()
            .map(|(key, count)| (key.as_bytes().to_vec(), *count))
            .collect();
        assert_eq!(counter.counts().collect::<HashMap<_, _>>(), expected);
    }

    #[test]
    fn whole_key_decoder_matches_simple_loop_for_every_length() {
        let mut state = 42_u64;
        for _ in 0..1024 {
            crate::random(&mut state);
            for k in 1..=32 {
                let key = state & (u64::MAX >> (64 - 2 * k));
                let expected: Vec<u8> = (0..k)
                    .map(|index| b"ACGT"[((key >> (2 * (k - 1 - index))) & 3) as usize])
                    .collect();
                assert_eq!(&decode_packed32(key, k)[..k], expected, "k={k}");
            }
        }
    }

    #[test]
    fn full_width_keys_preserve_high_bits_and_leading_as() {
        for k in [32, 40, 48, 64, 96, 128] {
            let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
            counter.add_record(&vec![b'T'; k + 1]).unwrap();
            counter.add_record(&vec![b'A'; k]).unwrap();
            let leading_as = format!("{}C", "A".repeat(k - 1));
            counter.add_record(leading_as.as_bytes()).unwrap();
            assert_counts(
                &counter,
                &[(&"T".repeat(k), 2), (&"A".repeat(k), 1), (&leading_as, 1)],
            );

            let mut canonical = Counter::new(k, StrandMode::Canonical).unwrap();
            canonical.add_record(&vec![b'T'; k + 1]).unwrap();
            canonical.add_record(&vec![b'A'; k]).unwrap();
            assert_counts(&canonical, &[(&"A".repeat(k), 3)]);
        }
    }

    #[test]
    fn every_invalid_byte_breaks_runs_for_all_backends() {
        for k in [3, 32, 40, 48, 64, 96, 128, 160, 192, 224, 256, 257] {
            let mut record = Vec::new();
            for byte in 0..=u8::MAX {
                if b"ACGTacgt".contains(&byte) {
                    continue;
                }
                record.extend(std::iter::repeat_n(b'A', k - 1));
                record.push(byte);
            }
            record.extend(std::iter::repeat_n(b'A', k));
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let mut counter = Counter::new(k, strand).unwrap();
                counter.add_record(&record).unwrap();
                assert_counts(&counter, &[(&"A".repeat(k), 1)]);
            }
        }
    }

    #[test]
    fn rejects_invalid_k_and_unrepresentable_capacity() {
        assert!(matches!(
            Counter::new(0, StrandMode::Canonical),
            Err(Error::InvalidK)
        ));
        assert!(matches!(
            Counter::with_capacity(0, StrandMode::Canonical, usize::MAX),
            Err(Error::InvalidK)
        ));
        for k in [31, 33, 129, 257] {
            assert!(matches!(
                Counter::with_capacity(k, StrandMode::Canonical, usize::MAX),
                Err(Error::ReserveFailed)
            ));
        }
    }

    #[test]
    fn tsv_formats_decimal_boundaries_and_maximum_counts() {
        for k in [1, 33, 257] {
            let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
            counter.add_record(&vec![b'A'; k]).unwrap();
            let mut values = vec![u64::MAX];
            for exponent in 0..=19 {
                let power = 10_u64.pow(exponent);
                values.extend([power - 1, power, power + 1]);
            }
            for value in values.into_iter().filter(|&value| value > 0) {
                counter.counts.set_counts(value);
                let mut output = Vec::new();
                counter.write_tsv(&mut output).unwrap();
                assert_eq!(output, format!("{}\t{value}\n", "A".repeat(k)).as_bytes());
            }
        }
    }

    #[test]
    fn tsv_handles_short_writes_and_propagates_write_failures() {
        struct Writer {
            bytes: Vec<u8>,
            remaining: usize,
        }
        impl Write for Writer {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                if self.remaining == 0 {
                    return Err(io::Error::other("injected output failure"));
                }
                let len = bytes.len().min(self.remaining).min(2);
                self.bytes.extend_from_slice(&bytes[..len]);
                self.remaining -= len;
                Ok(len)
            }
            fn flush(&mut self) -> io::Result<()> {
                panic!("write_tsv must leave flushing to the caller")
            }
        }
        for k in [3, 33, 129] {
            let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
            counter.add_record(&vec![b'A'; k]).unwrap();
            let expected = format!("{}\t1\n", "A".repeat(k));
            for remaining in [0, 2, k, k + 1, expected.len()] {
                let mut writer = Writer {
                    bytes: Vec::new(),
                    remaining,
                };
                let result = counter.write_tsv(&mut writer);
                if remaining == expected.len() {
                    result.unwrap();
                } else {
                    assert_eq!(result.unwrap_err().kind(), io::ErrorKind::Other);
                }
                assert_eq!(writer.bytes, &expected.as_bytes()[..remaining]);
            }
        }
    }

    #[test]
    fn matches_naive_counts_and_tsv_on_mixed_records() {
        let mut state = 42_u64;
        let mut records: Vec<Vec<u8>> = (0..32)
            .map(|len| {
                (0..len)
                    .map(|_| {
                        crate::random(&mut state);
                        b"ACGTacgtN-"[(state % 10) as usize]
                    })
                    .collect()
            })
            .collect();

        // Exercise every backend, full-width keys, palindromes, and long valid runs.
        records.push(b"ACGT".to_vec());
        for len in [31, 32, 33, 64, 65, 96, 97, 128, 129, 1024] {
            let valid: Vec<u8> = (0..len)
                .map(|_| {
                    crate::random(&mut state);
                    b"ACGTacgt"[(state % 8) as usize]
                })
                .collect();
            let mut ambiguous = valid.clone();
            for base in ambiguous.iter_mut().skip(31).step_by(97) {
                *base = b'N';
            }
            records.extend([valid, ambiguous]);
        }

        for &k in TEST_KS {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                // Grown from the least capacity.
                let mut counter = Counter::with_capacity(k, strand, 1).unwrap();
                let mut tsv = Vec::new();
                counter.write_tsv(&mut tsv).unwrap();
                assert!(counter.is_empty() && tsv.is_empty());
                let mut expected = HashMap::new();
                for record in records.iter().chain(&records) {
                    counter.add_record(record).unwrap();
                    for window in record.windows(k) {
                        let mut key = window.to_ascii_uppercase();
                        if !key.iter().all(|base| b"ACGT".contains(base)) {
                            continue;
                        }
                        if strand.is_canonical() {
                            let reverse: Vec<u8> = key
                                .iter()
                                .rev()
                                .map(|base| match base {
                                    b'A' => b'T',
                                    b'C' => b'G',
                                    b'G' => b'C',
                                    b'T' => b'A',
                                    _ => unreachable!(),
                                })
                                .collect();
                            key = key.min(reverse);
                        }
                        *expected.entry(key).or_insert(0_u64) += 1;
                    }
                    assert_eq!(
                        counter.counts().collect::<HashMap<_, _>>(),
                        expected,
                        "k={k}, strand={strand:?}, record length={}",
                        record.len()
                    );
                }
                counter.write_tsv(&mut tsv).unwrap();
                let mut rows: Vec<_> = tsv.split(|&b| b == b'\n').map(Vec::from).collect();
                // The last row ends in a newline, after which is nothing.
                let expected = expected.into_iter();
                let expected = expected.map(|(key, count)| [key, format!("\t{count}").into_bytes()].concat());
                let mut expected: Vec<_> = expected.chain([Vec::new()]).collect();
                rows.sort();
                expected.sort();
                assert_eq!(rows, expected, "k={k}, strand={strand:?}");
            }
        }
    }

    #[test]
    fn overflow_keeps_earlier_windows_and_stops_before_later_ones() {
        for k in [1, 32, 33, 129, 257] {
            for strand in [StrandMode::Forward, StrandMode::Canonical] {
                let mut counter = Counter::new(k, strand).unwrap();
                counter.add_record(&vec![b'A'; k]).unwrap();
                counter.counts.set_counts(u64::MAX);
                let mut record = vec![b'C'];
                record.extend(vec![b'A'; k + 1]);
                record.push(b'G');
                assert_eq!(counter.add_record(&record), Err(Error::CountOverflow));
                let first = format!("C{}", "A".repeat(k - 1));
                assert_counts(&counter, &[(&"A".repeat(k), u64::MAX), (&first, 1)]);
            }
        }
    }
}
