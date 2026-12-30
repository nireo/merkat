use std::fs::File;
use std::io::{BufReader, Cursor};
use std::path::PathBuf;
use std::sync::{Arc, Mutex, PoisonError};

use merkat::database::{DatabaseReader, Positioned};
use merkat::files::{self, OutputFormat};
use merkat::input::{self, Progress};
use merkat::{
    Action, CountFilter, Counter, CountsAlong, Database, DiskCounter, DiskCounts, Dump, Filter,
    InputStats, Limit, Matrix, ParallelCounter, Profile, ReadsSummary, SetOperation, StrandMode,
};
use pyo3::buffer::PyUntypedBuffer;
use pyo3::exceptions::{
    PyMemoryError, PyOSError, PyOverflowError, PyRuntimeError, PyTypeError, PyValueError,
};
use pyo3::ffi;
use pyo3::prelude::*;
use pyo3::types::{
    PyBool, PyByteArray, PyBytes, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple,
};

const IO_BUFFER_SIZE: usize = 64 * 1024;
const RECORD_BATCH_BYTES: usize = 1024 * 1024;
const QUERY_BATCH_ITEMS: usize = 4096;
const SIGNAL_CHECK_STRIDE: usize = 65_536;

fn map_error(error: merkat::Error) -> PyErr {
    match error {
        merkat::Error::InvalidK
        | merkat::Error::IncompatibleCounters
        | merkat::Error::InvalidThreads => PyValueError::new_err(error.to_string()),
        merkat::Error::CountOverflow => PyOverflowError::new_err(error.to_string()),
        merkat::Error::ReserveFailed => PyMemoryError::new_err(error.to_string()),
        merkat::Error::WorkerFailed => PyRuntimeError::new_err(error.to_string()),
        merkat::Error::TemporaryFile => PyOSError::new_err(error.to_string()),
    }
}

fn map_io_error(error: std::io::Error) -> PyErr {
    if let Some(merkat_err) = error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<merkat::Error>())
    {
        return map_error(*merkat_err);
    }
    if error.kind() == std::io::ErrorKind::InvalidInput {
        return PyValueError::new_err(error.to_string());
    }
    PyErr::from(error)
}

fn make_filter(min_count: u64, max_count: Option<u64>) -> CountFilter {
    CountFilter { min_count, max_count }
}

/// An error about what was given.
fn wrong<T>(message: impl Into<String>) -> PyResult<T> {
    Err(PyValueError::new_err(message.into()))
}

/// `path` itself rather than an iterable of paths.
fn is_path(path: &Bound<'_, PyAny>) -> PyResult<bool> {
    Ok(path.is_instance_of::<PyString>() || path.hasattr("__fspath__")?)
}

enum SeqBytes<'a> {
    Borrowed(&'a [u8]),
    Owned(Vec<u8>),
}

impl SeqBytes<'_> {
    fn as_slice(&self) -> &[u8] {
        match self {
            Self::Borrowed(s) => s,
            Self::Owned(v) => v.as_slice(),
        }
    }
}

/// Extract sequence bytes from `str`, `bytes`, or a 1-D byte buffer (`bytearray`,
/// `memoryview`, `mmap`, etc.). Immutable `str`/`bytes` are borrowed zero-copy;
/// mutable/generic buffers are copied into an owned `Vec<u8>` so they are safe
/// to read across `py.detach`.
fn extract_seq_bytes<'a>(obj: &'a Bound<'_, PyAny>) -> PyResult<SeqBytes<'a>> {
    if let Ok(s) = obj.cast::<PyString>() {
        return Ok(SeqBytes::Borrowed(s.to_str()?.as_bytes()));
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(SeqBytes::Borrowed(b.as_bytes()));
    }
    if let Ok(buf) = PyUntypedBuffer::get(obj) {
        if buf.dimensions() != 1 || buf.item_size() != 1 || buf.suboffsets().is_some() {
            return Err(PyTypeError::new_err(
                "expected str, bytes, or a 1-D byte buffer",
            ));
        }
        let n = buf.shape()[0];
        let mut out = Vec::with_capacity(n);
        if n > 0 {
            let base = buf.buf_ptr() as *const u8;
            if buf.is_c_contiguous() {
                // SAFETY: `buf` is a valid C-contiguous 1-D byte buffer of length `n`.
                let slice = unsafe { std::slice::from_raw_parts(base, n) };
                out.extend_from_slice(slice);
            } else {
                let stride = buf.strides()[0];
                for i in 0..n {
                    // SAFETY: `i < shape[0]` with no suboffsets; offset is in bounds of `buf`.
                    let byte = unsafe { *base.offset(i as isize * stride) };
                    out.push(byte);
                }
            }
        }
        return Ok(SeqBytes::Owned(out));
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, or a 1-D byte buffer",
    ))
}

/// Reject passing a bare sequence (`str`, `bytes`, `bytearray`, `memoryview`)
/// where an iterable of sequences is expected.
fn reject_single_sequence(obj: &Bound<'_, PyAny>, fn_name: &str) -> PyResult<()> {
    if obj.is_instance_of::<PyString>()
        || obj.is_instance_of::<PyBytes>()
        || obj.is_instance_of::<PyByteArray>()
        || PyUntypedBuffer::get(obj).is_ok()
    {
        return Err(PyTypeError::new_err(format!(
            "{fn_name} expects an iterable of sequences, not a single str/bytes/buffer"
        )));
    }
    Ok(())
}

fn extract_paths(paths: &Bound<'_, PyAny>) -> PyResult<Vec<PathBuf>> {
    if is_path(paths)? {
        return Ok(vec![paths.extract::<PathBuf>()?]);
    }
    if paths.is_instance_of::<PyBytes>() || paths.is_instance_of::<PyByteArray>() {
        return Err(PyTypeError::new_err(
            "paths must be str, os.PathLike, or an iterable of them",
        ));
    }
    paths.try_iter()?.map(|path| path?.extract()).collect()
}

#[derive(Clone, Copy)]
enum PackedBufKind {
    Words { signed: bool, big_endian: Option<bool> },
    Bytes,
}

fn classify_packed_format(fmt: &str, item_size: usize) -> Option<PackedBufKind> {
    let (big_endian, code) = match fmt.as_bytes() {
        [c] => (None, *c),
        [b'@' | b'=', c] => (None, *c),
        [b'<', c] => (Some(false), *c),
        [b'>' | b'!', c] => (Some(true), *c),
        _ => return None,
    };
    match code {
        b'Q' | b'L' if item_size == 8 => Some(PackedBufKind::Words { signed: false, big_endian }),
        b'q' | b'l' if item_size == 8 => Some(PackedBufKind::Words { signed: true, big_endian }),
        b'B' if item_size == 1 => Some(PackedBufKind::Bytes),
        _ => None,
    }
}

/// Extract 2-bit packed `u64` keys from either a 1-D buffer (`uint64`, `int64`,
/// or native-endian `B` byte buffer whose length is a multiple of 8, handling
/// explicit `<`/`>`/`!` endianness and arbitrary strides) or a non-buffer
/// iterable of integers.
fn extract_packed_keys(keys: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
    if let Ok(buf) = PyUntypedBuffer::get(keys) {
        if buf.dimensions() != 1 {
            return Err(PyValueError::new_err(format!(
                "expected a 1-D buffer for packed keys, got {}-D",
                buf.dimensions()
            )));
        }
        if buf.suboffsets().is_some() {
            return Err(PyTypeError::new_err(
                "buffers with suboffsets are not supported",
            ));
        }
        let fmt = buf.format().to_str().unwrap_or("");
        let kind = classify_packed_format(fmt, buf.item_size()).ok_or_else(|| {
            PyTypeError::new_err(format!(
                "unsupported buffer format {fmt:?} (itemsize={}) for packed u64 keys",
                buf.item_size()
            ))
        })?;
        let n = buf.shape()[0];
        let base = buf.buf_ptr() as *const u8;
        return match kind {
            PackedBufKind::Bytes => {
                if !buf.is_c_contiguous() {
                    return Err(PyValueError::new_err(
                        "byte buffers for packed keys must be C-contiguous",
                    ));
                }
                if !n.is_multiple_of(8) {
                    return Err(PyValueError::new_err(
                        "byte buffer length must be a multiple of 8 bytes",
                    ));
                }
                let count = n / 8;
                let mut out = Vec::with_capacity(count);
                for i in 0..count {
                    // SAFETY: `buf` is C-contiguous with `n == count * 8` bytes.
                    let raw = unsafe { std::ptr::read_unaligned(base.add(i * 8).cast::<[u8; 8]>()) };
                    out.push(u64::from_ne_bytes(raw));
                }
                Ok(out)
            }
            PackedBufKind::Words { signed, big_endian } => {
                let stride = buf.strides()[0];
                let negative = if signed { 1 << 63 } else { 0 };
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    // SAFETY: `i < shape[0]` with `item_size == 8` and no suboffsets.
                    let raw = unsafe {
                        std::ptr::read_unaligned(base.offset(i as isize * stride).cast::<[u8; 8]>())
                    };
                    let val = match big_endian {
                        None => u64::from_ne_bytes(raw),
                        Some(false) => u64::from_le_bytes(raw),
                        Some(true) => u64::from_be_bytes(raw),
                    };
                    if val & negative != 0 {
                        return wrong("packed keys must be non-negative");
                    }
                    out.push(val);
                }
                Ok(out)
            }
        };
    }

    if keys.is_instance_of::<PyString>() {
        return Err(PyTypeError::new_err(
            "expected a uint64 buffer or iterable of ints, not str",
        ));
    }
    keys.try_iter()?.map(|key| key?.extract()).collect()
}

fn parse_memory_size(value: &Bound<'_, PyAny>) -> PyResult<u64> {
    if value.is_instance_of::<PyInt>() {
        let size: u64 = value.extract()?;
        if size < files::MIN_MEMORY {
            return wrong("memory must be at least 64 MiB (67108864 bytes)");
        }
        return Ok(size);
    }
    if let Ok(value) = value.cast::<PyString>() {
        return files::parse_size(value.to_str()?).or_else(wrong);
    }
    Err(PyTypeError::new_err(
        "memory must be an int (bytes) or str (such as '4G' or '500M')",
    ))
}

/// `threads`, or every core if it is `None`, as `merkat count` takes.
fn threads_or_all(threads: Option<usize>) -> PyResult<usize> {
    match threads {
        Some(0) => Err(map_error(merkat::Error::InvalidThreads)),
        threads => Ok(threads.unwrap_or_else(files::all_cores)),
    }
}

/// The bytes of `memory`, or three quarters of the machine's if it is `None`,
/// as `merkat count` takes.
fn memory_or_default(memory: Option<&Bound<'_, PyAny>>) -> PyResult<u64> {
    memory.map_or_else(|| Ok(files::default_memory()), parse_memory_size)
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

/// Progress hook that periodically re-attaches to Python to check pending
/// signals (such as Ctrl-C / `KeyboardInterrupt`) during long streaming I/O.
fn signal_progress_callback(
    interrupted: &Mutex<Option<PyErr>>,
) -> impl Fn(Progress<'_>) -> std::io::Result<()> + Sync + '_ {
    move |_| {
        let err = Python::attach(|py| py.check_signals().err());
        if let Some(py_err) = err {
            let mut slot = interrupted.lock().unwrap_or_else(PoisonError::into_inner);
            slot.get_or_insert(py_err);
            return Err(std::io::Error::new(
                std::io::ErrorKind::Interrupted,
                "interrupted by signal",
            ));
        }
        Ok(())
    }
}

fn finish_with_signal<T>(
    result: std::io::Result<T>,
    interrupted: Mutex<Option<PyErr>>,
) -> PyResult<T> {
    match interrupted.into_inner().unwrap_or_else(PoisonError::into_inner) {
        Some(error) => Err(error),
        None => result.map_err(map_io_error),
    }
}

/// The count of a k-mer, or `default` if there is none.
fn count_or_default(py: Python<'_>, count: u64, default: GetDefault) -> PyResult<Py<PyAny>> {
    match (count, default) {
        (0, GetDefault::Value(value)) => Ok(value),
        (count, _) => Ok(count.into_pyobject(py)?.into_any().unbind()),
    }
}

/// A k-mer, as a `str`.
fn py_kmer<'py>(py: Python<'py>, kmer: &[u8]) -> Bound<'py, PyString> {
    PyString::new(py, std::str::from_utf8(kmer).expect("k-mers are ASCII"))
}

/// Refuse packed k-mers of more bases than a word has.
fn check_packed(k: usize, what: &str) -> PyResult<()> {
    match k {
        ..=32 => Ok(()),
        _ => wrong(format!("packed {what} require k <= 32")),
    }
}

fn out_of_range(k: usize) -> PyErr {
    PyValueError::new_err(format!("packed key out of range for k={k}"))
}

/// Two bytearrays of `n` pieces each, of `key` bytes and of eight, which
/// `fill` writes without the GIL.
fn export_buffers<'py>(
    py: Python<'py>,
    n: usize,
    key: usize,
    fill: impl FnOnce(std::slice::ChunksExactMut<'_, u8>, std::slice::ChunksExactMut<'_, u8>) + Send,
) -> PyResult<(Bound<'py, PyByteArray>, Bound<'py, PyByteArray>)> {
    let buffer = |size: usize| {
        let bytes = n.checked_mul(size);
        let bytes = bytes.ok_or_else(|| PyMemoryError::new_err("export buffer size overflow"))?;
        PyByteArray::new_with(py, bytes, |_| Ok(()))
    };
    let (keys, counts) = (buffer(key)?, buffer(8)?);
    // SAFETY: Both bytearrays are freshly created, not GC-tracked,
    // exclusively owned by this stack frame (unreachable from Python),
    // and kept alive across `detach`.
    let (key_bytes, count_bytes) = unsafe { (keys.as_bytes_mut(), counts.as_bytes_mut()) };
    py.detach(|| fill(key_bytes.chunks_exact_mut(key), count_bytes.chunks_exact_mut(8)));
    Ok((keys, counts))
}

/// Sentinel allowing `Counter.get(kmer, default=0)` to distinguish an omitted
/// default (returning `0`) from an explicit `default=None` (returning `None`).
enum GetDefault {
    Zero,
    Value(Py<PyAny>),
}

impl<'a, 'py> FromPyObject<'a, 'py> for GetDefault {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        Ok(Self::Value(obj.to_owned().unbind()))
    }
}

/// Record and base counts reported after reading FASTA/FASTQ/BAM files.
#[pyclass(name = "InputStats", module = "merkat", frozen, eq, hash, get_all)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct PyInputStats {
    records: u64,
    bases: u64,
}

impl From<InputStats> for PyInputStats {
    fn from(stats: InputStats) -> Self {
        Self {
            records: stats.records,
            bases: stats.bases,
        }
    }
}

#[pymethods]
impl PyInputStats {
    fn __repr__(&self) -> String {
        format!("InputStats(records={}, bases={})", self.records, self.bases)
    }
}

/// The bytes of `counts`, as native-endian `uint64`.
fn counts_buffer<'py>(py: Python<'py>, counts: Vec<u64>) -> PyResult<Bound<'py, PyByteArray>> {
    let length = counts
        .len()
        .checked_mul(8)
        .ok_or_else(|| PyMemoryError::new_err("query result buffer size overflow"))?;
    PyByteArray::new_with(py, length, |bytes| {
        for (bytes, count) in bytes.chunks_exact_mut(8).zip(counts) {
            bytes.copy_from_slice(&count.to_ne_bytes());
        }
        Ok(())
    })
}

/// How many of the sequences of an iterable are taken at a time.
struct Batch {
    items: usize,
    bytes: usize,
}

const ALL: Batch = Batch { items: usize::MAX, bytes: usize::MAX };
const RECORDS: Batch = Batch { items: usize::MAX, bytes: RECORD_BATCH_BYTES };
const QUERIES: Batch = Batch { items: QUERY_BATCH_ITEMS, bytes: usize::MAX };

/// Hand the sequences of an iterable, one after the other, and where each
/// ends to `take`, a batch of them at a time.
fn extract_sequences(
    py: Python<'_>,
    sequences: &Bound<'_, PyAny>,
    name: &str,
    batch: Batch,
    mut take: impl FnMut(&[u8], &[usize]) -> PyResult<()>,
) -> PyResult<()> {
    reject_single_sequence(sequences, name)?;
    let (mut bytes, mut ends) = (Vec::new(), Vec::new());
    for (index, item) in sequences.try_iter()?.enumerate() {
        if index.is_multiple_of(SIGNAL_CHECK_STRIDE) {
            py.check_signals()?;
        }
        let item = item?;
        let sequence = extract_seq_bytes(&item)?;
        let sequence = sequence.as_slice();
        // Not worth a copy, if it is a batch of its own.
        let alone = sequence.len() >= batch.bytes;
        if !alone {
            bytes.extend_from_slice(sequence);
            ends.push(bytes.len());
        }
        if !ends.is_empty() && (alone || ends.len() >= batch.items || bytes.len() >= batch.bytes) {
            take(&bytes, &ends)?;
            bytes.clear();
            ends.clear();
        }
        if alone {
            take(sequence, &[sequence.len()])?;
        }
    }
    if !ends.is_empty() {
        take(&bytes, &ends)?;
    }
    Ok(())
}

/// What lies between the `ends` in `bytes`.
fn pieces<'a>(bytes: &'a [u8], ends: &'a [usize]) -> impl Iterator<Item = &'a [u8]> {
    let mut start = 0;
    ends.iter().map(move |&end| {
        let piece = &bytes[start..end];
        start = end;
        piece
    })
}

/// A `.merkat` database that k-mers are looked up in without loading it, so it
/// may be larger than memory. Can be used by several Python threads at a time.
#[pyclass(name = "Database", module = "merkat", frozen)]
struct PyDatabase {
    inner: Mutex<Option<Arc<Database>>>,
    path: PathBuf,
    threads: usize,
}

impl PyDatabase {
    fn get_open(&self) -> PyResult<Arc<Database>> {
        let inner = self.inner.lock().unwrap_or_else(PoisonError::into_inner);
        inner.clone().map_or_else(|| wrong("database is closed"), Ok)
    }

    fn count(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        let bytes = extract_seq_bytes(kmer)?;
        self.get_open()?.get(bytes.as_slice()).map_err(map_io_error)
    }

    fn get_open_packed(&self) -> PyResult<Arc<Database>> {
        let database = self.get_open()?;
        check_packed(database.k(), "queries")?;
        Ok(database)
    }

    fn many_packed(&self, py: Python<'_>, keys: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let database = self.get_open_packed()?;
        let keys = extract_packed_keys(keys)?;
        py.detach(|| database.get_packed_many(&keys))
            .map_err(map_io_error)
    }

    fn along(&self, py: Python<'_>, sequence: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let database = self.get_open()?;
        let bytes = extract_seq_bytes(sequence)?;
        py.detach(|| database.counts_along(bytes.as_slice()))
            .map_err(map_io_error)
    }

    fn along_many(&self, py: Python<'_>, sequences: &Bound<'_, PyAny>) -> PyResult<CountsAlong> {
        let database = self.get_open()?;
        let mut along = None;
        let name = "counts_along_many()";
        extract_sequences(py, sequences, name, ALL, |bytes, ends| {
            let counts = py.detach(|| database.counts_along_many(pieces(bytes, ends)));
            along = Some(counts.map_err(map_io_error)?);
            Ok(())
        })?;
        match along {
            Some(along) => Ok(along),
            None => database.counts_along_many([]).map_err(map_io_error),
        }
    }

    fn iterate(&self, with_counts: bool) -> PyResult<PyDatabaseIterator> {
        let reader = self.get_open()?.reader().map_err(map_io_error)?;
        Ok(PyDatabaseIterator {
            reader: Some(reader),
            with_counts,
        })
    }
}

#[pymethods]
impl PyDatabase {
    #[new]
    #[pyo3(signature = (path, *, threads = None))]
    fn new(py: Python<'_>, path: PathBuf, threads: Option<usize>) -> PyResult<Self> {
        let threads = threads_or_all(threads)?;
        let database = py.detach(|| Database::open(&path)).map_err(map_io_error)?;
        Ok(Self {
            inner: Mutex::new(Some(Arc::new(database.with_threads(threads)))),
            path,
            threads,
        })
    }

    #[getter]
    fn k(&self) -> PyResult<usize> {
        Ok(self.get_open()?.k())
    }

    #[getter]
    fn canonical(&self) -> PyResult<bool> {
        Ok(self.get_open()?.header().strand.is_canonical())
    }

    /// The least count of the k-mers that were kept.
    #[getter]
    fn min_count(&self) -> PyResult<u64> {
        Ok(self.get_open()?.summary().filter.min_count)
    }

    /// The largest count of the k-mers that were kept, or `None`.
    #[getter]
    fn max_count(&self) -> PyResult<Option<u64>> {
        Ok(self.get_open()?.summary().filter.max_count)
    }

    fn __len__(&self) -> PyResult<usize> {
        usize::try_from(self.get_open()?.len())
            .map_err(|_| PyOverflowError::new_err("too many k-mers"))
    }

    fn __bool__(&self) -> PyResult<bool> {
        Ok(!self.get_open()?.is_empty())
    }

    fn __contains__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(self.count(kmer)? > 0)
    }

    fn __getitem__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        self.count(kmer)
    }

    /// Look up a k-mer count, returning `default` (0 if omitted) if absent.
    #[pyo3(signature = (kmer, default = GetDefault::Zero), text_signature = "(self, kmer, default=0)")]
    fn get(
        &self,
        py: Python<'_>,
        kmer: &Bound<'_, PyAny>,
        default: GetDefault,
    ) -> PyResult<Py<PyAny>> {
        count_or_default(py, self.count(kmer)?, default)
    }

    /// Look up many k-mers at once, returning a `list[int]` in input order.
    /// This is much faster than one at a time, and if the database is not in
    /// memory, the more the faster.
    fn get_many(&self, py: Python<'_>, kmers: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let database = self.get_open()?;
        let mut results = Vec::new();
        extract_sequences(py, kmers, "get_many()", ALL, |bytes, ends| {
            results = py
                .detach(|| database.get_many(pieces(bytes, ends)))
                .map_err(map_io_error)?;
            Ok(())
        })?;
        Ok(results)
    }

    /// Look up a 2-bit packed k-mer (`k <= 32`). Raises `ValueError` if
    /// `k > 32` or if `key` has nonzero bits above `2 * k`.
    fn get_packed(&self, key: u64) -> PyResult<u64> {
        let database = self.get_open_packed()?;
        if database.k() < 32 && key >> (2 * database.k()) != 0 {
            return Err(out_of_range(database.k()));
        }
        database.get_packed(key).map_err(map_io_error)
    }

    /// Look up many 2-bit packed k-mers (`k <= 32`), as `Counter.get_packed_many`.
    fn get_packed_many(&self, py: Python<'_>, keys: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        self.many_packed(py, keys)
    }

    /// Look up many 2-bit packed k-mers (`k <= 32`), returning a raw
    /// native-endian `uint64` `bytearray` (wrap with `numpy.frombuffer(..., dtype="uint64")`).
    fn get_packed_many_buffer<'py>(
        &self,
        py: Python<'py>,
        keys: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyByteArray>> {
        counts_buffer(py, self.many_packed(py, keys)?)
    }

    /// The counts of all k-mers of a sequence, from its first on. K-mers with
    /// other bases than A, C, G and T have none.
    fn counts_along(&self, py: Python<'_>, sequence: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        self.along(py, sequence)
    }

    /// The counts of all k-mers of a sequence, as a raw native-endian `uint64`
    /// `bytearray` (wrap with `numpy.frombuffer(..., dtype="uint64")`).
    fn counts_along_buffer<'py>(
        &self,
        py: Python<'py>,
        sequence: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyByteArray>> {
        counts_buffer(py, self.along(py, sequence)?)
    }

    /// The counts of all k-mers of every sequence of an iterable, a list for
    /// each, as `counts_along` gives them. They are looked up together, on
    /// all the threads of the database, which is much faster than one
    /// sequence at a time.
    fn counts_along_many<'py>(
        &self,
        py: Python<'py>,
        sequences: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyList>> {
        let along = self.along_many(py, sequences)?;
        let lists: PyResult<Vec<_>> = along.iter().map(|counts| PyList::new(py, counts)).collect();
        PyList::new(py, lists?)
    }

    /// As `counts_along_many`, as two raw native-endian `uint64`
    /// `bytearray`s: the counts of all the sequences, one after the other, and
    /// where those of each end. With NumPy, `np.split(np.frombuffer(counts,
    /// dtype="uint64"), np.frombuffer(ends, dtype="uint64")[:-1])` makes an
    /// array for each.
    fn counts_along_many_buffer<'py>(
        &self,
        py: Python<'py>,
        sequences: &Bound<'py, PyAny>,
    ) -> PyResult<(Bound<'py, PyByteArray>, Bound<'py, PyByteArray>)> {
        let (counts, ends) = self.along_many(py, sequences)?.into_parts();
        let ends = ends.into_iter().map(|end| end as u64).collect();
        Ok((counts_buffer(py, counts)?, counts_buffer(py, ends)?))
    }

    /// Return the k-mer count spectrum as sorted `(count, frequency)` pairs,
    /// which the database has stored; `all_counted` includes the k-mers that
    /// were counted but, by limits on their counts, left out.
    #[pyo3(signature = (*, all_counted = false))]
    fn histogram(&self, all_counted: bool) -> PyResult<Vec<(u64, u64)>> {
        let database = self.get_open()?;
        let summary = database.summary();
        Ok(if all_counted {
            summary.histogram.rows().to_vec()
        } else {
            summary.histogram.filtered(summary.filter).rows().to_vec()
        })
    }

    /// Iterate over all k-mers, in no particular order.
    fn __iter__(&self) -> PyResult<PyDatabaseIterator> {
        self.iterate(false)
    }

    /// Iterate over all `(kmer, count)` pairs, in no particular order.
    fn items(&self) -> PyResult<PyDatabaseIterator> {
        self.iterate(true)
    }

    /// Write the k-mers whose counts are within limits as headerless
    /// `KMER<TAB>COUNT` rows, in alphabetical order if `sorted`, and only
    /// those that start with `prefix` if there is one: canonical k-mers are
    /// the smaller of a k-mer and its reverse complement.
    #[pyo3(signature = (path, *, min_count = 1, max_count = None, sorted = false, prefix = None))]
    fn write_tsv(
        &self,
        py: Python<'_>,
        path: PathBuf,
        min_count: u64,
        max_count: Option<u64>,
        sorted: bool,
        prefix: Option<&str>,
    ) -> PyResult<()> {
        let database = self.get_open()?;
        let dump = Dump::new(self.threads)
            .filter(make_filter(min_count, max_count))
            .prefix(prefix.unwrap_or_default().as_bytes())
            .sorted(sorted);
        py.detach(|| files::write_dump(&database, &dump, &self.path, &path))
            .map_err(map_io_error)
    }

    /// Verify the checksums of everything, which takes reading all of it.
    /// Raises `OSError` if the database is damaged.
    fn verify(&self, py: Python<'_>) -> PyResult<()> {
        let database = self.get_open()?;
        py.detach(|| database.verify()).map_err(map_io_error)
    }

    fn close(&self) {
        *self.inner.lock().unwrap_or_else(PoisonError::into_inner) = None;
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> bool {
        self.close();
        false
    }

    fn __repr__(&self) -> String {
        match self.get_open() {
            Ok(database) => format!(
                "Database(k={}, canonical={}, len={})",
                database.k(),
                py_bool(database.header().strand.is_canonical()),
                database.len()
            ),
            Err(_) => "Database(closed)".to_owned(),
        }
    }
}

/// Streams the entries of a `Database`.
#[pyclass(name = "DatabaseIterator", module = "merkat")]
struct PyDatabaseIterator {
    reader: Option<DatabaseReader<BufReader<Positioned<File>>>>,
    with_counts: bool,
}

#[pymethods]
impl PyDatabaseIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        let Some(reader) = self.reader.as_mut() else {
            return Ok(None);
        };
        match reader.next_entry() {
            Ok(Some((kmer, count))) => {
                let kmer = py_kmer(py, kmer);
                Ok(Some(if self.with_counts {
                    (kmer, count).into_pyobject(py)?.into_any().unbind()
                } else {
                    kmer.into_any().unbind()
                }))
            }
            Ok(None) => {
                self.reader = None;
                Ok(None)
            }
            Err(error) => {
                self.reader = None;
                Err(map_io_error(error))
            }
        }
    }
}

/// Exact in-memory DNA k-mer counter backed by Rust.
#[pyclass(name = "Counter", module = "merkat")]
struct PyCounter {
    inner: Counter,
}

impl PyCounter {
    fn count(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        Ok(self.inner.get(extract_seq_bytes(kmer)?.as_slice()))
    }

    fn stream_files(&mut self, py: Python<'_>, paths: &[PathBuf]) -> PyResult<PyInputStats> {
        let interrupted = Mutex::new(None);
        let result = py.detach(|| {
            let cb = signal_progress_callback(&interrupted);
            let mut stream = input::Stream::serial(&mut self.inner).with_progress(&cb);
            paths.iter().try_for_each(|path| stream.add_file(path))?;
            stream.finish()
        });
        Ok(finish_with_signal(result, interrupted)?.into())
    }

    /// Hand every k-mer within the limits, and its count, to `take`.
    fn each<'py>(
        &self,
        py: Python<'py>,
        filter: CountFilter,
        mut take: impl FnMut(Bound<'py, PyString>, u64) -> PyResult<()>,
    ) -> PyResult<()> {
        for (i, (kmer, count)) in self.inner.counts_filtered(filter).enumerate() {
            if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
                py.check_signals()?;
            }
            take(py_kmer(py, &kmer), count)?;
        }
        Ok(())
    }
}

#[pymethods]
impl PyCounter {
    #[new]
    #[pyo3(signature = (k, *, canonical = true, capacity = 0))]
    fn new(k: usize, canonical: bool, capacity: usize) -> PyResult<Self> {
        let inner = Counter::with_capacity(k, StrandMode::of(canonical), capacity).map_err(map_error)?;
        Ok(Self { inner })
    }

    #[getter]
    fn k(&self) -> usize {
        self.inner.k()
    }

    #[getter]
    fn canonical(&self) -> bool {
        self.inner.strand().is_canonical()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __bool__(&self) -> bool {
        !self.inner.is_empty()
    }

    fn __contains__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(self.count(kmer)? > 0)
    }

    fn __getitem__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        self.count(kmer)
    }

    /// Iterate over all k-mer strings. Note: materializes the key list in
    /// memory; for very large counters prefer `to_numpy()` or `DatabaseReader`.
    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let keys = self.keys(py, 1, None)?;
        Ok(keys.try_iter()?.into_any())
    }

    fn __repr__(&self) -> String {
        format!(
            "Counter(k={}, canonical={}, distinct={})",
            self.inner.k(),
            py_bool(self.inner.strand().is_canonical()),
            self.inner.len()
        )
    }

    /// Pickle support using merkat's compact binary format.
    fn __reduce__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let bytes = py
            .detach(|| -> std::io::Result<Vec<u8>> {
                let mut buf = Vec::new();
                self.inner.write_binary(&mut buf)?;
                Ok(buf)
            })
            .map_err(map_io_error)?;
        let cls = py.get_type::<PyCounter>();
        let constructor = cls.getattr("_from_binary_bytes")?;
        let args = PyTuple::new(py, [PyBytes::new(py, &bytes)])?;
        PyTuple::new(py, [constructor.into_any(), args.into_any()])
    }

    #[staticmethod]
    fn _from_binary_bytes(py: Python<'_>, data: &Bound<'_, PyBytes>) -> PyResult<Self> {
        let slice = data.as_bytes();
        let inner = py
            .detach(|| Counter::read_binary(Cursor::new(slice)))
            .map_err(map_io_error)?;
        Ok(Self { inner })
    }

    /// Count all valid k-mers in one DNA record (`str`, `bytes`, or 1-D byte buffer).
    fn add_record(&mut self, py: Python<'_>, sequence: &Bound<'_, PyAny>) -> PyResult<()> {
        let bytes = extract_seq_bytes(sequence)?;
        py.detach(|| self.inner.add_record(bytes.as_slice()))
            .map_err(map_error)
    }

    /// Count all valid k-mers across an iterable of DNA records.
    fn add_records(&mut self, py: Python<'_>, records: &Bound<'_, PyAny>) -> PyResult<()> {
        extract_sequences(py, records, "add_records()", RECORDS, |bytes, ends| {
            py.detach(|| self.inner.add_records(pieces(bytes, ends)))
                .map_err(map_error)
        })
    }

    /// Stream FASTA/FASTQ (plain or gzipped) or BAM records from `path` into this counter.
    fn add_file(&mut self, py: Python<'_>, path: PathBuf) -> PyResult<PyInputStats> {
        self.stream_files(py, &[path])
    }

    /// Stream FASTA/FASTQ (plain or gzipped) or BAM records from `paths` into this counter.
    fn add_files(&mut self, py: Python<'_>, paths: &Bound<'_, PyAny>) -> PyResult<PyInputStats> {
        self.stream_files(py, &extract_paths(paths)?)
    }

    /// Merge all counts from `other` into this counter, leaving `other` empty.
    ///
    /// Note: on `OverflowError`, `other` has already been consumed and `self`
    /// may contain partially merged counts.
    fn merge(
        slf: &Bound<'_, PyCounter>,
        py: Python<'_>,
        other: &Bound<'_, PyCounter>,
    ) -> PyResult<()> {
        if slf.as_ptr() == other.as_ptr() {
            return wrong("cannot merge a Counter into itself");
        }
        let mut this = slf.try_borrow_mut()?;
        let mut other_ref = other.try_borrow_mut()?;
        if this.inner.k() != other_ref.inner.k() || this.inner.strand() != other_ref.inner.strand()
        {
            return Err(map_error(merkat::Error::IncompatibleCounters));
        }
        let replacement =
            Counter::new(other_ref.inner.k(), other_ref.inner.strand()).map_err(map_error)?;
        let mut taken = std::mem::replace(&mut other_ref.inner, replacement);
        drop(other_ref);
        let target = &mut this.inner;
        if taken.len() > target.len() {
            std::mem::swap(target, &mut taken);
        }
        py.detach(|| target.merge(taken)).map_err(map_error)
    }

    /// Look up the count of `kmer`, returning `default` (0) if absent or invalid.
    #[pyo3(signature = (kmer, default = GetDefault::Zero))]
    fn get(
        &self,
        py: Python<'_>,
        kmer: &Bound<'_, PyAny>,
        default: GetDefault,
    ) -> PyResult<Py<PyAny>> {
        count_or_default(py, self.count(kmer)?, default)
    }

    /// Look up many k-mers at once, returning a `list[int]` in input order.
    fn get_many(&self, py: Python<'_>, kmers: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let mut results = Vec::new();
        extract_sequences(py, kmers, "get_many()", QUERIES, |bytes, ends| {
            results.extend(py.detach(|| self.inner.get_many(pieces(bytes, ends))));
            Ok(())
        })?;
        Ok(results)
    }

    /// Look up a 2-bit packed k-mer (`k <= 32`). Raises `ValueError` if
    /// `k > 32` or if `key` has nonzero bits above `2 * k`.
    fn get_packed(&self, key: u64) -> PyResult<u64> {
        check_packed(self.inner.k(), "queries")?;
        self.inner
            .get_packed(key)
            .ok_or_else(|| out_of_range(self.inner.k()))
    }

    /// Look up many 2-bit packed k-mers (`k <= 32`), returning a `list[int]`.
    ///
    /// Accepts a 1-D `uint64`/`int64` buffer (native or explicit `<`/`>` endian),
    /// a contiguous native-endian byte buffer whose length is a multiple of 8
    /// (such as from `to_packed_buffers()`), or an iterable of ints. Out-of-range
    /// keys yield `0`.
    fn get_packed_many(&self, py: Python<'_>, keys: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        check_packed(self.inner.k(), "queries")?;
        let key_vec = extract_packed_keys(keys)?;
        Ok(py
            .detach(|| self.inner.get_packed_many(&key_vec))
            .expect("k <= 32 verified"))
    }

    /// Look up many 2-bit packed k-mers (`k <= 32`), returning a raw
    /// native-endian `uint64` `bytearray` (wrap with `numpy.frombuffer(..., dtype="uint64")`).
    fn get_packed_many_buffer<'py>(
        &self,
        py: Python<'py>,
        keys: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyByteArray>> {
        counts_buffer(py, self.get_packed_many(py, keys)?)
    }

    /// Return the k-mer count spectrum as sorted `(count, frequency)` pairs.
    fn histogram(&self, py: Python<'_>) -> Vec<(u64, u64)> {
        py.detach(|| self.inner.histogram().rows().to_vec())
    }

    /// Return up to `n` most abundant `(kmer, count)` pairs (count descending,
    /// ties broken alphabetically).
    fn top_k<'py>(&self, py: Python<'py>, n: usize) -> PyResult<Bound<'py, PyList>> {
        let entries = py.detach(|| self.inner.top_k(n));
        let items = entries.iter().map(|(kmer, count)| (py_kmer(py, kmer), *count));
        PyList::new(py, items.collect::<Vec<_>>())
    }

    /// Count distinct k-mers whose count falls within `[min_count, max_count]`.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn count_filtered(&self, py: Python<'_>, min_count: u64, max_count: Option<u64>) -> usize {
        let filter = make_filter(min_count, max_count);
        py.detach(|| self.inner.len_filtered(filter))
    }

    /// Return `(kmer, count)` pairs matching the optional count bounds.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn items<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<Bound<'py, PyList>> {
        let filter = make_filter(min_count, max_count);
        let list = PyList::empty(py);
        self.each(py, filter, |kmer, count| list.append((kmer, count)))?;
        Ok(list)
    }

    /// Return k-mer strings matching the optional count bounds.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn keys<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<Bound<'py, PyList>> {
        let filter = make_filter(min_count, max_count);
        let list = PyList::empty(py);
        self.each(py, filter, |kmer, _| list.append(kmer))?;
        Ok(list)
    }

    /// Return k-mer counts matching the optional count bounds.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn values(&self, py: Python<'_>, min_count: u64, max_count: Option<u64>) -> Vec<u64> {
        let filter = make_filter(min_count, max_count);
        py.detach(|| {
            self.inner
                .counts_filtered(filter)
                .map(|(_, count)| count)
                .collect()
        })
    }

    /// Materialize matching entries as a Python `dict[str, int]`.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn to_dict<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let filter = make_filter(min_count, max_count);
        let dict = PyDict::new(py);
        self.each(py, filter, |kmer, count| dict.set_item(kmer, count))?;
        Ok(dict)
    }

    /// Export matching entries (`k <= 32`) as a `(keys, counts)` pair of raw
    /// native-endian `uint64` bytearrays (wrap with `numpy.frombuffer`).
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn to_packed_buffers<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<(Bound<'py, PyByteArray>, Bound<'py, PyByteArray>)> {
        check_packed(self.inner.k(), "exports")?;
        let filter = make_filter(min_count, max_count);
        let n = py.detach(|| self.inner.len_filtered(filter));
        export_buffers(py, n, 8, |keys, counts| {
            let entries = self.inner.packed_counts_filtered(filter);
            let entries = entries.expect("k <= 32 verified");
            for (((key, count), to), counted) in entries.zip(keys).zip(counts) {
                to.copy_from_slice(&key.to_ne_bytes());
                counted.copy_from_slice(&count.to_ne_bytes());
            }
        })
    }

    /// Export matching entries (any `k`) as a `(keys, counts)` pair of raw
    /// bytearrays: `keys` has fixed-width `k`-byte ASCII entries and `counts`
    /// has native-endian `uint64` values.
    #[pyo3(signature = (*, min_count = 1, max_count = None))]
    fn to_ascii_buffers<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<(Bound<'py, PyByteArray>, Bound<'py, PyByteArray>)> {
        let filter = make_filter(min_count, max_count);
        let n = py.detach(|| self.inner.len_filtered(filter));
        export_buffers(py, n, self.inner.k(), |keys, counts| {
            let entries = self.inner.counts_filtered(filter);
            for (((kmer, count), to), counted) in entries.zip(keys).zip(counts) {
                to.copy_from_slice(&kmer);
                counted.copy_from_slice(&count.to_ne_bytes());
            }
        })
    }

    /// Export matching entries as NumPy arrays `(keys, counts)` backed directly
    /// by Rust-filled bytearrays (zero-copy between the bytearray and NumPy).
    ///
    /// With `packed=False` (default), `keys` has dtype `S{k}` (fixed-width
    /// ASCII bytes) and works for any `k`. With `packed=True` (`k <= 32`),
    /// `keys` has dtype `uint64`. `counts` always has dtype `uint64`.
    #[pyo3(signature = (*, min_count = 1, max_count = None, packed = false))]
    fn to_numpy<'py>(
        &self,
        py: Python<'py>,
        min_count: u64,
        max_count: Option<u64>,
        packed: bool,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let np = py.import("numpy")?;
        let (keys_ba, counts_ba, key_dtype) = if packed {
            let (k, c) = self.to_packed_buffers(py, min_count, max_count)?;
            (k, c, "uint64".to_owned())
        } else {
            let (k, c) = self.to_ascii_buffers(py, min_count, max_count)?;
            (k, c, format!("S{}", self.inner.k()))
        };
        let keys_arr = np.call_method1("frombuffer", (keys_ba, key_dtype))?;
        let counts_arr = np.call_method1("frombuffer", (counts_ba, "uint64"))?;
        PyTuple::new(py, [keys_arr, counts_arr])
    }

    /// Write headerless `KMER<TAB>COUNT` rows to `path`.
    #[pyo3(signature = (path, *, min_count = 1, max_count = None))]
    fn write_tsv(
        &self,
        py: Python<'_>,
        path: PathBuf,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<()> {
        let filter = make_filter(min_count, max_count);
        let write = || files::write_file(&path, |file| self.inner.write_tsv_filtered(filter, file));
        py.detach(write).map_err(map_io_error)?;
        Ok(())
    }

    /// Write a `.merkat` binary database to `path`.
    #[pyo3(signature = (path, *, min_count = 1, max_count = None))]
    fn write_binary(
        &self,
        py: Python<'_>,
        path: PathBuf,
        min_count: u64,
        max_count: Option<u64>,
    ) -> PyResult<()> {
        let filter = make_filter(min_count, max_count);
        let write = || files::write_file(&path, |file| self.inner.write_binary_filtered(filter, file));
        py.detach(write).map_err(map_io_error)?;
        Ok(())
    }

    /// Load a `.merkat` binary database from `path` into memory.
    #[staticmethod]
    fn read_binary(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let inner = py
            .detach(|| -> std::io::Result<Counter> {
                let file = File::open(&path)?;
                Counter::read_binary(BufReader::with_capacity(IO_BUFFER_SIZE, file))
            })
            .map_err(map_io_error)?;
        Ok(Self { inner })
    }
}

/// Count k-mers directly from one or more FASTA/FASTQ (plain or gzipped) or BAM
/// files.
#[pyfunction]
#[pyo3(signature = (paths, k, *, canonical = true, threads = None, readers = 2, capacity = 0))]
fn count_files(
    py: Python<'_>,
    paths: &Bound<'_, PyAny>,
    k: usize,
    canonical: bool,
    threads: Option<usize>,
    readers: usize,
    capacity: usize,
) -> PyResult<PyCounter> {
    let threads = threads_or_all(threads)?;
    check_readers(readers)?;
    let paths = extract_paths(paths)?;
    let strand = StrandMode::of(canonical);
    let interrupted = Mutex::new(None);
    let result = py.detach(|| -> std::io::Result<Counter> {
        let cb = signal_progress_callback(&interrupted);
        if threads == 1 {
            let mut counter = Counter::with_capacity(k, strand, capacity)?;
            let mut stream = input::Stream::serial(&mut counter).with_progress(&cb);
            paths.iter().try_for_each(|path| stream.add_file(path))?;
            stream.finish()?;
            Ok(counter)
        } else {
            let parallel = ParallelCounter::with_capacity(k, strand, threads, capacity)?;
            input::count_parallel_files(|| parallel.input(), &paths, readers, Some(&cb))?;
            Ok(parallel.finish()?)
        }
    });
    let inner = finish_with_signal(result, interrupted)?;
    Ok(PyCounter { inner })
}

fn check_readers(readers: usize) -> PyResult<()> {
    match readers {
        0 => wrong("readers must be greater than zero"),
        _ => Ok(()),
    }
}

/// Count the k-mers of `paths` for `function`, within `memory`.
#[allow(clippy::too_many_arguments)]
fn count_to_disk(
    py: Python<'_>,
    function: &str,
    paths: &[PathBuf],
    k: usize,
    memory: u64,
    canonical: bool,
    threads: usize,
    readers: usize,
    temp_dir: Option<PathBuf>,
) -> PyResult<DiskCounts> {
    check_readers(readers)?;
    if !(1..=DiskCounter::MAX_K).contains(&k) {
        let most = DiskCounter::MAX_K;
        return wrong(format!("{function} supports k from 1 to {most}"));
    }
    let directory = temp_dir.unwrap_or_else(std::env::temp_dir);
    let interrupted = Mutex::new(None);
    let result = py.detach(|| {
        let cb = signal_progress_callback(&interrupted);
        let counter = DiskCounter::new(k, StrandMode::of(canonical), threads, memory, &directory)?;
        input::count_parallel_files(|| counter.input(), paths, readers, Some(&cb))
            .map_err(|error| counter.why(error))?;
        Ok(counter
            .finish()?
            .with_threads(threads + readers.min(paths.len())))
    });
    finish_with_signal(result, interrupted)
}

/// Count k-mers from FASTA/FASTQ/BAM files within a memory budget (`k <= 256`) and
/// write them straight to `output` as `format` says: a merkat database
/// (`"binary"`), text (`"tsv"`), a KMC database (`"kmc"`, two files named by
/// `output`), a KFF file (`"kff"`) or a FastK table (`"fastk"`, a stub that
/// `output` names and a hidden part beside it). Returns the number of k-mers
/// written.
#[pyfunction]
#[pyo3(signature = (paths, output, k, *, memory = None, canonical = true, threads = None, readers = 2, temp_dir = None, format = "binary", sorted = false, min_count = 1, max_count = None))]
#[allow(clippy::too_many_arguments)]
fn count_files_to_disk(
    py: Python<'_>,
    paths: &Bound<'_, PyAny>,
    output: PathBuf,
    k: usize,
    memory: Option<&Bound<'_, PyAny>>,
    canonical: bool,
    threads: Option<usize>,
    readers: usize,
    temp_dir: Option<PathBuf>,
    format: &str,
    sorted: bool,
    min_count: u64,
    max_count: Option<u64>,
) -> PyResult<u64> {
    let threads = threads_or_all(threads)?;
    let format = OutputFormat::parse(format).map_err(map_io_error)?;
    if sorted && format != OutputFormat::Tsv {
        return wrong(match format {
            OutputFormat::Kmc => "KMC databases are sorted: leave out sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out sorted",
            OutputFormat::Fastk => "FastK tables are sorted: leave out sorted",
            _ => "databases are not sorted; use Database.write_tsv(..., sorted=True)",
        });
    }
    format.check(k, StrandMode::of(canonical)).map_err(map_io_error)?;
    let ordered = memory.is_none();
    let memory = memory_or_default(memory)?;
    let paths = extract_paths(paths)?;
    for file in format.files(&output) {
        files::check_output(&paths, &file).map_err(map_io_error)?;
    }
    let name = "count_files_to_disk";
    let counts = count_to_disk(py, name, &paths, k, memory, canonical, threads, readers, temp_dir)?
        .sorted(sorted)
        .filter(make_filter(min_count, max_count))
        // Without a limit there is room to keep the output in order.
        .ordered(ordered);
    let summary = py.detach(|| files::write_counts(counts, format, &output, files::create));
    Ok(summary.map_err(map_io_error)?.entries)
}

/// Convert a merkat database, KMC database, KFF file or FastK table at `input`
/// to another of them at `output`: of the format `to` names (`"binary"` or
/// `"merkat"`, `"kmc"`, `"kff"` or `"fastk"`), or else that of the extension of
/// `output` (`.merkat`, `.kmc_pre` or `.kmc_suf`, `.kff`, `.ktab`). A KMC
/// database is named by either of its files or by what their names start with. Sorting stays within `memory`,
/// and what does not fit waits in a temporary file in `temp_dir`. Returns the
/// number of k-mers written.
#[pyfunction]
#[pyo3(signature = (input, output, *, to = None, threads = None, memory = None, temp_dir = None, min_count = 1, max_count = None))]
#[allow(clippy::too_many_arguments)]
fn convert(
    py: Python<'_>,
    input: PathBuf,
    output: PathBuf,
    to: Option<&str>,
    threads: Option<usize>,
    memory: Option<&Bound<'_, PyAny>>,
    temp_dir: Option<PathBuf>,
    min_count: u64,
    max_count: Option<u64>,
) -> PyResult<u64> {
    let threads = threads_or_all(threads)?;
    let to = to.map(OutputFormat::parse).transpose().map_err(map_io_error)?;
    let memory = memory_or_default(memory)?;
    let converted = py.detach(|| {
        let (convert, format) = files::open_conversion(&input, &output, to, "to=")?;
        let inputs = OutputFormat::from(convert.format()).files(&input);
        for file in format.files(&output) {
            files::check_output(&inputs, &file)?;
        }
        let convert = convert
            .threads(threads)
            .memory(memory)
            .directory(temp_dir.unwrap_or_else(std::env::temp_dir))
            .filter(make_filter(min_count, max_count));
        files::write_converted(&convert, format, &output, files::create)
    });
    Ok(converted.map_err(map_io_error)?.entries)
}

/// Count k-mers from FASTA/FASTQ/BAM files within a memory budget (`k <= 256`) and
/// return only their count spectrum, as sorted `(count, frequency)` pairs.
#[pyfunction]
#[pyo3(signature = (paths, k, *, memory = None, canonical = true, threads = None, readers = 2, temp_dir = None))]
#[allow(clippy::too_many_arguments)]
fn count_files_histogram(
    py: Python<'_>,
    paths: &Bound<'_, PyAny>,
    k: usize,
    memory: Option<&Bound<'_, PyAny>>,
    canonical: bool,
    threads: Option<usize>,
    readers: usize,
    temp_dir: Option<PathBuf>,
) -> PyResult<Vec<(u64, u64)>> {
    let threads = threads_or_all(threads)?;
    let memory = memory_or_default(memory)?;
    let paths = extract_paths(paths)?;
    let name = "count_files_histogram";
    let counts = count_to_disk(py, name, &paths, k, memory, canonical, threads, readers, temp_dir)?;
    let histogram = py.detach(|| counts.histogram()).map_err(map_io_error)?;
    Ok(histogram.rows().to_vec())
}

/// Count k-mers across an iterable of DNA records (`str`, `bytes`, or 1-D byte buffers).
#[pyfunction]
#[pyo3(signature = (records, k, *, canonical = true, threads = None, capacity = 0))]
fn count_records(
    py: Python<'_>,
    records: &Bound<'_, PyAny>,
    k: usize,
    canonical: bool,
    threads: Option<usize>,
    capacity: usize,
) -> PyResult<PyCounter> {
    let threads = threads_or_all(threads)?;
    if threads == 1 {
        let mut counter = PyCounter::new(k, canonical, capacity)?;
        counter.add_records(py, records)?;
        return Ok(counter);
    }
    let strand = StrandMode::of(canonical);
    let mut parallel =
        ParallelCounter::with_capacity(k, strand, threads, capacity).map_err(map_error)?;
    extract_sequences(py, records, "count_records()", RECORDS, |bytes, ends| {
        py.detach(|| pieces(bytes, ends).try_for_each(|record| parallel.add_record(record)))
            .map_err(map_error)
    })?;
    let inner = py.detach(|| parallel.finish()).map_err(map_error)?;
    Ok(PyCounter { inner })
}

/// Load a `.merkat` binary database from `path` into memory.
#[pyfunction]
fn read_binary(py: Python<'_>, path: PathBuf) -> PyResult<PyCounter> {
    PyCounter::read_binary(py, path)
}

/// Open a `.merkat` binary database to look k-mers up in, without loading it.
#[pyfunction]
#[pyo3(signature = (path, *, threads = None))]
fn open_database(py: Python<'_>, path: PathBuf, threads: Option<usize>) -> PyResult<PyDatabase> {
    PyDatabase::new(py, path, threads)
}

/// Make the union, intersection or difference of databases, as `expression`
/// says of them by their names (see `merkat ops --help`), and write it to
/// `output` if there is one. `databases` maps names to `Database` objects or
/// paths. Returns the count spectrum of the result, as sorted `(count,
/// frequency)` pairs, of all its k-mers, including those that `min_count` and
/// `max_count` leave out of `output`. `input_min_count` and `input_max_count`
/// take only the k-mers of some counts of the databases: an int for all, or a
/// dict of names to ints. `count_cap` makes larger counts of the result that,
/// before `min_count`, `max_count` and the spectrum see them.
#[pyfunction]
#[pyo3(signature = (
    expression, databases, output = None, *, threads = None, min_count = 1, max_count = None,
    input_min_count = None, input_max_count = None, count_cap = None
))]
#[allow(clippy::too_many_arguments)]
fn ops(
    py: Python<'_>,
    expression: &str,
    databases: &Bound<'_, PyDict>,
    output: Option<PathBuf>,
    threads: Option<usize>,
    min_count: u64,
    max_count: Option<u64>,
    input_min_count: Option<&Bound<'_, PyAny>>,
    input_max_count: Option<&Bound<'_, PyAny>>,
    count_cap: Option<u64>,
) -> PyResult<Vec<(u64, u64)>> {
    let threads = threads_or_all(threads)?;
    if count_cap == Some(0) {
        return wrong("count_cap must be at least 1");
    }
    let mut operation = SetOperation::parse(expression)
        .map_err(map_io_error)?
        .threads(threads)
        .filter(make_filter(min_count, max_count))
        .cap(count_cap);
    let names: Vec<String> = databases
        .keys()
        .iter()
        .map(|name| name.extract())
        .collect::<PyResult<_>>()
        .map_err(|_| PyTypeError::new_err("database names must be strings"))?;
    let least = input_limits(input_min_count, &names, "input_min_count")?;
    let most = input_limits(input_max_count, &names, "input_max_count")?;
    for ((name, least), most) in names.iter().zip(least).zip(most) {
        if operation.names().contains(name) {
            let filter = make_filter(least.unwrap_or(1), most);
            operation = operation.input_filter(name, filter).map_err(map_io_error)?;
        }
    }
    let mut named: Vec<(String, Arc<Database>)> = Vec::with_capacity(databases.len());
    let mut paths = Vec::new();
    for (name, database) in databases.iter() {
        let name: String = name
            .extract()
            .map_err(|_| PyTypeError::new_err("database names must be strings"))?;
        let (path, opened) = database_or_path(py, &database)?;
        paths.push(path);
        named.push((name, opened));
    }
    if let Some(output) = &output {
        files::check_output(&paths, output).map_err(map_io_error)?;
    }
    for (name, database) in &named {
        operation = operation.input(name, database).map_err(map_io_error)?;
    }
    let result = py.detach(|| -> std::io::Result<_> {
        let summary = match &output {
            Some(output) => files::write_file(output, |writer| operation.write_binary(writer))?,
            None => operation.summary()?,
        };
        Ok(summary.histogram.rows().to_vec())
    });
    result.map_err(map_io_error)
}

/// What `profile` and `filter_reads` read, and what they wrote.
#[pyclass(name = "ReadsSummary", module = "merkat", frozen, eq, hash, get_all)]
#[derive(Clone, PartialEq, Eq, Hash)]
struct PyReadsSummary {
    /// The reads, and their bases.
    reads: u64,
    bases: u64,
    /// Their k-mers, and those of them found: in the database for `profile`,
    /// with counts within the limits for `filter_reads`.
    kmers: u64,
    found: u64,
    /// The reads written, and their bases, of which `masked` were masked.
    written: u64,
    written_bases: u64,
    masked: u64,
}

impl From<ReadsSummary> for PyReadsSummary {
    fn from(summary: ReadsSummary) -> Self {
        Self {
            reads: summary.reads,
            bases: summary.bases,
            kmers: summary.kmers,
            found: summary.found,
            written: summary.written,
            written_bases: summary.written_bases,
            masked: summary.masked,
        }
    }
}

#[pymethods]
impl PyReadsSummary {
    fn __repr__(&self) -> String {
        format!(
            "ReadsSummary(reads={}, bases={}, kmers={}, found={}, written={}, \
             written_bases={}, masked={})",
            self.reads,
            self.bases,
            self.kmers,
            self.found,
            self.written,
            self.written_bases,
            self.masked
        )
    }
}

/// The memory to look up k-mers in, if it is given.
fn lookup_memory(memory: Option<&Bound<'_, PyAny>>) -> PyResult<Option<u64>> {
    memory.map(parse_memory_size).transpose()
}

/// A number of k-mers, if an int, or a share of them, if a float.
fn extract_limit(value: &Bound<'_, PyAny>, name: &str) -> PyResult<Limit> {
    if value.is_instance_of::<PyInt>() && !value.is_instance_of::<PyBool>() {
        return Ok(Limit::Kmers(value.extract()?));
    }
    if value.is_instance_of::<PyFloat>() {
        let share: f64 = value.extract()?;
        if !(0.0..=1.0).contains(&share) {
            let message = format!("{name} as a share is from 0.0 to 1.0");
            return wrong(message);
        }
        return Ok(Limit::Share(share));
    }
    let message = format!("{name} is a number of k-mers (int) or a share of them (float)");
    Err(PyTypeError::new_err(message))
}

/// Paths, given one by one or as pairs, one by one.
fn extract_pairs(inputs: &Bound<'_, PyAny>) -> PyResult<Vec<PathBuf>> {
    let mut paths = Vec::new();
    let wrong = || PyTypeError::new_err("inputs are pairs of paths, or paths two by two");
    if is_path(inputs)? {
        return Err(wrong());
    }
    for item in inputs.try_iter()? {
        let item = item?;
        if is_path(&item)? {
            paths.push(item.extract()?);
            continue;
        }
        let pair: [PathBuf; 2] = item.extract().map_err(|_| wrong())?;
        paths.extend(pair);
    }
    Ok(paths)
}

/// Write a line for every read of the FASTA, FASTQ or BAM files `inputs`, gzip or
/// not, as `merkat profile` does: its name, and the count in `database` of
/// each of its k-mers from the first on, separated by tabs. `output` is
/// compressed if its name ends in '.gz'. `database` is a `Database` or a
/// path. Returns a `ReadsSummary`.
#[pyfunction]
#[pyo3(signature = (database, inputs, output, *, threads = None, memory = None))]
fn profile(
    py: Python<'_>,
    database: &Bound<'_, PyAny>,
    inputs: &Bound<'_, PyAny>,
    output: PathBuf,
    threads: Option<usize>,
    memory: Option<&Bound<'_, PyAny>>,
) -> PyResult<PyReadsSummary> {
    let threads = threads_or_all(threads)?;
    let memory = lookup_memory(memory)?;
    let inputs = extract_paths(inputs)?;
    let (path, database) = database_or_path(py, database)?;
    let summary = py.detach(|| {
        files::check_output(&[&inputs[..], &[path]].concat(), &output)?;
        let profile = Profile::new(&database)
            .threads(threads)
            .memory(memory)
            .gzip(files::gzip_level(&output));
        files::write_file(&output, |writer| profile.write_tsv(&inputs, writer))
    });
    Ok(summary.map_err(map_io_error)?.into())
}

/// Write the reads of the FASTA, FASTQ or BAM files `inputs` that their k-mers
/// say to keep, as `merkat filter` does (those of BAM files as FASTQ). A k-mer is found if its count in
/// `database` (a `Database` or a path) is from `min_count` to `max_count`.
/// Reads are kept if from `min_kmers` to `max_kmers` of their k-mers are
/// found, each a number (int) or a share of them (float, such as 0.5); or,
/// with `trim`, cut short where their first k-mer that is not found starts;
/// or, with `mask`, written with N for every base of the k-mers that are not.
/// With a pair of outputs, the inputs are pairs of files, of the first reads
/// and the second, and the two reads of a pair are kept or left out together.
/// Outputs are compressed if their names end in '.gz'. Returns a
/// `ReadsSummary`.
#[pyfunction]
#[pyo3(signature = (
    database, inputs, output, *, min_count = 1, max_count = None, min_kmers = None,
    max_kmers = None, trim = false, mask = false, threads = None, memory = None
))]
#[allow(clippy::too_many_arguments)]
fn filter_reads(
    py: Python<'_>,
    database: &Bound<'_, PyAny>,
    inputs: &Bound<'_, PyAny>,
    output: &Bound<'_, PyAny>,
    min_count: u64,
    max_count: Option<u64>,
    min_kmers: Option<&Bound<'_, PyAny>>,
    max_kmers: Option<&Bound<'_, PyAny>>,
    trim: bool,
    mask: bool,
    threads: Option<usize>,
    memory: Option<&Bound<'_, PyAny>>,
) -> PyResult<PyReadsSummary> {
    let threads = threads_or_all(threads)?;
    let memory = lookup_memory(memory)?;
    if min_count == 0 || max_count.is_some_and(|most| most < min_count) {
        let message = "min_count is at least 1, and max_count at least min_count";
        return wrong(message);
    }
    let limit = |value: Option<&Bound<'_, PyAny>>, name| {
        value.map(|value| extract_limit(value, name)).transpose()
    };
    let (least, most) = (limit(min_kmers, "min_kmers")?, limit(max_kmers, "max_kmers")?);
    let action = Action::of(trim, mask, least, most).map_err(map_io_error)?;
    let message = "output is a path, or a pair of them for pairs of reads";
    let outputs: Vec<PathBuf> = match is_path(output)? {
        true => vec![output.extract()?],
        false => output.extract().map_err(|_| PyTypeError::new_err(message))?,
    };
    let (first, second) = match &outputs[..] {
        [first] => (first, None),
        [first, second] => (first, Some(second.as_path())),
        _ => return wrong(message),
    };
    let inputs = match second {
        None => extract_paths(inputs)?,
        Some(_) => extract_pairs(inputs)?,
    };
    let (path, database) = database_or_path(py, database)?;
    let filter = Filter::new(&database)
        .threads(threads)
        .memory(memory)
        .found(make_filter(min_count, max_count))
        .action(action);
    let summary = py.detach(|| files::write_reads(filter, &path, &inputs, first, second));
    Ok(summary.map_err(map_io_error)?.into())
}

/// The limit of every database of `names` that `value` says: an int for
/// all, or a mapping of some names to ints.
fn input_limits(
    value: Option<&Bound<'_, PyAny>>,
    names: &[String],
    what: &str,
) -> PyResult<Vec<Option<u64>>> {
    let Some(value) = value else {
        return Ok(vec![None; names.len()]);
    };
    if let Ok(dict) = value.cast::<PyDict>() {
        let mut limits = vec![None; names.len()];
        for (name, limit) in dict.iter() {
            let name: String = name.extract()?;
            let Some(index) = names.iter().position(|known| *known == name) else {
                let message = format!("{what} names '{name}', which is not a database");
                return wrong(message);
            };
            limits[index] = Some(limit.extract()?);
        }
        return Ok(limits);
    }
    let limit: u64 = value.extract().map_err(|_| {
        PyTypeError::new_err(format!("{what} is an int, or a dict of names to ints"))
    })?;
    Ok(vec![Some(limit); names.len()])
}

/// A `Database` object, or one opened from a path, and its path.
fn database_or_path(
    py: Python<'_>,
    database: &Bound<'_, PyAny>,
) -> PyResult<(PathBuf, Arc<Database>)> {
    if let Ok(database) = database.cast::<PyDatabase>() {
        let database = database.get();
        return Ok((database.path.clone(), database.get_open()?));
    }
    let path: PathBuf = database
        .extract()
        .map_err(|_| PyTypeError::new_err("databases must be Database objects or paths"))?;
    let opened = py.detach(|| Database::open(&path)).map_err(map_io_error)?;
    Ok((path, Arc::new(opened)))
}

/// The bytes of the rows of a count matrix, which NumPy takes as they are,
/// and may change, through the buffer protocol.
#[pyclass(frozen, name = "_MatrixRows")]
struct PyMatrixRows {
    bytes: *mut [u8],
}

// SAFETY: the bytes are owned, and reached only through the buffer protocol,
// whose users see to how they read and write them, as with a bytearray.
unsafe impl Send for PyMatrixRows {}
unsafe impl Sync for PyMatrixRows {}

impl Drop for PyMatrixRows {
    fn drop(&mut self) {
        // SAFETY: the bytes were a box (see `matrix`), and no view of them is
        // left, as each holds a reference to this object.
        drop(unsafe { Box::from_raw(self.bytes) });
    }
}

#[pymethods]
impl PyMatrixRows {
    unsafe fn __getbuffer__(
        slf: Bound<'_, Self>,
        view: *mut ffi::Py_buffer,
        flags: std::ffi::c_int,
    ) -> PyResult<()> {
        let bytes = slf.get().bytes;
        // SAFETY: Python gives a view to fill, which then holds a reference
        // to this object, and so keeps the bytes.
        let filled = unsafe {
            ffi::PyBuffer_FillInfo(
                view,
                slf.as_ptr(),
                bytes.cast::<std::ffi::c_void>(),
                bytes.len() as ffi::Py_ssize_t,
                0,
                flags,
            )
        };
        if filled == -1 {
            return Err(PyErr::fetch(slf.py()));
        }
        Ok(())
    }

    unsafe fn __releasebuffer__(&self, _view: *mut ffi::Py_buffer) {}
}

/// Make a count matrix of databases, one for each sample (see `merkat matrix
/// --help`, and `merkat.matrix`, which this is the part of in Rust):
/// `databases` maps names to `Database` objects or paths, or is a sequence of
/// them, each named after its file. To `output`, as `format` or its extension
/// says, it returns `(rows, kmers)`; else `(rows, k, packed, count_bytes,
/// samples)`, the bytes of the rows and how they are stored.
#[pyfunction]
#[pyo3(signature = (databases, output = None, *, format = None, min_count = 1, min_samples = 1, max_samples = None, presence = false, packed = false, threads = None))]
#[allow(clippy::too_many_arguments)]
fn _matrix<'py>(
    py: Python<'py>,
    databases: &Bound<'py, PyAny>,
    output: Option<PathBuf>,
    format: Option<&str>,
    min_count: u64,
    min_samples: usize,
    max_samples: Option<usize>,
    presence: bool,
    packed: bool,
    threads: Option<usize>,
) -> PyResult<Bound<'py, PyTuple>> {
    let threads = threads_or_all(threads)?;
    let mut samples: Vec<(String, PathBuf, Arc<Database>)> = Vec::new();
    if let Ok(databases) = databases.cast::<PyDict>() {
        for (name, database) in databases.iter() {
            let name: String = name
                .extract()
                .map_err(|_| PyTypeError::new_err("sample names must be strings"))?;
            let (path, opened) = database_or_path(py, &database)?;
            samples.push((name, path, opened));
        }
    } else {
        let one = is_path(databases)?
            || databases.is_instance_of::<PyBytes>()
            || databases.cast::<PyDatabase>().is_ok();
        if one {
            let message = "databases are a mapping of names to Database objects or paths, \
                           or a sequence of them";
            return Err(PyTypeError::new_err(message));
        }
        for database in databases.try_iter()? {
            let (path, opened) = database_or_path(py, &database?)?;
            let name = path.file_stem().unwrap_or(path.as_os_str());
            samples.push((name.to_string_lossy().into_owned(), path, opened));
        }
    }
    let npy = match (format, &output) {
        (Some("npy"), Some(_)) => true,
        (Some("tsv"), Some(_)) => false,
        (Some(_), Some(_)) => return wrong("format is 'tsv' or 'npy'"),
        (Some(_), None) => return wrong("format is that of an output"),
        (None, output) => output
            .as_ref()
            .is_some_and(|output| output.extension().is_some_and(|extension| extension == "npy")),
    };
    if max_samples.is_some_and(|most| most < min_samples) {
        return wrong("max_samples is less than min_samples");
    }
    if let Some(output) = &output {
        let paths: Vec<PathBuf> = samples.iter().map(|(_, path, _)| path.clone()).collect();
        files::check_output(&paths, output).map_err(map_io_error)?;
    }
    let mut matrix = Matrix::new()
        .threads(threads)
        .min_count(min_count)
        .min_samples(min_samples)
        .max_samples(max_samples.unwrap_or(usize::MAX))
        .presence(presence)
        .packed(packed);
    for (name, _, database) in &samples {
        matrix = matrix.sample(name, database).map_err(map_io_error)?;
    }
    match output {
        Some(output) => {
            let summary = py
                .detach(|| {
                    files::write_file(&output, |writer| match npy {
                        true => matrix.write_npy(writer),
                        false => matrix.write_tsv(writer),
                    })
                })
                .map_err(map_io_error)?;
            (summary.rows, summary.kmers).into_pyobject(py)
        }
        None => {
            let (layout, rows) = py
                .detach(|| -> std::io::Result<_> {
                    let layout = matrix.layout()?;
                    let mut rows = Vec::new();
                    matrix.write_rows(&mut rows)?;
                    Ok((layout, rows))
                })
                .map_err(map_io_error)?;
            let rows = PyMatrixRows {
                bytes: Box::into_raw(rows.into_boxed_slice()),
            };
            let made = (rows, layout.k, layout.packed, layout.count_bytes, layout.samples);
            made.into_pyobject(py)
        }
    }
}

#[pymodule]
fn _merkat(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<PyCounter>()?;
    m.add_class::<PyInputStats>()?;
    m.add_class::<PyDatabase>()?;
    m.add_class::<PyDatabaseIterator>()?;
    m.add_function(wrap_pyfunction!(count_files, m)?)?;
    m.add_function(wrap_pyfunction!(count_files_to_disk, m)?)?;
    m.add_function(wrap_pyfunction!(count_files_histogram, m)?)?;
    m.add_function(wrap_pyfunction!(count_records, m)?)?;
    m.add_function(wrap_pyfunction!(convert, m)?)?;
    m.add_function(wrap_pyfunction!(read_binary, m)?)?;
    m.add_function(wrap_pyfunction!(open_database, m)?)?;
    m.add_function(wrap_pyfunction!(ops, m)?)?;
    m.add_class::<PyReadsSummary>()?;
    m.add_function(wrap_pyfunction!(profile, m)?)?;
    m.add_function(wrap_pyfunction!(filter_reads, m)?)?;
    m.add_class::<PyMatrixRows>()?;
    m.add_function(wrap_pyfunction!(_matrix, m)?)?;
    Ok(())
}
