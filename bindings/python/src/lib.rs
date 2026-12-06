use std::fs::File;
use std::io::{BufReader, BufWriter, Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use merkat::database::{DatabaseReader, Positioned};
use merkat::input::{self, Progress};
use merkat::{
    Action, Convert, CountFilter, Counter, CountsAlong, Database, DiskCounter, Dump, Filter,
    Format, InputStats, Limit, Matrix, ParallelCounter, Profile, ReadsSummary, SetOperation,
    StrandMode, Summary, kmc_paths,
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
const MIN_DISK_MEMORY: u64 = 64 << 20;
/// The gzip level of outputs whose names end in '.gz', as `merkat` writes.
const GZIP_LEVEL: u32 = 4;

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

fn strand_mode(canonical: bool) -> StrandMode {
    if canonical {
        StrandMode::Canonical
    } else {
        StrandMode::Forward
    }
}

fn make_filter(min_count: u64, max_count: Option<u64>) -> CountFilter {
    CountFilter {
        min_count,
        max_count,
    }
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
    if paths.is_instance_of::<PyString>() || paths.hasattr("__fspath__")? {
        return Ok(vec![paths.extract::<PathBuf>()?]);
    }
    if paths.is_instance_of::<PyBytes>() || paths.is_instance_of::<PyByteArray>() {
        return Err(PyTypeError::new_err(
            "paths must be str, os.PathLike, or an iterable of them",
        ));
    }
    let mut out = Vec::new();
    for item in paths.try_iter()? {
        out.push(item?.extract::<PathBuf>()?);
    }
    Ok(out)
}

#[derive(Clone, Copy)]
enum PackedBufKind {
    U64 { big_endian: Option<bool> },
    I64 { big_endian: Option<bool> },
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
        b'Q' | b'L' if item_size == 8 => Some(PackedBufKind::U64 { big_endian }),
        b'q' | b'l' if item_size == 8 => Some(PackedBufKind::I64 { big_endian }),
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
            PackedBufKind::U64 { big_endian } => {
                let stride = buf.strides()[0];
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
                    out.push(val);
                }
                Ok(out)
            }
            PackedBufKind::I64 { big_endian } => {
                let stride = buf.strides()[0];
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    // SAFETY: `i < shape[0]` with `item_size == 8` and no suboffsets.
                    let raw = unsafe {
                        std::ptr::read_unaligned(base.offset(i as isize * stride).cast::<[u8; 8]>())
                    };
                    let val = match big_endian {
                        None => i64::from_ne_bytes(raw),
                        Some(false) => i64::from_le_bytes(raw),
                        Some(true) => i64::from_be_bytes(raw),
                    };
                    if val < 0 {
                        return Err(PyValueError::new_err("packed keys must be non-negative"));
                    }
                    out.push(val as u64);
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
    let mut vec = Vec::new();
    for item in keys.try_iter()? {
        vec.push(item?.extract::<u64>()?);
    }
    Ok(vec)
}

fn check_output_path(inputs: &[PathBuf], output: &Path) -> PyResult<()> {
    if let Some(parent) = output.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::metadata(parent).map_err(map_io_error)?;
    }
    let output_canonical = match std::fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(map_io_error(error)),
    };
    for input in inputs {
        if let Ok(input_canonical) = std::fs::canonicalize(input)
            && input_canonical == output_canonical
        {
            return Err(PyValueError::new_err("output must not be an input file"));
        }
    }
    Ok(())
}

fn parse_memory_size(value: &Bound<'_, PyAny>) -> PyResult<u64> {
    if let Ok(int_val) = value.cast::<PyInt>() {
        let size: u64 = int_val.extract()?;
        if size < MIN_DISK_MEMORY {
            return Err(PyValueError::new_err(
                "memory must be at least 64 MiB (67108864 bytes)",
            ));
        }
        return Ok(size);
    }
    if let Ok(str_val) = value.cast::<PyString>() {
        let s = str_val.to_str()?;
        let digits = s.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        let shift = match s[digits.len()..].to_ascii_uppercase().as_str() {
            "" | "B" => 0,
            "K" | "KB" | "KIB" => 10,
            "M" | "MB" | "MIB" => 20,
            "G" | "GB" | "GIB" => 30,
            "T" | "TB" | "TIB" => 40,
            _ => {
                return Err(PyValueError::new_err(
                    "expected a byte count or size string such as '4G' or '500M'",
                ));
            }
        };
        let size = digits
            .parse::<u64>()
            .ok()
            .and_then(|n| n.checked_mul(1 << shift))
            .filter(|&n| n >= MIN_DISK_MEMORY)
            .ok_or_else(|| {
                PyValueError::new_err("expected a memory size of at least 64M, such as '4G'")
            })?;
        return Ok(size);
    }
    Err(PyTypeError::new_err(
        "memory must be an int (bytes) or str (such as '4G' or '500M')",
    ))
}

/// `threads`, or every core if it is `None`, as `merkat count` takes.
fn threads_or_all(threads: Option<usize>) -> PyResult<usize> {
    match threads {
        Some(0) => Err(map_error(merkat::Error::InvalidThreads)),
        Some(threads) => Ok(threads),
        None => Ok(std::thread::available_parallelism().map_or(1, usize::from)),
    }
}

/// The bytes of `memory`, or three quarters of the machine's if it is `None`,
/// as `merkat count` takes.
fn memory_or_default(memory: Option<&Bound<'_, PyAny>>) -> PyResult<u64> {
    match memory {
        Some(memory) => parse_memory_size(memory),
        None => Ok((merkat::total_memory() / 4 * 3).max(MIN_DISK_MEMORY)),
    }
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
            let mut slot = interrupted.lock().unwrap_or_else(|p| p.into_inner());
            if slot.is_none() {
                *slot = Some(py_err);
            }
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
    if let Some(py_err) = interrupted.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(py_err);
    }
    result.map_err(map_io_error)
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

/// Record and base counts reported after reading FASTA/FASTQ files.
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
fn counts_buffer<'py>(
    py: Python<'py>,
    counts: PyResult<Vec<u64>>,
) -> PyResult<Bound<'py, PyByteArray>> {
    let counts = counts?;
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

/// The k-mers of an iterable, one after the other, and where each ends.
fn extract_kmers(
    py: Python<'_>,
    kmers: &Bound<'_, PyAny>,
    batch: usize,
    mut look_up: impl FnMut(&[u8], &[usize]) -> PyResult<()>,
) -> PyResult<()> {
    extract_sequences(py, kmers, "get_many()", batch, &mut look_up)
}

/// The sequences of an iterable, one after the other, and where each ends,
/// `batch` of them at a time.
fn extract_sequences(
    py: Python<'_>,
    kmers: &Bound<'_, PyAny>,
    name: &str,
    batch: usize,
    mut look_up: impl FnMut(&[u8], &[usize]) -> PyResult<()>,
) -> PyResult<()> {
    reject_single_sequence(kmers, name)?;
    let (mut bytes, mut ends) = (Vec::new(), Vec::new());
    for (index, item) in kmers.try_iter()?.enumerate() {
        if index.is_multiple_of(SIGNAL_CHECK_STRIDE) {
            py.check_signals()?;
        }
        let item = item?;
        bytes.extend_from_slice(extract_seq_bytes(&item)?.as_slice());
        ends.push(bytes.len());
        if ends.len() >= batch {
            look_up(&bytes, &ends)?;
            bytes.clear();
            ends.clear();
        }
    }
    if !ends.is_empty() {
        look_up(&bytes, &ends)?;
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
        let inner = self.inner.lock().unwrap_or_else(|poison| poison.into_inner());
        inner
            .clone()
            .ok_or_else(|| PyValueError::new_err("database is closed"))
    }

    fn count(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        let bytes = extract_seq_bytes(kmer)?;
        self.get_open()?.get(bytes.as_slice()).map_err(map_io_error)
    }

    fn get_open_packed(&self) -> PyResult<Arc<Database>> {
        let database = self.get_open()?;
        if database.k() > 32 {
            return Err(PyValueError::new_err("packed queries require k <= 32"));
        }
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
        extract_sequences(py, sequences, name, usize::MAX, |bytes, ends| {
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
        Ok(self.get_open()?.header().strand == StrandMode::Canonical)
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
        match (self.count(kmer)?, default) {
            (0, GetDefault::Value(value)) => Ok(value),
            (count, _) => Ok(count.into_pyobject(py)?.into_any().unbind()),
        }
    }

    /// Look up many k-mers at once, returning a `list[int]` in input order.
    /// This is much faster than one at a time, and if the database is not in
    /// memory, the more the faster.
    fn get_many(&self, py: Python<'_>, kmers: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let database = self.get_open()?;
        let mut results = Vec::new();
        extract_kmers(py, kmers, usize::MAX, |bytes, ends| {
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
            let message = format!("packed key out of range for k={}", database.k());
            return Err(PyValueError::new_err(message));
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
        counts_buffer(py, self.many_packed(py, keys))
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
        counts_buffer(py, self.along(py, sequence))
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
        Ok((counts_buffer(py, Ok(counts))?, counts_buffer(py, Ok(ends))?))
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
        check_output_path(std::slice::from_ref(&self.path), &path)?;
        let prefix = prefix.unwrap_or_default();
        let (bases, k) = (prefix.len(), database.k());
        if bases > k {
            let message = format!("the prefix has {bases} bases, more than k = {k}");
            return Err(PyValueError::new_err(message));
        }
        if !prefix.bytes().all(|base| b"ACGTacgt".contains(&base)) {
            return Err(PyValueError::new_err("the prefix must be of A, C, G and T"));
        }
        let dump = Dump::new(self.threads)
            .filter(make_filter(min_count, max_count))
            .prefix(prefix.as_bytes())
            .sorted(sorted);
        py.detach(|| -> std::io::Result<()> {
            let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(&path)?);
            dump.write_file_tsv(database.file(), &mut writer)?;
            writer.flush()
        })
        .map_err(map_io_error)
    }

    /// Verify the checksums of everything, which takes reading all of it.
    /// Raises `OSError` if the database is damaged.
    fn verify(&self, py: Python<'_>) -> PyResult<()> {
        let database = self.get_open()?;
        py.detach(|| database.verify()).map_err(map_io_error)
    }

    fn close(&self) {
        *self.inner.lock().unwrap_or_else(|poison| poison.into_inner()) = None;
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
                py_bool(database.header().strand == StrandMode::Canonical),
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
                let kmer = std::str::from_utf8(kmer).expect("k-mers are ASCII");
                let kmer = PyString::new(py, kmer);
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

#[pymethods]
impl PyCounter {
    #[new]
    #[pyo3(signature = (k, *, canonical = true, capacity = 0))]
    fn new(k: usize, canonical: bool, capacity: usize) -> PyResult<Self> {
        let inner = Counter::with_capacity(k, strand_mode(canonical), capacity).map_err(map_error)?;
        Ok(Self { inner })
    }

    #[getter]
    fn k(&self) -> usize {
        self.inner.k()
    }

    #[getter]
    fn canonical(&self) -> bool {
        self.inner.strand() == StrandMode::Canonical
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __bool__(&self) -> bool {
        !self.inner.is_empty()
    }

    fn __contains__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<bool> {
        let bytes = extract_seq_bytes(kmer)?;
        Ok(self.inner.get(bytes.as_slice()) > 0)
    }

    fn __getitem__(&self, kmer: &Bound<'_, PyAny>) -> PyResult<u64> {
        let bytes = extract_seq_bytes(kmer)?;
        Ok(self.inner.get(bytes.as_slice()))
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
            py_bool(self.inner.strand() == StrandMode::Canonical),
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
        reject_single_sequence(records, "add_records()")?;
        let mut buf = Vec::with_capacity(RECORD_BATCH_BYTES);
        let mut ends = Vec::new();
        let flush =
            |counter: &mut Counter, buf: &mut Vec<u8>, ends: &mut Vec<usize>| -> PyResult<()> {
                if ends.is_empty() {
                    return Ok(());
                }
                let result = py.detach(|| {
                    let mut start = 0;
                    let slices = ends.iter().map(|&end| {
                        let slice = &buf[start..end];
                        start = end;
                        slice
                    });
                    counter.add_records(slices)
                });
                buf.clear();
                ends.clear();
                result.map_err(map_error)
            };

        for (i, item) in records.try_iter()?.enumerate() {
            if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
                py.check_signals()?;
            }
            let item = item?;
            let bytes = extract_seq_bytes(&item)?;
            let slice = bytes.as_slice();
            if slice.len() >= RECORD_BATCH_BYTES {
                flush(&mut self.inner, &mut buf, &mut ends)?;
                py.detach(|| self.inner.add_record(slice))
                    .map_err(map_error)?;
                continue;
            }
            buf.extend_from_slice(slice);
            ends.push(buf.len());
            if buf.len() >= RECORD_BATCH_BYTES {
                flush(&mut self.inner, &mut buf, &mut ends)?;
            }
        }
        flush(&mut self.inner, &mut buf, &mut ends)
    }

    /// Stream FASTA/FASTQ records (plain or gzipped) from `path` into this counter.
    fn add_file(&mut self, py: Python<'_>, path: PathBuf) -> PyResult<PyInputStats> {
        let interrupted = Mutex::new(None);
        let result = py.detach(|| {
            let cb = signal_progress_callback(&interrupted);
            let mut stream = input::Stream::serial(&mut self.inner).with_progress(&cb);
            stream.add_file(&path)?;
            stream.finish()
        });
        Ok(finish_with_signal(result, interrupted)?.into())
    }

    /// Stream FASTA/FASTQ records (plain or gzipped) from `paths` into this counter.
    fn add_files(&mut self, py: Python<'_>, paths: &Bound<'_, PyAny>) -> PyResult<PyInputStats> {
        let paths = extract_paths(paths)?;
        let interrupted = Mutex::new(None);
        let result = py.detach(|| {
            let cb = signal_progress_callback(&interrupted);
            let mut stream = input::Stream::serial(&mut self.inner).with_progress(&cb);
            for path in &paths {
                stream.add_file(path)?;
            }
            stream.finish()
        });
        Ok(finish_with_signal(result, interrupted)?.into())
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
            return Err(PyValueError::new_err("cannot merge a Counter into itself"));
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
        let bytes = extract_seq_bytes(kmer)?;
        let count = self.inner.get(bytes.as_slice());
        if count > 0 {
            return Ok(count.into_pyobject(py)?.into_any().unbind());
        }
        match default {
            GetDefault::Zero => Ok(0_u64.into_pyobject(py)?.into_any().unbind()),
            GetDefault::Value(value) => Ok(value),
        }
    }

    /// Look up many k-mers at once, returning a `list[int]` in input order.
    fn get_many(&self, py: Python<'_>, kmers: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        let mut results = Vec::new();
        extract_kmers(py, kmers, QUERY_BATCH_ITEMS, |bytes, ends| {
            results.extend(py.detach(|| self.inner.get_many(pieces(bytes, ends))));
            Ok(())
        })?;
        Ok(results)
    }

    /// Look up a 2-bit packed k-mer (`k <= 32`). Raises `ValueError` if
    /// `k > 32` or if `key` has nonzero bits above `2 * k`.
    fn get_packed(&self, key: u64) -> PyResult<u64> {
        if self.inner.k() > 32 {
            return Err(PyValueError::new_err("packed queries require k <= 32"));
        }
        self.inner.get_packed(key).ok_or_else(|| {
            PyValueError::new_err(format!(
                "packed key out of range for k={}",
                self.inner.k()
            ))
        })
    }

    /// Look up many 2-bit packed k-mers (`k <= 32`), returning a `list[int]`.
    ///
    /// Accepts a 1-D `uint64`/`int64` buffer (native or explicit `<`/`>` endian),
    /// a contiguous native-endian byte buffer whose length is a multiple of 8
    /// (such as from `to_packed_buffers()`), or an iterable of ints. Out-of-range
    /// keys yield `0`.
    fn get_packed_many(&self, py: Python<'_>, keys: &Bound<'_, PyAny>) -> PyResult<Vec<u64>> {
        if self.inner.k() > 32 {
            return Err(PyValueError::new_err("packed queries require k <= 32"));
        }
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
        if self.inner.k() > 32 {
            return Err(PyValueError::new_err("packed queries require k <= 32"));
        }
        let key_vec = extract_packed_keys(keys)?;
        let byte_len = key_vec
            .len()
            .checked_mul(8)
            .ok_or_else(|| PyMemoryError::new_err("query result buffer size overflow"))?;
        let out_ba = PyByteArray::new_with(py, byte_len, |_| Ok(()))?;
        // SAFETY: `out_ba` is freshly created, not GC-tracked, exclusively owned
        // by this stack frame, and kept alive across `detach`.
        let out_buf = unsafe { out_ba.as_bytes_mut() };
        py.detach(|| {
            let counts = self
                .inner
                .get_packed_many(&key_vec)
                .expect("k <= 32 verified");
            for (i, count) in counts.into_iter().enumerate() {
                let offset = i * 8;
                out_buf[offset..offset + 8].copy_from_slice(&count.to_ne_bytes());
            }
        });
        Ok(out_ba)
    }

    /// Return the k-mer count spectrum as sorted `(count, frequency)` pairs.
    fn histogram(&self, py: Python<'_>) -> Vec<(u64, u64)> {
        py.detach(|| self.inner.histogram().rows().to_vec())
    }

    /// Return up to `n` most abundant `(kmer, count)` pairs (count descending,
    /// ties broken alphabetically).
    fn top_k<'py>(&self, py: Python<'py>, n: usize) -> PyResult<Bound<'py, PyList>> {
        let entries = py.detach(|| self.inner.top_k(n));
        let mut items = Vec::with_capacity(entries.len());
        for (kmer, count) in entries {
            let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
            items.push((PyString::new(py, s), count));
        }
        PyList::new(py, items)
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
        for (i, (kmer, count)) in self.inner.counts_filtered(filter).enumerate() {
            if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
                py.check_signals()?;
            }
            let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
            list.append((PyString::new(py, s), count))?;
        }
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
        for (i, (kmer, _)) in self.inner.counts_filtered(filter).enumerate() {
            if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
                py.check_signals()?;
            }
            let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
            list.append(PyString::new(py, s))?;
        }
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
        for (i, (kmer, count)) in self.inner.counts_filtered(filter).enumerate() {
            if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
                py.check_signals()?;
            }
            let s = std::str::from_utf8(&kmer).expect("k-mers are ASCII");
            dict.set_item(PyString::new(py, s), count)?;
        }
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
        if self.inner.k() > 32 {
            return Err(PyValueError::new_err("packed export requires k <= 32"));
        }
        let filter = make_filter(min_count, max_count);
        let n = py.detach(|| self.inner.len_filtered(filter));
        let byte_len = n
            .checked_mul(8)
            .ok_or_else(|| PyMemoryError::new_err("export buffer size overflow"))?;
        let keys_ba = PyByteArray::new_with(py, byte_len, |_| Ok(()))?;
        let counts_ba = PyByteArray::new_with(py, byte_len, |_| Ok(()))?;
        // SAFETY: Both bytearrays are freshly created, not GC-tracked,
        // exclusively owned by this stack frame (unreachable from Python),
        // and kept alive across `detach`.
        let (keys_buf, counts_buf) =
            unsafe { (keys_ba.as_bytes_mut(), counts_ba.as_bytes_mut()) };
        py.detach(|| {
            let iter = self
                .inner
                .packed_counts_filtered(filter)
                .expect("k <= 32 verified");
            for (i, (key, count)) in iter.enumerate() {
                let offset = i * 8;
                keys_buf[offset..offset + 8].copy_from_slice(&key.to_ne_bytes());
                counts_buf[offset..offset + 8].copy_from_slice(&count.to_ne_bytes());
            }
        });
        Ok((keys_ba, counts_ba))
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
        let k = self.inner.k();
        let filter = make_filter(min_count, max_count);
        let n = py.detach(|| self.inner.len_filtered(filter));
        let keys_len = n
            .checked_mul(k)
            .ok_or_else(|| PyMemoryError::new_err("export buffer size overflow"))?;
        let counts_len = n
            .checked_mul(8)
            .ok_or_else(|| PyMemoryError::new_err("export buffer size overflow"))?;
        let keys_ba = PyByteArray::new_with(py, keys_len, |_| Ok(()))?;
        let counts_ba = PyByteArray::new_with(py, counts_len, |_| Ok(()))?;
        // SAFETY: Freshly created, non-GC-tracked, unshared bytearrays kept alive across `detach`.
        let (keys_buf, counts_buf) =
            unsafe { (keys_ba.as_bytes_mut(), counts_ba.as_bytes_mut()) };
        py.detach(|| {
            for (i, (kmer, count)) in self.inner.counts_filtered(filter).enumerate() {
                let k_off = i * k;
                let c_off = i * 8;
                keys_buf[k_off..k_off + k].copy_from_slice(&kmer);
                counts_buf[c_off..c_off + 8].copy_from_slice(&count.to_ne_bytes());
            }
        });
        Ok((keys_ba, counts_ba))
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
        py.detach(|| -> std::io::Result<()> {
            let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(&path)?);
            self.inner.write_tsv_filtered(filter, &mut writer)?;
            writer.flush()
        })
        .map_err(map_io_error)?;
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
        py.detach(|| -> std::io::Result<()> {
            let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(&path)?);
            self.inner.write_binary_filtered(filter, &mut writer)?;
            writer.flush()
        })
        .map_err(map_io_error)?;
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

/// Count k-mers directly from one or more FASTA/FASTQ files (plain or gzipped).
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
    if readers == 0 {
        return Err(PyValueError::new_err("readers must be greater than zero"));
    }
    let paths = extract_paths(paths)?;
    let strand = strand_mode(canonical);
    let interrupted = Mutex::new(None);
    let inner = py.detach(|| -> PyResult<Counter> {
        let cb = signal_progress_callback(&interrupted);
        if threads == 1 {
            let mut counter = Counter::with_capacity(k, strand, capacity).map_err(map_error)?;
            let mut stream = input::Stream::serial(&mut counter).with_progress(&cb);
            for path in &paths {
                stream.add_file(path).map_err(map_io_error)?;
            }
            stream.finish().map_err(map_io_error)?;
            Ok(counter)
        } else {
            let parallel =
                ParallelCounter::with_capacity(k, strand, threads, capacity).map_err(map_error)?;
            input::count_parallel_files(|| parallel.input(), &paths, readers, Some(&cb))
                .map_err(map_io_error)?;
            parallel.finish().map_err(map_error)
        }
    });
    if let Some(py_err) = interrupted.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(py_err);
    }
    Ok(PyCounter { inner: inner? })
}

/// What an output is written as: a merkat database, text, a KMC database or a
/// KFF file.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OutputFormat {
    Binary,
    Tsv,
    Kmc,
    Kff,
}

impl OutputFormat {
    fn parse(format: &str) -> PyResult<Self> {
        match format {
            "binary" | "merkat" => Ok(Self::Binary),
            "tsv" => Ok(Self::Tsv),
            "kmc" => Ok(Self::Kmc),
            "kff" => Ok(Self::Kff),
            _ => Err(PyValueError::new_err(
                "format must be 'binary', 'tsv', 'kmc' or 'kff'",
            )),
        }
    }

    /// The files that an output at `path` is: two for a KMC database, named
    /// by `path` with `.kmc_pre` and `.kmc_suf` (less either extension).
    fn files(self, path: &Path) -> Vec<PathBuf> {
        match self {
            Self::Kmc => {
                let (prefixes, suffixes) = kmc_paths(path);
                vec![prefixes, suffixes]
            }
            _ => vec![path.to_owned()],
        }
    }
}

/// Write the file at `path`, or both of a KMC database, as `write` does.
fn write_files(
    format: OutputFormat,
    path: &Path,
    write: impl FnOnce(&mut dyn Write, Option<&mut dyn Write>) -> std::io::Result<Summary>,
) -> std::io::Result<Summary> {
    let create = |path: &Path| -> std::io::Result<BufWriter<File>> {
        Ok(BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(path)?))
    };
    let files = format.files(path);
    let mut first = create(&files[0])?;
    let summary = match files.get(1) {
        Some(second) => {
            let mut second = create(second)?;
            let summary = write(&mut first, Some(&mut second))?;
            second.flush()?;
            summary
        }
        None => write(&mut first, None)?,
    };
    first.flush()?;
    Ok(summary)
}

/// Count k-mers from FASTA/FASTQ files within a memory budget (`k <= 256`) and
/// write them straight to `output` as `format` says: a merkat database
/// (`"binary"`), text (`"tsv"`), a KMC database (`"kmc"`, two files named by
/// `output`) or a KFF file (`"kff"`). Returns the number of k-mers written.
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
    if readers == 0 {
        return Err(PyValueError::new_err("readers must be greater than zero"));
    }
    if !(1..=DiskCounter::MAX_K).contains(&k) {
        return Err(PyValueError::new_err(format!(
            "count_files_to_disk supports k from 1 to {}",
            DiskCounter::MAX_K
        )));
    }
    let format = OutputFormat::parse(format)?;
    if sorted && format != OutputFormat::Tsv {
        return Err(PyValueError::new_err(match format {
            OutputFormat::Kmc => "KMC databases are sorted: leave out sorted",
            OutputFormat::Kff => "KFF files are written a sorted section at a time: leave out sorted",
            _ => "databases are not sorted; use Database.write_tsv(..., sorted=True)",
        }));
    }
    let ordered = memory.is_none();
    let memory_bytes = memory_or_default(memory)?;
    let paths = extract_paths(paths)?;
    for file in format.files(&output) {
        check_output_path(&paths, &file)?;
    }
    let strand = strand_mode(canonical);
    let directory = temp_dir.unwrap_or_else(std::env::temp_dir);
    let interrupted = Mutex::new(None);

    let result = py.detach(|| -> std::io::Result<u64> {
        let cb = signal_progress_callback(&interrupted);
        let counter = DiskCounter::new(k, strand, threads, memory_bytes, &directory)?;
        input::count_parallel_files(|| counter.input(), &paths, readers, Some(&cb))?;
        let bins = counter
            .finish()?
            .with_threads(threads + readers.min(paths.len()))
            .sorted(sorted)
            .filter(make_filter(min_count, max_count))
            // Without a limit there is room to keep the output in order.
            .ordered(ordered);
        let summary = write_files(format, &output, |writer, suffixes| match format {
            OutputFormat::Binary => bins.write_binary(writer),
            OutputFormat::Tsv => bins.write_tsv(writer),
            OutputFormat::Kmc => bins.write_kmc(writer, suffixes.expect("two files")),
            OutputFormat::Kff => bins.write_kff(writer),
        })?;
        Ok(summary.entries)
    });
    finish_with_signal(result, interrupted)
}

/// Convert a merkat database, KMC database or KFF file at `input` to another of
/// them at `output`: of the format `to` names (`"binary"` or `"merkat"`,
/// `"kmc"` or `"kff"`), or else that of the extension of `output` (`.merkat`,
/// `.kmc_pre` or `.kmc_suf`, `.kff`). A KMC database is named by either of its
/// files or by what their names start with. Sorting stays within `memory`,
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
    let format = match to {
        Some(to) => OutputFormat::parse(to)?,
        None => match Format::of_name(&output) {
            Some(Format::Merkat) => OutputFormat::Binary,
            Some(Format::Kmc) => OutputFormat::Kmc,
            Some(Format::Kff) => OutputFormat::Kff,
            None => {
                return Err(PyValueError::new_err(
                    "say what to convert to with to=, or by the output's extension",
                ));
            }
        },
    };
    if format == OutputFormat::Tsv {
        return Err(PyValueError::new_err(
            "convert writes 'merkat', 'kmc' or 'kff'; open_database(...).write_tsv() writes text",
        ));
    }
    let memory = memory_or_default(memory)?;
    let directory = temp_dir.unwrap_or_else(std::env::temp_dir);
    let convert = py.detach(|| Convert::open(&input)).map_err(map_io_error)?;
    let same = matches!(
        (convert.format(), format),
        (Format::Merkat, OutputFormat::Binary)
            | (Format::Kmc, OutputFormat::Kmc)
            | (Format::Kff, OutputFormat::Kff)
    );
    if same {
        return Err(PyValueError::new_err("the input is of that format already"));
    }
    if format == OutputFormat::Kmc {
        Format::Kmc.check_k(convert.k()).map_err(map_io_error)?;
    }
    let inputs = match convert.format() {
        Format::Kmc => OutputFormat::Kmc.files(&input),
        _ => vec![input.clone()],
    };
    for file in format.files(&output) {
        check_output_path(&inputs, &file)?;
    }
    let convert = convert
        .threads(threads)
        .memory(memory)
        .directory(directory)
        .filter(make_filter(min_count, max_count));
    let result = py.detach(|| {
        write_files(format, &output, |writer, suffixes| match format {
            OutputFormat::Kmc => convert.write_kmc(writer, suffixes.expect("two files")),
            OutputFormat::Kff => convert.write_kff(writer),
            _ => convert.write_merkat(writer),
        })
    });
    Ok(result.map_err(map_io_error)?.entries)
}

/// Count k-mers from FASTA/FASTQ files within a memory budget (`k <= 256`) and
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
    if readers == 0 {
        return Err(PyValueError::new_err("readers must be greater than zero"));
    }
    if !(1..=DiskCounter::MAX_K).contains(&k) {
        return Err(PyValueError::new_err(format!(
            "count_files_histogram supports k from 1 to {}",
            DiskCounter::MAX_K
        )));
    }
    let memory_bytes = memory_or_default(memory)?;
    let paths = extract_paths(paths)?;
    let directory = temp_dir.unwrap_or_else(std::env::temp_dir);
    let interrupted = Mutex::new(None);
    let result = py.detach(|| -> std::io::Result<_> {
        let cb = signal_progress_callback(&interrupted);
        let strand = strand_mode(canonical);
        let counter = DiskCounter::new(k, strand, threads, memory_bytes, &directory)?;
        input::count_parallel_files(|| counter.input(), &paths, readers, Some(&cb))?;
        let bins = counter
            .finish()?
            .with_threads(threads + readers.min(paths.len()));
        Ok(bins.histogram()?.rows().to_vec())
    });
    finish_with_signal(result, interrupted)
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
    reject_single_sequence(records, "count_records()")?;
    let strand = strand_mode(canonical);
    if threads == 1 {
        let mut counter = PyCounter::new(k, canonical, capacity)?;
        counter.add_records(py, records)?;
        return Ok(counter);
    }
    let mut parallel =
        ParallelCounter::with_capacity(k, strand, threads, capacity).map_err(map_error)?;
    let mut buf = Vec::with_capacity(RECORD_BATCH_BYTES);
    let mut ends = Vec::new();
    let flush = |parallel: &mut ParallelCounter,
                 buf: &mut Vec<u8>,
                 ends: &mut Vec<usize>|
     -> PyResult<()> {
        if ends.is_empty() {
            return Ok(());
        }
        let result = py.detach(|| {
            let mut start = 0;
            for &end in ends.iter() {
                parallel.add_record(&buf[start..end])?;
                start = end;
            }
            Ok::<_, merkat::Error>(())
        });
        buf.clear();
        ends.clear();
        result.map_err(map_error)
    };

    for (i, item) in records.try_iter()?.enumerate() {
        if i.is_multiple_of(SIGNAL_CHECK_STRIDE) {
            py.check_signals()?;
        }
        let item = item?;
        let bytes = extract_seq_bytes(&item)?;
        let slice = bytes.as_slice();
        if slice.len() >= RECORD_BATCH_BYTES {
            flush(&mut parallel, &mut buf, &mut ends)?;
            py.detach(|| parallel.add_record(slice))
                .map_err(map_error)?;
            continue;
        }
        buf.extend_from_slice(slice);
        ends.push(buf.len());
        if buf.len() >= RECORD_BATCH_BYTES {
            flush(&mut parallel, &mut buf, &mut ends)?;
        }
    }
    flush(&mut parallel, &mut buf, &mut ends)?;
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
        return Err(PyValueError::new_err("count_cap must be at least 1"));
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
        check_output_path(&paths, output)?;
    }
    for (name, database) in &named {
        operation = operation.input(name, database).map_err(map_io_error)?;
    }
    let result = py.detach(|| -> std::io::Result<_> {
        let summary = match &output {
            Some(output) => {
                let file = File::create(output)?;
                let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
                let summary = operation.write_binary(&mut writer)?;
                writer.flush()?;
                summary
            }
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

/// The gzip level of an output: compressed if its name ends in '.gz'.
fn gzip_level(path: &Path) -> Option<u32> {
    path.extension()
        .is_some_and(|extension| extension == "gz")
        .then_some(GZIP_LEVEL)
}

/// A file created for writing reads to.
fn reads_output(path: &Path) -> std::io::Result<BufWriter<File>> {
    let file = File::create(path).map_err(|error| {
        std::io::Error::new(error.kind(), format!("{}: {error}", path.display()))
    })?;
    Ok(BufWriter::with_capacity(IO_BUFFER_SIZE, file))
}

/// The memory to look up k-mers in, or 1 GiB.
fn lookup_memory(memory: Option<&Bound<'_, PyAny>>) -> PyResult<u64> {
    memory.map_or(Ok(1 << 30), parse_memory_size)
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
            return Err(PyValueError::new_err(message));
        }
        return Ok(Limit::Share(share));
    }
    let message = format!("{name} is a number of k-mers (int) or a share of them (float)");
    Err(PyTypeError::new_err(message))
}

/// Paths, given one by one or as pairs, as pairs.
fn extract_pairs(inputs: &Bound<'_, PyAny>) -> PyResult<Vec<(PathBuf, PathBuf)>> {
    let mut paths = Vec::new();
    let wrong = || PyTypeError::new_err("inputs are pairs of paths, or paths two by two");
    if inputs.is_instance_of::<PyString>() || inputs.hasattr("__fspath__")? {
        return Err(wrong());
    }
    for item in inputs.try_iter()? {
        let item = item?;
        if item.is_instance_of::<PyString>() || item.hasattr("__fspath__")? {
            paths.push(item.extract::<PathBuf>()?);
            continue;
        }
        let pair: Vec<PathBuf> = item.extract().map_err(|_| wrong())?;
        if pair.len() != 2 {
            return Err(wrong());
        }
        paths.extend(pair);
    }
    if paths.len() % 2 != 0 {
        let message = "inputs of pairs are an even number of files, the first reads and the second";
        return Err(PyValueError::new_err(message));
    }
    let mut paths = paths.into_iter();
    Ok(std::iter::from_fn(|| Some((paths.next()?, paths.next()?))).collect())
}

/// Write a line for every read of the FASTA or FASTQ files `inputs`, gzip or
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
    check_output_path(&[&inputs[..], &[path]].concat(), &output)?;
    let profile = Profile::new(&database)
        .threads(threads)
        .memory(memory)
        .gzip(gzip_level(&output));
    let summary = py.detach(|| -> std::io::Result<_> {
        let mut writer = reads_output(&output)?;
        let summary = profile.write_tsv(&inputs, &mut writer)?;
        writer.flush()?;
        Ok(summary)
    });
    Ok(summary.map_err(map_io_error)?.into())
}

/// Write the reads of the FASTA or FASTQ files `inputs` that their k-mers say
/// to keep, as `merkat filter` does. A k-mer is found if its count in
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
        return Err(PyValueError::new_err(message));
    }
    let limits = min_kmers.is_some() || max_kmers.is_some();
    let action = match (trim, mask) {
        (true, true) => return Err(PyValueError::new_err("trim or mask, not both")),
        _ if (trim || mask) && limits => {
            let message = "min_kmers and max_kmers are of keeping reads, not of trim or mask";
            return Err(PyValueError::new_err(message));
        }
        (true, false) => Action::Trim,
        (false, true) => Action::Mask,
        (false, false) => Action::Keep {
            min: match min_kmers {
                Some(least) => extract_limit(least, "min_kmers")?,
                None => Limit::Kmers(u64::from(max_kmers.is_none())),
            },
            max: match max_kmers {
                Some(most) => extract_limit(most, "max_kmers")?,
                None => Limit::Share(1.0),
            },
        },
    };
    let single = output.is_instance_of::<PyString>() || output.hasattr("__fspath__")?;
    let outputs: Vec<PathBuf> = match single {
        true => vec![output.extract()?],
        false => output.extract().map_err(|_| {
            PyTypeError::new_err("output is a path, or a pair of them for pairs of reads")
        })?,
    };
    let (path, database) = database_or_path(py, database)?;
    let filter = Filter::new(&database)
        .threads(threads)
        .memory(memory)
        .gzip(gzip_level(&outputs[0]))
        .found(make_filter(min_count, max_count))
        .action(action);
    let summary = match &outputs[..] {
        [output] => {
            let inputs = extract_paths(inputs)?;
            check_output_path(&[&inputs[..], &[path]].concat(), output)?;
            py.detach(|| -> std::io::Result<_> {
                let mut writer = reads_output(output)?;
                let summary = filter.write(&inputs, &mut writer)?;
                writer.flush()?;
                Ok(summary)
            })
        }
        [first, second] => {
            let pairs = extract_pairs(inputs)?;
            if gzip_level(first) != gzip_level(second) {
                let message = "compress both outputs, with names that end in '.gz', or neither";
                return Err(PyValueError::new_err(message));
            }
            if first == second {
                return Err(PyValueError::new_err("the two outputs must differ"));
            }
            let mut all: Vec<PathBuf> = pairs
                .iter()
                .flat_map(|(first, second)| [first.clone(), second.clone()])
                .collect();
            all.push(path);
            check_output_path(&all, first)?;
            check_output_path(&all, second)?;
            py.detach(|| -> std::io::Result<_> {
                let (mut first, mut second) = (reads_output(first)?, reads_output(second)?);
                let summary = filter.write_pairs(&pairs, &mut first, &mut second)?;
                first.flush()?;
                second.flush()?;
                Ok(summary)
            })
        }
        _ => {
            let message = "output is a path, or a pair of them for pairs of reads";
            return Err(PyValueError::new_err(message));
        }
    };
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
                return Err(PyValueError::new_err(message));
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
        let one = databases.is_instance_of::<PyString>()
            || databases.is_instance_of::<PyBytes>()
            || databases.hasattr("__fspath__")?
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
        (Some(_), Some(_)) => return Err(PyValueError::new_err("format is 'tsv' or 'npy'")),
        (Some(_), None) => return Err(PyValueError::new_err("format is that of an output")),
        (None, output) => output
            .as_ref()
            .is_some_and(|output| output.extension().is_some_and(|extension| extension == "npy")),
    };
    if max_samples.is_some_and(|most| most < min_samples) {
        return Err(PyValueError::new_err("max_samples is less than min_samples"));
    }
    if let Some(output) = &output {
        let paths: Vec<PathBuf> = samples.iter().map(|(_, path, _)| path.clone()).collect();
        check_output_path(&paths, output)?;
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
                .detach(|| -> std::io::Result<_> {
                    let file = File::create(&output)?;
                    let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
                    let summary = match npy {
                        true => matrix.write_npy(&mut writer)?,
                        false => matrix.write_tsv(&mut writer)?,
                    };
                    writer.flush()?;
                    Ok(summary)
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
