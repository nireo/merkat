//! What the tests of several modules share.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, Seek, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::disk::{DiskCounts, TemporaryFile};
use crate::{Counter, Database, DiskCounter, Histogram, StrandMode};

/// K-mers and their counts.
pub(crate) type Table = BTreeMap<Vec<u8>, u64>;

/// The next of the numbers that tests make their data of, after `state`,
/// which must not be zero.
pub(crate) fn random(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

/// [`random`] with its state.
pub(crate) struct Random(pub(crate) u64);

impl Random {
    pub(crate) fn next(&mut self) -> u64 {
        random(&mut self.0)
    }

    pub(crate) fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

/// So many bytes of `alphabet`.
pub(crate) fn random_of(alphabet: &[u8], length: usize, state: &mut u64) -> Vec<u8> {
    let mut next = || alphabet[(random(state) % alphabet.len() as u64) as usize];
    (0..length).map(|_| next()).collect()
}

pub(crate) fn random_sequence(length: usize, mut state: u64) -> Vec<u8> {
    random_of(b"ACGT", length, &mut state)
}

/// Bases in either case, with stretches of one base, others that came before,
/// and unless `invalid` is 0, one in so many that is none.
pub(crate) fn sequence(length: usize, invalid: u64, state: u64) -> Vec<u8> {
    let mut random = Random(state + 1);
    let mut bases = Vec::with_capacity(length + 400);
    while bases.len() < length {
        let value = random.next() >> 33;
        if invalid != 0 && value.is_multiple_of(invalid) {
            bases.push(b'N');
        } else if value.is_multiple_of(301) {
            bases.extend(std::iter::repeat_n(b'A', (value % 400) as usize));
        } else if value.is_multiple_of(53) && bases.len() >= 40 {
            let from = (value as usize / 53) % (bases.len() - 39);
            bases.extend_from_within(from..from + 40);
        } else {
            bases.push(b"ACGTacgt"[(value % 8) as usize]);
        }
    }
    bases.truncate(length);
    bases
}

/// The codes of bases, 0 to 3, or 255 for what is none.
pub(crate) fn codes(bases: &[u8]) -> Vec<u8> {
    bases.iter().map(|&base| crate::DNA_BASES[usize::from(base)]).collect()
}

/// The histogram of the counts of `table`.
pub(crate) fn histogram_of(table: &Table) -> Histogram {
    Histogram::from_rows(table.values().map(|&count| (count, 1)))
}

/// The reverse complement of sequence, in upper case; what is no base stays.
pub(crate) fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    let other = |base: &u8| match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    };
    sequence.iter().rev().map(other).collect()
}

/// Reads of a sample: much of a genome that all share, a part of its own,
/// errors of its own, and repeats.
pub(crate) fn sample(seed: u64, length: usize) -> Vec<Vec<u8>> {
    let genome = random_sequence(length, 7);
    let start = (seed as usize * length / 5) % (length / 2);
    let mut reads = vec![
        genome[start..start + length / 2].to_vec(),
        genome[..length / 4].to_vec(),
        genome[..length / 8].to_vec(),
        random_sequence(length / 10, seed + 100),
        vec![b'C'; 100 + seed as usize],
    ];
    let mut error = genome[length / 3..length / 3 + 300].to_vec();
    error[150] = b"ACGT"[(seed % 4) as usize];
    reads.push(error);
    reads
}

/// A counter of the k-mers of `records`.
pub(crate) fn counted(
    records: impl IntoIterator<Item: AsRef<[u8]>>,
    k: usize,
    strand: StrandMode,
) -> Counter {
    let mut counter = Counter::new(k, strand).unwrap();
    for record in records {
        counter.add_record(record.as_ref()).unwrap();
    }
    counter
}

pub(crate) fn table(counter: &Counter) -> Table {
    counter.counts().collect()
}

/// The k-mers of `table` whose counts are such.
pub(crate) fn kept(table: &Table, counts: impl Fn(u64) -> bool) -> Table {
    let mut table = table.clone();
    table.retain(|_, count| counts(*count));
    table
}

/// The k-mers of `records` in bins, to be counted within that much memory.
pub(crate) fn binned(
    records: impl IntoIterator<Item: AsRef<[u8]>>,
    k: usize,
    strand: StrandMode,
    memory: u64,
) -> DiskCounts {
    let counter = DiskCounter::new(k, strand, 3, memory, &std::env::temp_dir()).unwrap();
    let mut input = counter.input();
    for record in records {
        input.add_record(record.as_ref()).unwrap();
    }
    input.finish().unwrap();
    counter.finish().unwrap()
}

/// What `write` writes.
pub(crate) fn written<T>(write: impl FnOnce(&mut Vec<u8>) -> io::Result<T>) -> Vec<u8> {
    let mut bytes = Vec::new();
    write(&mut bytes).unwrap();
    bytes
}

/// The bytes of a database of `records`, by values or, with some memory, by
/// minimizers.
pub(crate) fn database_of(
    records: impl IntoIterator<Item: AsRef<[u8]>>,
    k: usize,
    strand: StrandMode,
    memory: Option<u64>,
) -> Vec<u8> {
    match memory {
        None => written(|out| counted(records, k, strand).write_binary(out)),
        Some(memory) => written(|out| binned(records, k, strand, memory).write_binary(out)),
    }
}

/// A file of these bytes, at its start, that has no name or soon none.
pub(crate) fn file_of(bytes: &[u8]) -> io::Result<File> {
    let file = TemporaryFile::create(&std::env::temp_dir())?;
    (&*file).write_all(bytes)?;
    (&*file).rewind()?;
    file.try_clone()
}

/// The database of these bytes.
pub(crate) fn opened(bytes: &[u8]) -> io::Result<Database> {
    Database::of_file(file_of(bytes)?)
}

/// What a database holds, read from its start to its end.
pub(crate) fn contents(database: &Database) -> Table {
    let mut reader = database.reader().unwrap();
    let mut table = Table::new();
    while let Some((kmer, count)) = reader.next_entry().unwrap() {
        assert!(table.insert(kmer.to_vec(), count).is_none());
    }
    table
}

/// The k-mers and counts of rows, in their order.
pub(crate) fn rows(tsv: &[u8]) -> Vec<(Vec<u8>, u64)> {
    let row = |line: &str| {
        let (kmer, count) = line.split_once('\t').unwrap();
        (kmer.into(), count.parse().unwrap())
    };
    std::str::from_utf8(tsv).unwrap().lines().map(row).collect()
}

/// [`rows`] in no order, of which no two have the same k-mer.
pub(crate) fn table_of(tsv: &[u8]) -> Table {
    let rows = rows(tsv);
    let (length, table) = (rows.len(), Table::from_iter(rows));
    assert_eq!(table.len(), length, "duplicate key");
    table
}

pub(crate) fn gzip(bytes: &[u8], level: u32) -> Vec<u8> {
    let level = flate2::Compression::new(level);
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), level);
    encoder.write_all(bytes).unwrap();
    encoder.finish().unwrap()
}

/// What can be neither read nor written.
pub(crate) struct Fails;

impl io::Read for Fails {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        Err(io::Error::other("injected read failure"))
    }
}

impl Write for Fails {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        Err(io::Error::other("injected write failure"))
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// A directory of its own, removed with what is in it.
pub(crate) struct TempDir(PathBuf);

impl TempDir {
    pub(crate) fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let number = NEXT.fetch_add(1, Ordering::Relaxed);
        let name = format!("merkat-test-{}-{number}", std::process::id());
        let path = std::env::temp_dir().join(name);
        std::fs::create_dir(&path).unwrap();
        Self(path)
    }

    pub(crate) fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    /// A file of that name with these bytes.
    pub(crate) fn file(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}
