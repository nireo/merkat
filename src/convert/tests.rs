use std::collections::BTreeMap;
use std::fs;

use super::words::{self, LongKeys, words_of};
use super::*;
use crate::database::tests::{random_sequence, reverse_complement};
use crate::histogram::Tally;
use crate::{Counter, DiskCounter, Histogram};

type Model = BTreeMap<Vec<u8>, u64>;

/// A directory of its own, removed with what is in it.
struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "merkat-convert-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn canonical(kmer: &[u8], strand: StrandMode) -> Vec<u8> {
    let reverse = reverse_complement(kmer);
    match strand {
        StrandMode::Canonical if reverse.as_slice() < kmer => reverse,
        _ => kmer.to_vec(),
    }
}

/// The counts of the k-mers of `reads`.
fn model(reads: &[Vec<u8>], k: usize, strand: StrandMode) -> Model {
    let mut model = Model::new();
    for read in reads {
        for kmer in read.windows(k) {
            *model.entry(canonical(kmer, strand)).or_default() += 1;
        }
    }
    model
}

/// Reads of a genome, with some repeated more than others.
fn reads(seed: u64) -> Vec<Vec<u8>> {
    let genome = random_sequence(3_000, seed);
    let mut reads = Vec::new();
    for (index, start) in (0..genome.len() - 300).step_by(97).enumerate() {
        for _ in 0..1 + index % 4 {
            reads.push(genome[start..start + 300].to_vec());
        }
    }
    reads.push(random_sequence(700, seed ^ 0xabc));
    reads
}

/// A database of `reads`, binned by values, or with `memory`, by minimizers.
fn database(path: &Path, reads: &[Vec<u8>], k: usize, strand: StrandMode, memory: Option<u64>) {
    let mut bytes = Vec::new();
    match memory {
        None => {
            let mut counter = Counter::new(k, strand).unwrap();
            reads.iter().for_each(|read| counter.add_record(read).unwrap());
            counter.write_binary(&mut bytes).unwrap();
        }
        Some(memory) => {
            let counter = DiskCounter::new(k, strand, 2, memory, &std::env::temp_dir()).unwrap();
            let mut input = counter.input();
            reads.iter().for_each(|read| input.add_record(read).unwrap());
            input.finish().unwrap();
            counter.finish().unwrap().write_binary(&mut bytes).unwrap();
        }
    }
    fs::write(path, bytes).unwrap();
}

/// What a merkat database holds, every k-mer of which it finds by lookup.
fn contents(path: &Path) -> Model {
    let database = Database::open(path).unwrap();
    let mut reader = database.reader().unwrap();
    let mut model = Model::new();
    while let Some((kmer, count)) = reader.next_entry().unwrap() {
        assert!(model.insert(kmer.to_vec(), count).is_none());
    }
    for (kmer, &count) in &model {
        assert_eq!(database.get(kmer).unwrap(), count);
    }
    model
}

/// Write what `path` holds as `to`, at `output` (for KMC, what the names of
/// its files start with).
fn convert(path: &Path, to: Format, output: &Path, with: impl Fn(Convert) -> Convert) -> Summary {
    let convert = with(Convert::open(path).unwrap());
    match to {
        Format::Merkat => convert.write_merkat(fs::File::create(output).unwrap()),
        Format::Kff => convert.write_kff(fs::File::create(output).unwrap()),
        Format::Kmc => {
            let (prefixes, suffixes) = kmc_paths(output);
            let files = (fs::File::create(prefixes).unwrap(), fs::File::create(suffixes).unwrap());
            convert.write_kmc(files.0, files.1)
        }
    }
    .unwrap()
}

/// The contents of a KMC database or KFF file, by way of a merkat database.
fn contents_of(path: &Path, temp: &TempDir) -> Model {
    let database = temp.join("contents.merkat");
    convert(path, Format::Merkat, &database, |convert| convert);
    contents(&database)
}

fn histogram(model: &Model) -> Histogram {
    let mut rows = BTreeMap::new();
    model.values().for_each(|&count| *rows.entry(count).or_default() += 1);
    Histogram::from_rows(rows)
}

#[test]
fn words_are_numbers_of_bases() {
    for k in [1, 2, 3, 4, 5, 15, 31, 32, 33, 36, 63, 64, 65, 96, 97, 100, 128, 129, 200, 257] {
        let n = words_of(k);
        assert_eq!(n, k.div_ceil(32));
        for seed in 1..20 {
            let kmer = random_sequence(k, seed * 7 + k as u64);
            // Shifted in, a base at a time.
            let mut kmer_words = vec![u64::MAX; n];
            for &base in &kmer {
                let code = u64::from(crate::DNA_BASES[usize::from(base)]);
                words::shift_in(&mut kmer_words, code, words::first_mask(k));
            }
            // The same as its bytes, of which the first may have more bits.
            let mut packed = Vec::new();
            words::push_be(&kmer_words, k.div_ceil(4), &mut packed);
            let mut padded = packed.clone();
            padded[0] |= !(u8::MAX >> (8 * packed.len() - 2 * k));
            let mut from_bytes = vec![0; n];
            words::from_be(&padded, &mut from_bytes);
            from_bytes[0] &= words::first_mask(k);
            assert_eq!(from_bytes, kmer_words, "k={k}");
            // Its bases, two bits each, the first highest.
            for (index, &base) in kmer.iter().enumerate() {
                let code = words::bits_at(&kmer_words, 2 * (k - 1 - index), 2);
                assert_eq!(b"ACGT"[code as usize], base);
            }
            // Bits put somewhere are found there.
            let mut put = vec![0; n];
            let at = (seed as usize * 13) % (2 * k).saturating_sub(32).max(1);
            let bits = (2 * k - at).min(32) as u32;
            let value = 0xdead_beef_u64 & (u64::MAX >> (64 - bits));
            words::add_at(&mut put, value, at);
            assert_eq!(words::bits_at(&put, at, bits), value);
            // The reverse complement, and the lesser of both.
            let mut reverse = vec![0; n];
            words::reverse_complement(&kmer_words, k, &mut reverse);
            let mut expected = vec![0; n];
            for &base in &reverse_complement(&kmer) {
                let code = u64::from(crate::DNA_BASES[usize::from(base)]);
                words::shift_in(&mut expected, code, words::first_mask(k));
            }
            assert_eq!(reverse, expected, "k={k}");
            let mut lesser = kmer_words.clone();
            words::canonicalize(&mut lesser, k, &mut vec![0; n]);
            assert_eq!(lesser, kmer_words.clone().min(expected));
        }
    }
}

#[test]
fn long_keys_come_back_and_sort_as_databases_have_them() {
    use crate::database::compare;
    for k in [33_usize, 40, 41, 48, 49, 64, 65, 96, 97, 128, 129, 150, 300] {
        let header = DatabaseHeader {
            k,
            strand: StrandMode::Canonical,
            binning: Binning::Value,
            bins: 1,
        };
        let (keys_of, size) = (header.keys(), header.extra());
        let keys = LongKeys::new(k, keys_of, size);
        let width = 1 + keys.extra_words();
        let (mut records, mut database) = (Vec::new(), Records::default());
        let mut bytes = Vec::new();
        for seed in 0..300 {
            // Some k-mers alike but in their first bases, whose values may be
            // too.
            let mut kmer = random_sequence(k, seed / 3 + 1);
            kmer[(seed % 3) as usize] = b"ACGT"[(seed % 4) as usize];
            let mut kmer_words = vec![0; words_of(k)];
            for &base in &kmer {
                let code = u64::from(crate::DNA_BASES[usize::from(base)]);
                words::shift_in(&mut kmer_words, code, words::first_mask(k));
            }
            let mut record = vec![0; width];
            keys.record(&kmer_words, &mut record, &mut bytes);
            let mut extra = Vec::new();
            keys.push_extra(&record, &mut extra);
            assert_eq!(extra.len(), size);
            let mut back = Vec::new();
            keys.push_words(record[0], &extra, &mut back);
            assert_eq!(back, kmer_words, "k={k}");
            database.append(&[record[0]], &[1], &extra);
            records.push(record);
        }
        // Records sort as the keys of a database do.
        for i in 0..records.len() {
            for j in 0..records.len() {
                let expected = compare(keys_of, size, &database, i, &database, j);
                assert_eq!(records[i].cmp(&records[j]), expected, "k={k}");
            }
        }
    }
}

#[test]
fn conversions_keep_every_kmer() {
    let temp = TempDir::new();
    let reads = reads(5);
    for k in [1, 4, 7, 16, 21, 31, 32, 33, 45, 64, 65, 100, 128, 129, 140] {
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let expected = model(&reads, k, strand);
            // By minimizers too, in passes, for k <= 32.
            let memories: &[Option<u64>] = if k <= 32 { &[None, Some(1 << 20)] } else { &[None] };
            for &memory in memories {
                let source = temp.join("source.merkat");
                database(&source, &reads, k, strand, memory);
                assert_eq!(contents(&source), expected);
                for (threads, memory) in [(1, 1 << 30), (3, 1 << 30), (3, 1 << 16)] {
                    let with = |convert: Convert| {
                        let convert = convert.threads(threads).memory(memory);
                        convert.directory(std::env::temp_dir())
                    };
                    let about = format!("k={k} {strand:?} {memory} on {threads}");
                    let mut formats = vec![Format::Kff];
                    if k <= 256 {
                        formats.push(Format::Kmc);
                    }
                    for format in formats {
                        let file = match format {
                            Format::Kff => temp.join("converted.kff"),
                            _ => temp.join("converted"),
                        };
                        let summary = convert(&source, format, &file, with);
                        assert_eq!(summary.entries, expected.len() as u64, "{about}");
                        assert_eq!(summary.histogram, histogram(&expected), "{about}");
                        let opened = Convert::open(&file).unwrap();
                        assert_eq!((opened.format(), opened.k(), opened.strand()), (format, k, strand));
                        // And back.
                        let back = temp.join("back.merkat");
                        let summary = convert(&file, Format::Merkat, &back, with);
                        assert_eq!(summary.histogram, histogram(&expected), "{about}");
                        assert_eq!(contents(&back), expected, "{about} {format:?}");
                        // And on: KMC to KFF and KFF to KMC.
                        let other = match format {
                            Format::Kmc => Format::Kff,
                            _ => Format::Kmc,
                        };
                        if k <= 256 {
                            let on = match other {
                                Format::Kff => temp.join("on.kff"),
                                _ => temp.join("on"),
                            };
                            convert(&file, other, &on, with);
                            assert_eq!(contents_of(&on, &temp), expected, "{about} {format:?}");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn filters_leave_out_kmers_but_not_their_histogram() {
    let temp = TempDir::new();
    let reads = reads(9);
    for k in [21, 40] {
        let all = model(&reads, k, StrandMode::Canonical);
        let source = temp.join("source.merkat");
        database(&source, &reads, k, StrandMode::Canonical, None);
        let filter = CountFilter {
            min_count: 2,
            max_count: Some(3),
        };
        let expected: Model = all
            .iter()
            .filter(|&(_, &count)| filter.matches(count))
            .map(|(kmer, &count)| (kmer.clone(), count))
            .collect();
        assert!(!expected.is_empty() && expected.len() < all.len());
        for format in [Format::Merkat, Format::Kmc, Format::Kff] {
            let file = temp.join("filtered");
            let input = match format {
                Format::Merkat => temp.join("kff"),
                _ => source.clone(),
            };
            if format == Format::Merkat {
                convert(&source, Format::Kff, &input, |convert| convert);
            }
            let summary = convert(&input, format, &file, |convert| convert.filter(filter));
            assert_eq!(summary.entries, expected.len() as u64);
            assert_eq!(summary.histogram, histogram(&all));
            assert_eq!(summary.filter, filter);
            let found = match format {
                Format::Merkat => contents(&file),
                _ => contents_of(&file, &temp),
            };
            assert_eq!(found, expected, "k={k} {format:?}");
        }
    }
}

/// Bases of a k-mer, as KMC and KFF pack them: two bits each, in whole bytes,
/// the last lowest.
fn packed_bases(kmer: &[u8], encoding: [u8; 4]) -> Vec<u8> {
    let mut bytes = vec![0; kmer.len().div_ceil(4)];
    let skip = 4 * bytes.len() - kmer.len();
    for (index, &base) in kmer.iter().enumerate() {
        let code = encoding[usize::from(crate::DNA_BASES[usize::from(base)])];
        let at = skip + index;
        bytes[at / 4] |= code << (6 - 2 * (at % 4));
    }
    bytes
}

/// How many bins a KMC database of the second version has, and the bin of
/// each k-mer.
type Bins = (usize, fn(&[u8]) -> usize);

/// The files of a KMC database of the k-mers, in order, of the first version,
/// or of the second, with the bins that `bin` gives them.
fn kmc_files(
    path: &Path,
    k: usize,
    canonical: bool,
    prefix: usize,
    counter: usize,
    kmers: &[(Vec<u8>, u64)],
    second: Option<Bins>,
) {
    let (prefixes, suffixes) = kmc_paths(path);
    let each = 1 << (2 * prefix);
    let bins = second.map_or(1, |(bins, _)| bins);
    let mut by_bin = vec![Vec::new(); bins];
    for (kmer, count) in kmers {
        let bin = second.map_or(0, |(_, bin)| bin(kmer));
        by_bin[bin].push((kmer.clone(), *count));
    }
    let (mut table, mut records) = (Vec::new(), b"KMCS".to_vec());
    let mut written = 0_u64;
    for bin in &by_bin {
        let mut starts = vec![0_u64; each + 1];
        for (kmer, _) in bin {
            let packed = packed_bases(&kmer[..prefix], [0, 1, 2, 3]);
            let code = packed.iter().fold(0, |code, &byte| code << 8 | usize::from(byte));
            starts[code + 1] += 1;
        }
        for index in 0..each {
            starts[index + 1] += starts[index];
            table.extend_from_slice(&(written + starts[index]).to_le_bytes());
        }
        for (kmer, count) in bin {
            records.extend_from_slice(&packed_bases(&kmer[prefix..], [0, 1, 2, 3]));
            records.extend_from_slice(&count.to_le_bytes()[..counter]);
        }
        written += bin.len() as u64;
    }
    records.extend_from_slice(b"KMCS");
    fs::write(suffixes, records).unwrap();
    let mut bytes = b"KMCP".to_vec();
    bytes.extend_from_slice(&table);
    let mut header = Vec::new();
    let mut words = vec![k as u32, 0, counter as u32, prefix as u32];
    if second.is_some() {
        // The end of the last bin, and a map of signatures of 2 bases.
        bytes.extend_from_slice(&written.to_le_bytes());
        (0..17_u32).for_each(|signature| bytes.extend_from_slice(&(signature % 3).to_le_bytes()));
        words.push(2);
    }
    words.extend([2, 1_000_000_000]);
    words.iter().for_each(|word| header.extend_from_slice(&word.to_le_bytes()));
    header.extend_from_slice(&(kmers.len() as u64).to_le_bytes());
    header.push(u8::from(!canonical));
    header.resize(header.len() + 27, 0);
    let version: u32 = if second.is_some() { 0x200 } else { 0 };
    header.extend_from_slice(&version.to_le_bytes());
    bytes.extend_from_slice(&header);
    bytes.extend_from_slice(&(header.len() as u32).to_le_bytes());
    bytes.extend_from_slice(b"KMCP");
    fs::write(prefixes, bytes).unwrap();
}

#[test]
fn kmc_databases_of_either_version_are_read() {
    let temp = TempDir::new();
    let sequence = random_sequence(5_000, 3);
    for (k, prefix, counter) in [(4, 4, 1), (5, 1, 2), (31, 7, 4), (40, 4, 3), (70, 6, 1)] {
        let model = model(std::slice::from_ref(&sequence), k, StrandMode::Canonical);
        let kmers: Vec<(Vec<u8>, u64)> = model
            .iter()
            .map(|(kmer, &count)| (kmer.clone(), count.min((1 << (8 * counter.min(7))) - 1)))
            .collect();
        let expected: Model = kmers.iter().cloned().collect();
        let path = temp.join("db");
        kmc_files(&path, k, true, prefix, counter, &kmers, None);
        assert_eq!(contents_of(&path, &temp), expected, "k={k}");
        // Bins by anything, here the last base.
        let bin: fn(&[u8]) -> usize = |kmer| usize::from(crate::DNA_BASES[usize::from(kmer[kmer.len() - 1])] % 3);
        kmc_files(&path, k, true, prefix, counter, &kmers, Some((3, bin)));
        assert_eq!(contents_of(&path, &temp), expected, "k={k}, second version");
        // Named by either file.
        let (prefixes, suffixes) = kmc_paths(&path);
        for name in [prefixes, suffixes] {
            assert_eq!(Format::of(&name).unwrap(), Format::Kmc);
            assert_eq!(Convert::open(&name).unwrap().k(), k);
        }
    }
}

#[test]
fn damaged_kmc_databases_are_refused() {
    let temp = TempDir::new();
    let path = temp.join("db");
    let model = model(&[random_sequence(500, 4)], 21, StrandMode::Canonical);
    let kmers: Vec<(Vec<u8>, u64)> = model.into_iter().collect();
    let (prefixes, suffixes) = kmc_paths(&path);
    let error = |what: &str| {
        let opened = Convert::open(&path).and_then(|convert| {
            convert.write_merkat(io::sink())?;
            Ok(())
        });
        let error = opened.expect_err(what);
        assert_eq!(error.kind(), io::ErrorKind::InvalidData, "{what}: {error}");
    };
    kmc_files(&path, 21, true, 5, 4, &kmers, None);
    let suffix = fs::read(&suffixes).unwrap();
    fs::write(&suffixes, &suffix[..suffix.len() - 5]).unwrap();
    error("short suffixes");
    let mut zero = suffix.clone();
    let at = zero.len() - 4 - 4;
    zero[at..at + 4].fill(0);
    fs::write(&suffixes, zero).unwrap();
    error("a count of 0");
    fs::write(&suffixes, &suffix).unwrap();
    let prefix = fs::read(&prefixes).unwrap();
    let mut table = prefix.clone();
    table[4 + 8 * 3] = 0xff;
    fs::write(&prefixes, table).unwrap();
    error("a table that does not ascend");
    fs::write(&prefixes, &prefix[..prefix.len() - 1]).unwrap();
    error("no marker at the end");
    // A k-mer that is not canonical, in a database of canonical ones.
    let mut other = kmers.clone();
    other[0].0 = reverse_complement(&other[0].0);
    other.sort();
    kmc_files(&path, 21, true, 5, 4, &other, None);
    if other[0].0 != kmers[0].0 {
        error("a k-mer that is not canonical");
    }
}

/// How a KFF file is made, in tests.
struct Kff {
    encoding: [u8; 4],
    bytes: Vec<u8>,
}

impl Kff {
    fn new(encoding: [u8; 4], unique: bool, canonical: bool) -> Self {
        let code = encoding.iter().fold(0, |code, &base| code << 2 | base);
        let mut bytes = b"KFF".to_vec();
        bytes.extend_from_slice(&[1, 0, code, u8::from(unique), u8::from(canonical)]);
        bytes.extend_from_slice(&3_u32.to_be_bytes());
        bytes.extend_from_slice(b"hi!");
        Self { encoding, bytes }
    }

    fn values(&mut self, values: &[(&str, u64)]) {
        self.bytes.push(b'v');
        self.bytes.extend_from_slice(&(values.len() as u64).to_be_bytes());
        for (name, value) in values {
            self.bytes.extend_from_slice(name.as_bytes());
            self.bytes.push(0);
            self.bytes.extend_from_slice(&value.to_be_bytes());
        }
    }

    /// A raw section of blocks of sequences and the data of each k-mer, with
    /// the numbers of k-mers in that many bytes.
    fn raw(&mut self, numbers: usize, data: usize, blocks: &[(&[u8], &[u64])], k: usize) {
        self.bytes.push(b'r');
        self.bytes.extend_from_slice(&(blocks.len() as u64).to_be_bytes());
        for (sequence, counts) in blocks {
            assert_eq!(sequence.len() + 1 - k, counts.len());
            self.bytes.extend_from_slice(&(counts.len() as u64).to_be_bytes()[8 - numbers..]);
            self.bytes.extend_from_slice(&packed_bases(sequence, self.encoding));
            counts.iter().for_each(|count| self.bytes.extend_from_slice(&count.to_be_bytes()[8 - data..]));
        }
    }

    /// A minimizer section, of blocks with the minimizer at a place of each.
    fn minimizer(&mut self, m: usize, numbers: usize, places: usize, data: usize, blocks: &[(&[u8], usize, &[u64])]) {
        self.bytes.push(b'm');
        self.bytes.extend_from_slice(&packed_bases(&blocks[0].0[blocks[0].1..][..m], self.encoding));
        self.bytes.extend_from_slice(&(blocks.len() as u64).to_be_bytes());
        for (sequence, place, counts) in blocks {
            self.bytes.extend_from_slice(&(counts.len() as u64).to_be_bytes()[8 - numbers..]);
            self.bytes.extend_from_slice(&(*place as u64).to_be_bytes()[8 - places..]);
            let without = [&sequence[..*place], &sequence[place + m..]].concat();
            self.bytes.extend_from_slice(&packed_bases(&without, self.encoding));
            counts.iter().for_each(|count| self.bytes.extend_from_slice(&count.to_be_bytes()[8 - data..]));
        }
    }

    fn write(mut self, path: &Path) {
        self.bytes.extend_from_slice(b"KFF");
        fs::write(path, self.bytes).unwrap();
    }
}

#[test]
fn kff_files_of_every_kind_of_section_are_read() {
    let temp = TempDir::new();
    let path = temp.join("file.kff");
    for k in [5, 31, 33, 70] {
        let sequence = random_sequence(300 + k, k as u64);
        let windows: Vec<&[u8]> = sequence.windows(k).collect();
        let counts: Vec<u64> = (0..windows.len() as u64).map(|index| index % 5 + 1).collect();
        let mut expected = Model::new();
        let mut add = |kmer: &[u8], count: u64, strand| {
            if count > 0 {
                *expected.entry(canonical(kmer, strand)).or_default() += count;
            }
        };
        // Another encoding; blocks of one k-mer and of several, the numbers of
        // which have bytes for ceil(log2(max)) bits; data of other sizes; a
        // count of 0, which is no k-mer; minimizers; and the k-mers of the
        // other strand, made canonical.
        let encoding = [0, 2, 3, 1];
        let mut file = Kff::new(encoding, false, true);
        file.values(&[("k", k as u64), ("max", 1), ("data_size", 2), ("ordered", 0)]);
        let ones: Vec<(&[u8], &[u64])> = (0..20).map(|i| (windows[i], &counts[i..i + 1])).collect();
        file.raw(0, 2, &ones, k);
        (0..20).for_each(|i| add(windows[i], counts[i], StrandMode::Canonical));
        // 256 k-mers at most: a byte holds the number of each block.
        file.values(&[("k", k as u64), ("max", 256), ("data_size", 1)]);
        let reverse = reverse_complement(&sequence[20..20 + k + 9]);
        let mut zero = counts[20..30].to_vec();
        zero[3] = 0;
        file.raw(1, 1, &[(&sequence[20..20 + k + 9], &zero), (&reverse, &counts[30..40])], k);
        for (index, kmer) in sequence[20..20 + k + 9].windows(k).enumerate() {
            add(kmer, zero[index], StrandMode::Canonical);
        }
        for (index, kmer) in reverse.windows(k).enumerate() {
            add(kmer, counts[30 + index], StrandMode::Canonical);
        }
        // No data: counts of 1. Places of minimizers in a byte, as k + max - 1
        // is 256 at most.
        let (m, max) = (3.min(k), 257 - k as u64);
        file.values(&[("k", k as u64), ("m", m as u64), ("max", max), ("data_size", 0)]);
        // Every block has the minimizer of the section.
        let second = [&sequence[52..52 + m], &sequence[100..100 + k - m]].concat();
        let blocks: Vec<(&[u8], usize, &[u64])> =
            vec![(&sequence[50..50 + k + 4], 2, &[1; 5]), (&second, 0, &[1])];
        file.minimizer(m, 1, 1, 0, &blocks);
        for kmer in sequence[50..50 + k + 4].windows(k).chain([second.as_slice()]) {
            add(kmer, 1, StrandMode::Canonical);
        }
        // An index, which is passed over.
        file.bytes.push(b'i');
        file.bytes.extend_from_slice(&1_u64.to_be_bytes());
        file.bytes.push(b'v');
        file.bytes.extend_from_slice(&(-5_i64).to_be_bytes());
        file.bytes.extend_from_slice(&0_u64.to_be_bytes());
        file.write(&path);
        let convert = Convert::open(&path).unwrap();
        assert_eq!((convert.format(), convert.k(), convert.strand()), (Format::Kff, k, StrandMode::Canonical));
        assert_eq!(contents_of(&path, &temp), expected, "k={k}");
    }
}

#[test]
fn kff_counts_of_any_size_are_kept() {
    let temp = TempDir::new();
    let (path, k) = (temp.join("large.kff"), 25);
    let sequence = random_sequence(k + 2, 11);
    let counts = [1 << 40, u64::from(u32::MAX) + 1, 7];
    let mut file = Kff::new([0, 1, 2, 3], true, false);
    file.values(&[("k", k as u64), ("max", 3), ("data_size", 8)]);
    file.raw(1, 8, &[(&sequence, &counts)], k);
    file.write(&path);
    let expected: Model = sequence.windows(k).map(<[u8]>::to_vec).zip(counts).collect();
    assert_eq!(contents_of(&path, &temp), expected);
    // Exact in KFF; in KMC, the largest count it holds.
    let kff = temp.join("again.kff");
    convert(&path, Format::Kff, &kff, |convert| convert);
    assert_eq!(contents_of(&kff, &temp), expected);
    let kmc = temp.join("db");
    convert(&path, Format::Kmc, &kmc, |convert| convert);
    let clamped = expected.iter().map(|(kmer, &count)| (kmer.clone(), count.min(u32::MAX.into())));
    assert_eq!(contents_of(&kmc, &temp), clamped.collect());
}

#[test]
fn kff_files_written_have_an_index_and_a_footer() {
    let temp = TempDir::new();
    let reads = reads(2);
    for (k, strand) in [(31, StrandMode::Canonical), (40, StrandMode::Forward)] {
        let source = temp.join("source.merkat");
        database(&source, &reads, k, strand, None);
        let path = temp.join("written.kff");
        convert(&source, Format::Kff, &path, |convert| convert.threads(3));
        let bytes = fs::read(&path).unwrap();
        let number = |at: usize| u64::from_be_bytes(bytes[at..at + 8].try_into().unwrap());
        assert_eq!(&bytes[..8], &[b'K', b'F', b'F', 1, 0, 0b00_01_10_11, 1, u8::from(strand == StrandMode::Canonical)]);
        // The footer, by its size before the end.
        let end = bytes.len();
        assert_eq!(&bytes[end - 23..end - 11], b"footer_size\0");
        let footer = end - 3 - number(end - 11) as usize;
        assert_eq!(bytes[footer], b'v');
        let at = bytes[footer..].windows(12).position(|name| name == b"first_index\0").unwrap();
        let index = number(footer + at + 12) as usize;
        let at = bytes[footer..].windows(9).position(|name| name == b"nb_kmers\0").unwrap();
        assert_eq!(number(footer + at + 9), model(&reads, k, strand).len() as u64);
        // The index says where every section is, from its end.
        assert_eq!(bytes[index], b'i');
        let sections = number(index + 1) as usize;
        let index_end = index + 9 + 9 * sections + 8;
        assert_eq!(number(index_end - 8), 0);
        let mut raw = 0;
        for entry in 0..sections {
            let at = index + 9 + 9 * entry;
            let start = (index_end as i64 + number(at + 1) as i64) as usize;
            assert_eq!(bytes[start], bytes[at], "section {entry}");
            raw += usize::from(bytes[at] == b'r');
            if bytes[at] == b'r' {
                // Each in order.
                let blocks = number(start + 1) as usize;
                let size = k.div_ceil(4) + bytes_for(*model(&reads, k, strand).values().max().unwrap());
                let kmers: Vec<&[u8]> = (0..blocks)
                    .map(|block| &bytes[start + 9 + block * size..][..k.div_ceil(4)])
                    .collect();
                assert!(kmers.is_sorted());
            }
        }
        assert!(raw > 0);
        assert_eq!(index_end, footer);
    }
}

#[test]
fn damaged_kff_files_are_refused() {
    let temp = TempDir::new();
    let path = temp.join("bad.kff");
    let sequence = random_sequence(40, 1);
    let refused = |file: Kff, what: &str| {
        file.write(&path);
        let error = Convert::open(&path)
            .and_then(|convert| convert.write_merkat(io::sink()).map(drop))
            .expect_err(what);
        assert_eq!(error.kind(), io::ErrorKind::InvalidData, "{what}: {error}");
    };
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.values(&[("k", 21), ("max", 1)]);
    file.raw(0, 0, &[(&sequence[..21], &[1])], 21);
    refused(file, "no data_size");
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.values(&[("k", 21), ("max", 1), ("data_size", 1)]);
    file.raw(0, 1, &[(&sequence[..21], &[1])], 21);
    file.values(&[("k", 22), ("max", 1), ("data_size", 1)]);
    file.raw(0, 1, &[(&sequence[..22], &[1])], 22);
    refused(file, "two lengths");
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.values(&[("k", 21), ("max", 1), ("data_size", 1)]);
    file.raw(0, 1, &[(&sequence[..21], &[1])], 21);
    file.bytes.pop();
    refused(file, "cut short");
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.bytes.push(b'x');
    refused(file, "an unknown section");
    let mut file = Kff::new([0, 1, 1, 3], true, true);
    file.values(&[("k", 21), ("max", 1), ("data_size", 1)]);
    refused(file, "an encoding of two bases alike");
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.values(&[("k", 21), ("max", 4), ("data_size", 1)]);
    file.raw(1, 1, &[(&sequence[..21 + 4], &[1; 5])], 21);
    refused(file, "more k-mers in a block than max");
}

#[test]
fn sorted_kmers_are_made_one_tallied_and_filtered() {
    let entries = [(1, 2), (1, 3), (2, 1), (5, 1), (5, 1), (5, u64::MAX), (7, 4), (9, 1)];
    let mut tally = Tally::default();
    let filter = CountFilter {
        min_count: 2,
        max_count: Some(10),
    };
    let kept: Vec<(u64, u64)> = Kept::new(entries.into_iter(), &mut tally, filter).collect();
    assert_eq!(kept, [(1, 5), (7, 4)]);
    // All of them, filtered or not, the sum of the counts of 5 the largest.
    let rows = [(1, 2), (4, 1), (5, 1), (u64::MAX, 1)];
    assert_eq!(tally.finish().rows(), rows);
    let mut tally = Tally::default();
    assert_eq!(Kept::new([].into_iter(), &mut tally, filter).count(), 0);
}

#[test]
fn kmc_holds_no_kmers_longer_than_256() {
    let temp = TempDir::new();
    let source = temp.join("long.merkat");
    database(&source, &[random_sequence(400, 2)], 257, StrandMode::Canonical, None);
    let convert = Convert::open(&source).unwrap();
    let error = convert.write_kmc(io::sink(), io::sink()).unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
    // KFF does.
    let kff = temp.join("long.kff");
    convert.write_kff(fs::File::create(&kff).unwrap()).unwrap();
    assert_eq!(contents_of(&kff, &temp), contents(&source));
}

#[test]
fn formats_are_known_by_contents_and_names() {
    let temp = TempDir::new();
    assert_eq!(Format::of_name("a/b.merkat"), Some(Format::Merkat));
    assert_eq!(Format::of_name("b.kmc_pre"), Some(Format::Kmc));
    assert_eq!(Format::of_name("b.kmc_suf"), Some(Format::Kmc));
    assert_eq!(Format::of_name("b.kff"), Some(Format::Kff));
    assert_eq!(Format::of_name("b.txt"), None);
    assert_eq!(Format::of_name("b"), None);
    let named = |path: &str| {
        let (prefixes, suffixes) = kmc_paths(path);
        (prefixes.to_str().unwrap().to_owned(), suffixes.to_str().unwrap().to_owned())
    };
    for path in ["x/db", "x/db.kmc_pre", "x/db.kmc_suf"] {
        assert_eq!(named(path), ("x/db.kmc_pre".into(), "x/db.kmc_suf".into()));
    }
    assert_eq!(named("db.v2").0, "db.v2.kmc_pre");
    let other = temp.join("other.txt");
    fs::write(&other, "ACGT\t1\n").unwrap();
    assert_eq!(Format::of(&other).unwrap_err().kind(), io::ErrorKind::InvalidData);
    assert_eq!(Format::of(temp.join("none")).unwrap_err().kind(), io::ErrorKind::NotFound);
}
