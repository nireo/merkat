use std::collections::BTreeMap;
use std::fs;

use super::words::{self, LongKeys, words_of};
use super::*;
use crate::testing::{Random, Table, TempDir, database_of, random_sequence, reverse_complement};
use crate::histogram::Tally;
use crate::Histogram;

fn canonical(kmer: &[u8], strand: StrandMode) -> Vec<u8> {
    let reverse = reverse_complement(kmer);
    match strand {
        StrandMode::Canonical if reverse.as_slice() < kmer => reverse,
        _ => kmer.to_vec(),
    }
}

/// The counts of the k-mers of `reads`.
fn model(reads: &[Vec<u8>], k: usize, strand: StrandMode) -> Table {
    let mut model = Table::new();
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
    fs::write(path, database_of(reads, k, strand, memory)).unwrap();
}

/// What a merkat database holds, every k-mer of which it finds by lookup.
fn contents(path: &Path) -> Table {
    let database = Database::open(path).unwrap();
    let model = crate::testing::contents(&database);
    for (kmer, &count) in &model {
        assert_eq!(database.get(kmer).unwrap(), count);
    }
    model
}

/// Write what `path` holds as `to`, at `output` (for KMC, what the names of
/// its files start with; for FastK, its stub).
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
        Format::Fastk => {
            let (stub, part) = fastk_paths(output, 1);
            convert.write_fastk(fs::File::create(stub).unwrap(), fs::File::create(part).unwrap())
        }
    }
    .unwrap()
}

/// The contents of a KMC database, KFF file or FastK table, by way of a merkat
/// database.
fn contents_of(path: &Path, temp: &TempDir) -> Table {
    let database = temp.join("contents.merkat");
    convert(path, Format::Merkat, &database, |convert| convert);
    contents(&database)
}

fn histogram(model: &Table) -> Histogram {
    let mut rows = BTreeMap::new();
    model.values().for_each(|&count| *rows.entry(count).or_default() += 1);
    Histogram::from_rows(rows)
}

#[test]
fn words_are_numbers_of_bases() {
    for k in [1, 4, 5, 31, 32, 33, 64, 65, 129, 257] {
        let n = words_of(k);
        assert_eq!(n, k.div_ceil(32));
        for seed in 1..5 {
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
    for k in [33_usize, 41, 49, 65, 129, 300] {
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
        for seed in 0..100 {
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
    // Databases by values, or by minimizers in passes; converted in memory or
    // sorted on disk.
    let cases = [
        (4, StrandMode::Canonical, Some(1 << 20), 1, 1 << 30),
        (32, StrandMode::Forward, None, 3, 1 << 16),
        (33, StrandMode::Canonical, None, 3, 1 << 30),
        (129, StrandMode::Forward, None, 3, 1 << 16),
        (300, StrandMode::Canonical, None, 2, 1 << 16),
    ];
    for (k, strand, counting, threads, memory) in cases {
        let expected = model(&reads, k, strand);
        let source = temp.join("source.merkat");
        database(&source, &reads, k, strand, counting);
        assert_eq!(contents(&source), expected);
        let with = |convert: Convert| convert.threads(threads).memory(memory).directory(std::env::temp_dir());
        let (kff, kmc, back) = (temp.join("c.kff"), temp.join("c"), temp.join("back.merkat"));
        let summary = convert(&source, Format::Kff, &kff, with);
        assert_eq!((summary.entries, summary.histogram), (expected.len() as u64, histogram(&expected)));
        let opened = Convert::open(&kff).unwrap();
        assert_eq!((opened.format(), opened.k(), opened.strand()), (Format::Kff, k, strand));
        // KFF to KMC to merkat, or for longer k-mers KFF to merkat.
        let last = if k <= 256 {
            convert(&kff, Format::Kmc, &kmc, with);
            kmc
        } else {
            kff
        };
        let summary = convert(&last, Format::Merkat, &back, with);
        assert_eq!(summary.histogram, histogram(&expected), "k={k}");
        assert_eq!(contents(&back), expected, "k={k}");
        // And through a FastK table, which holds canonical k-mers.
        if strand == StrandMode::Canonical && k >= fastk::MIN_K {
            let table = temp.join("c.ktab");
            let summary = convert(&source, Format::Fastk, &table, with);
            assert_eq!(summary.histogram, histogram(&expected), "k={k}");
            assert_eq!(contents_of(&table, &temp), expected, "k={k} FastK");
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
    for (k, prefix, counter) in [(5, 1, 2), (31, 7, 4), (70, 6, 1)] {
        let model = model(std::slice::from_ref(&sequence), k, StrandMode::Canonical);
        let kmers: Vec<(Vec<u8>, u64)> = model
            .iter()
            .map(|(kmer, &count)| (kmer.clone(), count.min((1 << (8 * counter.min(7))) - 1)))
            .collect();
        let expected: Table = kmers.iter().cloned().collect();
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
fn kff_files_without_kmers_have_a_k_and_those_of_too_many_are_refused() {
    let temp = TempDir::new();
    let (source, path) = (temp.join("none.merkat"), temp.join("none.kff"));
    database(&source, &[], 21, StrandMode::Canonical, None);
    Convert::open(&source).unwrap().write_kff(fs::File::create(&path).unwrap()).unwrap();
    assert_eq!(Convert::open(&path).unwrap().k(), 21);
    assert!(contents_of(&path, &temp).is_empty());
    // Sections of more blocks than there are bytes: of k-mers of 5 bases, and
    // of nothing at all.
    for (k, m, data) in [(5, None, 1), (5, Some(2), 0), (1, Some(1), 0)] {
        for blocks in [1 << 20, 1 << 42, 1 << 62, u64::MAX] {
            let mut file = Kff::new([0, 1, 3, 2], true, true);
            file.values(&[("k", k), ("m", 1), ("max", 1), ("data_size", data)]);
            file.bytes.extend_from_slice(if m.is_some() { b"m\0" } else { b"r" });
            file.bytes.extend_from_slice(&u64::to_be_bytes(blocks));
            file.bytes.extend_from_slice(&[0; 50]);
            file.write(&path);
            assert!(Convert::open(&path).is_err(), "k={k}, blocks={blocks}");
        }
    }
}

#[test]
fn kff_files_of_every_kind_of_section_are_read() {
    let temp = TempDir::new();
    let path = temp.join("file.kff");
    for k in [5, 33] {
        let sequence = random_sequence(300 + k, k as u64);
        let windows: Vec<&[u8]> = sequence.windows(k).collect();
        let counts: Vec<u64> = (0..windows.len() as u64).map(|index| index % 5 + 1).collect();
        let mut expected = Table::new();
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
    let expected: Table = sequence.windows(k).map(<[u8]>::to_vec).zip(counts).collect();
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

/// Bases of a k-mer, as FastK packs them: two bits each, the first highest,
/// with zeros after the last.
fn fastk_bases(kmer: &[u8]) -> Vec<u8> {
    let mut bytes = vec![0; kmer.len().div_ceil(4)];
    for (index, &base) in kmer.iter().enumerate() {
        bytes[index / 4] |= crate::DNA_BASES[usize::from(base)] << (6 - 2 * (index % 4));
    }
    bytes
}

/// A FastK table of the k-mers of each part, which together are in order,
/// with an index of `prefix` bytes; what is not given is as FastK has it.
fn fastk_files(path: &Path, k: usize, prefix: usize, parts: &[&[(Vec<u8>, u64)]], least: i32) {
    let mut ends = vec![0_u64; 1 << (8 * prefix)];
    for (number, kmers) in parts.iter().enumerate() {
        let mut bytes = (k as i32).to_le_bytes().to_vec();
        bytes.extend_from_slice(&(kmers.len() as u64).to_le_bytes());
        for (kmer, count) in kmers.iter() {
            let bases = fastk_bases(kmer);
            let code = bases[..prefix].iter().fold(0, |code, &byte| code << 8 | usize::from(byte));
            ends[code] += 1;
            bytes.extend_from_slice(&bases[prefix..]);
            bytes.extend_from_slice(&(*count as u16).to_le_bytes());
        }
        fs::write(fastk_paths(path, number + 1).1, bytes).unwrap();
    }
    let mut stub = Vec::new();
    for word in [k as i32, parts.len() as i32, least, prefix as i32] {
        stub.extend_from_slice(&word.to_le_bytes());
    }
    let mut end = 0;
    for count in ends {
        end += count;
        stub.extend_from_slice(&end.to_le_bytes());
    }
    fs::write(fastk_paths(path, 1).0, stub).unwrap();
}

#[test]
fn fastk_tables_are_written_as_fastk_writes_them() {
    let temp = TempDir::new();
    let reads = reads(9);
    for k in [5, 8, 12, 31, 32, 33, 40, 64, 65, 97] {
        let expected = model(&reads, k, StrandMode::Canonical);
        let source = temp.join("source.merkat");
        database(&source, &reads, k, StrandMode::Canonical, None);
        let table = temp.join("written");
        for (threads, memory) in [(1, 1 << 30), (4, 1 << 16)] {
            let with = |convert: Convert| {
                let filter = CountFilter::at_least(2);
                convert.threads(threads).memory(memory).directory(std::env::temp_dir()).filter(filter)
            };
            convert(&source, Format::Fastk, &table, with);
            let (stub, part) = fastk_paths(&table, 1);
            let (stub, part) = (fs::read(stub).unwrap(), fs::read(part).unwrap());
            let word = |at: usize| i32::from_le_bytes(stub[at..at + 4].try_into().unwrap());
            // An index of whole bases, and of more only for more k-mers.
            let prefix = word(12) as usize;
            assert_eq!([word(0), word(4), word(8)], [k as i32, 1, 2], "k={k}");
            assert_eq!(prefix, 1, "k={k}");
            // What FastK would write of the k-mers of a count of 2 or more.
            let kept: Vec<(Vec<u8>, u64)> =
                expected.iter().filter(|&(_, &count)| count >= 2).map(|(kmer, &count)| (kmer.clone(), count)).collect();
            let model = temp.join("model");
            fastk_files(&model, k, prefix, &[&kept], 2);
            let (model_stub, model_part) = fastk_paths(&model, 1);
            assert!(fs::read(model_stub).unwrap() == stub, "k={k}");
            assert!(fs::read(model_part).unwrap() == part, "k={k}");
            assert_eq!(contents_of(&table, &temp), kept.into_iter().collect(), "k={k}");
        }
    }
}

#[test]
fn fastk_tables_of_several_parts_are_read() {
    let temp = TempDir::new();
    let sequence = random_sequence(20_000, 6);
    for (k, prefix) in [(7, 1), (21, 2), (31, 3), (45, 2)] {
        let expected = model(std::slice::from_ref(&sequence), k, StrandMode::Canonical);
        let kmers: Vec<(Vec<u8>, u64)> = expected.clone().into_iter().collect();
        // Parts that end where a prefix does, one of them empty, as FastK
        // has them.
        let prefix_of = |kmer: &[u8]| fastk_bases(kmer)[..prefix].to_vec();
        let mut cuts = vec![0];
        for at in [kmers.len() / 3, kmers.len() / 3, 2 * kmers.len() / 3] {
            let mut at = at.max(*cuts.last().unwrap());
            while at > 0 && at < kmers.len() && prefix_of(&kmers[at].0) == prefix_of(&kmers[at - 1].0) {
                at += 1;
            }
            cuts.push(at);
        }
        cuts.push(kmers.len());
        let parts: Vec<&[(Vec<u8>, u64)]> = cuts.windows(2).map(|pair| &kmers[pair[0]..pair[1]]).collect();
        let path = temp.join("parts.ktab");
        fastk_files(&path, k, prefix, &parts, 1);
        let opened = Convert::open(temp.join("parts")).unwrap();
        assert_eq!((opened.format(), opened.k(), opened.strand()), (Format::Fastk, k, StrandMode::Canonical));
        assert_eq!(opened.kmers(), Some(kmers.len() as u64));
        assert_eq!(contents_of(&path, &temp), expected, "k={k}");
    }
}

#[test]
fn fastk_counts_stop_at_32767() {
    let temp = TempDir::new();
    let (path, k) = (temp.join("large.kff"), 25);
    let sequence = random_sequence(k + 3, 13);
    let counts = [1 << 40, 32_768, 32_767, 7];
    let mut file = Kff::new([0, 1, 2, 3], true, true);
    file.values(&[("k", k as u64), ("max", 4), ("data_size", 8)]);
    file.raw(1, 8, &[(&sequence, &counts)], k);
    file.write(&path);
    let mut expected = Table::new();
    for (kmer, count) in sequence.windows(k).zip(counts) {
        *expected.entry(canonical(kmer, StrandMode::Canonical)).or_default() += count.min(32_767);
    }
    let table = temp.join("large");
    let summary = convert(&path, Format::Fastk, &table, |convert| convert);
    assert_eq!(summary.histogram.max_count(), 1 << 40);
    assert_eq!(contents_of(&table, &temp), expected);
}

#[test]
fn fastk_tables_hold_canonical_kmers_of_5_bases_or_more() {
    let temp = TempDir::new();
    for (k, strand) in [(4, StrandMode::Canonical), (21, StrandMode::Forward)] {
        let source = temp.join("source.merkat");
        database(&source, &[random_sequence(100, 2)], k, strand, None);
        let error = Convert::open(&source).unwrap().write_fastk(io::sink(), io::Cursor::new(Vec::new()));
        assert_eq!(error.unwrap_err().kind(), io::ErrorKind::InvalidInput, "k={k}");
    }
}

#[test]
fn damaged_fastk_tables_are_refused() {
    let temp = TempDir::new();
    let path = temp.join("db");
    let kmers = model(&[random_sequence(500, 4)], 21, StrandMode::Canonical);
    let kmers: Vec<(Vec<u8>, u64)> = kmers.into_iter().collect();
    let (stub, part) = fastk_paths(&path, 1);
    let error = |what: &str| {
        let opened = Convert::open(&stub).and_then(|convert| {
            convert.write_merkat(io::sink())?;
            Ok(())
        });
        let error = opened.expect_err(what);
        assert_eq!(error.kind(), io::ErrorKind::InvalidData, "{what}: {error}");
    };
    fastk_files(&path, 21, 1, &[&kmers], 1);
    let records = fs::read(&part).unwrap();
    fs::write(&part, &records[..records.len() - 1]).unwrap();
    error("a short part");
    let mut zero = records.clone();
    let end = zero.len();
    zero[end - 2..].fill(0);
    fs::write(&part, zero).unwrap();
    error("a count of 0");
    let mut padded = records.clone();
    // The last byte of the first k-mer, of one base and six bits of zeros.
    padded[PART_TEST + 4] |= 1;
    fs::write(&part, padded).unwrap();
    error("bits after the last base");
    fs::write(&part, &records).unwrap();
    let index = fs::read(&stub).unwrap();
    let mut wrong = index.clone();
    wrong[16 + 8 * 3] = 0xff;
    fs::write(&stub, wrong).unwrap();
    error("an index that does not ascend");
    fs::write(&stub, &index[..index.len() - 1]).unwrap();
    error("a short stub");
    // Both strands, as Symmex has them, of k-mers of one word or more: the
    // reverse complement of one, and of more, one whose first word is that of
    // its reverse complement, which is less only after it.
    for k in [21, 40, 70] {
        let table = model(&[random_sequence(500, 4)], k, StrandMode::Canonical);
        let kmers: Vec<(Vec<u8>, u64)> = table.into_iter().collect();
        let mut planted = vec![reverse_complement(&kmers[0].0)];
        if k > 32 {
            let ends = random_sequence(k - 32 * ((k - 1) / 32), 5);
            let middle = random_sequence(k - 2 * ends.len(), 6);
            let middle = middle.clone().max(reverse_complement(&middle));
            planted.push([ends.as_slice(), &middle, &reverse_complement(&ends)].concat());
        }
        for kmer in planted {
            let mut both = kmers.clone();
            both.push((kmer, 3));
            both.sort();
            both.dedup_by(|a, b| a.0 == b.0);
            fastk_files(&path, k, 1, &[&both], 1);
            error(&format!("k-mers of both strands, k={k}"));
        }
    }
}

/// Bytes of the header of a part.
const PART_TEST: usize = 12;

/// Smudgeplot's `hetmers` the slow way: of the k-mers of `table` counted at
/// least `least` times, and of their reverse complements, the pairs that
/// differ at one base, of counts that add up to 1000 or less, counted by the
/// sum and the smaller count if neither k-mer is in another such pair.
fn hetmers_model(table: &Table, least: u64) -> String {
    let mut both = Table::new();
    for (kmer, &count) in table.iter().filter(|&(_, &count)| count >= least) {
        both.insert(kmer.clone(), count);
        both.insert(reverse_complement(kmer), count);
    }
    let mut pairs: BTreeMap<&[u8], u64> = BTreeMap::new();
    let mut found = Vec::new();
    for (x, &x_count) in &both {
        for at in 0..x.len() {
            for base in *b"ACGT" {
                let mut y = x.clone();
                y[at] = base;
                match both.get_key_value(&y) {
                    Some((y, &y_count)) if y != x && x_count + y_count <= 1000 => {
                        *pairs.entry(x).or_default() += 1;
                        if x < y {
                            found.push((x, y, x_count, y_count));
                        }
                    }
                    _ => {}
                }
            }
        }
    }
    let mut plot: BTreeMap<(u64, u64), u64> = BTreeMap::new();
    for (x, y, x_count, y_count) in found {
        if pairs[x.as_slice()] <= 1 && pairs[y.as_slice()] <= 1 {
            *plot.entry((x_count + y_count, x_count.min(y_count))).or_default() += 1;
        }
    }
    let rows = plot.into_iter().filter(|&((_, less), _)| less < 500);
    rows.map(|((sum, less), pairs)| format!("{less}\t{}\t{pairs}\n", sum - less)).collect()
}

/// Canonical k-mers of two haplotypes of a genome, of different counts, with
/// repeats of different counts again, a k-mer that is its own reverse
/// complement but at the middle base, or for even k, one that is, and
/// k-mers a base from each.
fn hetmer_table(k: usize, seed: u64) -> Table {
    let mut random = Random(seed | 1);
    let genome = random_sequence(1_500, seed);
    let mut other = genome.clone();
    for at in (11..other.len()).step_by(47) {
        other[at] = if other[at] == b'A' { b'C' } else { b'A' };
    }
    let repeat = [&genome[200..400], &genome[200..400]].concat();
    let mut sequences = vec![(genome, 20), (other, 23), (repeat, 300)];
    // K-mers that are their own reverse complements but for the middle base
    // of odd k: one with a k-mer a base from it, which it pairs with too, and
    // one without.
    let middle: &[u8] = if k % 2 == 1 { b"C" } else { b"" };
    let mirror = |half: Vec<u8>| [half.as_slice(), middle, &reverse_complement(&half)].concat();
    let (mirror, lone) = (mirror(random_sequence(k / 2, seed ^ 7)), mirror(random_sequence(k / 2, !seed)));
    let mut near = mirror.clone();
    near[0] = if near[0] == b'G' { b'T' } else { b'G' };
    sequences.extend([(mirror, 15), (near, 17), (lone, 19)]);
    let mut table = Table::new();
    for (sequence, count) in sequences {
        for kmer in sequence.windows(k) {
            let count = count + random.below(9) as u64 + if random.below(50) == 0 { 2_000 } else { 0 };
            *table.entry(canonical(kmer, StrandMode::Canonical)).or_default() += count;
        }
    }
    table
}

/// A KFF file of the k-mers of `table`, each in a block of its own; or,
/// unless `unique`, each twice, of both strands, with its count split.
fn kff_of(path: &Path, k: usize, table: &Table, unique: bool) {
    let mut kmers = Vec::new();
    for (kmer, &count) in table {
        match unique || count < 2 {
            true => kmers.push((kmer.clone(), count)),
            false => kmers.extend([(kmer.clone(), count / 2), (reverse_complement(kmer), count - count / 2)]),
        }
    }
    let mut file = Kff::new([0, 1, 2, 3], unique, true);
    file.values(&[("k", k as u64), ("max", 1), ("data_size", 8)]);
    let counts: Vec<[u64; 1]> = kmers.iter().map(|&(_, count)| [count]).collect();
    let blocks: Vec<(&[u8], &[u64])> =
        kmers.iter().zip(&counts).map(|((kmer, _), count)| (kmer.as_slice(), count.as_slice())).collect();
    // Of one k-mer a block, a block holds no number of them.
    file.raw(0, 8, &blocks, k);
    file.write(path);
}

#[test]
fn hetmers_are_the_pairs_that_smudgeplot_counts() {
    let temp = TempDir::new();
    let path = temp.join("table.kff");
    for k in [5, 6, 7, 12, 16, 17, 21, 31, 32, 33, 40, 63, 64] {
        let table = hetmer_table(k, k as u64);
        for unique in [true, false] {
            kff_of(&path, k, &table, unique);
            for least in [1, 25] {
                let expected = hetmers_model(&table, least);
                for (threads, memory) in [(4, 1 << 30), (1, 1 << 16), (3, 1 << 16)] {
                    let convert = Convert::open(&path).unwrap().threads(threads).memory(memory);
                    let convert = convert.directory(temp.join("")).filter(CountFilter::at_least(least));
                    let hetmers = convert.hetmers().unwrap();
                    let mut smu = Vec::new();
                    let rows = hetmers.write_smu(&mut smu).unwrap();
                    let at = format!("k={k} unique={unique} least={least} threads={threads}");
                    assert_eq!(String::from_utf8(smu).unwrap(), expected, "{at}");
                    assert_eq!(rows as usize, expected.lines().count(), "{at}");
                    assert!(hetmers.counted() > 0 || k < 12, "{at}");
                }
            }
        }
    }
}

#[test]
fn hetmers_are_of_canonical_kmers_of_up_to_64_bases() {
    let temp = TempDir::new();
    let path = temp.join("table.kff");
    let table = hetmer_table(65, 1);
    kff_of(&path, 65, &table, true);
    let error = Convert::open(&path).unwrap().hetmers().err().unwrap();
    assert!(error.to_string().contains("64 bases"), "{error}");
    let source = temp.join("forward.merkat");
    database(&source, &reads(3), 21, StrandMode::Forward, None);
    let error = Convert::open(&source).unwrap().hetmers().err().unwrap();
    assert!(error.to_string().contains("canonical"), "{error}");
}
