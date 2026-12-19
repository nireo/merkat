use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use flate2::Compression;
use flate2::write::GzEncoder;

type Table = BTreeMap<String, u64>;

/// Samples that share some 5-mers.
const SAMPLES: [&[u8]; 3] = [
    b">a\nACGTACGTTTGACCATTGACGGA\n>b\nAAAAAAAAAACGTACG\n",
    b">c\nCGTACGTTTGACCATTCCCCCCAAAA\n",
    b">d\nTTTTTTTTGGGGACGTAC\n",
];

/// Arguments, of `&str` or `String`.
trait Arg: AsRef<std::ffi::OsStr> + std::fmt::Debug {}
impl<T: AsRef<std::ffi::OsStr> + std::fmt::Debug> Arg for T {}

fn command(args: &[impl Arg]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_merkat"));
    command.args(args).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped());
    command
}

fn run(args: &[impl Arg], input: &[u8]) -> Output {
    let mut child = command(args).spawn().unwrap();
    // Input and output can both exceed what a pipe holds.
    let mut stdin = child.stdin.take().unwrap();
    std::thread::scope(|scope| {
        scope.spawn(move || {
            let _ = stdin.write_all(input);
        });
        child.wait_with_output().unwrap()
    })
}

/// The stdout of a run that must succeed.
fn ok(args: &[impl Arg], input: &[u8]) -> Vec<u8> {
    let output = run(args, input);
    assert!(output.status.success(), "{args:?}: {}", String::from_utf8_lossy(&output.stderr));
    output.stdout
}

/// The stderr of a run that must fail without writing to stdout.
fn fails(args: &[impl Arg], input: &[u8]) -> String {
    let output = run(args, input);
    assert!(!output.status.success() && output.stdout.is_empty(), "{args:?}");
    String::from_utf8(output.stderr).unwrap()
}

/// The rows of TSV, in order.
fn rows(text: &[u8]) -> Vec<(String, u64)> {
    let text = std::str::from_utf8(text).unwrap();
    let row = |line: &str| {
        let (key, value) = line.split_once('\t').unwrap();
        (key.to_owned(), value.parse().unwrap())
    };
    text.lines().map(row).collect()
}

fn table(text: &[u8]) -> Table {
    rows(text).into_iter().collect()
}

fn gzip(input: &[u8]) -> Vec<u8> {
    let mut writer = GzEncoder::new(Vec::new(), Compression::fast());
    writer.write_all(input).unwrap();
    writer.finish().unwrap()
}

/// A gzip file whose checksum is wrong.
fn corrupt_gzip() -> Vec<u8> {
    let mut corrupt = gzip(b">x\nACGT\n");
    let crc = corrupt.len() - 8;
    corrupt[crc] ^= 1;
    corrupt
}

fn gunzip(path: &str) -> Vec<u8> {
    let mut text = Vec::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap()).read_to_end(&mut text).unwrap();
    text
}

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let name = format!("merkat-test-{}-{}", std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed));
        let path = std::env::temp_dir().join(name);
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn file(&self, name: &str, contents: &[u8]) -> String {
        let path = self.path(name);
        fs::write(&path, contents).unwrap();
        path
    }

    /// Where a file of that name goes, which need not be there.
    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_owned()
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn reverse_complement(kmer: &[u8]) -> Vec<u8> {
    let complement = |base: &u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    kmer.iter().rev().map(complement).collect()
}

/// The k-mer that counts for `kmer`, or none if it has another base.
fn key(kmer: &[u8], forward: bool) -> Option<String> {
    let kmer = kmer.to_ascii_uppercase();
    if !kmer.iter().all(|base| b"ACGT".contains(base)) {
        return None;
    }
    let reverse = reverse_complement(&kmer);
    let key = if forward { kmer } else { kmer.min(reverse) };
    Some(String::from_utf8(key).unwrap())
}

/// The sequences of FASTA records, each on one line.
fn sequences(fasta: &[u8]) -> impl Iterator<Item = &[u8]> {
    fasta.split(|&byte| byte == b'\n').filter(|line| !line.is_empty() && line[0] != b'>')
}

/// What counting the k-mers of FASTA must give.
fn reference(fasta: &[u8], k: usize, forward: bool) -> Table {
    let mut counts = Table::new();
    for kmer in sequences(fasta).flat_map(|sequence| sequence.windows(k)) {
        if let Some(key) = key(kmer, forward) {
            *counts.entry(key).or_default() += 1;
        }
    }
    counts
}

/// The rows of a histogram.
fn spectrum(text: &[u8]) -> BTreeMap<u64, u64> {
    rows(text).into_iter().map(|(count, kmers)| (count.parse().unwrap(), kmers)).collect()
}

fn histogram_of(counts: &Table) -> BTreeMap<u64, u64> {
    let mut rows = BTreeMap::new();
    counts.values().for_each(|&count| *rows.entry(count).or_default() += 1);
    rows
}

fn random(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state >> 11
}

/// FASTA reads of a small genome with errors, unknown bases and lowercase, so
/// that counts differ.
fn reads(number: usize, length: usize) -> Vec<u8> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let genome: Vec<u8> = (0..3000).map(|_| b"ACGT"[(random(&mut state) & 3) as usize]).collect();
    let mut reads = Vec::new();
    for index in 0..number {
        let start = random(&mut state) as usize % (genome.len() - length);
        reads.extend_from_slice(b">r\n");
        for &base in &genome[start..start + length] {
            let wrong = random(&mut state).is_multiple_of(60);
            let base = if wrong { b"ACGTN"[(random(&mut state) % 5) as usize] } else { base };
            reads.push(if index % 7 == 0 { base.to_ascii_lowercase() } else { base });
        }
        reads.push(b'\n');
    }
    reads
}

/// FASTQ reads of the genome of [`reads`] and of random bases, some too short
/// for a k-mer, and their names and sequences.
fn fastq_reads(number: usize, seed: u64) -> (Vec<u8>, Vec<(String, Vec<u8>)>) {
    let genome = sequences(&reads(1, 2999)).next().unwrap().to_vec();
    let mut state = seed | 1;
    let (mut text, mut reads) = (Vec::new(), Vec::new());
    for index in 0..number {
        let (least, range) = if index % 11 == 0 { (0, 25) } else { (60, 120) };
        let length = least + (random(&mut state) % range) as usize;
        let start = random(&mut state) as usize % (genome.len() - length);
        let mut sequence = match index % 4 {
            0 => (0..length).map(|_| b"ACGT"[(random(&mut state) & 3) as usize]).collect(),
            _ => genome[start..start + length].to_vec(),
        };
        if index % 3 == 0 && length > 0 {
            sequence[random(&mut state) as usize % length] = b'N';
        }
        let name = format!("r{seed}.{index}");
        text.extend_from_slice(&fastq(&name, &sequence));
        reads.push((name, sequence));
    }
    (text, reads)
}

fn fastq(name: &str, sequence: &[u8]) -> Vec<u8> {
    let mut text = format!("@{name} description\n").into_bytes();
    text.extend_from_slice(sequence);
    text.extend_from_slice(b"\n+\n");
    text.extend(std::iter::repeat_n(b'I', sequence.len()));
    text.push(b'\n');
    text
}

#[test]
fn reads_awkward_input() {
    let temp = TempDir::new();
    let acg = |count| Table::from([("ACG".to_owned(), count)]);
    // Canonical unless told otherwise.
    assert_eq!(table(&ok(&["count", "-k", "3"], b">a\nACG\n>b\ncgt\n")), acg(2));
    let forward = ok(&["count", "-k", "3", "--forward", "-"], b">a\nACG\n>b\ncgt\n");
    assert_eq!(table(&forward), Table::from([("ACG".to_owned(), 1), ("CGT".to_owned(), 1)]));
    // Wrapped FASTQ with CRLF, a quality starting with '@' and no last newline.
    assert_eq!(table(&ok(&["count", "-k", "3"], b"@x\r\nAC\r\nGT\r\n+\r\n@+\r\n!!")), acg(2));
    // A gzip member may end within a record.
    let members = [gzip(b">a\nAC"), gzip(b"GT\n")].concat();
    assert_eq!(table(&ok(&["count", "-k", "3"], &members)), acg(2));
    // Files and stdin, whatever their names, are not joined.
    let first = temp.file("no-extension", b">x\nAC\n");
    let second = temp.file("compressed.data", &gzip(b"@x\nGT\n+\n!!\n"));
    assert_eq!(table(&ok(&["count", "-k", "3", &first, "-", &second], b">x\nACG\n")), acg(1));
    // Files listed in files, or on stdin.
    let both = temp.file("both.fa", b">x\nACGT\n");
    let list = temp.file("list", format!("{both}\r\n\n{both}").as_bytes());
    assert_eq!(table(&ok(&["count", "-k", "3", &format!("@{list}")], b"")), acg(4));
    assert_eq!(table(&ok(&["count", "-k", "3", "@-"], both.as_bytes())), acg(2));
    // Nothing to count is a warning that says why.
    for (input, warning) in [
        (&b""[..], "no records"),
        (b">x\nAC\n", "its one record has no 3 bases in a row"),
        (b">x\nNNNN\n>y\nACNGT\n", "none of its 2 records has 3 bases"),
    ] {
        let output = run(&["count", "-k", "3"], &gzip(input));
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success() && output.stdout.is_empty(), "{stderr}");
        assert!(stderr.starts_with("merkat: warning: ") && stderr.contains(warning), "{stderr}");
    }
}

#[test]
fn counts_are_right_in_every_mode() {
    let temp = TempDir::new();
    let scratch = temp.path("scratch");
    fs::create_dir(&scratch).unwrap();
    // Reads, and one long record of unknown bases about where chunks end.
    let mut fasta = reads(300, 170);
    let mut long = b"acGTTGCAGATTCGAC".repeat(17_000);
    for at in [65_535, 65_536, 262_143] {
        long[at] = b'N';
    }
    fasta.extend_from_slice(&[b">long\n", &long[..], b"\n"].concat());
    let plain = temp.file("reads.fa", &fasta);
    let compressed = temp.file("reads.fa.gz", &gzip(&fasta));
    let database = temp.path("counts.merkat");
    let histogram = temp.path("counts.hist");
    for (k, forward) in
        [(1, false), (5, true), (31, false), (32, true), (33, false), (65, true), (140, false)]
    {
        let expected = reference(&fasta, k, forward);
        let in_order: Vec<_> = expected.clone().into_iter().collect();
        let k = k.to_string();
        let strand: &[&str] = if forward { &["--forward"] } else { &[] };
        let base = [&["count", "-k", &k][..], strand].concat();
        let count = |mode: &[&str], input: &str| -> Vec<String> {
            [&base[..], mode, &[input]].concat().into_iter().map(str::to_owned).collect()
        };
        assert_eq!(table(&ok(&count(&["-t", "1"], &plain), b"")), expected, "k={k}");
        let disk = ["-t", "3", "-m", "64M", "--temp-dir", &scratch];
        assert!(rows(&ok(&count(&[&disk[..], &["--sorted"]].concat(), &compressed), b"")) == in_order);
        // Databases, alike whatever the threads, and their histograms.
        let mut written = Vec::new();
        for threads in ["1", "3"] {
            let mode = ["-t", threads, "--format", "binary", "-o", &database, "--histogram", &histogram];
            ok(&count(&mode, &compressed), b"");
            written.push(fs::read(&database).unwrap());
            assert_eq!(spectrum(&fs::read(&histogram).unwrap()), histogram_of(&expected), "k={k}");
        }
        assert!(written[0] == written[1], "k={k}");
        assert!(rows(&ok(&["dump", "--sorted", &database], b"")) == in_order, "k={k}");
        ok(&count(&[&disk[..], &["--format", "binary", "-o", &database]].concat(), &plain), b"");
        assert_eq!(table(&ok(&["dump"], &fs::read(&database).unwrap())), expected, "k={k} on disk");
    }
    assert_eq!(fs::read_dir(&scratch).unwrap().count(), 0);
}

#[test]
fn files_of_kmers_round_trip_through_kmc_and_kff() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(300, 170));
    let path = |name| temp.path(name);
    let (merkat, kmc, kff, back) = (path("c.merkat"), path("c"), path("c.kff"), path("b.merkat"));
    let held = |file: &str| {
        ok(&["convert", file, "-o", &back, "--to", "merkat"], b"");
        table(&ok(&["dump", &back], b""))
    };
    for (k, strand) in [("5", "--forward"), ("32", "-t1"), ("45", "-t3"), ("140", "--forward")] {
        let count = ["count", "-k", k, strand, &input];
        let expected = table(&ok(&count, b""));
        ok(&[&count[..], &["--format", "binary", "-o", &merkat]].concat(), b"");
        // merkat to KMC to KFF to merkat, and back the other way on disk.
        ok(&["convert", &merkat, "-o", &kmc, "--to", "kmc"], b"");
        ok(&["convert", &format!("{kmc}.kmc_suf"), "-o", &kff], b"");
        assert_eq!(held(&kff), expected, "k={k}");
        ok(&["convert", &merkat, "-o", &kff, "-m", "64M"], b"");
        ok(&["convert", &kff, "-o", &kmc, "--to", "kmc", "-m", "64M"], b"");
        assert_eq!(held(&kmc), expected, "k={k}");
        // Counted straight into either, and converted with limits on counts.
        for (format, file) in [("kmc", &kmc), ("kff", &kff)] {
            ok(&[&count[..], &["--format", format, "-o", file]].concat(), b"");
            assert_eq!(held(file), expected, "k={k} {format}");
        }
        let mut repeated = expected.clone();
        repeated.retain(|_, count| (2..=5).contains(count));
        ok(&["convert", &merkat, "-o", &kff, "--min-count", "2", "--max-count", "5"], b"");
        assert_eq!(held(&kff), repeated, "k={k} filtered");
    }
    // What each holds.
    let info = |file: &str| String::from_utf8(ok(&["info", file], b"")).unwrap();
    let small = temp.file("small.fa", b">x\nACGTAAAAAA\n>y\nACGNT\n");
    ok(&["count", "-k", "3", "--format", "binary", "-o", &merkat, "--max-count", "3", &small], b"");
    let expected = "format\tmerkat 4\nk\t3\ncanonical\ttrue\nkmers\t3\ntotal\t5\nunique\t2\n\
        largest\t3\nmin_count\t1\nmax_count\t3\ncounted\t4\ncounted_total\t9\n";
    assert_eq!(info(&merkat), expected);
    ok(&["count", "-k", "5", "--forward", "--format", "kmc", "-o", &kmc, &small], b"");
    ok(&["count", "-k", "5", "--forward", "--format", "kff", "-o", &kff, &small], b"");
    for (file, format) in [(&format!("{kmc}.kmc_pre"), "kmc"), (&kff, "kff")] {
        assert_eq!(info(file), format!("format\t{format}\nk\t5\ncanonical\tfalse\nkmers\t5\n"));
    }
}

#[test]
fn fastk_tables_are_written_and_read() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(300, 170));
    let (merkat, stub, back) = (temp.path("c.merkat"), temp.path("c"), temp.path("b.merkat"));
    let held = |file: &str| {
        ok(&["convert", file, "-o", &back], b"");
        table(&ok(&["dump", &back], b""))
    };
    for k in ["5", "31", "40", "140"] {
        let count = ["count", "-k", k, "-t3", &input];
        let expected = table(&ok(&count, b""));
        // Counted in memory and on disk, named with '.ktab' or without.
        for (extra, name) in [(&[][..], stub.clone()), (&["-m", "64M"][..], format!("{stub}.ktab"))] {
            ok(&[&count[..], extra, &["--format", "fastk", "-o", &name]].concat(), b"");
            assert_eq!(held(&name), expected, "k={k} {extra:?}");
        }
        assert!(fs::metadata(temp.path(".c.ktab.1")).unwrap().len() > 12);
        // Converted, by the extension, and with limits on counts.
        ok(&[&count[..], &["--format", "binary", "-o", &merkat]].concat(), b"");
        ok(&["convert", &merkat, "-o", &format!("{stub}.ktab")], b"");
        assert_eq!(held(&stub), expected, "k={k}");
        let mut repeated = expected.clone();
        repeated.retain(|_, count| (2..=5).contains(count));
        ok(&["convert", &merkat, "-o", &stub, "--to", "fastk", "--min-count", "2", "--max-count", "5"], b"");
        assert_eq!(held(&stub), repeated, "k={k} filtered");
        let kmers = repeated.len();
        let info = String::from_utf8(ok(&["info", &stub], b"")).unwrap();
        assert_eq!(info, format!("format\tfastk\nk\t{k}\ncanonical\ttrue\nkmers\t{kmers}\n"));
    }
    for (args, message) in [
        (&["count", "-k", "4", "--format", "fastk", "-o", &stub, &input][..], "5 bases or more"),
        (&["count", "-k", "21", "--forward", "--format", "fastk", "-o", &stub, &input], "leave out --forward"),
        (&["count", "-k", "21", "--format", "fastk", &input], "a FastK table is two files"),
        (&["count", "-k", "21", "--format", "fastk", "--sorted", "-o", &stub, &input], "FastK tables are sorted"),
    ] {
        let stderr = fails(args, b"");
        assert!(stderr.contains(message), "{args:?}: {stderr}");
    }
}

/// Smudgeplot's `hetmers` the slow way: of the k-mers of `counts` seen at
/// least `least` times, and their reverse complements, the pairs a base apart
/// of counts that add up to 1000 or less, by the sum and the smaller count, if
/// neither k-mer is in another pair.
fn hetmers(counts: &Table, least: u64) -> String {
    let mut both = BTreeMap::new();
    for (kmer, &count) in counts.iter().filter(|&(_, &count)| count >= least) {
        both.insert(kmer.as_bytes().to_vec(), count);
        both.insert(reverse_complement(kmer.as_bytes()), count);
    }
    let (mut pairs, mut found) = (BTreeMap::new(), Vec::new());
    for (x, &x_count) in &both {
        for at in 0..x.len() {
            for base in *b"ACGT" {
                let mut y = x.clone();
                y[at] = base;
                match both.get(&y) {
                    Some(&y_count) if y != *x && x_count + y_count <= 1000 => {
                        *pairs.entry(x.clone()).or_insert(0) += 1;
                        if *x < y {
                            found.push((x.clone(), y, x_count, y_count));
                        }
                    }
                    _ => {}
                }
            }
        }
    }
    let mut plot = BTreeMap::new();
    for (x, y, x_count, y_count) in found {
        if pairs[&x] == 1 && pairs[&y] == 1 {
            *plot.entry((x_count + y_count, x_count.min(y_count))).or_insert(0) += 1;
        }
    }
    let rows = plot.into_iter().filter(|&((_, less), _)| less < 500);
    rows.map(|((sum, less), pairs)| format!("{less}\t{}\t{pairs}\n", sum - less)).collect()
}

#[test]
fn hetmers_count_the_pairs_that_smudgeplot_does() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(300, 170));
    let (database, stub, smu) = (temp.path("c.merkat"), temp.path("c.ktab"), temp.path("c.smu"));
    for k in ["21", "40"] {
        ok(&["count", "-k", k, "--format", "binary", "-o", &database, &input], b"");
        ok(&["convert", &database, "-o", &stub], b"");
        let counts = table(&ok(&["dump", &database], b""));
        for least in ["1", "2"] {
            // K-mers of errors are a base from those of the genome.
            let expected = hetmers(&counts, least.parse().unwrap());
            assert!(least != "1" || expected.lines().count() > 10, "k={k}");
            let written = ok(&["hetmers", &database, "-L", least], b"");
            assert_eq!(String::from_utf8(written).unwrap(), expected, "k={k} -L {least}");
            ok(&["hetmers", &stub, "-L", least, "-m", "64M", "-t", "3", "-o", &smu], b"");
            assert_eq!(fs::read_to_string(&smu).unwrap(), expected, "k={k} -L {least}");
        }
    }
    let forward = temp.path("f.merkat");
    ok(&["count", "-k", "21", "--forward", "--format", "binary", "-o", &forward, &input], b"");
    let long = temp.path("long.merkat");
    ok(&["count", "-k", "65", "--format", "binary", "-o", &long, &input], b"");
    for (args, message) in [
        (&["hetmers", &forward, "-L", "2"][..], "canonical"),
        (&["hetmers", &long, "-L", "2"], "64 bases"),
        (&["hetmers", &database], "--min-count"),
        (&["hetmers", "-", "-L", "2"], "not '-'"),
        (&["hetmers", &database, "-L", "2", "-o", &database], "must not be an input"),
    ] {
        let stderr = fails(args, b"");
        assert!(stderr.contains(message), "{args:?}: {stderr}");
    }
}

#[test]
fn dumps_and_histograms_leave_out_what_they_are_told_to() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(400, 170));
    let database = temp.path("counts.merkat");
    for k in ["21", "40"] {
        ok(&["count", "-k", k, "--format", "binary", "-o", &database, &input], b"");
        let all = rows(&ok(&["dump", &database], b""));
        let bytes = fs::read(&database).unwrap();
        let mut repeated: Vec<_> = all.iter().filter(|(_, count)| (2..=8).contains(count)).cloned().collect();
        let args = ["dump", "--min-count", "2", "--max-count", "8", "-t", "3"];
        assert!(rows(&ok(&[&args[..], &[&database]].concat(), b"")) == repeated, "k={k}");
        repeated.sort();
        assert!(rows(&ok(&[&args[..], &["--sorted", "-m", "64M"]].concat(), &bytes)) == repeated);
        let prefixed: Vec<_> = all.iter().filter(|(kmer, _)| kmer.starts_with("CGT")).cloned().collect();
        assert!(rows(&ok(&["dump", "--prefix", "cgt", &database], b"")) == prefixed, "k={k}");
        // Histograms of what is in the database, or of all that was counted.
        ok(&["count", "-k", k, "--format", "binary", "--min-count", "3", "-o", &database, &input], b"");
        let counts = all.into_iter().collect();
        let spectrum = |args: &[&str]| spectrum(&ok(&[&["histogram", &database], args].concat(), b""));
        let mut expected = histogram_of(&counts);
        assert_eq!(spectrum(&["--all"]), expected);
        expected.retain(|&count, _| count >= 3);
        assert_eq!(spectrum(&[]), expected);
        let full = (1..=6).map(|count| (count, expected.get(&count).copied().unwrap_or(0)));
        assert_eq!(spectrum(&["--full", "--max-count", "6"]), full.collect());
    }
}

#[test]
fn queries_find_kmers_without_loading_the_database() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(400, 170));
    let database = temp.path("counts.merkat");
    for k in [21, 40] {
        let k_text = k.to_string();
        ok(&["count", "-k", &k_text, "--format", "binary", "-o", &database, &input], b"");
        let counts = table(&ok(&["dump", &database], b""));
        // Every k-mer, of either strand and either case, and one that is not there.
        let mut asked = String::new();
        let mut expected = String::new();
        for (index, (kmer, count)) in counts.iter().enumerate() {
            let kmer = match index % 3 {
                0 => kmer.clone(),
                1 => String::from_utf8(reverse_complement(kmer.as_bytes())).unwrap(),
                _ => kmer.to_ascii_lowercase(),
            };
            asked += &format!("{kmer}\n");
            expected += &format!("{kmer}\t{count}\n");
        }
        let absent = &"ACGT".repeat(20)[..k];
        let absent_count = counts.get(absent).copied().unwrap_or(0);
        asked += &format!("{absent} and more\n");
        expected += &format!("{absent}\t{absent_count}\n");
        let list = temp.file("list", asked.as_bytes());
        for threads in ["1", "3"] {
            assert!(
                ok(&["query", "-t", threads, "-m", "64M", &database], asked.as_bytes())
                    == expected.as_bytes()
            );
        }
        assert!(ok(&["query", &database, "-f", &list], b"") == expected.as_bytes());
        assert_eq!(ok(&["query", &database, absent], b""), format!("{absent}\t{absent_count}\n").as_bytes());
        let message = fails(&["query", &database], format!("{absent}\nAC\n").as_bytes());
        assert!(message.contains(&format!("line 2: expected a k-mer of length {k}")), "{message}");
    }
}

#[test]
fn ops_combine_databases_as_the_expression_says() {
    let temp = TempDir::new();
    let mut named = Vec::new();
    let mut tables = Vec::new();
    for (name, input) in ["a", "b", "c"].iter().zip(SAMPLES) {
        let path = temp.path(&format!("{name}.merkat"));
        ok(&["count", "-k", "5", "--format", "binary", "-o", &path], input);
        tables.push(reference(input, 5, false));
        named.push(format!("{name}={path}"));
    }
    let out = temp.path("out.merkat");
    let combined = |expression: &str, extra: &[&str]| {
        let given = named.iter().map(String::as_str);
        ok(&[&["ops", expression, "-o", &out][..], &given.collect::<Vec<_>>(), extra].concat(), b"");
        table(&ok(&["dump", &out], b""))
    };
    let (a, b, c) = (&tables[0], &tables[1], &tables[2]);
    let sum = |tables: &[&Table]| {
        let mut sum = Table::new();
        for (kmer, count) in tables.iter().flat_map(|table| table.iter()) {
            *sum.entry(kmer.clone()).or_default() += count;
        }
        sum
    };
    let all = sum(&[a, b, c]);
    assert_eq!(combined("a + b + c", &[]), all);
    // '*' goes first.
    let mut both: Table =
        a.iter().filter_map(|(kmer, &count)| Some((kmer.clone(), count.max(*b.get(kmer)?)))).collect();
    both.retain(|kmer, _| !c.contains_key(kmer));
    assert!(!both.is_empty());
    assert_eq!(combined("c - c + a *[max] b - c", &[]), both);
    let mut only = a.clone();
    only.retain(|kmer, _| !b.contains_key(kmer) && !c.contains_key(kmer));
    assert_eq!(combined("a - (b + c)", &[]), only);
    // Inputs limited, as NAME=N or N for the others; counts capped, then limited.
    let within = |table: &Table, least: u64, most: u64| {
        let mut table = table.clone();
        table.retain(|_, count| (least..=most).contains(count));
        table
    };
    let mut expected = sum(&[&within(a, 2, u64::MAX), &within(b, 1, 1), &within(c, 2, u64::MAX)]);
    let limits = ["--input-min-count", "2", "--input-max-count", "b=1", "--input-min-count", "b=1"];
    assert_eq!(combined("a + b + c", &limits), expected);
    expected.values_mut().for_each(|count| *count = (*count).min(2));
    expected.retain(|_, count| *count >= 2);
    assert_eq!(
        combined("a + b + c", &[&limits[..], &["--count-cap", "2", "--min-count", "2"]].concat()),
        expected
    );
    // The histogram alone, of all k-mers of the result.
    let histogram = ok(
        &["ops", "a + b + c", &named[0], &named[1], &named[2], "--min-count", "3", "--histogram", "-"],
        b"",
    );
    assert_eq!(spectrum(&histogram), histogram_of(&all));
}

#[test]
fn matrices_have_a_column_for_each_database() {
    let temp = TempDir::new();
    let mut databases = Vec::new();
    let mut every: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for (sample, input) in SAMPLES.iter().enumerate() {
        let path = temp.path(&format!("s{sample}.merkat"));
        ok(&["count", "-k", "5", "--format", "binary", "-o", &path], input);
        for (kmer, count) in reference(input, 5, false) {
            every.entry(kmer).or_insert_with(|| vec![0; 3])[sample] = count;
        }
        databases.push(path);
    }
    let named = format!("x={}", databases[2]);
    let matrix = |extra: &[&str]| {
        let text =
            ok(&[&["matrix", &databases[0], &databases[1], &named, "-o", "-"][..], extra].concat(), b"");
        let text = String::from_utf8(text).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("kmer\ts0\ts1\tx"));
        let cells = |line: &str| {
            let mut cells = line.split('\t');
            let kmer = cells.next().unwrap().to_owned();
            (kmer, cells.map(|cell| cell.parse().unwrap()).collect())
        };
        lines.map(cells).collect::<BTreeMap<String, Vec<u64>>>()
    };
    assert_eq!(matrix(&["-t", "1"]), every);
    let mut shared = every.clone();
    shared.retain(|_, cells| cells.iter().filter(|&&cell| cell > 0).count() >= 2);
    assert!(!shared.is_empty() && shared.len() < every.len());
    assert_eq!(matrix(&["--min-samples", "2"]), shared);
    let mut presence = every.clone();
    presence.values_mut().flatten().for_each(|cell| *cell = u64::from(*cell >= 2));
    presence.retain(|_, cells| cells.contains(&1));
    assert_eq!(matrix(&["--min-count", "2", "--presence"]), presence);
    // NumPy: a header, then the bases of each k-mer and a byte for each count.
    let npy = temp.path("m.npy");
    ok(&["matrix", &databases[0], &databases[1], &named, "-o", &npy], b"");
    let bytes = fs::read(&npy).unwrap();
    assert_eq!(&bytes[..8], b"\x93NUMPY\x01\x00");
    let length = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    let header = std::str::from_utf8(&bytes[10..10 + length]).unwrap();
    assert!(header.starts_with("{'descr': [('kmer', '|S5'), ('counts', '|u1', (3,))]"), "{header}");
    let read = bytes[10 + length..].chunks(8).map(|row| {
        (
            String::from_utf8(row[..5].to_vec()).unwrap(),
            row[5..].iter().map(|&cell| u64::from(cell)).collect(),
        )
    });
    assert_eq!(read.collect::<BTreeMap<String, Vec<u64>>>(), every);
}

#[test]
fn matrices_of_sequences_are_those_of_their_databases() {
    let temp = TempDir::new();
    let mut databases = Vec::new();
    let mut inputs = Vec::new();
    for (sample, input) in SAMPLES.iter().enumerate() {
        let database = temp.path(&format!("s{sample}.merkat"));
        ok(&["count", "-k", "5", "--format", "binary", "-o", &database], input);
        databases.push(database);
        inputs.push(match sample {
            0 => temp.file("s0.fa", input),
            _ => temp.file(&format!("s{sample}.fa.gz"), &gzip(input)),
        });
    }
    let sorted = |matrix: Vec<u8>| {
        let mut lines: Vec<String> = String::from_utf8(matrix).unwrap().lines().map(str::to_owned).collect();
        lines[1..].sort();
        lines
    };
    let matrix = |files: &[String], extra: &[&str]| {
        let files: Vec<&str> = files.iter().map(String::as_str).collect();
        sorted(ok(&[&["matrix", "-o", "-"][..], &files, extra].concat(), b""))
    };
    for extra in [&[][..], &["--min-count", "2", "--min-samples", "2"], &["--presence", "--max-samples", "1"]] {
        let want = matrix(&databases, extra);
        assert_eq!(matrix(&inputs, &[&["-k", "5"], extra].concat()), want, "{extra:?}");
        assert_eq!(matrix(&inputs, &[&["-k", "5", "-m", "64M", "-t", "1"], extra].concat()), want, "{extra:?}");
    }
    // A list, and a sample of two files, which is as if it were counted twice.
    let list = format!("{}\n\nx={}\nx={}\n", inputs[0], inputs[1], inputs[1]);
    let list = format!("@{}", temp.file("list", list.as_bytes()));
    let twice = matrix(&[list], &["-k", "5"]);
    assert_eq!(twice[0], "kmer\ts0\tx");
    let once = matrix(&databases[..2], &[]);
    assert_eq!(twice.len(), once.len());
    for (twice, once) in twice.iter().zip(&once).skip(1) {
        let cells = |row: &str| row.rsplit_once('\t').map(|(rest, cell)| (rest.to_owned(), cell.parse().unwrap())).unwrap();
        let ((rest, twice), (of_once, once)): ((_, u64), (_, u64)) = (cells(twice), cells(once));
        assert!(rest == of_once && twice == 2 * once);
    }
    let npy = temp.path("m.npy");
    ok(&["matrix", "-k", "5", "--count-bytes", "2", &inputs[0], &inputs[1], "-o", &npy], b"");
    let bytes = fs::read(&npy).unwrap();
    let length = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    let header = std::str::from_utf8(&bytes[10..10 + length]).unwrap();
    let rows = once.len() - 1;
    let want = format!("{{'descr': [('kmer', '|S5'), ('counts', '<u2', (2,))], 'fortran_order': False, 'shape': ({rows},)");
    assert!(header.starts_with(&want), "{header}");
    assert_eq!(bytes.len(), 10 + length + 9 * rows);
}

#[test]
fn profiles_and_filters_go_by_the_kmers_of_reads() {
    let temp = TempDir::new();
    let k = 25;
    let genome = reads(300, 150);
    let database = temp.path("genome.merkat");
    ok(&["count", "-k", &k.to_string(), "--format", "binary", "-o", &database], &genome);
    let counts = reference(&genome, k, false);
    let along = |sequence: &[u8]| -> Vec<u64> {
        let count = |kmer| key(kmer, false).and_then(|key| counts.get(&key).copied()).unwrap_or(0);
        sequence.windows(k).map(count).collect()
    };
    let (text, reads) = fastq_reads(500, 3);
    let input = temp.file("reads.fq", &text);
    // Profiles, also from compressed stdin to a compressed file.
    let mut expected = String::new();
    for (name, sequence) in &reads {
        expected += name;
        along(sequence).iter().for_each(|count| expected += &format!("\t{count}"));
        expected += "\n";
    }
    assert!(ok(&["profile", "-t", "3", &database, &input], b"") == expected.as_bytes());
    let profile = temp.path("profile.tsv.gz");
    ok(&["profile", &database, "-o", &profile], &gzip(&text));
    assert!(gunzip(&profile) == expected.as_bytes());
    // Reads kept by how many of their k-mers are found.
    let kept = |args: &[&str], keep: &dyn Fn(usize, usize) -> bool, least: u64| {
        let found = |sequence: &[u8]| along(sequence).iter().filter(|&&count| count >= least).count();
        let keep =
            |(_, sequence): &&(String, Vec<u8>)| keep(found(sequence), sequence.len().saturating_sub(k - 1));
        let expected: Vec<u8> =
            reads.iter().filter(keep).flat_map(|(name, sequence)| fastq(name, sequence)).collect();
        assert!(ok(&[&["filter", &database, &input][..], args].concat(), b"") == expected, "{args:?}");
    };
    kept(&[], &|found, _| found >= 1, 1);
    kept(&["--max-kmers", "0"], &|found, _| found == 0, 1);
    kept(&["--min-kmers", "0.5", "-t", "3"], &|found, all| all > 0 && found * 2 >= all, 1);
    kept(&["--min-kmers", "10", "--max-kmers", "40"], &|found, _| (10..=40).contains(&found), 1);
    kept(&["--min-count", "3"], &|found, _| found >= 1, 3);
    // Trimmed at their first k-mer not found, or with its bases masked.
    let (mut trimmed, mut masked) = (Vec::new(), Vec::new());
    for (name, sequence) in &reads {
        let found: Vec<bool> = along(sequence).iter().map(|&count| count > 0).collect();
        match found.iter().position(|&found| !found) {
            None if !found.is_empty() => trimmed.extend(fastq(name, sequence)),
            Some(first) if first > 0 => trimmed.extend(fastq(name, &sequence[..first + k - 1])),
            _ => {}
        }
        let mut sequence = sequence.clone();
        for at in found.iter().enumerate().filter(|(_, found)| !**found).map(|(at, _)| at) {
            sequence[at..at + k].fill(b'N');
        }
        masked.extend(fastq(name, &sequence));
    }
    assert!(ok(&["filter", &database, &input, "--trim"], b"") == trimmed);
    let output = temp.path("masked.fq.gz");
    ok(&["filter", &database, &input, "--mask", "-o", &output], b"");
    assert!(gunzip(&output) == masked);
    // Pairs are kept or left out together, by all of their k-mers.
    let (second_text, second) = fastq_reads(500, 6);
    let second_input = temp.file("second.fq", &second_text);
    let outputs = [temp.path("out1.fq"), temp.path("out2.fq")];
    let pairs = ["filter", &database, &input, &second_input, "-o", &outputs[0], "-p", &outputs[1]];
    ok(&[&pairs[..], &["--min-kmers", "0.5"]].concat(), b"");
    let found = |sequence: &[u8]| along(sequence).iter().filter(|&&count| count > 0).count();
    let windows = |sequence: &[u8]| sequence.len().saturating_sub(k - 1);
    let keep: Vec<bool> = reads
        .iter()
        .zip(&second)
        .map(|((_, first), (_, second))| {
            let all = windows(first) + windows(second);
            all > 0 && 2 * (found(first) + found(second)) >= all
        })
        .collect();
    assert!(keep.contains(&true) && keep.contains(&false));
    for (output, reads) in outputs.iter().zip([&reads, &second]) {
        let expected: Vec<u8> = reads
            .iter()
            .zip(&keep)
            .filter(|(_, keep)| **keep)
            .flat_map(|((name, sequence), _)| fastq(name, sequence))
            .collect();
        assert!(fs::read(output).unwrap() == expected);
    }
}

#[test]
fn counts_only_the_kmers_of_a_panel() {
    let temp = TempDir::new();
    // Some of the reads, and what none of them has.
    let mut panel = reads(30, 170);
    panel.extend_from_slice(b">unseen\nACGTTGCATTGACCAGGATTTACCATGACAGGATTACCAGATTTAGACCAGATAGGGAC\n");
    let panel = temp.file("panel.fa", &panel);
    let text = reads(400, 150);
    let input = temp.file("reads.fa", &text);
    let (database, all, only) = (temp.path("panel.merkat"), temp.path("all.merkat"), temp.path("only.merkat"));
    for (k, forward) in [("5", false), ("21", false), ("31", true), ("32", false), ("40", false), ("100", true)] {
        let strand: &[&str] = if forward { &["--forward"] } else { &[] };
        let count = |args: &[&str], stdin: &[u8]| ok(&[&["count", "-k", k], strand, args].concat(), stdin);
        count(&["--format", "binary", "-o", &database, &panel], b"");
        let of_reads = table(&count(&[&input], b""));
        let mut expected: Table = table(&ok(&["dump", &database], b""));
        expected.iter_mut().for_each(|(kmer, count)| *count = of_reads.get(kmer).copied().unwrap_or(0));
        let seen: Table = expected.clone().into_iter().filter(|&(_, count)| count > 0).collect();
        assert!(k == "5" || (!seen.is_empty() && seen.len() < expected.len()), "k={k}");
        // Every k-mer of the panel has a row, unless those of no count are left out.
        let rows_of = |args: &[&str], stdin: &[u8]| rows(&count(&[&["--only", &database], args].concat(), stdin));
        let unsorted = rows_of(&[&input], b"");
        assert_eq!(unsorted.len(), expected.len());
        assert!(unsorted.into_iter().collect::<Table>() == expected, "k={k}");
        // The sequences of the panel are the same panel.
        let of_sequences = rows(&count(&["--only", &panel, &input], b""));
        assert!(of_sequences.into_iter().collect::<Table>() == expected, "k={k}");
        assert!(rows_of(&["--sorted", "-t", "3", "-"], &gzip(&text)).into_iter().eq(expected.clone()), "k={k}");
        assert!(rows_of(&["--min-count", "1", &input], b"").into_iter().collect::<Table>() == seen);
        let twice: Table = expected.iter().map(|(kmer, count)| (kmer.clone(), 2 * count)).collect();
        assert!(rows_of(&[&input, "-"], &text).into_iter().collect::<Table>() == twice, "k={k}");
        // A database has the k-mers that were seen: those that counting
        // everything and keeping the panel's leaves.
        count(&["--only", &database, "--format", "binary", "-o", &only, &input], b"");
        assert!(table(&ok(&["dump", &only], b"")) == seen, "k={k}");
        count(&["--format", "binary", "-o", &all, &input], b"");
        let kept = temp.path("kept.merkat");
        ok(&["ops", "r *[left] p", &format!("r={all}"), &format!("p={database}"), "-o", &kept], b"");
        assert!(ok(&["dump", "--sorted", &only], b"") == ok(&["dump", "--sorted", &kept], b""), "k={k}");
        let summary = count(&["--only", &database, "--summary", "-", "--histogram", "/dev/null", &input], b"");
        let summary = String::from_utf8(summary).unwrap();
        let distinct = format!("\"distinct\": {},", seen.len());
        assert!(summary.contains("panel.merkat\",") && summary.contains(&distinct), "{summary}");
    }
    // Nothing of the panel in the reads, or no panel: a warning, and zeros.
    let none = run(&["count", "-k", "100", "--forward", "--only", &database], b">x\nACGTNACGT\n");
    let warning = String::from_utf8(none.stderr).unwrap();
    assert!(none.status.success() && warning.contains("no k-mer of the panel"), "{warning}");
    assert!(rows(&none.stdout).iter().all(|&(_, count)| count == 0) && !none.stdout.is_empty());
}

#[test]
fn writes_a_row_for_every_sequence_of_a_panel() {
    let temp = TempDir::new();
    // AAC is in two places, and c has no k-mer.
    let panel = temp.file("panel.fa.gz", &gzip(b">a one\nAAAC\n>b\nAA\nCG\n>c\nAC\n"));
    let output = ok(&["count", "-k", "3", "--forward", "--only", &panel, "--per-sequence", "-"], b">r\nAAAA\n>s\nAACG\n");
    let expected = "sequence\tkmers\tfound\tmin\tmedian\tmean\tunique\tunique_found\tunique_min\tunique_median\tunique_mean\n\
                    a\t2\t2\t1\t1.5\t1.50\t1\t1\t2\t2\t2.00\n\
                    b\t2\t2\t1\t1\t1.00\t1\t1\t1\t1\t1.00\n\
                    c\t0\t0\tNA\tNA\tNA\t0\t0\tNA\tNA\tNA\n";
    assert_eq!(String::from_utf8(output).unwrap(), expected);
}

#[test]
fn summaries_and_progress_say_what_was_counted() {
    let temp = TempDir::new();
    // ACG (and CGT) three times, GTA (TAC) once, TAA once, AAA four times.
    let input = temp.file("odd \"name\".fa", b">x\nACGTAAAAAA\n>y\nACGNT\n");
    let args = ["count", "-k", "3", "--min-count", "2", "--summary", "-", "--progress"];
    let output = run(&[&args[..], &["--histogram", "/dev/null", &input]].concat(), b"");
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    for field in [
        "\"k\": 3,",
        "\"canonical\": true,",
        "\"records\": 2,",
        "\"bases\": 15,",
        "\"total\": 9,",
        "\"distinct\": 4,",
        "\"unique\": 2,",
        "\"max_count\": 4,",
        "\"min_count\": 2,",
        "\"output\": null,",
        "odd \\\"name\\\".fa\"]",
    ] {
        assert!(text.contains(field), "{field}: {text}");
    }
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(stderr.contains("2 records, 15 bases, 4 distinct k-mers"), "{stderr}");
}

#[test]
fn mistakes_are_reported_and_leave_files_alone() {
    let temp = TempDir::new();
    let input = temp.file("input.fa", b">x\nACGTACGTTTGACCATTGACGGA\n");
    let keep = temp.file("keep", b"keep me\n");
    let (database, kmc, kff) = (temp.path("c.merkat"), temp.path("c"), temp.path("c.kff"));
    ok(&["count", "-k", "5", "--format", "binary", "-o", &database, &input], b"");
    ok(&["convert", &database, "-o", &kmc, "--to", "kmc"], b"");
    ok(&["convert", &database, "-o", &kff], b"");
    let other = temp.path("other.merkat");
    ok(&["count", "-k", "6", "--format", "binary", "-o", &other, &input], b"");
    let bytes = fs::read(&database).unwrap();
    let mut damaged = bytes.clone();
    damaged[50] ^= 1;
    let damaged = temp.file("damaged.merkat", &damaged);
    let short = temp.file("short.merkat", &bytes[..bytes.len() - 1]);
    let corrupt = corrupt_gzip();
    let (a, b) = (format!("a={database}"), format!("b={other}"));
    let second = temp.path("second.fq");
    let corrupt_input = temp.file("corrupt.fa.gz", &corrupt);
    // Other names of a file that is yet to be made, and of one that is there.
    let (new, dotted, linked) = (temp.path("new.tsv"), temp.path("./new.tsv"), temp.path("linked.fa"));
    fs::hard_link(&input, &linked).unwrap();
    for (args, stdin, message) in [
        (&["count", "-k", "0"][..], &b""[..], "greater than zero"),
        (&["count", "-k", "3", "-t", "0"], b"", "invalid value"),
        (&["count", "-k", "3", "/nonexistent/x.fa"], b"", "/nonexistent/x.fa"),
        (&["count", "-k", "3", "-o", &keep, &input, "-"], b">x\nAC GT\n", "line 2: invalid sequence byte"),
        (&["count", "-k", "3", "-o", &keep], b"@x\nACGT\n+\n!!!\n", "truncated quality"),
        (&["count", "-k", "3", "-o", &keep], &corrupt, "gzip"),
        (&["count", "-k", "3", "-o", &input, &input], b"", "output must not be an input"),
        (&["count", "-k", "3", "--histogram", &keep, "-o", &keep, &input], b"", "must not be the same file"),
        (&["count", "-k", "3", "--histogram", &new, "-o", &dotted, &input], b"", "must not be the same file"),
        (&["count", "-k", "3", "-o", &linked, &input], b"", "output must not be an input"),
        (&["count", "-k", "3", "-o", &temp.path("none/x"), &corrupt_input], b"", "none: No such file"),
        (&["count", "-k", "3", "-o", &temp.path(""), &corrupt_input], b"", "is a directory"),
        (&["count", "-k", "3", "--min-count", "5", "--max-count", "3", &input], b"", "at least 5 and at most 3"),
        (&["ops", "a", &a, "--input-max-count", "a=2", "--input-min-count", "3", "-o", &keep], b"", "at most 2"),
        (&["filter", &database, &input, "--min-count", "5", "--max-count", "3"], b"", "at most 3"),
        (&["count", "-k", "300", "-m", "64M", &input], b"", "k from 1 to 256"),
        (&["count", "-k", "5", "-m", "1M", &input], b"", "at least 64M"),
        (&["count", "-k", "6", "--only", &database, &input], b"", "count both the same way"),
        (&["count", "-k", "5", "--forward", "--only", &database, &input], b"", "count both the same way"),
        (&["count", "-k", "5", "--only", &database, "-m", "1G", &input], b"", "leave out --memory"),
        (&["count", "-k", "5", "--only", &kff, &input], b"", "convert it first"),
        (&["count", "-k", "5", "--only", &database, "--per-sequence", &input], b"", "not a database of it"),
        (&["count", "-k", "5", "--only", &input, "--per-sequence", "--sorted", &input], b"", "leave out --format"),
        (&["count", "-k", "5", "--per-sequence", &input], b"", "--only"),
        (&["count", "-k", "5", "--only", &database, "-o", &database, &input], b"", "output must not be an input"),
        (&["count", "-k", "5", "--format", "binary", "--sorted", "-o", &keep, &input], b"", "dump --sorted"),
        (&["count", "-k", "5", "--format", "kmc", &input], b"", "a KMC database is two files"),
        (&["dump", &short, "-o", &keep], b"", "incomplete"),
        (&["dump", &damaged, "-o", &keep], b"", "damaged"),
        (&["dump", "-o", &keep], b"not a database", "expected a merkat database"),
        (&["dump", &database, "-o", &database], b"", "output must not be an input"),
        (&["dump", "--prefix", "ACN", &database], b"", "A, C, G and T"),
        (&["info", &input], b"", "not a merkat database"),
        (&["query", &database, "ACG"], b"", "expected a k-mer of length 5"),
        (&["query", "-", "ACGTA"], b"", "in a file"),
        (&["ops", "a + b", &a, &b, "-o", &keep], b"", "'a' has k = 5, but 'b' k = 6"),
        (&["ops", "a +", &a, "-o", &keep], b"", "expression: expected a name"),
        (&["ops", "a", &a, &b, "-o", &keep], b"", "the expression has no 'b'"),
        (&["ops", "a", &a, "-o", &keep, "--input-min-count", "c=2"], b"", "no database is named 'c'"),
        (&["convert", &database, "-o", &temp.path("x")], b"", "say what to convert to with --to"),
        (&["convert", &kff, "-o", &kff, "--to", "merkat"], b"", "output must not be an input"),
        (&["convert", &input, "-o", &keep, "--to", "kff"], b"", "not a merkat database, KMC database, KFF file or FastK"),
        (&["matrix", &database, &other, "-o", &keep], b"", "'c' has k = 5, but 'other' k = 6"),
        (&["matrix", &database, &database, "-o", &keep], b"", "two samples are named 'c'"),
        (&["matrix", "-k", "5", &input, &input, "-o", &keep], b"", "two samples are named 'input'"),
        (&["matrix", "-k", "5", &database, "-o", &keep], b"", "leave out -k"),
        (&["matrix", "-k", "300", &input, "-o", &keep], b"", "k from 1 to 256"),
        (&["matrix", "-k", "5", &input, "-", "-o", &keep], b"", "not '-'"),
        (&["matrix", "-k", "5", &input, "-o", &input], b"", "output must not be an input"),
        (&["matrix", "--forward", &database, "-o", &keep], b"", "-k"),
        (&["matrix", "-m", "1G", &database, "-o", &keep], b"", "with -k"),
        (&["filter", &database, &input, "-o", &keep, "-p", &second], b"", "in pairs"),
        (&["filter", &database, &input, "--min-kmers", "1.5"], b"", "from 0.0 to 1.0"),
        (&["filter", &database, &input, "--trim", "--mask"], b"", "cannot be used with"),
        (&["profile", &input, &input], b"", "expected a merkat database"),
    ] {
        let stderr = fails(args, stdin);
        assert!(stderr.contains(message), "{args:?}: {stderr}");
    }
    assert_eq!(fs::read(&keep).unwrap(), b"keep me\n");
    assert_eq!(fs::read(&database).unwrap(), bytes);
    // What is left of a matrix is not taken for one that is complete.
    let (large, cut) = (temp.path("large.merkat"), temp.path("cut.npy"));
    ok(&["count", "-k", "21", "--format", "binary", "-o", &large], &reads(3_000, 150));
    let mut half = fs::read(&large).unwrap();
    let middle = half.len() / 2;
    half[middle] ^= 1;
    let half = temp.file("half.merkat", &half);
    fails(&["matrix", "-t", "1", &large, &half, "-o", &cut], b"");
    assert!(fs::read(&cut).is_ok_and(|written| !written.starts_with(b"\x93NUMPY")));
    // Damaged KMC and KFF files.
    let suffixes = format!("{kmc}.kmc_suf");
    let length = fs::metadata(&suffixes).unwrap().len();
    fs::OpenOptions::new().write(true).open(&suffixes).unwrap().set_len(length - 3).unwrap();
    fs::write(&kff, &fs::read(&kff).unwrap()[..20]).unwrap();
    for file in [&kmc, &kff] {
        fails(&["convert", file, "-o", &temp.path("y.merkat")], b"");
    }
}

#[test]
fn errors_are_reported_while_stdin_stays_open() {
    let temp = TempDir::new();
    let corrupt = corrupt_gzip();
    let corrupt = temp.file("corrupt.gz", &corrupt);
    // A sync flush makes the bad record decodable before the stream ends.
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(b"@x\nAC GT\n+\n!!!!!\n").unwrap();
    encoder.flush().unwrap();
    for (args, written, message) in [
        (vec!["count", "-k", "3"], encoder.get_ref().clone(), "line 2: invalid sequence byte"),
        (vec!["count", "-k", "31", "-t", "3", &corrupt, "-"], Vec::new(), corrupt.as_str()),
        (vec!["count", "-k", "31", "-t", "3", &corrupt, "/dev/stdin"], Vec::new(), corrupt.as_str()),
    ] {
        let mut child = command(&args).spawn().unwrap();
        let mut stdin = child.stdin.take().unwrap();
        stdin.write_all(&written).unwrap();
        stdin.flush().unwrap();
        let started = Instant::now();
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if started.elapsed() > Duration::from_secs(20) {
                child.kill().unwrap();
                panic!("{args:?} waited for the end of stdin");
            }
            std::thread::sleep(Duration::from_millis(10));
        };
        drop(stdin);
        let mut stderr = String::new();
        child.stderr.take().unwrap().read_to_string(&mut stderr).unwrap();
        assert!(!status.success() && stderr.contains(message), "{args:?}: {stderr}");
    }
}

#[test]
fn bam_files_are_read_as_the_reads_that_were_sequenced() {
    // A header without references, and reads of ACCGTTN: as it is, aligned to the
    // reverse strand, and in a secondary alignment.
    let mut bam = b"BAM\x01\0\0\0\0\0\0\0\0".to_vec();
    for (name, flags, bases, quality) in [
        (b'x', 0x41_u16, [0x12, 0x24, 0x88, 0xf0], [0, 1, 2, 3, 4, 5, 6]),
        (b'y', 0x10, [0xf1, 0x12, 0x44, 0x80], [6, 5, 4, 3, 2, 1, 0]),
        (b'z', 0x100, [0x11, 0x11, 0x11, 0x10], [9; 7]),
    ] {
        let mut record = vec![0; 8];
        record.extend([2, 0, 0, 0, 0, 0]);
        record.extend(flags.to_le_bytes());
        record.extend(7_u32.to_le_bytes());
        record.extend([0; 12]);
        record.extend([name, 0]);
        record.extend(bases);
        record.extend(quality);
        bam.extend((record.len() as u32).to_le_bytes());
        bam.extend(record);
    }
    let expected: Table = [("ACC", 2), ("CCG", 2), ("CGT", 2), ("GTT", 2)]
        .map(|(kmer, count)| (kmer.into(), count))
        .into();
    let count = ["count", "-k", "3", "--forward"];
    assert_eq!(table(&ok(&count, &bam)), expected);
    assert_eq!(table(&ok(&count, &gzip(&bam))), expected);
    let temp = TempDir::new();
    let database = temp.path("reads.merkat");
    ok(&[&count[..], &["--format", "binary", "-o", &database]].concat(), &bam);
    let reads = ok(&["filter", &database], &bam);
    assert_eq!(reads, b"@x/1\nACCGTTN\n+\n!\"#$%&'\n@y\nACCGTTN\n+\n!\"#$%&'\n");
    let error = fails(&count, &bam[..bam.len() - 1]);
    assert!(error.contains("BAM record 3: unexpected end of the file"), "{error}");
}
