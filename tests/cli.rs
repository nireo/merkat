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

#[test]
fn hetmers_count_the_pairs_that_smudgeplot_does() {
    let temp = TempDir::new();
    // Three reads, and two that differ in the middle base: 21-mers in pairs.
    let (read, other) = ("ACGTTGCATTGACCAGGATTTACCATGACAGGATTACCAGA", "ACGTTGCATTGACCAGGATTGACCATGACAGGATTACCAGA");
    let fasta = format!(">a\n{read}\n>b\n{other}\n").repeat(2) + ">a\n" + read;
    let input = temp.file("reads.fa", fasta.as_bytes());
    let (database, stub, smu) = (temp.path("c.merkat"), temp.path("c.ktab"), temp.path("c.smu"));
    ok(&["count", "-k", "21", "--format", "binary", "-o", &database, &input], b"");
    ok(&["convert", &database, "-o", &stub], b"");
    for (least, expected) in [("1", "2\t3\t42\n"), ("3", "")] {
        assert_eq!(ok(&["hetmers", &database, "-L", least], b""), expected.as_bytes());
        ok(&["hetmers", &stub, "-L", least, "-m", "64M", "-t", "3", "-o", &smu], b"");
        assert_eq!(fs::read_to_string(&smu).unwrap(), expected);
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
    let database = temp.path("genome.merkat");
    let genome = b">g\nACGGATTACCA\n>g\nCGGAT\n";
    ok(&["count", "-k", "5", "--format", "binary", "-o", &database], genome);
    // All, the first three, the last, and none of the 5-mers are found.
    let reads = [("all", "ACGGATTA"), ("first", "ACGGATTC"), ("last", "CCGGAT"), ("none", "GGGGGG"), ("short", "ACG")];
    let of = |reads: &[(&str, &str)]| -> Vec<u8> {
        reads.iter().flat_map(|(name, sequence)| fastq(name, sequence.as_bytes())).collect()
    };
    let input = temp.file("reads.fq", &of(&reads));
    let profiles = "all\t1\t2\t1\t1\nfirst\t1\t2\t1\t0\nlast\t0\t2\nnone\t0\t0\nshort\n";
    assert_eq!(ok(&["profile", "-t", "3", &database, &input], b""), profiles.as_bytes());
    // Also from compressed stdin to a compressed file.
    let profile = temp.path("profile.tsv.gz");
    ok(&["profile", &database, "-o", &profile], &gzip(&of(&reads)));
    assert_eq!(gunzip(&profile), profiles.as_bytes());
    let [all, first, last, none, short] = reads;
    let cut = ("first", "ACGGATT");
    let masked = [all, ("first", "ACGNNNNN"), ("last", "NNNNNT"), ("none", "NNNNNN"), short];
    for (args, expected) in [
        (&[][..], &[all, first, last][..]),
        (&["--max-kmers", "0"], &[none, short]),
        (&["--min-kmers", "0.5", "-t", "3"], &[all, first, last]),
        (&["--min-kmers", "0.75", "--max-kmers", "3"], &[first]),
        (&["--min-kmers", "2", "--max-kmers", "0.9"], &[first]),
        (&["--min-count", "2", "--max-count", "2"], &[all, first, last]),
        (&["--min-count", "3"], &[]),
        (&["--trim"], &[all, cut]),
        (&["--mask"], &masked),
    ] {
        let output = temp.path("out.fq.gz");
        assert_eq!(ok(&[&["filter", &database, &input][..], args].concat(), b""), of(expected), "{args:?}");
        ok(&[&["filter", &database, &input, "-o", &output][..], args].concat(), b"");
        assert_eq!(gunzip(&output), of(expected), "{args:?}");
    }
    // Pairs are kept or left out together, by all of their k-mers.
    let mates = temp.file("mates.fq", &of(&[none, none, all, all, none]));
    let outputs = [temp.path("out1.fq"), temp.path("out2.fq")];
    let pairs = ["filter", &database, &input, &mates, "-o", &outputs[0], "-p", &outputs[1]];
    ok(&[&pairs[..], &["--min-kmers", "0.6"]].concat(), b"");
    for (output, expected) in outputs.iter().zip([[all, last, none], [none, all, all]]) {
        assert_eq!(fs::read(output).unwrap(), of(&expected[..]));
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
    let (database, only) = (temp.path("panel.merkat"), temp.path("only.merkat"));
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
        // A database has the k-mers that were seen.
        count(&["--only", &database, "--format", "binary", "-o", &only, &input], b"");
        assert!(table(&ok(&["dump", &only], b"")) == seen, "k={k}");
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

/// A block of BGZF, as BAM files are made of; they end with an empty one.
fn bgzf_block(bytes: &[u8]) -> Vec<u8> {
    let mut deflated = flate2::write::DeflateEncoder::new(Vec::new(), Compression::default());
    deflated.write_all(bytes).unwrap();
    let deflated = deflated.finish().unwrap();
    let mut checksum = flate2::Crc::new();
    checksum.update(bytes);
    let mut block = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0".to_vec();
    block.extend((deflated.len() as u16 + 25).to_le_bytes());
    block.extend(deflated);
    block.extend(checksum.sum().to_le_bytes());
    block.extend((bytes.len() as u32).to_le_bytes());
    block
}

#[test]
fn files_that_were_cut_short_and_counts_that_were_capped_are_warned_of() {
    let temp = TempDir::new();
    let warnings = |args: &[&str]| {
        let output = run(args, b"");
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{args:?}: {stderr}");
        stderr
    };
    let cut = [bgzf_block(b">a\nACGTACGT\n"), bgzf_block(b">b\nACGTA\n")].concat();
    let whole = temp.file("whole.fa.gz", &[&cut[..], &bgzf_block(b"")].concat());
    let cut = temp.file("cut.fa.gz", &cut);
    let (database, table) = (temp.path("c.merkat"), temp.path("c.tsv"));
    let count = ["count", "-k", "5", "--format", "binary", "-o", &database];
    assert_eq!(warnings(&[&count[..], &[&whole]].concat()), "");
    let filter = ["filter", &database, "-o", &table];
    for args in [&count[..], &["matrix", "-k", "5", "-o", &table], &["profile", &database, "-o", &table], &filter] {
        let stderr = warnings(&[args, &[&whole, &cut]].concat());
        assert_eq!(stderr.matches("merkat: warning:").count(), 1, "{args:?}: {stderr}");
        assert!(stderr.contains("cut.fa.gz: has no end marker"), "{args:?}: {stderr}");
    }
    // 40,000 k-mers of As, and some others.
    let input = temp.file("a.fa", format!(">a\n{}CGGATTACCA\n", "A".repeat(40_020)).as_bytes());
    let (stub, capped) = (temp.path("c.ktab"), "FastK tables hold counts of up to 32767: 1 of 11 k-mers");
    let stderr = warnings(&["count", "-k", "21", "--format", "fastk", "-o", &stub, &input]);
    assert!(stderr.contains(capped), "{stderr}");
    for (format, warned) in [("binary", false), ("kmc", false), ("kff", false), ("fastk", true)] {
        let path = temp.path(&format!("counts-{format}"));
        assert_eq!(warnings(&["count", "-k", "21", "--format", format, "-o", &path, &input]).contains(capped), warned);
    }
    ok(&["count", "-k", "21", "--format", "binary", "-o", &database, &input], b"");
    let stderr = warnings(&["convert", &database, "-o", &stub]);
    assert!(stderr.contains(capped), "{stderr}");
    // Not if they are left out.
    assert_eq!(warnings(&["convert", &database, "--max-count", "9", "-o", &stub]), "");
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
fn cram_files_are_read_with_their_reference() {
    let data = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/cram/");
    let [reference, cram, reads] = ["ref.fa", "v30.cram", "reads.txt"].map(|name| format!("{data}{name}"));
    let fasta: String = std::fs::read_to_string(reads).unwrap().lines().map(|read| format!(">r\n{read}\n")).collect();
    let bytes = std::fs::read(&cram).unwrap();
    let count = ["count", "-k", "11", "--forward", "-t", "2"];
    let with = [&count[..], &["--reference", &reference]].concat();
    let expected = table(&ok(&count, fasta.as_bytes()));
    assert!(expected.len() > 1000);
    assert_eq!(table(&ok(&[&with[..], &[&cram]].concat(), b"")), expected);
    assert_eq!(table(&ok(&with, &bytes)), expected);
    let error = fails(&[&count[..], &[&cram]].concat(), b"");
    // (Threads read containers at the same time, and any may be the first to fail.)
    assert!(error.contains("v30.cram: CRAM container ") && error.contains("(--reference)"), "{error}");
    // The reference is an input too, which is not written to.
    let temp = TempDir::new();
    let genome = std::fs::read(&reference).unwrap();
    let copy = temp.file("copy.fa", &genome);
    fails(&[&count[..], &["--reference", &copy, "-o", &copy, &cram]].concat(), b"");
    assert_eq!(std::fs::read(&copy).unwrap(), genome);
    let matrix = ["matrix", "-k", "11", "--forward", "--reference", &reference, "-o", "-", &cram];
    let rows = String::from_utf8(ok(&matrix, b"")).unwrap();
    assert_eq!(table(rows.split_once('\n').unwrap().1.as_bytes()), expected);
    // Without the container that ends it, it may have been cut short.
    let cut = temp.file("cut.cram", &bytes[..bytes.len() - 38]);
    let output = run(&[&with[..], &[&cut]].concat(), b"");
    assert!(output.status.success() && table(&output.stdout) == expected);
    assert!(String::from_utf8_lossy(&output.stderr).contains("cut.cram: has no end marker"));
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
