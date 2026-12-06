use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use flate2::Compression;
use flate2::write::GzEncoder;

fn run(args: &[&str], input: &[u8]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_merkat"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // Input and output can both exceed pipe capacity; feed input concurrently.
    let mut stdin = child.stdin.take().unwrap();
    std::thread::scope(|scope| {
        scope.spawn(move || {
            let _ = stdin.write_all(input);
        });
        child.wait_with_output().unwrap()
    })
}

/// The rows of a successful run, in the order they were written.
fn rows(output: &Output) -> Vec<(String, u64)> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout.clone())
        .unwrap()
        .lines()
        .map(|line| {
            let (key, count) = line.split_once('\t').unwrap();
            (key.to_owned(), count.parse().unwrap())
        })
        .collect()
}

fn table(output: &Output) -> BTreeMap<String, u64> {
    rows(output).into_iter().collect()
}

fn gzip(input: &[u8]) -> Vec<u8> {
    let mut writer = GzEncoder::new(Vec::new(), Compression::fast());
    writer.write_all(input).unwrap();
    writer.finish().unwrap()
}

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        static NEXT_ID: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "merkat-test-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn file(&self, name: &str, contents: &[u8]) -> String {
        let path = self.0.join(name);
        fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_owned()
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

#[test]
fn stdin_defaults_to_canonical_and_forward_is_explicit() {
    let input = b">a\nACG\n>b\ncgt\n";
    let canonical = run(&["count", "-k", "3"], input);
    assert_eq!(table(&canonical), BTreeMap::from([("ACG".to_owned(), 2)]));
    assert!(canonical.stderr.is_empty());
    let forward = run(&["count", "-k", "3", "--forward", "-"], input);
    assert_eq!(
        table(&forward),
        BTreeMap::from([("ACG".to_owned(), 1), ("CGT".to_owned(), 1)])
    );
}

#[test]
fn accepts_wrapped_fastq_crlf_and_no_final_newline() {
    let output = run(&["count", "-k", "3"], b"@x\r\nAC\r\nGT\r\n+\r\n@+\r\n!!");
    assert_eq!(table(&output), BTreeMap::from([("ACG".to_owned(), 2)]));
}

#[test]
fn detects_gzip_stdin_and_concatenated_members() {
    let mut compressed = gzip(b">a\nAC");
    // A gzip member boundary need not be a record or line boundary.
    compressed.extend(gzip(b"GT\n"));
    let output = run(&["count", "-k", "3"], &compressed);
    assert_eq!(table(&output), BTreeMap::from([("ACG".to_owned(), 2)]));
}

#[test]
fn combines_files_and_stdin_without_joining_records() {
    let temp = TempDir::new();
    let first = temp.file("no-extension", b">x\nAC\n");
    let second = temp.file("compressed.data", &gzip(b"@x\nGT\n+\n!!\n"));
    let output = run(&["count", "-k", "3", &first, "-", &second], b">x\nACG\n");
    assert_eq!(table(&output), BTreeMap::from([("ACG".to_owned(), 1)]));
}

#[test]
fn huge_single_line_and_wrapped_fasta_preserve_chunk_windows() {
    let sequence = b"ACGTGTCAGATTCGAC".repeat(20_000);
    let mut input = b">large\n".to_vec();
    input.extend_from_slice(&sequence);
    input.extend_from_slice(b"\n>short\nAC\n>short2\nGT\n");
    for k in [1, 32, 33, 129] {
        let output = run(&["count", "-k", &k.to_string(), "--forward"], &input);
        let actual = table(&output);
        let mut expected = merkat::Counter::new(k, merkat::StrandMode::Forward).unwrap();
        expected.add_record(&sequence).unwrap();
        expected.add_record(b"AC").unwrap();
        expected.add_record(b"GT").unwrap();
        let expected = expected
            .counts()
            .map(|(key, count)| (String::from_utf8(key).unwrap(), count))
            .collect();
        assert_eq!(actual, expected, "k={k}");
    }
    let mut wrapped = b">large\n".to_vec();
    for chunk in sequence.chunks(71) {
        wrapped.extend_from_slice(chunk);
        wrapped.push(b'\n');
    }
    let output = run(&["count", "-k", "31"], &wrapped);
    let total: u64 = table(&output).values().sum();
    assert_eq!(total, (sequence.len() - 30) as u64);
}

#[test]
fn writes_output_file_and_progress_only_to_stderr() {
    let temp = TempDir::new();
    let path = temp.0.join("counts.tsv");
    let output = run(
        &[
            "count",
            "-k",
            "3",
            "--output",
            path.to_str().unwrap(),
            "--progress",
        ],
        b">x\nACGT\n",
    );
    assert!(output.status.success());
    assert!(output.stdout.is_empty());
    assert_eq!(fs::read_to_string(path).unwrap(), "ACG\t2\n");
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(stderr.contains("1 records, 4 bases, 1 distinct k-mers"));
}

#[test]
fn output_does_not_depend_on_the_number_of_threads() {
    let temp = TempDir::new();
    let mut state = 5_u64;
    let mut reads = Vec::new();
    for read in 0..400 {
        reads.extend_from_slice(format!("@{read}\n").as_bytes());
        // Reads of a small genome, with the odd unknown base.
        let start = (state >> 7) as usize % 900;
        for at in 0..100_u64 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let base = (start as u64 + at).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            reads.push(if state.is_multiple_of(101) {
                b'N'
            } else {
                b"ACGT"[(base >> 40 & 3) as usize]
            });
        }
        reads.extend_from_slice(b"\n+\n");
        reads.extend_from_slice(&[b'F'; 100]);
        reads.push(b'\n');
    }
    let input = temp.file("reads.fq", &reads);
    for k in ["5", "21", "31", "32"] {
        let expected = run(&["count", "-k", k, "-m", "64M", &input], b"");
        assert!(expected.status.success() && !expected.stdout.is_empty());
        let mut databases = Vec::new();
        for threads in ["1", "2", "8"] {
            let counted = run(&["count", "-k", k, "-t", threads, &input], b"");
            assert_eq!(table(&counted), table(&expected), "k={k} threads={threads}");
            let path = temp.0.join(format!("{k}-{threads}.merkat"));
            let path = path.to_str().unwrap();
            let args = ["count", "-k", k, "-t", threads, "--format", "binary", &input, "-o", path];
            assert!(run(&args, b"").status.success());
            databases.push(fs::read(path).unwrap());
        }
        assert!(databases.iter().all(|bytes| *bytes == databases[0]), "k={k}");
    }
}

#[test]
fn input_errors_do_not_truncate_output_and_identify_file_and_line() {
    let temp = TempDir::new();
    let input = temp.file("bad.fa", b">x\nAC GT\n");
    let output_path = temp.file("keep.tsv", b"keep me\n");
    let output = run(&["count", "-k", "3", "-o", &output_path, &input], b"");
    assert!(!output.status.success());
    assert!(output.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("bad.fa: line 2:"), "{stderr}");
    assert_eq!(fs::read(output_path).unwrap(), b"keep me\n");
}

#[test]
fn rejects_malformed_fastq_and_damaged_gzip() {
    let mut truncated = gzip(b">x\nACGT\n");
    truncated.truncate(truncated.len() - 4);
    let mut corrupt = gzip(b">x\nACGT\n");
    let crc = corrupt.len() - 8;
    corrupt[crc] ^= 1;
    for input in [
        b"@x\nACGT\n+\n!!!\n".to_vec(),
        b"@x\nACGT\n+\n!!!!!\n".to_vec(),
        b"@x\nACGT\n".to_vec(),
        truncated,
        corrupt,
    ] {
        let output = run(&["count", "-k", "3"], &input);
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(!output.stderr.is_empty());
    }
}

#[test]
fn handles_empty_and_short_inputs() {
    // Nothing is counted, and a warning says why.
    let cases: [(&[u8], &str); 5] = [
        (b"", "no records"),
        (b">x\nAC\n", "its one record has no 3 bases in a row"),
        (b"@x\n\n+\n\n", "its one record has no 3 bases"),
        (b">x\nNNNN\n>y\nACNGT\n", "none of its 2 records has 3 bases"),
        (b">x\nACG\n", ""),
    ];
    for (input, warning) in cases {
        for input in [input.to_vec(), gzip(input)] {
            let output = run(&["count", "-k", "3"], &input);
            let stderr = String::from_utf8(output.stderr.clone()).unwrap();
            if warning.is_empty() {
                assert!(stderr.is_empty() && !table(&output).is_empty(), "{stderr}");
            } else {
                assert!(table(&output).is_empty());
                let warned = stderr.starts_with("merkat: warning: ") && stderr.contains(warning);
                assert!(warned, "{stderr}");
            }
        }
    }
}

#[test]
fn validates_arguments_and_missing_files() {
    for args in [
        vec!["count", "-k", "0"],
        vec!["count", "-k", "-1"],
        vec!["count", "-k", "abc"],
        vec!["count"],
        vec!["count", "-k", "3", "-", "-"],
        vec!["count", "-k", "3", "/nonexistent/merkat-input.fa"],
    ] {
        let output = run(&args, b"");
        assert!(!output.status.success(), "{args:?}");
        assert!(!output.stderr.is_empty());
    }
    assert!(run(&["--help"], b"").status.success());
    assert!(run(&["count", "--help"], b"").status.success());
    assert!(run(&["--version"], b"").status.success());
}

#[test]
fn binary_output_and_streaming_dump_match_tsv_for_all_modes() {
    let mut input = b">mixed\n".to_vec();
    input.extend_from_slice(&b"acGTTACGAGTCAGATTCGAC".repeat(8));
    input.extend_from_slice(b"\n>ambiguous\nACGTNNACGT\n");
    for k in [1, 32, 33, 65, 129] {
        let k = k.to_string();
        for forward in [false, true] {
            let mut args = vec!["count", "-k", &k];
            if forward {
                args.push("--forward");
            }
            let expected = table(&run(&args, &input));
            args.extend(["--format", "binary"]);
            let binary = run(&args, &input);
            assert!(
                binary.status.success(),
                "{}",
                String::from_utf8_lossy(&binary.stderr)
            );
            assert!(binary.stdout.starts_with(b"MERKATDB"));
            assert!(binary.stderr.is_empty());
            let loaded = merkat::Counter::read_binary(binary.stdout.as_slice()).unwrap();
            assert_eq!(loaded.len(), expected.len());
            assert_eq!(table(&run(&["dump"], &binary.stdout)), expected);
        }
    }
    for input in [b"".as_slice(), b">empty\n", b">short\nAC\n", b">n\nNNNN\n"] {
        let binary = run(&["count", "-k", "31", "--format", "binary"], input);
        assert!(binary.status.success());
        assert!(merkat::Counter::read_binary(binary.stdout.as_slice()).unwrap().is_empty());
        assert!(table(&run(&["dump", "-"], &binary.stdout)).is_empty());
    }
}

#[test]
fn writes_binary_file_and_exports_tsv_file() {
    let temp = TempDir::new();
    let database = temp.0.join("counts.merkat");
    let tsv = temp.0.join("counts.tsv");
    let output = run(
        &[
            "count",
            "-k",
            "3",
            "--format",
            "binary",
            "--output",
            database.to_str().unwrap(),
            "--progress",
        ],
        &gzip(b">x\nACGT\n"),
    );
    assert!(output.status.success());
    assert!(output.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("1 records, 4 bases, 1 distinct k-mers")
    );
    let output = run(
        &[
            "dump",
            database.to_str().unwrap(),
            "-o",
            tsv.to_str().unwrap(),
        ],
        b"",
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert_eq!(fs::read_to_string(tsv).unwrap(), "ACG\t2\n");
}

#[test]
fn dump_rejects_invalid_databases_and_identifies_input() {
    let binary = run(&["count", "-k", "3", "--format", "binary"], b">x\nACG\n").stdout;
    let mut trailing = binary.clone();
    trailing.push(0);
    let mut version = binary.clone();
    version[8] = 2;
    // A byte of the only block.
    let mut damaged = binary.clone();
    damaged[50] ^= 1;
    let temp = TempDir::new();
    for input in [
        b"".to_vec(),
        b"not a database".to_vec(),
        binary[..binary.len() - 1].to_vec(),
        trailing,
        version,
        damaged,
    ] {
        for command in [&["dump"][..], &["dump", "--sorted"], &["histogram"]] {
            let output = run(command, &input);
            assert!(!output.status.success());
            assert!(output.stdout.is_empty());
            assert!(!output.stderr.is_empty());
        }
        // A file is read in another way.
        let file = temp.file("damaged.merkat", &input);
        let output = run(&["dump", &file], b"");
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains("damaged.merkat"));
    }
    // Of a file, the end is looked at first, so that one that is incomplete
    // is refused before anything is written.
    let keep = temp.file("keep.tsv", b"keep me\n");
    let short = temp.file("short.merkat", &binary[..binary.len() - 1]);
    let output = run(&["dump", &short, "-o", &keep], b"");
    assert!(String::from_utf8_lossy(&output.stderr).contains("incomplete"));
    assert_eq!(fs::read(keep).unwrap(), b"keep me\n");
    let temp = TempDir::new();
    let bad = temp.file("bad.merkat", b"bad");
    let keep = temp.file("keep.tsv", b"keep me\n");
    let output = run(&["dump", &bad, "-o", &keep], b"");
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("bad.merkat"));
    assert_eq!(fs::read(keep).unwrap(), b"keep me\n");
    assert!(
        !run(&["dump", "/nonexistent/merkat.db"], b"")
            .status
            .success()
    );
    assert!(
        !run(&["count", "-k", "3", "--format", "unknown"], b"")
            .status
            .success()
    );
}

#[test]
fn count_and_dump_refuse_overwriting_inputs() {
    let temp = TempDir::new();
    let input = temp.file("input.fa", b">x\nACGT\n");
    for format in ["tsv", "binary"] {
        let output = run(
            &["count", "-k", "3", "--format", format, "-o", &input, &input],
            b"",
        );
        assert!(!output.status.success());
        assert_eq!(fs::read(&input).unwrap(), b">x\nACGT\n");
    }
    let binary = run(&["count", "-k", "3", "--format", "binary"], b">x\nACGT\n").stdout;
    let database = temp.file("counts.merkat", &binary);
    assert!(
        !run(&["dump", &database, "-o", &database], b"")
            .status
            .success()
    );
    assert_eq!(fs::read(database).unwrap(), binary);
}

#[test]
fn parallel_cli_matches_serial_for_formats_compression_and_record_boundaries() {
    let mut sequence = b"acGTTGCAGATTCGAC".repeat(80_000);
    for index in [65_535, 65_536, 262_143, 262_144] {
        sequence[index] = b'N';
    }
    let mut fasta = b">long\r\n".to_vec();
    for part in sequence.chunks(77) {
        fasta.extend_from_slice(part);
        fasta.extend_from_slice(b"\r\n");
    }
    fasta.extend_from_slice(b">short\nAC\n>short2\nGT\n");
    let compressed_fasta = gzip(&fasta);
    for k in [1, 32, 33, 129] {
        let k = k.to_string();
        for forward in [false, true] {
            let mut args = vec!["count", "-k", &k];
            if forward {
                args.push("--forward");
            }
            let expected = table(&run(&args, &fasta));
            args.extend(["--threads", "3", "--progress", "--timings"]);
            let parallel = run(&args, &compressed_fasta);
            assert_eq!(table(&parallel), expected);
            let stderr = String::from_utf8_lossy(&parallel.stderr);
            assert!(stderr.contains("timings: "), "{stderr}");
            assert!(stderr.contains("distinct k-mers"), "{stderr}");
            args.extend(["--format", "binary"]);
            let binary = run(&args, &fasta);
            assert!(binary.status.success());
            assert_eq!(table(&run(&["dump"], &binary.stdout)), expected);
        }
    }
    // FASTQ qualities, mixed files, stdin, and invalid input retain their semantics.
    let temp = TempDir::new();
    let path = temp.file("reads.fastq", b"@a\nACG\n+\n!!!\n@b\nCGT\n+\n@@@\n");
    assert_eq!(
        table(&run(
            &["count", "-k", "3", "-t", "2", &path, "-"],
            b">c\nACG\n"
        )),
        BTreeMap::from([("ACG".to_owned(), 3)])
    );
    let output = temp.file("keep.tsv", b"keep me\n");
    let bad = run(
        &["count", "-k", "3", "-t", "2", "-o", &output],
        b"@x\nACGT\n+\n!!!\n",
    );
    assert!(!bad.status.success());
    assert!(bad.stdout.is_empty());
    assert_eq!(fs::read(output).unwrap(), b"keep me\n");
    assert!(table(&run(&["count", "-k", "31", "-t", "2",], b"")).is_empty());
    for threads in ["0", "-1", "18446744073709551615"] {
        assert!(
            !run(&["count", "-k", "3", "--threads", threads], b"")
                .status
                .success()
        );
    }
}

#[test]
fn concurrent_readers_preserve_counts_validation_and_final_progress_totals() {
    let temp = TempDir::new();
    let mut fasta = b">long\n".to_vec();
    fasta.extend_from_slice(&b"acGTTGCAACGTNN".repeat(21_000));
    fasta.extend_from_slice(b"\n>short\nAC\n");
    let plain = temp.file("reference.fa", &fasta);
    let mut fastq = Vec::new();
    for _ in 0..400 {
        fastq.extend_from_slice(b"@read\r\n");
        fastq.extend_from_slice(&b"ACGTTGCA".repeat(20));
        fastq.extend_from_slice(b"\r\n+\r\n");
        fastq.extend_from_slice(&[b'@'; 160]);
        fastq.extend_from_slice(b"\r\n");
    }
    let compressed = temp.file("reads.fq.gz", &gzip(&fastq));
    let stdin_file = temp.file("stdin.fa", b">stdin\nACGTTGCAACGTTGCA\n");
    for k in [31, 33, 129] {
        let k = k.to_string();
        for forward in [false, true] {
            let mut args = vec!["count", "-k", &k, &plain, &stdin_file, &compressed];
            if forward {
                args.push("--forward");
            }
            let expected = table(&run(&args, b">stdin\nACGTTGCAACGTTGCA\n"));
            for readers in ["1", "2", "8"] {
                let mut args = args.clone();
                args.extend([
                    "-t",
                    "3",
                    "--readers",
                    readers,
                    "--format",
                    "binary",
                    "--progress",
                ]);
                let binary = run(&args, b">stdin\nACGTTGCAACGTTGCA\n");
                assert!(
                    binary.status.success(),
                    "{}",
                    String::from_utf8_lossy(&binary.stderr)
                );
                assert_eq!(table(&run(&["dump"], &binary.stdout)), expected);
                assert!(
                    String::from_utf8_lossy(&binary.stderr).contains("403 records, 358018 bases,")
                );
            }
        }
    }
    let keep = temp.file("keep.merkat", b"preserve output");
    let mut corrupt = gzip(b">bad\nACGT\n");
    let crc = corrupt.len() - 8;
    corrupt[crc] ^= 1;
    let corrupt = temp.file("corrupt.gz", &corrupt);
    // Keep stdin open: literal and aliased stdin must not delay file errors.
    #[cfg(not(unix))]
    let aliases = ["-"];
    #[cfg(unix)]
    let aliases = ["-", "/dev/stdin", "/dev/fd/0"];
    for alias in aliases {
        let mut child = Command::new(env!("CARGO_BIN_EXE_merkat"))
            .args(["count", "-k", "31", "-t", "3", &corrupt, alias])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let stdin = child.stdin.take().unwrap();
        let (send, receive) = std::sync::mpsc::channel();
        let waiter =
            std::thread::spawn(move || send.send(child.wait_with_output().unwrap()).unwrap());
        let result = receive.recv_timeout(std::time::Duration::from_secs(5));
        drop(stdin);
        waiter.join().unwrap();
        let output = result.expect("file error waited for unrelated stdin EOF");
        assert!(!output.status.success(), "alias={alias}");
        assert!(String::from_utf8_lossy(&output.stderr).contains(&corrupt));
    }
    #[cfg(unix)]
    {
        // Descriptor aliases may report regular files when stdin is redirected.
        // On fdescfs they share an offset, so they must also retain serial order.
        let alias = temp.0.join("stdin-link");
        std::os::unix::fs::symlink("/dev/stdin", &alias).unwrap();
        for second in ["/dev/fd/0", alias.to_str().unwrap()] {
            let count = |threads| {
                Command::new(env!("CARGO_BIN_EXE_merkat"))
                    .args(["count", "-k", "31", "-t", threads, "/dev/stdin", second])
                    .stdin(fs::File::open(&plain).unwrap())
                    .output()
                    .unwrap()
            };
            assert_eq!(table(&count("3")), table(&count("1")));
        }
    }
    for bad in [corrupt.as_str(), "/nonexistent/merkat-concurrent.fa"] {
        let output = run(
            &[
                "count",
                "-k",
                "31",
                "-t",
                "3",
                "--readers",
                "2",
                "-o",
                &keep,
                &plain,
                bad,
            ],
            b"",
        );
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(bad),
            "bad={bad}; stderr={}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(fs::read(&keep).unwrap(), b"preserve output");
    }
    assert!(
        !run(&["count", "-k", "31", "--readers", "0"], b"")
            .status
            .success()
    );
}

#[test]
fn gzip_input_errors_are_reported_while_the_pipe_stays_open() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_merkat"))
        .args(["count", "-k", "3"])
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    // A sync flush makes the invalid record decodable before the stream ends.
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(b"@x\nAC GT\n+\n!!!!!\n").unwrap();
    encoder.flush().unwrap();
    stdin.write_all(encoder.get_ref()).unwrap();
    stdin.flush().unwrap();
    // Keep stdin open: the error must not wait for more input or EOF.
    let started = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break status;
        }
        if started.elapsed() > Duration::from_secs(20) {
            child.kill().unwrap();
            panic!("merkat did not report the error while its input stayed open");
        }
        std::thread::sleep(Duration::from_millis(10));
    };
    drop(stdin);
    assert!(!status.success());
    let mut stderr = String::new();
    child
        .stderr
        .take()
        .unwrap()
        .read_to_string(&mut stderr)
        .unwrap();
    assert!(stderr.contains("line 2: invalid sequence byte"), "{stderr}");
}

#[test]
fn sorted_output_is_alphabetical_in_memory_and_on_disk() {
    let temp = TempDir::new();
    let scratch = temp.0.join("scratch");
    fs::create_dir(&scratch).unwrap();
    let scratch = scratch.to_str().unwrap();
    // Reads with repeats, invalid bases and lowercase.
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut reads = Vec::new();
    for _ in 0..600 {
        reads.extend_from_slice(b">r\n");
        for _ in 0..140 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            reads.push(b"ACGTACGTacgtN"[(state % 13) as usize]);
        }
        reads.push(b'\n');
    }
    // Include one long valid run so k = 129 produces non-empty output.
    reads.extend_from_slice(b">long\n");
    for _ in 0..160 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        reads.push(b"ACGT"[(state & 3) as usize]);
    }
    reads.push(b'\n');
    let input = temp.file("reads.fa", &reads);
    let database = temp.0.join("sorted.merkat");
    let database = database.to_str().unwrap();
    for k in ["1", "31", "32", "40", "129"] {
        for strand in [&[][..], &["--forward"]] {
            let common = [&["count", "-k", k], strand, &[&input]].concat();
            // A map lists its keys in order: the rows expected, and theirs.
            let expected: Vec<(String, u64)> = table(&run(&common, b"")).into_iter().collect();
            assert!(!expected.is_empty());
            let wide = k.parse::<usize>().unwrap() > 32;
            for mode in [
                &["-t", "1"][..],
                &["-t", "3"],
                &["-t", "3", "--memory", "64M", "--temp-dir", scratch],
            ] {
                // Counting on disk is for k <= 32.
                if wide && mode.len() > 2 {
                    continue;
                }
                let sorted = [&common[..], mode, &["--sorted"]].concat();
                assert!(rows(&run(&sorted, b"")) == expected, "k={k} {mode:?}");
                // Databases are sorted when they are written as text.
                let binary = [&sorted[..], &["--format", "binary", "-o", database]].concat();
                let refused = run(&binary, b"");
                assert!(!refused.status.success());
                assert!(String::from_utf8_lossy(&refused.stderr).contains("dump --sorted"));
                let binary = [&common[..], mode, &["--format", "binary", "-o", database]].concat();
                assert!(run(&binary, b"").status.success(), "k={k} {mode:?}");
                assert!(
                    rows(&run(&["dump", "--sorted", database], b"")) == expected,
                    "k={k} {mode:?} binary"
                );
            }
        }
    }
    assert_eq!(fs::read_dir(scratch).unwrap().count(), 0);
}

#[test]
fn memory_limit_counts_on_disk_with_the_same_results() {
    let temp = TempDir::new();
    let scratch = temp.0.join("scratch");
    fs::create_dir(&scratch).unwrap();
    let scratch = scratch.to_str().unwrap();
    // Reads with repeats, an invalid base, and both orientations.
    let mut reads = Vec::new();
    for index in 0..400_u32 {
        let read: Vec<u8> = (0..90)
            .map(|base| b"ACGTN"[((index % 37 + 3) * (base + index % 5) % 11 % 5) as usize])
            .collect();
        reads.extend_from_slice(b">r\n");
        reads.extend_from_slice(&read);
        reads.push(b'\n');
    }
    let first = temp.file("first.fa", &reads);
    let second = temp.file("second.fa.gz", &gzip(&reads[..reads.len() / 2]));
    for k in ["5", "21", "32", "33", "64", "90"] {
        for strand in [&[][..], &["--forward"]] {
            let common = [&["count", "-k", k, "-t", "3"], strand, &[&first, &second]].concat();
            let expected = table(&run(&common, b""));
            assert!(!expected.is_empty());
            let disk = [&common[..], &["--memory", "64M", "--temp-dir", scratch]].concat();
            assert_eq!(table(&run(&disk, b"")), expected, "k={k}");
            let database = temp.0.join("counts.merkat");
            let binary = [
                &disk[..],
                &["--format", "binary", "-o", database.to_str().unwrap()],
            ];
            assert!(run(&binary.concat(), b"").status.success());
            let dumped = run(&["dump", database.to_str().unwrap()], b"");
            assert_eq!(table(&dumped), expected, "k={k} binary");
        }
    }
    // Standard input and one worker also work; the temporary file is gone.
    let stdin = run(
        &["count", "-k", "7", "-m", "64M", "--temp-dir", scratch],
        &reads,
    );
    assert_eq!(table(&stdin), table(&run(&["count", "-k", "7"], &reads)));
    assert_eq!(fs::read_dir(scratch).unwrap().count(), 0);

    for (arguments, message) in [
        (&["count", "-k", "257", "-m", "64M"][..], "k from 1 to 256"),
        (&["count", "-k", "5", "-m", "1M"], "at least 64M"),
        (&["count", "-k", "5", "-m", "lots"], "such as 4G"),
        (
            &[
                "count",
                "-k",
                "5",
                "-m",
                "64M",
                "--temp-dir",
                "/nonexistent/merkat",
            ],
            "/nonexistent/merkat",
        ),
    ] {
        let output = run(arguments, b">x\nACGTACGT\n");
        assert!(!output.status.success(), "{arguments:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains(message), "{arguments:?}: {stderr}");
    }
}

/// Reads of a small genome with errors, so that counts differ.
fn reads(number: usize, length: usize) -> Vec<u8> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state >> 11
    };
    let genome: Vec<u8> = (0..3000).map(|_| b"ACGT"[(random() & 3) as usize]).collect();
    let mut reads = Vec::new();
    for _ in 0..number {
        let start = random() as usize % (genome.len() - length);
        reads.extend_from_slice(b">r\n");
        for &base in &genome[start..start + length] {
            let wrong = random() % 60 == 0;
            reads.push(if wrong { b"ACGTN"[(random() % 5) as usize] } else { base });
        }
        reads.push(b'\n');
    }
    reads
}

/// The rows of a histogram.
fn spectrum(text: &[u8]) -> BTreeMap<u64, u64> {
    let text = std::str::from_utf8(text).unwrap();
    text.lines()
        .map(|line| {
            let (count, kmers) = line.split_once('\t').unwrap();
            (count.parse().unwrap(), kmers.parse().unwrap())
        })
        .collect()
}

#[test]
fn histograms_are_the_same_from_every_source() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(300, 170));
    let path = |name: &str| temp.0.join(name).to_str().unwrap().to_owned();
    let (database, file) = (path("counts.merkat"), path("counts.hist"));
    for k in ["5", "21", "32", "40", "130"] {
        let counts = table(&run(&["count", "-k", k, &input], b""));
        let mut expected = BTreeMap::new();
        for count in counts.values() {
            *expected.entry(*count).or_insert(0) += 1;
        }
        assert!(expected.len() > 2, "k={k}");
        // By itself, on stdout; with no k-mers written.
        let only = run(&["count", "-k", k, "--histogram", "-", &input], b"");
        assert_eq!(spectrum(&only.stdout), expected, "k={k}");
        assert!(only.stdout.is_ascii() && only.stderr.is_empty());
        for memory in [&[][..], &["-m", "64M"]] {
            if !memory.is_empty() && k.parse::<usize>().unwrap() > 32 {
                continue;
            }
            // Beside the k-mers, of which some are left out.
            for limits in [&[][..], &["--min-count", "2", "--max-count", "9"]] {
                for sorted in [&[][..], &["--sorted"]] {
                    let common =
                        [&["count", "-k", k, "--histogram", &file], memory, limits, sorted];
                    let common = common.concat();
                    let kept = |count: &u64| limits.is_empty() || (2..=9).contains(count);
                    let mut written = counts.clone();
                    written.retain(|_, count| kept(count));
                    let mut within = expected.clone();
                    within.retain(|count, _| kept(count));

                    let tsv = run(&[&common[..], &["-o", "-", &input]].concat(), b"");
                    assert_eq!(table(&tsv), written, "k={k} {common:?}");
                    assert_eq!(spectrum(&fs::read(&file).unwrap()), expected);
                    fs::remove_file(&file).unwrap();

                    if !sorted.is_empty() {
                        continue;
                    }
                    let binary = ["--format", "binary", "-o", &database, &input];
                    assert!(run(&[&common[..], &binary].concat(), b"").status.success());
                    assert_eq!(spectrum(&fs::read(&file).unwrap()), expected);
                    assert_eq!(table(&run(&["dump", &database], b"")), written);
                    let bytes = fs::read(&database).unwrap();
                    for (args, rows) in [
                        (&["histogram"][..], &within),
                        (&["histogram", "--all"], &expected),
                    ] {
                        let of_file = run(&[args, &[&database]].concat(), b"");
                        assert_eq!(spectrum(&of_file.stdout), *rows, "{args:?}");
                        let of_pipe = run(args, &bytes);
                        assert_eq!(of_pipe.stdout, of_file.stdout, "{args:?}");
                    }
                }
            }
        }
    }
    let small = run(&["count", "-k", "5", "--format", "binary", &input], b"").stdout;
    let full = run(&["histogram", "--full", "--max-count", "30"], &small).stdout;
    assert_eq!(spectrum(&full).keys().copied().max(), spectrum(&full).keys().copied().nth_back(0));
    let rows: Vec<u64> = spectrum(&full).into_keys().collect();
    assert!(rows.iter().enumerate().all(|(index, &count)| count == index as u64 + 1));
    let some = run(&["histogram", "--min-count", "3", "--max-count", "30"], &small).stdout;
    assert!(spectrum(&some).into_keys().all(|count| (3..=30).contains(&count)));
    // No input is no rows.
    let none = run(&["count", "-k", "5", "--histogram", "-"], b"");
    assert!(none.status.success() && none.stdout.is_empty());
}

#[test]
fn dump_filters_and_sorts_whatever_the_database_and_the_threads() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(400, 170));
    let database = temp.0.join("counts.merkat");
    let database = database.to_str().unwrap();
    for k in ["4", "21", "32", "40", "130"] {
        let counts = table(&run(&["count", "-k", k, &input], b""));
        let count = ["count", "-k", k, "--format", "binary", "-o", database, &input];
        assert!(run(&count, b"").status.success());
        let bytes = fs::read(database).unwrap();
        let plain = run(&["dump", "-t", "1", database], b"");
        assert_eq!(table(&plain), counts, "k={k}");
        for (least, most) in [(1, None), (2, None), (1, Some(1)), (3, Some(8)), (9, Some(3))] {
            let (least_text, most_text) = (format!("{least}"), format!("{}", most.unwrap_or(0)));
            let mut args = vec!["dump", "--min-count", &least_text];
            if most.is_some() {
                args.extend(["--max-count", &most_text]);
            }
            let matching = |count: &u64| *count >= least && most.is_none_or(|most| *count <= most);
            let expected: Vec<_> = rows(&plain)
                .into_iter()
                .filter(|(_, count)| matching(count))
                .collect();
            for threads in ["1", "2", "7"] {
                let args = [&args[..], &["-t", threads]].concat();
                // In the order of the database, from a file and a pipe.
                let of_file = run(&[&args[..], &[database]].concat(), b"");
                assert!(rows(&of_file) == expected, "k={k} {args:?}");
                assert!(run(&args, &bytes).stdout == of_file.stdout);
                // Sorted, in memory and mostly on disk.
                let mut in_order = expected.clone();
                in_order.sort();
                for memory in [&[][..], &["-m", "64M"]] {
                    let sorted = [&args[..], &["--sorted"], memory].concat();
                    let of_file = run(&[&sorted[..], &[database]].concat(), b"");
                    assert!(rows(&of_file) == in_order, "k={k} {sorted:?}");
                    assert!(run(&sorted, &bytes).stdout == of_file.stdout);
                }
            }
        }
    }
}

#[test]
fn dumps_have_only_the_kmers_of_a_prefix() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(200, 300));
    let database = temp.path("counts.merkat");
    for k in ["3", "21", "32", "33", "64", "65", "129", "256"] {
        let count = ["count", "-k", k, "--format", "binary", "-o", &database, &input];
        succeed(&count);
        for sorted in [false, true] {
            let sorted: &[&str] = if sorted { &["--sorted"] } else { &[] };
            let all = rows(&succeed(&[&["dump", "-t", "3", &database][..], sorted].concat()));
            for prefix in ["A", "cg", "TTG", "ACGTACGTACGTACGTACGTACGTACGTACGTAC", &"G".repeat(3)] {
                if prefix.len() > k.parse().unwrap() {
                    continue;
                }
                let upper = prefix.to_ascii_uppercase();
                let starts = |(kmer, _): &&(String, u64)| kmer.starts_with(&upper);
                let expected: Vec<_> = all.iter().filter(starts).cloned().collect();
                for threads in ["1", "4"] {
                    let args = ["dump", "-t", threads, "--prefix", prefix, &database];
                    let found = rows(&succeed(&[&args[..], sorted].concat()));
                    assert!(found == expected, "k={k} prefix={prefix} {sorted:?}");
                }
            }
        }
        // A k-mer of each first base, and none longer than k or of other bases.
        let first: u64 = ["A", "C", "G", "T"]
            .iter()
            .map(|base| rows(&succeed(&["dump", "--prefix", base, &database])).len() as u64)
            .sum();
        assert_eq!(first, rows(&succeed(&["dump", &database])).len() as u64);
        let longer = "A".repeat(k.parse::<usize>().unwrap() + 1);
        let output = run(&["dump", "--prefix", &longer, &database], b"");
        assert!(String::from_utf8_lossy(&output.stderr).contains("more than k"));
        let output = run(&["dump", "--prefix", "ACN", &database], b"");
        assert!(String::from_utf8_lossy(&output.stderr).contains("A, C, G and T"));
    }
}

#[test]
fn info_says_what_a_file_of_kmers_holds() {
    let temp = TempDir::new();
    // ACG (and CGT) three times, GTA (TAC) once, TAA once, AAA four times.
    let input = temp.file("reads.fa", b">x\nACGTAAAAAA\n>y\nACGNT\n");
    let database = temp.path("counts.merkat");
    let lines = |output: Output| -> Vec<(String, String)> {
        let text = String::from_utf8(succeed_output(output)).unwrap();
        let split = |line: &str| line.split_once('\t').map(|(a, b)| (a.to_owned(), b.to_owned()));
        text.lines().map(|line| split(line).unwrap()).collect()
    };
    succeed(&["count", "-k", "3", "--format", "binary", "-o", &database, &input]);
    let expected = [
        ("format", "merkat 4"),
        ("k", "3"),
        ("canonical", "true"),
        ("kmers", "4"),
        ("total", "9"),
        ("unique", "2"),
        ("largest", "4"),
        ("min_count", "1"),
        ("max_count", "-"),
        ("counted", "4"),
        ("counted_total", "9"),
    ];
    let expected: Vec<(String, String)> =
        expected.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
    assert_eq!(lines(run(&["info", &database], b"")), expected);
    assert_eq!(lines(run(&["info"], &fs::read(&database).unwrap())), expected);
    // Limits on counts leave some out.
    let args = ["count", "-k", "3", "--format", "binary", "--min-count", "2", "--max-count", "3"];
    succeed(&[&args[..], &["-o", &database, &input]].concat());
    let found = lines(run(&["info", &database], b""));
    for (name, value) in [("kmers", "1"), ("total", "3"), ("unique", "0"), ("largest", "3")] {
        assert!(found.contains(&(name.to_owned(), value.to_owned())), "{name}: {found:?}");
    }
    for (name, value) in [("min_count", "2"), ("max_count", "3"), ("counted", "4")] {
        assert!(found.contains(&(name.to_owned(), value.to_owned())), "{name}: {found:?}");
    }
    // KMC databases and KFF files, of one strand.
    let kmc = temp.path("counts");
    succeed(&["count", "-k", "5", "--forward", "--format", "kmc", "-o", &kmc, &input]);
    let kff = temp.path("counts.kff");
    succeed(&["count", "-k", "5", "--forward", "--format", "kff", "-o", &kff, &input]);
    for (path, format) in [(kmc.clone(), "kmc"), (format!("{kmc}.kmc_suf"), "kmc"), (kff, "kff")] {
        let found = lines(run(&["info", &path], b""));
        let want = [("format", format), ("k", "5"), ("canonical", "false"), ("kmers", "5")];
        let want: Vec<(String, String)> =
            want.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
        assert_eq!(found, want, "{path}");
    }
    let output = run(&["info", &input], b"");
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("not a merkat database"));
}

/// The output of a run that must have succeeded.
fn succeed_output(output: Output) -> Vec<u8> {
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    output.stdout
}

#[test]
fn inputs_can_be_listed_in_files() {
    let temp = TempDir::new();
    let first = temp.file("first.fa", b">x\nACGTA\n");
    let second = temp.file("second name.fa", &gzip(b">y\nACGTA\n"));
    let list = temp.file("list", format!("{first}\r\n\n{second}").as_bytes());
    let expected = table(&run(&["count", "-k", "3", &first, &second], b""));
    let at = format!("@{list}");
    assert_eq!(table(&run(&["count", "-k", "3", &at], b"")), expected);
    let names = format!("{first}\n{second}\n");
    assert_eq!(table(&run(&["count", "-k", "3", "@-"], names.as_bytes())), expected);
    let three = table(&run(&["count", "-k", "3", &first, &at, "-"], b">z\nACG\n"));
    assert_eq!(three["ACG"], 3 * expected["ACG"] / 2 + 1);
    // Nothing listed is nothing counted, and a list must be there.
    let empty = format!("@{}", temp.file("empty", b"\n"));
    assert!(table(&run(&["count", "-k", "3", &empty], b"")).is_empty());
    let missing = run(&["count", "-k", "3", "@/nonexistent/list"], b"");
    assert!(String::from_utf8_lossy(&missing.stderr).contains("/nonexistent/list"));
    // A listed file must not be written to either.
    let refused = run(&["count", "-k", "3", "-o", &first, &at], b"");
    assert!(!refused.status.success());
    assert_eq!(fs::read(&first).unwrap(), b">x\nACGTA\n");
}

#[test]
fn summaries_say_what_was_counted() {
    let temp = TempDir::new();
    let input = temp.file("odd \"name\".fa", b">x\nACGTAAAAAA\n>y\nACGNT\n");
    let path = temp.0.join("summary.json");
    let path = path.to_str().unwrap();
    for (k, written) in [("3", "4"), ("33", "0")] {
        let output = run(&["count", "-k", k, "--summary", path, &input], b"");
        assert!(output.status.success());
        let text = fs::read_to_string(path).unwrap();
        let fields: Vec<&str> = text.lines().map(str::trim).collect();
        for field in [
            &format!("\"k\": {k},"),
            "\"canonical\": true,",
            "\"records\": 2,",
            "\"bases\": 15,",
            &format!("\"written\": {written}"),
            "\"max_count\": null,",
        ] {
            assert!(fields.contains(&field), "{field}: {text}");
        }
        assert!(text.contains("odd \\\"name\\\".fa\"]"), "{text}");
    }
    // ACG (and CGT) three times, GTA (TAC) once, TAA once, AAA four times.
    let output = run(
        &["count", "-k", "3", "--min-count", "2", "--histogram", path, "--summary", "-", &input],
        b"",
    );
    let text = String::from_utf8(output.stdout).unwrap();
    for field in [
        "\"total\": 9,",
        "\"distinct\": 4,",
        "\"unique\": 2,",
        "\"max_count\": 4,",
        "\"written\": 0",
        "\"min_count\": 2,",
        "\"output\": null,",
    ] {
        assert!(text.contains(field), "{field}: {text}");
    }
}

#[test]
fn outputs_must_differ_and_not_be_inputs() {
    let temp = TempDir::new();
    let input = temp.file("input.fa", b">x\nACGT\n");
    let there = temp.file("there", b"keep me\n");
    let new = temp.0.join("new");
    let new = new.to_str().unwrap();
    for args in [
        &["--histogram", "-", "-o", "-"][..],
        &["--histogram", "-", "--summary", "-"],
        &["--histogram", &there, "-o", &there],
        &["--histogram", new, "--summary", new],
        &["--histogram", &input],
        &["--summary", &input],
    ] {
        let output = run(&[&["count", "-k", "3", &input], args].concat(), b"");
        assert!(!output.status.success(), "{args:?}");
        assert!(output.stdout.is_empty(), "{args:?}");
    }
    assert_eq!(fs::read(there).unwrap(), b"keep me\n");
    assert_eq!(fs::read(&input).unwrap(), b">x\nACGT\n");
    assert!(!temp.0.join("new").exists());
    let discarded = ["--histogram", "/dev/null", "--summary", "/dev/null", "-o", "/dev/null"];
    let output = run(&[&["count", "-k", "3", &input], &discarded[..]].concat(), b"");
    #[cfg(unix)]
    assert!(output.status.success());
}

#[test]
fn queries_find_kmers_without_loading_the_database() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(400, 170));
    let database = temp.0.join("counts.merkat");
    let database = database.to_str().unwrap();
    for k in ["4", "21", "32", "40", "130"] {
        let counts = table(&run(&["count", "-k", k, &input], b""));
        let count = ["count", "-k", k, "--format", "binary", "-o", database, &input];
        assert!(run(&count, b"").status.success());
        // What the database says itself, and k-mers it does not have.
        let mut expected = run(&["dump", database], b"").stdout;
        let absent = "ACGT".repeat(40)[..k.parse().unwrap()].to_owned();
        let found = counts.get(&absent).copied().unwrap_or(0);
        expected.extend_from_slice(format!("{absent}\t{found}\n").as_bytes());
        let list = temp.file("list", &expected);
        for threads in ["1", "3"] {
            let args = ["query", "-t", threads, "-m", "64M", database];
            assert!(run(&args, &expected).stdout == expected, "k={k}");
            assert!(run(&[&args[..], &["-f", &list]].concat(), b"").stdout == expected);
        }
        let output = temp.0.join("found.tsv");
        let output = output.to_str().unwrap();
        assert!(run(&["query", database, "-f", &list, "-o", output], b"").status.success());
        assert!(fs::read(output).unwrap() == expected);
        let some: Vec<&str> = counts.keys().take(20).map(String::as_str).collect();
        let found = run(&[&["query", database][..], &some].concat(), b"");
        let rows: Vec<_> = some.iter().map(|&kmer| (kmer.to_owned(), counts[kmer])).collect();
        assert_eq!(self::rows(&found), rows);
        // Nothing, and what is no k-mer.
        let none = run(&["query", database], b"");
        assert!(none.status.success() && none.stdout.is_empty());
        let error = |args: &[&str], input: &[u8]| {
            let output = run(args, input);
            assert!(!output.status.success() && output.stdout.is_empty(), "{args:?}");
            String::from_utf8(output.stderr).unwrap()
        };
        let expects = format!("expected a k-mer of length {k}");
        assert!(error(&["query", database, "ACG"], b"").contains(&expects));
        let lines = format!("{absent}\nAC\n");
        let message = error(&["query", database], lines.as_bytes());
        assert!(message.contains(&format!("line 2: {expects}")), "{message}");
        assert!(error(&["query", database, "-f", "/nonexistent"], b"").contains("/nonexistent"));
        assert!(error(&["query", "/nonexistent", &absent], b"").contains("/nonexistent"));
        assert!(error(&["query", &input, &absent], b"").contains("expected a merkat database"));
        assert!(error(&["query", "-", &absent], b"").contains("in a file"));
        // Neither the database nor the list is written over.
        for path in [database, &list] {
            let before = fs::read(path).unwrap();
            error(&["query", database, "-f", &list, "-o", path], b"");
            assert!(fs::read(path).unwrap() == before);
        }
    }
}

#[test]
fn ops_combine_databases_as_the_expression_says() {
    let temp = TempDir::new();
    let fasta = [
        b">a\nACGTACGTTTGACCATTGACGGA\n>b\nAAAAAAAAAACGTACG\n".as_slice(),
        b">c\nCGTACGTTTGACCATTCCCCCCAAAA\n",
        b">d\nTTTTTTTTGGGGACGTAC\n",
    ];
    let mut databases = Vec::new();
    let mut tables = Vec::new();
    for (index, input) in fasta.iter().enumerate() {
        let path = temp.file(&format!("{index}.merkat"), b"");
        let counted = run(&["count", "-k", "5", "--format", "binary", "-o", &path], input);
        assert!(counted.status.success());
        tables.push(table(&run(&["dump", &path], b"")));
        databases.push(path);
    }
    let named = |name: &str, index: usize| format!("{name}={}", databases[index]);
    let out = temp.file("out.merkat", b"");
    let combined = |expression: &str, extra: &[&str]| {
        let given: Vec<String> = ["a", "b", "c"]
            .iter()
            .enumerate()
            .filter(|(_, name)| expression.contains(**name))
            .map(|(index, name)| named(name, index))
            .collect();
        let mut args = vec!["ops", expression, "-o", &out];
        args.extend(given.iter().map(String::as_str));
        args.extend(extra);
        let made = run(&args, b"");
        assert!(made.status.success(), "{}", String::from_utf8_lossy(&made.stderr));
        table(&run(&["dump", &out], b""))
    };
    let (a, b, c) = (&tables[0], &tables[1], &tables[2]);
    let mut expected = a.clone();
    for (kmer, count) in b.iter().chain(c) {
        *expected.entry(kmer.clone()).or_insert(0) += count;
    }
    assert_eq!(combined("a + b + c", &[]), expected);
    let mut both: BTreeMap<String, u64> = BTreeMap::new();
    for (kmer, &count) in a {
        if let Some(&other) = b.get(kmer) {
            both.insert(kmer.clone(), count.max(other));
        }
    }
    assert_eq!(combined("a *[max] b", &[]), both);
    // ((a * b) + c) - c, which leaves out those of c.
    both.retain(|kmer, _| !c.contains_key(kmer));
    assert!(!both.is_empty());
    assert_eq!(combined("a *[max] b + c - c", &[]), both);
    let mut only = a.clone();
    only.retain(|kmer, _| !b.contains_key(kmer) && !c.contains_key(kmer));
    assert_eq!(combined("a - (b + c)", &[]), only);
    let mut repeated = expected.clone();
    repeated.retain(|_, count| *count >= 2);
    assert_eq!(combined("c + b + a", &["--min-count", "2", "-t", "1"]), repeated);
    // Inputs limited, as NAME=N or N for the others, and counts capped.
    let limited = |table: &BTreeMap<String, u64>, least: u64, most: u64| -> BTreeMap<String, u64> {
        let mut table = table.clone();
        table.retain(|_, count| (least..=most).contains(count));
        table
    };
    let mut expected = limited(a, 2, u64::MAX);
    for (kmer, count) in limited(b, 1, 1).iter().chain(&limited(c, 2, u64::MAX)) {
        *expected.entry(kmer.clone()).or_insert(0) += count;
    }
    assert!(!expected.is_empty());
    let args = ["--input-min-count", "2", "--input-max-count", "b=1", "--input-min-count", "b=1"];
    assert_eq!(combined("a + b + c", &args), expected);
    expected.values_mut().for_each(|count| *count = (*count).min(2));
    assert_eq!(combined("a + b + c", &[&args[..], &["--count-cap", "2"]].concat()), expected);
    expected.retain(|_, count| *count >= 2);
    let capped = [&args[..], &["--count-cap", "2", "--min-count", "2"]].concat();
    assert_eq!(combined("a + b + c", &capped), expected);

    // The histogram alone, of all k-mers of the result.
    let (a, b) = (named("a", 0), named("b", 1));
    let histogram = run(&["ops", "a + b", &a, &b, "--min-count", "3", "--histogram", "-"], b"");
    let mut rows: BTreeMap<u64, u64> = BTreeMap::new();
    let mut union = tables[0].clone();
    for (kmer, count) in &tables[1] {
        *union.entry(kmer.clone()).or_insert(0) += count;
    }
    union.values().for_each(|&count| *rows.entry(count).or_insert(0) += 1);
    let shown: String = rows
        .iter()
        .map(|(count, kmers)| format!("{count}\t{kmers}\n"))
        .collect();
    assert_eq!(String::from_utf8(histogram.stdout).unwrap(), shown);

    for (args, message) in [
        (vec!["ops", "a + b", &a, &b], "nothing to write"),
        (vec!["ops", "a + b", &a, "b", "-o", &out], "expected NAME=FILE, not 'b'"),
        (vec!["ops", "a + b", &a, &a, "-o", &out], "'a' is given twice"),
        (vec!["ops", "a + b", &a, "-o", &out], "no database for 'b'"),
        (vec!["ops", "a", &a, &b, "-o", &out], "the expression has no 'b'"),
        (vec!["ops", "a +", &a, "-o", &out], "expression: expected a name"),
        (vec!["ops", "a", &a, "-o", &databases[0]], "output must not be an input file"),
        (vec!["ops", "a", &a, "-o", &out, "--input-min-count", "c=2"], "no database is named 'c'"),
        (vec!["ops", "a", &a, "-o", &out, "--input-max-count", "a=x"], "expected [NAME=]N"),
        (vec!["ops", "a", &a, "-o", &out, "--count-cap", "0"], "--count-cap"),
    ] {
        let failed = run(&args, b"");
        let stderr = String::from_utf8_lossy(&failed.stderr);
        assert!(!failed.status.success() && stderr.contains(message), "{args:?}: {stderr}");
    }
    // Databases of another k.
    let other = temp.file("other.merkat", b"");
    let counted = run(&["count", "-k", "6", "--format", "binary", "-o", &other], fasta[0]);
    assert!(counted.status.success());
    let other = format!("b={other}");
    let failed = run(&["ops", "a + b", &a, &other, "-o", &out], b"");
    assert!(String::from_utf8_lossy(&failed.stderr).contains("'a' has k = 5, but 'b' k = 6"));
}

/// A run that must succeed.
fn succeed(args: &[&str]) -> Output {
    let output = run(args, b"");
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

#[test]
fn kmers_stay_the_same_through_kmc_and_kff() {
    let temp = TempDir::new();
    let input = temp.file("reads.fa", &reads(300, 170));
    let scratch = temp.0.join("scratch");
    fs::create_dir(&scratch).unwrap();
    let scratch = scratch.to_str().unwrap();
    let path = |name| temp.path(name);
    let (merkat, kmc, kff, back) = (path("c.merkat"), path("c"), path("c.kff"), path("b.merkat"));
    // What a merkat database of a KMC database or a KFF file holds.
    let held = |file: &str, to: &str| {
        succeed(&["convert", file, "-o", &back, "--to", to]);
        table(&succeed(&["dump", &back]))
    };
    let strands: [&[&str]; 2] = [&[], &["--forward"]];
    for (k, strand) in [("5", 0), ("31", 1), ("32", 0), ("45", 0), ("64", 1), ("140", 0)] {
        let common = [&["count", "-k", k, "-t", "3"], strands[strand], &[&input]].concat();
        let expected = table(&succeed(&common));
        assert!(!expected.is_empty());
        succeed(&[&common[..], &["--format", "binary", "-o", &merkat]].concat());
        let histogram = succeed(&["histogram", &merkat]).stdout;

        // From merkat to KMC, to KFF, and back; then the other way round,
        // within a limit on memory, which leaves no temporary files. (Sorting
        // on disk takes more k-mers than these: the unit tests set a smaller
        // limit.)
        succeed(&["convert", &merkat, "-o", &kmc, "--to", "kmc", "-t", "2"]);
        succeed(&["convert", &format!("{kmc}.kmc_suf"), "-o", &kff]);
        assert_eq!(held(&kff, "merkat"), expected, "k={k}");
        assert_eq!(succeed(&["histogram", &back]).stdout, histogram, "k={k}");
        let disk = ["-m", "64M", "--temp-dir", scratch];
        succeed(&[&["convert", &merkat, "-o", &kff][..], &disk].concat());
        succeed(&[&["convert", &kff, "-o", &kmc, "--to", "kmc"][..], &disk].concat());
        assert_eq!(held(&kmc, "merkat"), expected, "k={k} on disk");
        assert_eq!(fs::read_dir(scratch).unwrap().count(), 0);

        // Counted straight into either, in memory and, where it can be, on
        // disk.
        let mut ways = vec![common.clone()];
        if k.parse::<usize>().unwrap() <= 32 {
            ways.push([&common[..], &disk].concat());
        }
        for way in ways {
            succeed(&[&way[..], &["--format", "kmc", "-o", &kmc]].concat());
            assert_eq!(held(&kmc, "merkat"), expected, "{way:?} to KMC");
            succeed(&[&way[..], &["--format", "kff", "-o", &kff]].concat());
            assert_eq!(held(&kff, "merkat"), expected, "{way:?} to KFF");
        }

        // Filtered: a merkat database keeps the histogram of all it was
        // given.
        let mut repeated = expected.clone();
        repeated.retain(|_, count| (2..=5).contains(count));
        let filter = ["--min-count", "2", "--max-count", "5"];
        for to in [&format!("{kmc}.kmc_pre"), &kff] {
            succeed(&[&["convert", &merkat, "-o", to][..], &filter].concat());
            assert_eq!(held(to, "merkat"), repeated, "k={k} filtered to {to}");
        }
        succeed(&["convert", &merkat, "-o", &kff]);
        succeed(&[&["convert", &kff, "-o", &back][..], &filter].concat());
        assert_eq!(table(&succeed(&["dump", &back])), repeated, "k={k} filtered");
        assert_eq!(succeed(&["histogram", &back, "--all"]).stdout, histogram, "k={k}");
    }
}

#[test]
fn conversions_say_what_is_wrong() {
    let temp = TempDir::new();
    let merkat = temp.file("c.merkat", b"");
    let fasta = temp.file("r.fa", b">a\nACGTACGTTTGACCATTGACGGA\n");
    succeed(&["count", "-k", "5", &fasta, "--format", "binary", "-o", &merkat]);
    let path = |name| temp.path(name);
    let (kmc, kff) = (path("c"), path("c.kff"));
    succeed(&["convert", &merkat, "-o", &kmc, "--to", "kmc"]);
    succeed(&["convert", &merkat, "-o", &kff]);
    let long = temp.file("long.fa", &[b">a\n".as_slice(), &[b'A'; 300], b"\n"].concat());
    let missing = path("missing.merkat");
    let (prefixes, suffixes) = (format!("{kmc}.kmc_pre"), format!("{kmc}.kmc_suf"));
    for (args, message) in [
        (vec!["convert", &merkat, "-o", &path("x")], "say what to convert to with --to"),
        (vec!["convert", &merkat, "-o", &path("x.merkat")], "of that format already"),
        (vec!["convert", &prefixes, "-o", &suffixes], "of that format already"),
        (vec!["convert", &kmc, "-o", &prefixes, "--to", "kff"], "output must not be an input"),
        (vec!["convert", &kff, "-o", &kff, "--to", "merkat"], "output must not be an input"),
        (vec!["convert", &merkat, "-o", "-", "--to", "kmc"], "a KMC database is two files"),
        (vec!["convert", "-", "-o", &kff], "only a file can be converted"),
        (vec!["convert", &missing, "-o", &kff], "missing.merkat"),
        (vec!["convert", &fasta, "-o", &kff], "not a merkat database, KMC database or KFF"),
        (vec!["count", "-k", "5", &fasta, "--format", "kmc"], "a KMC database is two files"),
        (vec!["count", "-k", "5", &fasta, "--format", "kmc", "--sorted", "-o", &kmc], "leave out --sorted"),
        (vec!["count", "-k", "5", &fasta, "--format", "kff", "--sorted", "-o", &kff], "leave out --sorted"),
        (vec!["count", "-k", "257", &long, "--format", "kmc", "-o", &path("l")], "up to 256 bases"),
    ] {
        let failed = run(&args, b"");
        let stderr = String::from_utf8_lossy(&failed.stderr);
        assert!(!failed.status.success() && stderr.contains(message), "{args:?}: {stderr}");
    }
    // Nothing was written in place of what was refused.
    let mut left: Vec<String> = fs::read_dir(&temp.0)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    left.sort();
    assert_eq!(left, ["c.kff", "c.kmc_pre", "c.kmc_suf", "c.merkat", "long.fa", "r.fa"]);
    // A damaged KMC database or KFF file.
    let bytes = fs::read(&suffixes).unwrap();
    fs::write(&suffixes, &bytes[..bytes.len() - 3]).unwrap();
    let failed = run(&["convert", &kmc, "-o", &path("y.merkat")], b"");
    assert!(!failed.status.success(), "{}", String::from_utf8_lossy(&failed.stderr));
    let bytes = fs::read(&kff).unwrap();
    fs::write(&kff, &bytes[..bytes.len() / 2]).unwrap();
    let failed = run(&["convert", &kff, "-o", &path("y.merkat")], b"");
    assert!(!failed.status.success(), "{}", String::from_utf8_lossy(&failed.stderr));
}

#[test]
fn matrix_has_a_column_of_counts_for_each_database() {
    let temp = TempDir::new();
    let fasta = [
        b">a\nACGTACGTTTGACCATTGACGGA\n>b\nAAAAAAAAAACGTACG\n".as_slice(),
        b">c\nCGTACGTTTGACCATTCCCCCCAAAA\n",
        b">d\nTTTTTTTTGGGGACGTAC\n",
    ];
    let mut databases = Vec::new();
    let mut tables = Vec::new();
    for (index, input) in fasta.iter().enumerate() {
        let path = temp.file(&format!("s{index}.merkat"), b"");
        let counted = run(&["count", "-k", "5", "--format", "binary", "-o", &path], input);
        assert!(counted.status.success());
        tables.push(table(&succeed(&["dump", &path])));
        databases.push(path);
    }
    let named = format!("x={}", databases[2]);
    let matrix = |extra: &[&str]| {
        let mut args = vec!["matrix", &databases[0], &databases[1], &named, "-o", "-"];
        args.extend(extra);
        let text = String::from_utf8(succeed(&args).stdout).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("kmer\ts0\ts1\tx"));
        let rows: BTreeMap<String, Vec<u64>> = lines
            .map(|line| {
                let mut cells = line.split('\t');
                let kmer = cells.next().unwrap().to_owned();
                (kmer, cells.map(|cell| cell.parse().unwrap()).collect())
            })
            .collect();
        assert_eq!(rows.len(), text.lines().count() - 1, "a k-mer is in one row");
        rows
    };
    let mut every: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for (sample, table) in tables.iter().enumerate() {
        for (kmer, &count) in table {
            every.entry(kmer.clone()).or_insert_with(|| vec![0; 3])[sample] = count;
        }
    }
    assert_eq!(matrix(&[]), every);
    assert_eq!(matrix(&["-t", "1"]), every);
    let mut shared = every.clone();
    shared.retain(|_, cells| cells.iter().filter(|&&cell| cell > 0).count() >= 2);
    assert!(!shared.is_empty() && shared.len() < every.len());
    assert_eq!(matrix(&["--min-samples", "2"]), shared);
    let mut presence = every.clone();
    presence.values_mut().flatten().for_each(|cell| *cell = u64::from(*cell >= 2));
    presence.retain(|_, cells| cells.contains(&1));
    assert_eq!(matrix(&["--min-count", "2", "--presence"]), presence);

    // The same in NumPy's format: the bases of a k-mer, or its key, and three
    // counts of a byte each.
    let npy = temp.path("m.npy");
    for (extra, kmer, width) in [(None, "'|S5'", 5), (Some("--packed"), "'<u8'", 8)] {
        let mut args = vec!["matrix", &databases[0], &databases[1], &named, "-o", &npy];
        args.extend(extra);
        succeed(&args);
        let bytes = fs::read(&npy).unwrap();
        assert_eq!(&bytes[..8], b"\x93NUMPY\x01\x00");
        let length = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
        let header = std::str::from_utf8(&bytes[10..10 + length]).unwrap();
        let descr = format!("{{'descr': [('kmer', {kmer}), ('counts', '|u1', (3,))], 'fortran_order': False, ");
        assert!(header.starts_with(&descr), "{header}");
        assert!(header.contains(&format!("'shape': ({},)", every.len())), "{header}");
        let rows: Vec<&[u8]> = bytes[10 + length..].chunks(width + 3).collect();
        assert_eq!(rows.len(), every.len());
        assert!(rows.iter().all(|row| row.len() == width + 3));
        if extra.is_none() {
            let read: BTreeMap<String, Vec<u64>> = (rows.iter())
                .map(|row| {
                    let kmer = String::from_utf8(row[..5].to_vec()).unwrap();
                    (kmer, row[5..].iter().map(|&cell| u64::from(cell)).collect())
                })
                .collect();
            assert_eq!(read, every);
        }
        for sample in 0..3 {
            let sum: u64 = rows.iter().map(|row| u64::from(row[width + sample])).sum();
            assert_eq!(sum, tables[sample].values().sum::<u64>());
        }
    }

    let other = temp.file("other.merkat", b"");
    let counted = run(&["count", "-k", "6", "--format", "binary", "-o", &other], fasta[0]);
    assert!(counted.status.success());
    let (a, b) = (&databases[0], &databases[1]);
    let twice = format!("s0={b}");
    for (args, message) in [
        (vec!["matrix", a, &twice, "-o", "-"], "two samples are named 's0'"),
        (vec!["matrix", a, b, "-o", "-", "--min-samples", "2", "--max-samples", "1"], "less than"),
        (vec!["matrix", a, b, "-o", "-", "--format", "npy"], "not '-'"),
        (vec!["matrix", a, b, "-o", a], "output must not be an input file"),
        (vec!["matrix", a, &other, "-o", "-"], "'s0' has k = 5, but 'other' k = 6"),
        (vec!["matrix", a, &temp.path("none.merkat"), "-o", "-"], "none.merkat"),
    ] {
        let failed = run(&args, b"");
        let stderr = String::from_utf8_lossy(&failed.stderr);
        assert!(!failed.status.success() && stderr.contains(message), "{args:?}: {stderr}");
    }
}

/// The counts of a database, and of what is not in it, as it is looked up.
struct Counts {
    k: usize,
    table: BTreeMap<String, u64>,
}

impl Counts {
    fn of(kmer: &[u8], table: &BTreeMap<String, u64>) -> u64 {
        let reverse: Vec<u8> = kmer
            .iter()
            .rev()
            .map(|&base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let canonical = kmer.min(&reverse[..]);
        let valid = kmer.iter().all(|base| b"ACGT".contains(base));
        let key = std::str::from_utf8(canonical).unwrap();
        valid
            .then(|| table.get(key).copied())
            .flatten()
            .unwrap_or(0)
    }

    fn along(&self, sequence: &[u8]) -> Vec<u64> {
        let upper = sequence.to_ascii_uppercase();
        upper
            .windows(self.k)
            .map(|kmer| Self::of(kmer, &self.table))
            .collect()
    }
}

/// FASTQ reads of the genome of [`reads`] and of another, some lowercase and
/// some too short for a k-mer, named in order.
fn fastq_reads(number: usize, seed: u64) -> (Vec<u8>, Vec<(String, Vec<u8>)>) {
    let fasta = reads(1, 2999);
    let genome = &fasta[3..fasta.len() - 1];
    let mut state = seed;
    let mut random = move || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize
    };
    let mut text = Vec::new();
    let mut reads = Vec::new();
    for index in 0..number {
        let length = if index % 11 == 0 {
            random() % 25
        } else {
            60 + random() % 120
        };
        let start = random() % (genome.len() - length);
        let mut sequence: Vec<u8> = match index % 4 {
            0 => (0..length).map(|_| b"ACGT"[random() % 4]).collect(),
            _ => genome[start..start + length].to_vec(),
        };
        if index % 3 == 0 && length > 0 {
            sequence[random() % length] = b'N';
        }
        if index % 7 == 0 {
            sequence.make_ascii_lowercase();
        }
        let name = format!("r{seed}.{index}");
        text.extend_from_slice(format!("@{name} some description\n").as_bytes());
        text.extend_from_slice(&sequence);
        text.extend_from_slice(b"\n+\n");
        text.extend(std::iter::repeat_n(b'I', length));
        text.push(b'\n');
        reads.push((name, sequence));
    }
    (text, reads)
}

/// A database of the reads of [`reads`], and its counts.
fn read_database(temp: &TempDir, k: usize) -> (String, Counts) {
    let input = temp.file("genome.fa", &reads(300, 150));
    let database = temp.path("genome.merkat");
    let k_text = k.to_string();
    succeed(&[
        "count", "-k", &k_text, "--format", "binary", "-o", &database, &input,
    ]);
    let table = table(&succeed(&["count", "-k", &k_text, &input]));
    (database, Counts { k, table })
}

#[test]
fn profiles_have_the_counts_of_every_kmer_of_every_read() {
    let temp = TempDir::new();
    for k in [9, 31, 45] {
        let (database, counts) = read_database(&temp, k);
        let (text, reads) = fastq_reads(400, k as u64);
        let input = temp.file("reads.fq", &text);
        let mut expected = String::new();
        for (name, sequence) in &reads {
            expected += name;
            for count in counts.along(sequence) {
                expected += &format!("\t{count}");
            }
            expected += "\n";
        }
        for threads in ["1", "4"] {
            let output = succeed(&["profile", "-t", threads, &database, &input]);
            assert!(
                output.stdout == expected.as_bytes(),
                "k={k}, threads={threads}"
            );
        }
        // From stdin and compressed, into a compressed file, with a summary.
        let compressed = temp.path("profile.tsv.gz");
        let output = run(
            &["profile", &database, "-o", &compressed, "--progress"],
            &gzip(&text),
        );
        assert!(output.status.success() && output.stdout.is_empty());
        let mut found = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(&compressed).unwrap())
            .read_to_string(&mut found)
            .unwrap();
        assert!(found == expected, "k={k}");
        let summary = String::from_utf8(output.stderr).unwrap();
        assert!(
            summary.starts_with(&format!("{} reads, ", reads.len())),
            "{summary}"
        );
    }
}

#[test]
fn filters_keep_trim_and_mask_reads_by_their_kmers() {
    let temp = TempDir::new();
    let k = 25;
    let (database, counts) = read_database(&temp, k);
    let (text, reads) = fastq_reads(500, 3);
    let input = temp.file("reads.fq", &text);
    let record = |name: &str, sequence: &[u8]| {
        let mut text = format!("@{name} some description\n").into_bytes();
        text.extend_from_slice(sequence);
        text.extend_from_slice(b"\n+\n");
        text.extend(std::iter::repeat_n(b'I', sequence.len()));
        text.push(b'\n');
        text
    };
    let found = |sequence: &[u8], least: u64| -> Vec<bool> {
        counts
            .along(sequence)
            .into_iter()
            .map(|count| count >= least)
            .collect()
    };
    // Which reads are kept, by how many of their k-mers are found.
    let kept = |args: &[&str], keep: &dyn Fn(usize, usize) -> bool, least: u64| {
        let expected: Vec<u8> = reads
            .iter()
            .filter(|(_, sequence)| {
                let found = found(sequence, least);
                keep(found.iter().filter(|&&found| found).count(), found.len())
            })
            .flat_map(|(name, sequence)| record(name, sequence))
            .collect();
        let output = succeed(&[&["filter", &database, &input][..], args].concat());
        assert!(output.stdout == expected, "{args:?}");
    };
    kept(&[], &|hits, _| hits >= 1, 1);
    kept(&["--max-kmers", "0"], &|hits, _| hits == 0, 1);
    kept(
        &["--min-kmers", "0.5", "-t", "3"],
        &|hits, all| all > 0 && hits * 2 >= all,
        1,
    );
    kept(
        &["--min-kmers", "10", "--max-kmers", "40"],
        &|hits, _| (10..=40).contains(&hits),
        1,
    );
    kept(&["--min-count", "3"], &|hits, _| hits >= 1, 3);
    // Reads cut short at their first k-mer that is not found.
    let trimmed: Vec<u8> = reads
        .iter()
        .filter_map(|(name, sequence)| {
            let found = found(sequence, 1);
            match found.iter().position(|&found| !found) {
                None if !found.is_empty() => Some(record(name, sequence)),
                Some(first) if first > 0 => Some(record(name, &sequence[..first + k - 1])),
                _ => None,
            }
        })
        .flatten()
        .collect();
    assert!(succeed(&["filter", &database, &input, "--trim"]).stdout == trimmed);
    // Every base of a k-mer that is not found masked.
    let masked: Vec<u8> = reads
        .iter()
        .flat_map(|(name, sequence)| {
            let mut sequence = sequence.clone();
            for (at, found) in found(&sequence.clone(), 1).into_iter().enumerate() {
                if !found {
                    sequence[at..at + k].fill(b'N');
                }
            }
            record(name, &sequence)
        })
        .collect();
    let output = temp.path("masked.fq.gz");
    let mask = [
        "filter",
        &database,
        &input,
        "--mask",
        "-o",
        &output,
        "--progress",
    ];
    let summary = String::from_utf8(succeed(&mask).stderr).unwrap();
    assert!(
        summary.contains(&format!("{} reads written", reads.len())),
        "{summary}"
    );
    let mut found_text = Vec::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&output).unwrap())
        .read_to_end(&mut found_text)
        .unwrap();
    assert!(found_text == masked);
}

#[test]
fn filters_keep_pairs_together() {
    let temp = TempDir::new();
    let (database, counts) = read_database(&temp, 21);
    let (first_text, first) = fastq_reads(300, 5);
    let (second_text, second) = fastq_reads(300, 6);
    let inputs = [
        temp.file("r1.fq", &first_text),
        temp.file("r2.fq", &second_text),
    ];
    let hits = |sequence: &[u8]| {
        counts
            .along(sequence)
            .iter()
            .filter(|&&count| count > 0)
            .count()
    };
    let outputs = [temp.path("out1.fq"), temp.path("out2.fq")];
    let args = [
        "filter",
        &database,
        &inputs[0],
        &inputs[1],
        "-o",
        &outputs[0],
        "-p",
        &outputs[1],
    ];
    succeed(&args);
    let kept: Vec<usize> = (0..first.len())
        .filter(|&index| hits(&first[index].1) + hits(&second[index].1) > 0)
        .collect();
    assert!(kept.len() < first.len() && !kept.is_empty());
    for (output, (text, reads)) in outputs
        .iter()
        .zip([(&first_text, &first), (&second_text, &second)])
    {
        let expected: Vec<&str> = std::str::from_utf8(text)
            .unwrap()
            .split_inclusive('\n')
            .collect::<Vec<_>>()
            .chunks(4)
            .enumerate()
            .filter(|(index, _)| kept.contains(index))
            .flat_map(|(_, lines)| lines.iter().copied())
            .collect();
        assert_eq!(fs::read_to_string(output).unwrap(), expected.concat());
        assert_eq!(reads.len(), 300);
    }
    // Mistakes in pairs.
    let error = |args: &[&str]| {
        let output = run(args, b"");
        assert!(!output.status.success(), "{args:?}");
        String::from_utf8(output.stderr).unwrap()
    };
    let half = second_text
        .iter()
        .enumerate()
        .filter(|&(_, &byte)| byte == b'\n')
        .nth(4 * 150 - 1)
        .unwrap()
        .0;
    let shorter = temp.file("short.fq", &second_text[..=half]);
    let mut message = error(&[
        "filter",
        &database,
        &inputs[0],
        &shorter,
        "-o",
        &outputs[0],
        "-p",
        &outputs[1],
    ]);
    assert!(
        message.contains("short.fq") && message.contains("fewer reads than"),
        "{message}"
    );
    message = error(&[
        "filter",
        &database,
        &inputs[0],
        "-o",
        &outputs[0],
        "-p",
        &outputs[1],
    ]);
    assert!(message.contains("in pairs"), "{message}");
    let compressed = temp.path("out2.fq.gz");
    message = error(&[
        "filter",
        &database,
        &inputs[0],
        &inputs[1],
        "-o",
        &outputs[0],
        "-p",
        &compressed,
    ]);
    assert!(message.contains("'.gz'"), "{message}");
    message = error(&["filter", &database, &inputs[0], "--min-kmers", "1.5"]);
    assert!(message.contains("from 0.0 to 1.0"), "{message}");
    message = error(&["filter", &database, &inputs[0], "--trim", "--mask"]);
    assert!(message.contains("cannot be used with"), "{message}");
    message = error(&["filter", &database, &inputs[0], "-o", &inputs[0]]);
    assert!(fs::read(&inputs[0]).unwrap() == first_text, "{message}");
    message = error(&["profile", &inputs[0], &inputs[1]]);
    assert!(message.contains("expected a merkat database"), "{message}");
}
