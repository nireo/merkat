use std::io::{Read as _, Write as _};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use super::parse::{Block, Reader};
use super::*;
use crate::database::tests::{opened, random_sequence, reverse_complement};
use crate::{Counter, DiskCounter, StrandMode};

/// A directory of files, removed when it is dropped.
struct Directory(PathBuf);

impl Directory {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let name = format!(
            "merkat-reads-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        );
        let path = std::env::temp_dir().join(name);
        std::fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn file(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.0.join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A read: the rest of its header after its name, its bases, and its quality
/// scores if it is of FASTQ.
#[derive(Clone)]
struct Read {
    name: String,
    description: String,
    sequence: Vec<u8>,
    quality: Option<Vec<u8>>,
}

/// How reads are written.
#[derive(Clone, Copy)]
struct Style {
    wrap: Option<usize>,
    crlf: bool,
    /// Whether the last line has a line break.
    last: bool,
    /// Whether the line of a '+' repeats the header.
    named_plus: bool,
}

const STYLES: [Style; 4] = [
    Style {
        wrap: None,
        crlf: false,
        last: true,
        named_plus: false,
    },
    Style {
        wrap: Some(7),
        crlf: true,
        last: false,
        named_plus: true,
    },
    Style {
        wrap: None,
        crlf: true,
        last: true,
        named_plus: true,
    },
    Style {
        wrap: Some(60),
        crlf: false,
        last: false,
        named_plus: false,
    },
];

impl Read {
    fn header(&self) -> Vec<u8> {
        let marker = if self.quality.is_some() { "@" } else { ">" };
        format!("{marker}{}{}", self.name, self.description).into_bytes()
    }

    /// The bytes of the read, as it is written in that style.
    fn text(&self, style: Style, last: bool) -> Vec<u8> {
        let end: &[u8] = if style.crlf { b"\r\n" } else { b"\n" };
        let mut text = self.header();
        text.extend_from_slice(end);
        let lines = |bytes: &[u8], text: &mut Vec<u8>| {
            let width = style.wrap.unwrap_or(usize::MAX).min(bytes.len().max(1));
            if bytes.is_empty() {
                text.extend_from_slice(end);
            }
            for line in bytes.chunks(width) {
                text.extend_from_slice(line);
                text.extend_from_slice(end);
            }
        };
        lines(&self.sequence, &mut text);
        if let Some(quality) = &self.quality {
            text.push(b'+');
            if style.named_plus {
                text.extend_from_slice(self.name.as_bytes());
            }
            text.extend_from_slice(end);
            lines(quality, &mut text);
        }
        if last && !style.last {
            text.truncate(text.len() - end.len());
        }
        text
    }

    /// The read as it is written when it is not kept as it was.
    fn written(&self, sequence: &[u8]) -> Vec<u8> {
        let mut text = self.header();
        text.push(b'\n');
        text.extend_from_slice(sequence);
        text.push(b'\n');
        if let Some(quality) = &self.quality {
            text.extend_from_slice(b"+\n");
            text.extend_from_slice(&quality[..sequence.len()]);
            text.push(b'\n');
        }
        text
    }

    /// As it was read, with a line break at the end even if it is the last
    /// and the input had none.
    fn kept(&self, style: Style, last: bool) -> Vec<u8> {
        let mut text = self.text(style, last);
        if last && !style.last {
            text.push(b'\n');
        }
        text
    }
}

fn text(reads: &[Read], style: Style) -> Vec<u8> {
    let last = reads.len().saturating_sub(1);
    let texts = reads
        .iter()
        .enumerate()
        .map(|(index, read)| read.text(style, index == last));
    texts.flatten().collect()
}

/// The genome that the database is counted from.
fn genome() -> Vec<u8> {
    random_sequence(40_000, 3)
}

/// Reads of the genome and others, some with errors, some short, some with
/// other bases.
fn reads(count: usize, fastq: bool, seed: u64) -> Vec<Read> {
    let genome = genome();
    let other = random_sequence(40_000, seed + 100);
    (0..count)
        .map(|index| {
            let state = seed * 1_000_003 + index as u64 * 7_919;
            let length = match index % 13 {
                0 => (state % 20) as usize,
                1 => 30 + (state % 3) as usize,
                2 => 600 + (state % 400) as usize,
                _ => 80 + (state % 90) as usize,
            };
            let at = (state as usize / 13) % (40_000 - length);
            let mut sequence = match index % 5 {
                0 => other[at..at + length].to_vec(),
                1 => reverse_complement(&genome[at..at + length]),
                _ => genome[at..at + length].to_vec(),
            };
            if index % 3 == 0 && length > 50 {
                sequence[(state as usize / 7) % length] = b"ACGTN"[(state % 5) as usize];
            }
            if index % 17 == 0 {
                sequence.make_ascii_lowercase();
            }
            let quality = fastq.then(|| (0..length).map(|at| b'!' + (at % 40) as u8).collect());
            Read {
                name: format!("read{seed}.{index}"),
                description: if index % 2 == 0 {
                    format!(" sample {index}")
                } else {
                    String::new()
                },
                sequence,
                quality,
            }
        })
        .collect()
}

/// A database of the genome, counted in bins of minimizers as `count` does
/// if `minimizers`, else in bins of values, and a counter of it.
fn database(k: usize, minimizers: bool) -> (Database, Counter) {
    let genome = genome();
    let parts = [&genome[..], &genome[1_000..9_000], &genome[5_000..6_000]];
    let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
    let disk =
        DiskCounter::new(k, StrandMode::Canonical, 2, 1 << 30, &std::env::temp_dir()).unwrap();
    let mut input = disk.input();
    for part in parts {
        counter.add_record(part).unwrap();
        input.add_record(part).unwrap();
    }
    input.finish().unwrap();
    let mut bytes = Vec::new();
    if minimizers {
        disk.finish().unwrap().write_binary(&mut bytes).unwrap();
    } else {
        counter.write_binary(&mut bytes).unwrap();
    }
    (opened(&bytes).unwrap(), counter)
}

fn counts(counter: &Counter, sequence: &[u8]) -> Vec<u64> {
    sequence
        .windows(counter.k())
        .map(|kmer| counter.get(kmer))
        .collect()
}

fn gunzip(bytes: &[u8]) -> Vec<u8> {
    let mut text = Vec::new();
    flate2::read::MultiGzDecoder::new(bytes)
        .read_to_end(&mut text)
        .unwrap();
    text
}

#[test]
fn records_are_read_whole_from_any_block() {
    let directory = Directory::new();
    for fastq in [false, true] {
        let reads = reads(300, fastq, 1);
        for style in STYLES {
            let path = directory.file("reads", &text(&reads, style));
            for size in [1, 7, 100, 4096, 1 << 20] {
                let mut reader = Reader::open(&path, 2).unwrap();
                let mut read = 0;
                let mut block = Block::default();
                while !reader.is_done() {
                    block.clear();
                    let most = (size == 7).then_some(3);
                    reader.fill(&mut block, size, most).unwrap();
                    for record in &block.records {
                        let expected = &reads[read];
                        let last = read + 1 == reads.len();
                        assert_eq!(block.raw(record), expected.text(style, last), "{size}");
                        assert_eq!(block.header(record), expected.header());
                        assert_eq!(block.name(record), expected.name.as_bytes());
                        assert_eq!(block.sequence(record), expected.sequence);
                        let quality = record.quality.map(|quality| block.get(quality).to_vec());
                        assert_eq!(quality, expected.quality);
                        read += 1;
                    }
                    if let Some(most) = most {
                        assert!(block.records.len() == most || reader.is_done());
                    }
                }
                assert_eq!(read, reads.len());
            }
        }
    }
    let empty = directory.file("empty", b"");
    let mut block = Block::default();
    let mut reader = Reader::open(&empty, 1).unwrap();
    reader.fill(&mut block, 100, None).unwrap();
    assert!(block.records.is_empty() && reader.is_done());
}

#[test]
fn malformed_input_is_an_error_naming_its_line() {
    let directory = Directory::new();
    let cases: [(&[u8], &str); 9] = [
        (b"@a\nAC\n+\nII\nx\n", "line 5: expected a FASTQ '@' header"),
        (
            b"@a\nAC\n+\nI\n",
            "unexpected end of FASTQ: truncated quality scores",
        ),
        (
            b"@a\nAC\n+\nIII\n",
            "line 4: more quality scores than sequence bases",
        ),
        (
            b"@a\nAC\nGT",
            "unexpected end of FASTQ: missing '+' separator",
        ),
        (b"@a\nA C\n+\nIII\n", "line 2: invalid sequence byte"),
        (
            b"@a\nAC\n+\nI\tI\n",
            "line 4: quality scores must be printable ASCII",
        ),
        (
            b"@a\nAC\n+\nII\n@ \nAC\n+\nII\n",
            "line 5: missing record name",
        ),
        (b">a\nAC\n>b\nA1\n", "line 4: invalid sequence byte"),
        (
            b"ACGT\n",
            "line 1: expected a FASTA '>' or FASTQ '@' header",
        ),
    ];
    for (text, message) in cases {
        let path = directory.file("bad", text);
        let mut reader = Reader::open(&path, 1).unwrap();
        let mut block = Block::default();
        let mut error = None;
        while error.is_none() && !reader.is_done() {
            error = reader.fill(&mut block, 1, None).err();
        }
        let error = error.expect(message).to_string();
        assert!(error.contains(message) && error.contains("bad"), "{error}");
    }
}

#[test]
fn profiles_are_the_counts_along_every_read() {
    let directory = Directory::new();
    for (k, minimizers) in [(11, true), (31, true), (31, false), (33, true), (33, false)] {
        let (database, counter) = database(k, minimizers);
        let reads: Vec<Read> = [reads(500, true, 2), reads(70, false, 3)].concat();
        let inputs = [
            directory.file("a.fq", &text(&reads[..500], STYLES[1])),
            directory.file("b.fa", &text(&reads[500..], STYLES[3])),
        ];
        let mut expected = Vec::new();
        for read in &reads {
            expected.extend_from_slice(read.name.as_bytes());
            for count in counts(&counter, &read.sequence) {
                expected.extend_from_slice(format!("\t{count}").as_bytes());
            }
            expected.push(b'\n');
        }
        for (threads, gzip) in [(1, None), (4, None), (3, Some(1))] {
            let mut output = Vec::new();
            let profile = Profile::new(&database).threads(threads).gzip(gzip);
            let summary = profile.write_tsv(&inputs, &mut output).unwrap();
            if gzip.is_some() {
                output = gunzip(&output);
            }
            assert!(output == expected, "k={k}, threads={threads}");
            assert_eq!(summary.reads, reads.len() as u64);
            let kmers = reads.iter().map(|read| counts(&counter, &read.sequence));
            let found: u64 = kmers.flatten().filter(|&count| count > 0).count() as u64;
            assert_eq!(summary.found, found);
        }
    }
}

/// What a filter is expected to write of reads, one at a time or in pairs.
fn filtered(
    counter: &Counter,
    found: CountFilter,
    action: Action,
    reads: &[&[Read]],
    style: Style,
) -> ([Vec<u8>; 2], u64) {
    let k = counter.k();
    let is_found =
        |count: u64| count >= found.min_count && found.max_count.is_none_or(|most| count <= most);
    let mut outputs = [Vec::new(), Vec::new()];
    let mut count = 0;
    for index in 0..reads[0].len() {
        let mates: Vec<&Read> = reads.iter().map(|reads| &reads[index]).collect();
        let last = index + 1 == reads[0].len();
        let found: Vec<Vec<bool>> = mates
            .iter()
            .map(|read| {
                counts(counter, &read.sequence)
                    .into_iter()
                    .map(is_found)
                    .collect()
            })
            .collect();
        let written: Option<Vec<Vec<u8>>> = match action {
            Action::Keep { min, max } => {
                let kmers: usize = found.iter().map(Vec::len).sum();
                let hits = found.iter().flatten().filter(|&&found| found).count();
                let share = if kmers == 0 {
                    0.0
                } else {
                    hits as f64 / kmers as f64
                };
                let least = match min {
                    Limit::Kmers(least) => hits as u64 >= least,
                    Limit::Share(least) => share >= least,
                };
                let most = match max {
                    Limit::Kmers(most) => hits as u64 <= most,
                    Limit::Share(most) => share <= most,
                };
                (least && most).then(|| mates.iter().map(|read| read.kept(style, last)).collect())
            }
            Action::Trim => {
                let mut written = Vec::new();
                for (read, found) in mates.iter().zip(&found) {
                    match found.iter().position(|&found| !found) {
                        _ if found.is_empty() => {}
                        Some(0) => {}
                        None => written.push(read.kept(style, last)),
                        Some(first) => written.push(read.written(&read.sequence[..first + k - 1])),
                    }
                }
                (written.len() == mates.len()).then_some(written)
            }
            Action::Mask => {
                let written = mates.iter().zip(&found).map(|(read, found)| {
                    if found.iter().all(|&found| found) {
                        return read.kept(style, last);
                    }
                    let mut sequence = read.sequence.clone();
                    for (at, &found) in found.iter().enumerate() {
                        if !found {
                            sequence[at..at + k].fill(b'N');
                        }
                    }
                    read.written(&sequence)
                });
                Some(written.collect())
            }
        };
        for (output, text) in outputs.iter_mut().zip(written.into_iter().flatten()) {
            output.extend_from_slice(&text);
            count += 1;
        }
    }
    (outputs, count)
}

const ACTIONS: [Action; 7] = [
    Action::Keep {
        min: Limit::Kmers(1),
        max: Limit::Share(1.0),
    },
    Action::Keep {
        min: Limit::Kmers(0),
        max: Limit::Kmers(0),
    },
    Action::Keep {
        min: Limit::Share(0.5),
        max: Limit::Share(0.9),
    },
    Action::Keep {
        min: Limit::Kmers(20),
        max: Limit::Kmers(500),
    },
    Action::Keep {
        min: Limit::Share(0.0),
        max: Limit::Share(0.3),
    },
    Action::Trim,
    Action::Mask,
];

#[test]
fn reads_are_kept_trimmed_or_masked_as_their_kmers_say() {
    let directory = Directory::new();
    for (k, fastq, style) in [
        (15, true, STYLES[0]),
        (31, true, STYLES[1]),
        (40, false, STYLES[2]),
    ] {
        let (database, counter) = database(k, true);
        {
            let reads = reads(900, fastq, 4);
            let input = directory.file("reads", &text(&reads, style));
            for found in [
                CountFilter::default(),
                CountFilter::at_least(2),
                CountFilter::between(1, 1),
            ] {
                for action in ACTIONS {
                    let ([expected, _], written) =
                        filtered(&counter, found, action, &[&reads], style);
                    for threads in [1, 4] {
                        let filter = Filter::new(&database)
                            .threads(threads)
                            .found(found)
                            .action(action);
                        let mut output = Vec::new();
                        let summary = filter.write(&[&input], &mut output).unwrap();
                        let shown = format!("k={k}, {action:?}, {found:?}, threads={threads}");
                        assert!(output == expected, "{shown}");
                        assert_eq!(summary.reads, reads.len() as u64);
                        assert_eq!(summary.written, written, "{shown}");
                    }
                }
            }
        }
    }
}

#[test]
fn pairs_are_kept_or_left_out_together() {
    let directory = Directory::new();
    let (database, counter) = database(25, true);
    let (first, second) = (reads(700, true, 5), reads(700, true, 6));
    let style = STYLES[0];
    let inputs = [
        (
            directory.file("1a", &text(&first[..300], style)),
            directory.file("2a", &text(&second[..300], style)),
        ),
        (
            directory.file("1b", &text(&first[300..], style)),
            directory.file("2b", &text(&second[300..], style)),
        ),
    ];
    for action in ACTIONS {
        let (expected, _) = filtered(
            &counter,
            CountFilter::default(),
            action,
            &[&first, &second],
            style,
        );
        for threads in [1, 3] {
            for gzip in [None, Some(4)] {
                let filter = Filter::new(&database)
                    .threads(threads)
                    .action(action)
                    .gzip(gzip);
                let mut outputs = (Vec::new(), Vec::new());
                filter
                    .write_pairs(&inputs, &mut outputs.0, &mut outputs.1)
                    .unwrap();
                if gzip.is_some() {
                    outputs = (gunzip(&outputs.0), gunzip(&outputs.1));
                }
                assert!(outputs.0 == expected[0], "{action:?}, threads={threads}");
                assert!(outputs.1 == expected[1], "{action:?}, threads={threads}");
            }
        }
    }
    // Pairs of files must have as many reads as each other.
    let fewer = directory.file("fewer", &text(&second[..299], style));
    let more = directory.file("more", &text(&second[..301], style));
    let filter = Filter::new(&database);
    for (path, than) in [(&fewer, "fewer"), (&more, "more")] {
        let inputs = [(&inputs[0].0, path)];
        let error = filter
            .write_pairs(&inputs, Vec::new(), Vec::new())
            .unwrap_err();
        assert!(
            error
                .to_string()
                .contains(&format!("has {than} reads than")),
            "{error}"
        );
    }
}

#[test]
fn compressed_reads_are_read_as_they_are() {
    let directory = Directory::new();
    let (database, _) = database(21, false);
    let reads = reads(3_000, true, 7);
    let text = text(&reads, STYLES[0]);
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(1));
    encoder.write_all(&text).unwrap();
    let plain = directory.file("reads.fq", &text);
    let compressed = directory.file("reads.fq.gz", &encoder.finish().unwrap());
    let profile = Profile::new(&database).threads(2);
    let (mut expected, mut found) = (Vec::new(), Vec::new());
    profile.write_tsv(&[plain], &mut expected).unwrap();
    profile.write_tsv(&[compressed], &mut found).unwrap();
    assert!(!expected.is_empty() && found == expected);
}
