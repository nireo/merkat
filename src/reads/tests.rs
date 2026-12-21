use std::io::Read as _;

use super::parse::{Block, Reader};
use super::*;
use crate::testing::{TempDir, counted, database_of, opened, random_sequence, reverse_complement};
use crate::{Counter, StrandMode};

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
    Style { wrap: None, crlf: false, last: true, named_plus: false },
    Style { wrap: Some(7), crlf: true, last: false, named_plus: true },
    Style { wrap: None, crlf: true, last: true, named_plus: true },
    Style { wrap: Some(60), crlf: false, last: false, named_plus: false },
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
    let memory = minimizers.then_some(1 << 30);
    let bytes = database_of(parts, k, StrandMode::Canonical, memory);
    let counter = counted(parts, k, StrandMode::Canonical);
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
    let directory = TempDir::new();
    for fastq in [false, true] {
        let reads = reads(300, fastq, 1);
        for style in STYLES {
            let path = directory.file("reads", &text(&reads, style));
            for size in [1, 7, 4096] {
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
    let directory = TempDir::new();
    let cases: [(&[u8], &str); 9] = [
        (b"@a\nAC\n+\nII\nx\n", "line 5: expected a FASTQ '@' header"),
        (b"@a\nAC\n+\nI\n", "unexpected end of FASTQ: truncated quality scores"),
        (b"@a\nAC\n+\nIII\n", "line 4: more quality scores than sequence bases"),
        (b"@a\nAC\nGT", "unexpected end of FASTQ: missing '+' separator"),
        (b"@a\nA C\n+\nIII\n", "line 2: invalid sequence byte"),
        (b"@a\nAC\n+\nI\tI\n", "line 4: quality scores must be printable ASCII"),
        (b"@a\nAC\n+\nII\n@ \nAC\n+\nII\n", "line 5: missing record name"),
        (b">a\nAC\n>b\nA1\n", "line 4: invalid sequence byte"),
        (b"ACGT\n", "line 1: expected a FASTA '>' or FASTQ '@' header, BAM or CRAM"),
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
    let directory = TempDir::new();
    for (k, minimizers) in [(31, true), (33, false)] {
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
        for (threads, gzip) in [(4, None), (3, Some(1))] {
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

#[test]
fn shares_of_exactly_a_limit_are_within_it() {
    for (percent, kmers) in (1..=100).flat_map(|percent| [100, 200, 700].map(|kmers| (percent, kmers))) {
        let limit = Limit::Share(format!("{}", percent as f64 / 100.0).parse().unwrap());
        let found = percent * kmers / 100;
        assert!(limit.at_least(found, kmers) && limit.at_most(found, kmers), "{percent}% of {kmers}");
        assert!(!limit.at_least(found - 1, kmers) && !limit.at_most(found + 1, kmers), "{percent}% of {kmers}");
    }
    assert!(Limit::Share(0.0).at_least(0, 0) && !Limit::Share(0.1).at_least(0, 0));
    assert!(Limit::Share(0.0).at_most(0, 0));
}

const ACTIONS: [Action; 5] = [
    Action::Keep { min: Limit::Kmers(1), max: Limit::Share(1.0) },
    Action::Keep { min: Limit::Kmers(0), max: Limit::Kmers(0) },
    Action::Keep { min: Limit::Share(0.5), max: Limit::Kmers(500) },
    Action::Trim,
    Action::Mask,
];

#[test]
fn reads_are_kept_trimmed_or_masked_as_their_kmers_say() {
    let directory = TempDir::new();
    let (database, counter) = database(25, true);
    let (first, second) = (reads(700, true, 5), reads(700, true, 6));
    let style = STYLES[1];
    let input = directory.file("reads", &text(&first, style));
    // Pairs, in two pairs of files.
    let inputs = [
        (directory.file("1a", &text(&first[..300], STYLES[0])), directory.file("2a", &text(&second[..300], STYLES[0]))),
        (directory.file("1b", &text(&first[300..], STYLES[0])), directory.file("2b", &text(&second[300..], STYLES[0]))),
    ];
    for action in ACTIONS {
        for found in [CountFilter::default(), CountFilter::at_least(2)] {
            let ([expected, _], written) = filtered(&counter, found, action, &[&first], style);
            let filter = Filter::new(&database).threads(3).found(found).action(action);
            let mut output = Vec::new();
            let summary = filter.write(&[&input], &mut output).unwrap();
            assert!(output == expected, "{action:?}, {found:?}");
            assert_eq!((summary.reads, summary.written), (first.len() as u64, written));
        }
        let (expected, _) = filtered(&counter, CountFilter::default(), action, &[&first, &second], STYLES[0]);
        let filter = Filter::new(&database).threads(3).action(action).gzip(Some(4));
        let mut outputs = (Vec::new(), Vec::new());
        filter.write_pairs(&inputs, &mut outputs.0, &mut outputs.1).unwrap();
        assert!(gunzip(&outputs.0) == expected[0] && gunzip(&outputs.1) == expected[1], "{action:?}");
    }
    // Nothing is written as gzip that holds nothing.
    let none = Action::Keep { min: Limit::Kmers(u64::MAX), max: Limit::Share(1.0) };
    let filter = Filter::new(&database).action(none).gzip(Some(4));
    let mut outputs = (Vec::new(), Vec::new());
    filter.write_pairs(&inputs, &mut outputs.0, &mut outputs.1).unwrap();
    assert!(!outputs.0.is_empty() && gunzip(&outputs.0).is_empty() && gunzip(&outputs.1).is_empty());
    // Pairs of files must have as many reads as each other.
    let fewer = directory.file("fewer", &text(&second[..299], STYLES[0]));
    let more = directory.file("more", &text(&second[..301], STYLES[0]));
    for (path, than) in [(&fewer, "fewer"), (&more, "more")] {
        let error = Filter::new(&database).write_pairs(&[(&inputs[0].0, path)], Vec::new(), Vec::new()).unwrap_err();
        assert!(error.to_string().contains(&format!("has {than} reads than")), "{error}");
    }
}
