//! Reading one uncompressed FASTA or FASTQ file on the threads that count it.
//!
//! A single thread that reads and parses a file feeds only so many others: on
//! a server with many slow cores, hardly eight. So the threads that count take
//! parts of the file in turn, each of which is read, parsed and counted by the
//! same thread, without a copy of its sequence for another.
//!
//! A part is any range of bytes, and where it starts in a record only those
//! before it can say. Threads do not wait for that to parse: in FASTQ they look
//! for the first record that starts in the part, and in FASTA parse the rest of
//! a line as sequence. Then they take turns in the order of the file, when what
//! comes before is known, to check that they were right, which takes next to no
//! time, and count only then. So nothing is counted on a guess.
//!
//! What a part has that the quick parser of [`crate::input`] does not take, such
//! as wrapped FASTQ, a record that is cut short or any error, ends that: the
//! parser of streams goes on from there ([`End`]), with the line number that it
//! would have had. It also has the last word at the end of every file.

use std::fs::File;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::time::Duration;

use crate::input::{Newlines, split_fastq_record, valid_sequence, without_cr};
use crate::lock;
use crate::pargz::read_full_at;

/// Bytes of the file in a part: about as many bases in FASTA and FASTQ as a
/// batch has (see `crate::parallel`).
const FASTA_PART: u64 = if cfg!(test) { 61 } else { 1 << 20 };
const FASTQ_PART: u64 = if cfg!(test) { 97 } else { 2 << 20 };
/// Parts of a file that is small are smaller, so that all threads get some.
const SMALLEST_PART: u64 = if cfg!(test) { 61 } else { 256 << 10 };
/// Bytes read after a part of FASTQ at first, for its last record, and at most.
const MARGIN: usize = if cfg!(test) { 8 } else { 4 << 10 };
const MOST_MARGIN: usize = if cfg!(test) { 1 << 10 } else { 64 << 20 };

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Format {
    Fasta,
    Fastq,
}

/// Where in a line of FASTA a part ends.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Line {
    #[default]
    Start,
    /// In a header, which has had a name already or not.
    Header {
        named: bool,
    },
    Sequence,
}

/// How far the file is parsed for certain, and what the parser of what follows
/// must know.
#[derive(Debug, Default)]
pub(crate) struct End {
    pub(crate) offset: u64,
    pub(crate) line: Line,
    /// Lines that ended before `offset`.
    pub(crate) lines: u64,
    /// The last bases of the record that goes on there, k - 1 at most.
    pub(crate) bases_before: Vec<u8>,
    pub(crate) records: u64,
    pub(crate) bases: u64,
}

#[derive(Default)]
struct Turns {
    /// The part whose turn it is.
    next: usize,
    /// No part after `end` is to be counted.
    ended: bool,
    /// A part was dropped without being parsed, because a thread failed.
    lost: bool,
    end: End,
}

/// A file that threads read in parts.
pub(crate) struct Plain {
    file: File,
    length: u64,
    part: u64,
    format: Format,
    k: usize,
    /// Parts that a thread has started with.
    started: AtomicUsize,
    turns: Mutex<Turns>,
    changed: Condvar,
}

impl Plain {
    /// `file` starts with a header of `format`, and is read by `threads` threads.
    pub(crate) fn new(file: File, length: u64, format: Format, k: usize, threads: usize) -> Self {
        let most = match format {
            Format::Fasta => FASTA_PART,
            Format::Fastq => FASTQ_PART,
        };
        let even = length / (8 * threads as u64).max(1);
        Self {
            file,
            length,
            part: even.clamp(SMALLEST_PART, most),
            format,
            k,
            started: AtomicUsize::new(0),
            turns: Mutex::default(),
            changed: Condvar::new(),
        }
    }

    /// As many as there are parts, for threads to parse all of them.
    pub(crate) fn parts(self: &Arc<Self>) -> impl Iterator<Item = Part> + use<> {
        let plain = Arc::clone(self);
        let parts = usize::try_from(self.length.div_ceil(self.part)).unwrap_or(usize::MAX);
        (0..parts).map(move |_| Part {
            plain: Arc::clone(&plain),
            parsed: false,
        })
    }

    /// Records and bases of the parts that are parsed, or `None` if none of the
    /// rest will be.
    pub(crate) fn progress(&self) -> Option<(u64, u64)> {
        let turns = lock(&self.turns);
        (!turns.ended).then_some((turns.end.records, turns.end.bases))
    }

    /// Wait a moment for the part before `parts`; whether it is parsed, or never
    /// will be.
    pub(crate) fn wait(&self, parts: usize) -> bool {
        let turns = lock(&self.turns);
        let done = |turns: &Turns| turns.ended || turns.next >= parts;
        if done(&turns) {
            return true;
        }
        let waited = self.changed.wait_timeout(turns, Duration::from_millis(50));
        done(&waited.unwrap_or_else(PoisonError::into_inner).0)
    }

    /// Count no more parts. The file and how far it was parsed, or `None` if
    /// a thread failed.
    pub(crate) fn finish(&self) -> Option<(&File, End)> {
        let mut turns = lock(&self.turns);
        turns.ended = true;
        self.changed.notify_all();
        (!turns.lost).then(|| (&self.file, std::mem::take(&mut turns.end)))
    }

    /// Wait until the parts before `index` are parsed, unless no more are.
    fn turn(&self, index: usize) -> Option<MutexGuard<'_, Turns>> {
        let mut turns = lock(&self.turns);
        while !turns.ended && turns.next != index {
            turns = self
                .changed
                .wait(turns)
                .unwrap_or_else(PoisonError::into_inner);
        }
        (!turns.ended).then_some(turns)
    }
}

/// What a thread parses parts with, one after the other.
#[derive(Default)]
pub(crate) struct Parser {
    bytes: Vec<u8>,
    /// The sequences of records in `bytes`.
    sequences: Vec<(usize, usize)>,
    /// The k-mers that start before the part and end in it, as a record.
    across: Vec<u8>,
    newlines: Vec<usize>,
}

/// The next bytes of a [`Plain`] file, whichever they are once a thread starts
/// with them: those before them are then being parsed already, so that the wait
/// for them is short. If one is dropped before it is parsed, no more are.
pub(crate) struct Part {
    plain: Arc<Plain>,
    parsed: bool,
}

impl Part {
    /// Read and parse the part. The sequences to count, or `None` if it has none
    /// because the stream of input ends before it.
    pub(crate) fn parse(
        mut self,
        parser: &mut Parser,
    ) -> Option<impl Iterator<Item = &[u8]> + use<'_>> {
        parser.sequences.clear();
        parser.across.clear();
        if self.plain.progress().is_none() {
            self.parsed = true;
            return None;
        }
        let index = self.plain.started.fetch_add(1, Ordering::Relaxed);
        let start = index as u64 * self.plain.part;
        let end = (start + self.plain.part).min(self.plain.length);
        let taken = match self.plain.format {
            Format::Fasta => {
                let parsed = parser.fasta(&self.plain, start, end);
                self.take_turn(index, |turn, k| parser.join_fasta(parsed, turn, k, end))
            }
            Format::Fastq => {
                let parsed = parser.fastq(&self.plain, start, end);
                self.take_turn(index, |turn, _| parsed.follow(turn, end))
            }
        };
        taken.then(|| {
            let sequences = parser
                .sequences
                .iter()
                .map(|&(start, end)| &parser.bytes[start..end]);
            std::iter::once(&parser.across[..]).chain(sequences)
        })
    }

    /// Have `follow` move the end of what is parsed to after this part, or as far
    /// as it can, when all before it is. It says what there is to count, and
    /// whether the next part can go on.
    fn take_turn(&mut self, index: usize, follow: impl FnOnce(&mut End, usize) -> Taken) -> bool {
        let Some(mut turns) = self.plain.turn(index) else {
            self.parsed = true;
            return false;
        };
        let taken = follow(&mut turns.end, self.plain.k);
        turns.next += 1;
        turns.ended = taken.last;
        self.parsed = true;
        drop(turns);
        self.plain.changed.notify_all();
        taken.counts
    }
}

impl Drop for Part {
    fn drop(&mut self) {
        if !self.parsed {
            let mut turns = lock(&self.plain.turns);
            (turns.ended, turns.lost) = (true, true);
            self.plain.changed.notify_all();
        }
    }
}

/// What became of a part.
struct Taken {
    /// Whether its sequences are to be counted.
    counts: bool,
    /// Whether the parser of streams goes on from here.
    last: bool,
}

/// The records that start in a part of FASTQ.
struct Fastq {
    /// Where the first one starts, if one was found.
    start: Option<u64>,
    /// Where the last one ends.
    end: u64,
    records: u64,
    bases: u64,
    /// What comes next is not a record that is easily parsed.
    last: bool,
}

impl Fastq {
    fn follow(self, before: &mut End, end: u64) -> Taken {
        if before.offset >= end {
            // All in a record that starts before the part, if it has one. What
            // looked like a record in it was none.
            return Taken {
                counts: false,
                last: false,
            };
        }
        if self.start != Some(before.offset) {
            return Taken {
                counts: false,
                last: true,
            };
        }
        before.offset = self.end;
        before.lines += 4 * self.records;
        before.records += self.records;
        before.bases += self.bases;
        Taken {
            counts: true,
            last: self.last,
        }
    }
}

/// The lines of a part of FASTA.
#[derive(Default)]
struct Fasta {
    /// The rest of a line that starts before the part, which is the start of the
    /// first of the sequences.
    rest: Option<Rest>,
    /// Where in a line it ends.
    line: Line,
    /// Newlines and headers.
    lines: u64,
    records: u64,
    /// There is something wrong with it.
    invalid: bool,
}

struct Rest {
    length: usize,
    /// Whether it could be of a sequence, and whether a header has its name in it.
    sequence: bool,
    named: bool,
    /// Whether the line ends in the part.
    ends: bool,
}

impl Parser {
    /// Read the bytes of the file from `start` to `end`, and say whether all of
    /// them are there. Those up to `kept` of the buffer already are.
    fn read(&mut self, file: &File, start: u64, end: u64, kept: usize) -> bool {
        let length = (end - start) as usize;
        if self.bytes.len() < length {
            self.bytes.resize(length, 0);
        }
        let rest = &mut self.bytes[kept..length];
        read_full_at(file, rest, start + kept as u64).is_ok_and(|read| read == rest.len())
    }

    fn fastq(&mut self, plain: &Plain, start: u64, end: u64) -> Fastq {
        let mut parsed = Fastq {
            start: None,
            end: start,
            records: 0,
            bases: 0,
            last: true,
        };
        // The byte before says whether a line starts with the part.
        let base = start.saturating_sub(1);
        let limit = (end - base) as usize;
        let mut filled = 0;
        let mut margin = MARGIN;
        let mut position = 0;
        loop {
            let until = plain.length.min(end + margin as u64);
            if !self.read(&plain.file, base, until, filled) {
                return parsed;
            }
            filled = (until - base) as usize;
            let bytes = &self.bytes[..filled];
            if parsed.start.is_none() {
                match first_record(bytes, position, limit, start == 0) {
                    First::At(first) => {
                        position = first;
                        parsed.start = Some(base + first as u64);
                    }
                    First::None => return parsed,
                    First::Cut(candidate) => position = candidate,
                }
            }
            if parsed.start.is_some() {
                let records = &bytes[position..];
                let mut newlines = Newlines::new(records);
                let mut next = 0;
                while position + next < limit {
                    let Some(record) = split_fastq_record(records, next, &mut newlines) else {
                        break;
                    };
                    let sequence = position + record.sequence_start;
                    self.sequences
                        .push((sequence, sequence + record.sequence.len()));
                    parsed.records += 1;
                    parsed.bases += record.sequence.len() as u64;
                    next = record.end;
                }
                position += next;
                parsed.end = base + position as u64;
                if position >= limit {
                    parsed.last = false;
                    return parsed;
                }
            }
            // The record at `position` may just be longer than what was read.
            let cut = until < plain.length && !has_four_lines(&bytes[position..]);
            if !cut || margin >= MOST_MARGIN {
                return parsed;
            }
            margin *= 2;
        }
    }

    fn fasta(&mut self, plain: &Plain, start: u64, end: u64) -> Fasta {
        let mut parsed = Fasta::default();
        // The byte before says whether a line starts with the part, and the one
        // after whether a CR at its end is of a line ending.
        let base = start.saturating_sub(1);
        let until = plain.length.min(end + 1);
        if !self.read(&plain.file, base, until, 0) {
            parsed.invalid = true;
            return parsed;
        }
        let first = (start - base) as usize;
        let limit = (end - base) as usize;
        let follows_cr =
            self.bytes[limit - 1] == b'\r' && until > end && self.bytes[limit] == b'\n';
        let text = if follows_cr { limit - 1 } else { limit };
        self.newlines.clear();
        let mut newlines = Newlines::new(&self.bytes[first..limit]);
        while let Some(newline) = newlines.next() {
            self.newlines.push(first + newline);
        }
        parsed.lines = self.newlines.len() as u64;

        // Sequences are moved together, over the line endings and headers.
        let mut written = 0;
        let mut record = 0;
        let mut position = first;
        let mut lines = self.newlines.iter().copied();
        if start > 0 && self.bytes[0] != b'\n' {
            let newline = lines.next();
            let line = match newline {
                Some(newline) => without_cr(&self.bytes[first..newline]),
                None => &self.bytes[first..text.max(first)],
            };
            let length = line.len();
            parsed.rest = Some(Rest {
                length,
                sequence: valid_sequence(line),
                named: has_name(line),
                ends: newline.is_some(),
            });
            self.bytes.copy_within(first..first + length, 0);
            written = length;
            let Some(newline) = newline else {
                self.sequences.push((0, written));
                return parsed;
            };
            position = newline + 1;
        }
        loop {
            let newline = lines.next();
            let line = match newline {
                Some(newline) => without_cr(&self.bytes[position..newline]),
                None => &self.bytes[position..text.max(position)],
            };
            let length = line.len();
            if line.first() == Some(&b'>') {
                let named = has_name(&line[1..]);
                if newline.is_some() && !named {
                    parsed.invalid = true;
                    break;
                }
                self.sequences.push((record, written));
                record = written;
                parsed.records += 1;
                parsed.line = Line::Header { named };
            } else {
                if !valid_sequence(line) {
                    parsed.invalid = true;
                    break;
                }
                self.bytes.copy_within(position..position + length, written);
                written += length;
                parsed.line = Line::Sequence;
            }
            let Some(newline) = newline else {
                if position == limit {
                    parsed.line = Line::Start;
                }
                break;
            };
            position = newline + 1;
        }
        self.sequences.push((record, written));
        parsed
    }

    /// Put a part of FASTA after what comes `before` it, which says what the line
    /// is that it starts in, and has the first bases of the k-mers across both.
    fn join_fasta(&mut self, parsed: Fasta, before: &mut End, k: usize, end: u64) -> Taken {
        let mut line = parsed.line;
        let mut valid = !parsed.invalid;
        if let Some(rest) = &parsed.rest {
            match before.line {
                Line::Header { named } => {
                    // It is no sequence, whatever it looks like.
                    if let Some(first) = self.sequences.first_mut() {
                        first.0 = rest.length;
                    }
                    let named = named || rest.named;
                    valid &= named || !rest.ends;
                    if !rest.ends {
                        line = Line::Header { named };
                    }
                }
                Line::Sequence => {
                    valid &= rest.sequence;
                    if !rest.ends {
                        line = Line::Sequence;
                    }
                }
                // The file is another than it was.
                Line::Start => valid = false,
            }
        }
        if !valid {
            return Taken {
                counts: false,
                last: true,
            };
        }
        let (first, last) = (self.sequences[0], self.sequences[self.sequences.len() - 1]);
        let first = &self.bytes[first.0..first.1];
        if !before.bases_before.is_empty() {
            self.across.extend_from_slice(&before.bases_before);
            self.across
                .extend_from_slice(&first[..first.len().min(k - 1)]);
        }
        if self.sequences.len() > 1 {
            before.bases_before.clear();
        }
        let last = &self.bytes[last.0..last.1];
        before
            .bases_before
            .extend_from_slice(&last[last.len() - last.len().min(k - 1)..]);
        let excess = before.bases_before.len().saturating_sub(k - 1);
        before.bases_before.drain(..excess);
        before.offset = end;
        before.line = line;
        before.lines += parsed.lines;
        before.records += parsed.records;
        before.bases += self
            .sequences
            .iter()
            .map(|&(start, end)| (end - start) as u64)
            .sum::<u64>();
        Taken {
            counts: true,
            last: false,
        }
    }
}

pub(crate) fn has_name(header: &[u8]) -> bool {
    header.iter().any(|byte| !byte.is_ascii_whitespace())
}

/// Whether a record of FASTQ could end in `bytes`.
fn has_four_lines(bytes: &[u8]) -> bool {
    memchr::memchr_iter(b'\n', bytes).nth(3).is_some()
}

enum First {
    At(usize),
    /// No record starts before the limit.
    None,
    /// One might start here, but `bytes` end before it would.
    Cut(usize),
}

/// The first record of FASTQ that starts in `bytes` from `position` on and before
/// `limit`. The line that `position` is in has started before it, unless that is
/// where the last call was cut or this is the start of the file.
///
/// A quality line can start with '@' as well, but then the line after the next
/// is a sequence, which cannot start with '+'.
fn first_record(bytes: &[u8], position: usize, limit: usize, at_start: bool) -> First {
    if at_start {
        return First::At(0);
    }
    let after_line = |from: usize| memchr::memchr(b'\n', &bytes[from..]).map(|at| from + at + 1);
    let mut next = if position > 0 {
        Some(position)
    } else {
        after_line(0)
    };
    while let Some(line) = next.filter(|&line| line < limit) {
        if bytes.get(line) == Some(&b'@') {
            let mut newlines = Newlines::new(&bytes[line..]);
            if split_fastq_record(&bytes[line..], 0, &mut newlines).is_some() {
                return First::At(line);
            }
            if !has_four_lines(&bytes[line..]) {
                return First::Cut(line);
            }
        }
        next = after_line(line);
    }
    First::None
}

#[cfg(test)]
mod tests {
    use std::io;
    use std::path::Path;

    use super::*;
    use crate::input::{InputStats, Stream};
    use crate::testing::{Random, Table, TempDir, table};
    use crate::{Counter, ParallelCounter, StrandMode};

    const STRAND: StrandMode = StrandMode::Canonical;

    fn line(text: &mut Vec<u8>, bytes: &[u8], ending: &[u8]) {
        text.extend_from_slice(bytes);
        text.extend_from_slice(ending);
    }

    fn sequence(random: &mut Random, length: usize) -> Vec<u8> {
        // Few different k-mers, so that a wrong one is seen in their counts.
        (0..length)
            .map(|_| b"ACGTACGTACGTACGTacgtN-."[random.below(23)])
            .collect()
    }

    fn fasta(random: &mut Random, ending: &[u8]) -> Vec<u8> {
        let mut text = Vec::new();
        let width = [1, 7, 60, 61, 400][random.below(5)];
        for index in 0..1 + random.below(12) {
            let name = ">record ".repeat(1 + random.below(20) * random.below(2));
            line(&mut text, format!("{name}{index}").as_bytes(), ending);
            let longest = [5, 70, 900][random.below(3)];
            let length = random.below(longest);
            for piece in sequence(random, length).chunks(width) {
                line(&mut text, piece, ending);
                if random.below(20) == 0 {
                    line(&mut text, b"", ending);
                }
            }
        }
        text
    }

    fn fastq(random: &mut Random, ending: &[u8]) -> Vec<u8> {
        let mut text = Vec::new();
        let longest = [10, 50, 1500][random.below(3)];
        let wrapped = random.below(4) == 0;
        for index in 0..4 + random.below(30) {
            line(&mut text, format!("@read {index}").as_bytes(), ending);
            let length = random.below(longest);
            let bases = sequence(random, length);
            // Such as look like headers and separators.
            let mut quality: Vec<u8> = (0..length).map(|_| b"@+I"[random.below(3)]).collect();
            if let Some(first) = quality.first_mut() {
                *first = b'@';
            }
            let width = if wrapped { 40 } else { longest };
            for (lines, separator) in [(&bases, Some(b"+")), (&quality, None)] {
                if lines.is_empty() {
                    line(&mut text, b"", ending);
                }
                for piece in lines.chunks(width) {
                    line(&mut text, piece, ending);
                }
                if let Some(separator) = separator {
                    line(&mut text, separator, ending);
                }
            }
        }
        text
    }

    type Found = Result<(InputStats, Table), String>;

    fn by_one_thread(path: &Path, k: usize) -> Found {
        let mut counter = Counter::new(k, STRAND).unwrap();
        let mut stream = Stream::serial(&mut counter);
        stream.add_file(path).map_err(|error| error.to_string())?;
        let stats = stream.finish().unwrap();
        Ok((stats, table(&counter)))
    }

    fn in_parts(path: &Path, k: usize, threads: usize) -> Found {
        let counter = ParallelCounter::new(k, STRAND, threads).unwrap();
        let mut stream = Stream::parallel(counter.input());
        stream.add_parts(path).map_err(|error| error.to_string())?;
        let stats = stream.finish().unwrap();
        Ok((stats, table(&counter.finish().unwrap())))
    }

    /// Wherever parts start, and whatever is wrong with a file, the counts and
    /// errors are those of the parser of streams.
    #[test]
    fn files_are_counted_in_parts_as_by_one_thread() {
        let directory = TempDir::new();
        let mut random = Random(0x9e37_79b9_7f4a_7c15);
        let (mut valid, mut invalid) = (0, 0);
        for round in 0..3000 {
            let ending: &[u8] = [&b"\n"[..], b"\r\n"][random.below(2)];
            let mut text = match round % 2 {
                0 => fasta(&mut random, ending),
                _ => fastq(&mut random, ending),
            };
            match random.below(6) {
                0 => text.truncate(text.len() - ending.len()),
                1 => text.truncate(1 + random.below(text.len())),
                2 | 3 => {
                    let at = 1 + random.below(text.len() - 1);
                    text[at] = b"\n\r>@+ A*"[random.below(8)];
                }
                _ => {}
            }
            let path = directory.file("reads", &text);
            let k = [1, 2, 5, 31, 90, 300][random.below(6)];
            let expected = by_one_thread(&path, k);
            let found = in_parts(&path, k, 1 + random.below(5));
            assert_eq!(
                found,
                expected,
                "round {round}, k={k}:\n{}",
                String::from_utf8_lossy(&text)
            );
            match expected {
                Ok(_) => valid += 1,
                Err(_) => invalid += 1,
            }
        }
        assert!(
            valid > 1000 && invalid > 300,
            "{valid} valid, {invalid} invalid"
        );
    }

    /// Parse all parts on one thread, and say how far they went.
    fn parsed(directory: &TempDir, text: &[u8], format: Format) -> End {
        let file = File::open(directory.file("text", text)).unwrap();
        let plain = Arc::new(Plain::new(file, text.len() as u64, format, 31, 1));
        let mut parser = Parser::default();
        for part in plain.parts() {
            if let Some(sequences) = part.parse(&mut parser) {
                sequences.for_each(drop);
            }
        }
        plain.finish().unwrap().1
    }

    /// What one thread is to parse is the exception.
    #[test]
    fn ordinary_files_are_parsed_in_parts_to_their_end() {
        let directory = TempDir::new();
        for ending in ["\n", "\r\n"] {
            let read = format!(
                "@read{ending}{}{ending}+{ending}{}{ending}",
                "ACGT".repeat(9),
                "@+II".repeat(9)
            );
            let reads = read.repeat(50);
            let end = parsed(&directory, reads.as_bytes(), Format::Fastq);
            assert_eq!((end.offset, end.lines), (reads.len() as u64, 200));
            assert_eq!((end.records, end.bases), (50, 1800));
            for width in [1, 60, 5000] {
                let lines = "ACGT".repeat(500);
                let lines: Vec<&str> = (0..2000)
                    .step_by(width)
                    .map(|at| &lines[at..2000.min(at + width)])
                    .collect();
                let text = format!(">name{ending}{}{ending}", lines.join(ending)).repeat(3);
                let end = parsed(&directory, text.as_bytes(), Format::Fasta);
                assert_eq!((end.offset, end.line), (text.len() as u64, Line::Start));
                assert_eq!((end.records, end.bases), (3, 6000), "width {width}");
            }
        }
    }

    #[test]
    fn no_thread_waits_for_a_part_that_another_has_dropped() {
        let directory = TempDir::new();
        let text = b"@read\nACGT\n+\nIIII\n".repeat(50);
        let file = File::open(directory.file("text", &text)).unwrap();
        let plain = Arc::new(Plain::new(file, text.len() as u64, Format::Fastq, 3, 1));
        let mut parts = plain.parts();
        drop(parts.next());
        assert!(
            parts
                .next()
                .unwrap()
                .parse(&mut Parser::default())
                .is_none()
        );
        assert!(plain.wait(9) && plain.finish().is_none());
    }

    #[test]
    fn an_error_of_the_callback_ends_the_reading() {
        let directory = TempDir::new();
        let path = directory.file("reads", &b"@read\nACGT\n+\nIIII\n".repeat(5000));
        let counter = ParallelCounter::new(3, STRAND, 3).unwrap();
        let refuse = |_: crate::input::Progress<'_>| Err(io::Error::other("enough"));
        let mut stream = Stream::parallel(counter.input())
            .with_progress(&refuse)
            .overdue();
        assert!(
            stream
                .add_parts(&path)
                .unwrap_err()
                .to_string()
                .ends_with("enough")
        );
        drop(stream);
        counter.finish().unwrap();
    }
}
