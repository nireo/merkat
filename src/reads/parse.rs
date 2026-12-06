//! FASTA and FASTQ records, read a block at a time and kept whole.
//!
//! What is accepted is what counting accepts (see [`crate::input`]): line
//! breaks of LF or CRLF, wrapped lines, and a last line without a line break.
//! A record of one sequence line is where it was read; the lines of one that
//! is wrapped are joined beside the block.

use std::io::{self, BufRead};
use std::ops::Range;
use std::path::{Path, PathBuf};

use crate::input::{Newlines, valid_quality, valid_sequence, without_cr};

/// Bytes read at a time, at least.
const READ: usize = 64 << 10;

/// Where some bytes of a record are: in its block, or among the lines that
/// were joined.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Span {
    start: usize,
    length: usize,
    joined: bool,
}

impl Span {
    fn of(range: Range<usize>) -> Self {
        Self {
            start: range.start,
            length: range.len(),
            joined: false,
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.length
    }
}

/// A record of a block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Record {
    /// Where its bytes start, at its '>' or '@', and end, after its last line
    /// break if it has one.
    pub(crate) start: usize,
    pub(crate) end: usize,
    /// Where its first line ends, before any line break.
    pub(crate) header_end: usize,
    pub(crate) sequence: Span,
    /// Of a FASTQ record, its quality scores.
    pub(crate) quality: Option<Span>,
}

/// Whole records, as they were read.
#[derive(Default)]
pub(crate) struct Block {
    pub(crate) bytes: Vec<u8>,
    /// The lines of records that are wrapped, joined.
    joined: Vec<u8>,
    pub(crate) records: Vec<Record>,
}

impl Block {
    pub(crate) fn clear(&mut self) {
        self.bytes.clear();
        self.joined.clear();
        self.records.clear();
    }

    pub(crate) fn get(&self, span: Span) -> &[u8] {
        let bytes = if span.joined {
            &self.joined
        } else {
            &self.bytes
        };
        &bytes[span.start..][..span.length]
    }

    pub(crate) fn sequence(&self, record: &Record) -> &[u8] {
        self.get(record.sequence)
    }

    /// All its bytes, as they were read.
    pub(crate) fn raw(&self, record: &Record) -> &[u8] {
        &self.bytes[record.start..record.end]
    }

    /// Its first line, with its '>' or '@', without its line break.
    pub(crate) fn header(&self, record: &Record) -> &[u8] {
        &self.bytes[record.start..record.header_end]
    }

    /// Its name: its first line up to the first space or tab, without its '>'
    /// or '@'.
    pub(crate) fn name(&self, record: &Record) -> &[u8] {
        let header = &self.bytes[record.start + 1..record.header_end];
        let end = memchr::memchr2(b' ', b'\t', header).unwrap_or(header.len());
        &header[..end]
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Format {
    Fasta,
    Fastq,
}

/// The records of a file, read into blocks.
pub(crate) struct Reader {
    path: PathBuf,
    decoded: Box<dyn BufRead + Send>,
    format: Option<Format>,
    /// Lines before what is still to be parsed.
    lines: u64,
    /// The start of a record that the block before did not end in.
    carry: Vec<u8>,
    ended: bool,
}

impl Reader {
    /// Open a file, or stdin if `path` is '-', decompressing gzip on up to
    /// `decoders` threads.
    pub(crate) fn open(path: &Path, decoders: usize) -> io::Result<Self> {
        let decoded = crate::input::decoded(path, decoders).map_err(about(path))?;
        Ok(Self {
            path: path.to_owned(),
            decoded,
            format: None,
            lines: 0,
            carry: Vec::new(),
            ended: false,
        })
    }

    /// Whether every record has been read.
    pub(crate) fn is_done(&self) -> bool {
        self.ended && self.carry.is_empty()
    }

    /// Add records to `block` until it has at least `bytes` bytes, or until
    /// it has `records` records if that is given, or the file has none left.
    /// Errors name the file and the line.
    pub(crate) fn fill(
        &mut self,
        block: &mut Block,
        bytes: usize,
        records: Option<usize>,
    ) -> io::Result<()> {
        let path = self.path.clone();
        self.fill_inner(block, bytes, records).map_err(about(&path))
    }

    fn fill_inner(
        &mut self,
        block: &mut Block,
        bytes: usize,
        records: Option<usize>,
    ) -> io::Result<()> {
        let start = block.bytes.len();
        block.bytes.append(&mut self.carry);
        let most = records.unwrap_or(usize::MAX);
        let mut parsed = start;
        let mut added = 0;
        loop {
            if self.format.is_none() && block.bytes.len() > parsed {
                self.format = Some(match block.bytes[parsed] {
                    b'>' => Format::Fasta,
                    b'@' => Format::Fastq,
                    _ => {
                        return Err(invalid("line 1: expected a FASTA '>' or FASTQ '@' header"));
                    }
                });
            }
            let wanted = most - added;
            let before = block.records.len();
            parsed = match self.format {
                Some(Format::Fastq) => fastq(block, parsed, self.ended, wanted, &mut self.lines)?,
                Some(Format::Fasta) => fasta(block, parsed, self.ended, wanted, &mut self.lines)?,
                None => parsed,
            };
            added += block.records.len() - before;
            let full = block.bytes.len() - start >= bytes && records.is_none() && added > 0;
            if added == most || full || self.ended {
                break;
            }
            // Read at least as much again as there is of a record that did
            // not end, so that it is parsed again only so many times.
            let unparsed = block.bytes.len() - parsed;
            let wanted = (start + bytes).saturating_sub(block.bytes.len());
            self.read(&mut block.bytes, wanted.max(unparsed).max(READ))?;
        }
        self.carry.extend_from_slice(&block.bytes[parsed..]);
        block.bytes.truncate(parsed);
        Ok(())
    }

    /// Read `bytes` more, or what there is up to the end.
    fn read(&mut self, target: &mut Vec<u8>, bytes: usize) -> io::Result<()> {
        let end = target.len() + bytes;
        target.reserve(bytes);
        while target.len() < end {
            let available = match self.decoded.fill_buf() {
                Ok(available) => available,
                Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error),
            };
            if available.is_empty() {
                self.ended = true;
                return Ok(());
            }
            let taken = available.len().min(end - target.len());
            target.extend_from_slice(&available[..taken]);
            self.decoded.consume(taken);
        }
        Ok(())
    }
}

/// An error about the file at `path`.
fn about(path: &Path) -> impl Fn(io::Error) -> io::Error + '_ {
    move |error| io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// An error about the line that is `line` lines after the `lines` before.
fn on_line(lines: u64, line: u64, message: &str) -> io::Error {
    invalid(format!("line {}: {message}", lines + line))
}

/// A line from `at`, without its line break: where it is, and where the next
/// starts. `None` if it does not end in the bytes, unless they are all there
/// are (`ended`), or if there is none.
#[inline]
fn line(bytes: &[u8], at: usize, ended: bool) -> Option<(Range<usize>, usize)> {
    if at >= bytes.len() {
        return None;
    }
    let (end, next) = match memchr::memchr(b'\n', &bytes[at..]) {
        Some(length) => (at + length, at + length + 1),
        None if ended => (bytes.len(), bytes.len()),
        None => return None,
    };
    let length = without_cr(&bytes[at..end]).len();
    Some((at..at + length, next))
}

/// Whether a header line, after its '>' or '@', names a record.
fn named(header: &[u8]) -> bool {
    header.iter().any(|byte| !byte.is_ascii_whitespace())
}

/// The span of some lines: where the only one is, or where they were joined.
fn joined(bytes: &[u8], lines: &[Range<usize>], joined: &mut Vec<u8>) -> Span {
    if let [line] = lines {
        return Span::of(line.clone());
    }
    let start = joined.len();
    for line in lines {
        joined.extend_from_slice(&bytes[line.clone()]);
    }
    Span {
        start,
        length: joined.len() - start,
        joined: true,
    }
}

/// Parse up to `most` FASTQ records from `at` on, as far as they end in the
/// block's bytes, unless those are all there are (`ended`). Returns where the
/// next starts.
fn fastq(
    block: &mut Block,
    mut at: usize,
    ended: bool,
    most: usize,
    lines: &mut u64,
) -> io::Result<usize> {
    let Block {
        bytes,
        joined,
        records,
    } = block;
    let bytes = &bytes[..];
    let end = records.len().saturating_add(most);
    let mut newlines = Newlines::new(&bytes[at..]);
    let mut base = at;
    while records.len() < end && at < bytes.len() {
        if let Some(record) = simple_fastq(bytes, at, base, &mut newlines) {
            records.push(record);
            at = record.end;
            *lines += 4;
            continue;
        }
        let Some(record) = any_fastq(bytes, at, ended, joined, lines)? else {
            break;
        };
        records.push(record);
        at = record.end;
        newlines = Newlines::new(&bytes[at..]);
        base = at;
    }
    Ok(at)
}

/// A FASTQ record of four lines that end in the bytes, as nearly all are; the
/// newlines from `at` on are those of the bytes from `base` on. `None` for
/// anything else, which the general parser reads.
#[inline(always)]
fn simple_fastq(
    bytes: &[u8],
    at: usize,
    base: usize,
    newlines: &mut Newlines<'_>,
) -> Option<Record> {
    if bytes.get(at) != Some(&b'@') {
        return None;
    }
    let header_end = base + newlines.next()?;
    let sequence_end = base + newlines.next()?;
    // Anything other than '+' here is a wrapped sequence (or an error).
    if bytes.get(sequence_end + 1) != Some(&b'+') {
        return None;
    }
    let separator_end = base + newlines.next()?;
    let quality_end = base + newlines.next()?;
    let header = without_cr(&bytes[at + 1..header_end]);
    let sequence = without_cr(&bytes[header_end + 1..sequence_end]);
    let quality = without_cr(&bytes[separator_end + 1..quality_end]);
    // `valid_sequence` rejects a leading '+', which the general parser would
    // read as the separator of an empty record.
    let accepted = sequence.len() == quality.len()
        && named(header)
        && valid_sequence(sequence)
        && valid_quality(quality);
    if !accepted {
        return None;
    }
    let sequence_start = header_end + 1;
    let quality_start = separator_end + 1;
    Some(Record {
        start: at,
        end: quality_end + 1,
        header_end: at + 1 + header.len(),
        sequence: Span::of(sequence_start..sequence_start + sequence.len()),
        quality: Some(Span::of(quality_start..quality_start + quality.len())),
    })
}

/// A FASTQ record of any lines from `at`, as [`simple_fastq`] has those of
/// four; `None` if it does not end in the bytes, unless those are all there
/// are (`ended`).
fn any_fastq(
    bytes: &[u8],
    at: usize,
    ended: bool,
    joined: &mut Vec<u8>,
    lines: &mut u64,
) -> io::Result<Option<Record>> {
    let Some((header, mut next)) = line(bytes, at, ended) else {
        return Ok(None);
    };
    if bytes[at] != b'@' {
        return Err(on_line(*lines, 1, "expected a FASTQ '@' header"));
    }
    if !named(&bytes[at + 1..header.end]) {
        return Err(on_line(*lines, 1, "missing record name"));
    }
    let mut read = 1;
    let mut sequence = Vec::new();
    loop {
        if next >= bytes.len() {
            return match ended {
                true => Err(invalid("unexpected end of FASTQ: missing '+' separator")),
                false => Ok(None),
            };
        }
        let separator = bytes[next] == b'+';
        let Some((range, after)) = line(bytes, next, ended) else {
            return Ok(None);
        };
        read += 1;
        next = after;
        if separator {
            break;
        }
        if !valid_sequence(&bytes[range.clone()]) {
            let message = "invalid sequence byte (expected letters, '.' or '-')";
            return Err(on_line(*lines, read, message));
        }
        sequence.push(range);
    }
    let mut remaining: usize = sequence.iter().map(Range::len).sum();
    let mut quality = Vec::new();
    // Even an empty sequence has one (empty) line of quality scores.
    loop {
        if next >= bytes.len() {
            return match ended {
                true => Err(invalid("unexpected end of FASTQ: truncated quality scores")),
                false => Ok(None),
            };
        }
        let Some((range, after)) = line(bytes, next, ended) else {
            return Ok(None);
        };
        read += 1;
        next = after;
        if !valid_quality(&bytes[range.clone()]) {
            let message = "quality scores must be printable ASCII ('!' through '~')";
            return Err(on_line(*lines, read, message));
        }
        remaining = remaining
            .checked_sub(range.len())
            .ok_or_else(|| on_line(*lines, read, "more quality scores than sequence bases"))?;
        quality.push(range);
        if remaining == 0 {
            break;
        }
    }
    *lines += read;
    Ok(Some(Record {
        start: at,
        end: next,
        header_end: header.end,
        sequence: self::joined(bytes, &sequence, joined),
        quality: Some(self::joined(bytes, &quality, joined)),
    }))
}

/// Parse up to `most` FASTA records from `at` on, as [`fastq`] does.
fn fasta(
    block: &mut Block,
    mut at: usize,
    ended: bool,
    most: usize,
    lines: &mut u64,
) -> io::Result<usize> {
    let Block {
        bytes,
        joined,
        records,
    } = block;
    let bytes = &bytes[..];
    let end = records.len().saturating_add(most);
    let mut sequence = Vec::new();
    'records: while records.len() < end && at < bytes.len() {
        let Some((header, mut next)) = line(bytes, at, ended) else {
            break;
        };
        // (Only the first line of a file can be another, and that is found
        // when its format is.)
        debug_assert_eq!(bytes[at], b'>');
        if !named(&bytes[at + 1..header.end]) {
            return Err(on_line(*lines, 1, "missing record name"));
        }
        let mut read = 1;
        sequence.clear();
        // Its lines are those up to the next header, or to the end.
        while next < bytes.len() && bytes[next] != b'>' {
            let Some((range, after)) = line(bytes, next, ended) else {
                break 'records;
            };
            read += 1;
            if !valid_sequence(&bytes[range.clone()]) {
                let message = "invalid sequence byte (expected letters, '.' or '-')";
                return Err(on_line(*lines, read, message));
            }
            sequence.push(range);
            next = after;
        }
        if next >= bytes.len() && !ended {
            break;
        }
        if sequence.is_empty() {
            sequence.push(next..next);
        }
        *lines += read;
        records.push(Record {
            start: at,
            end: next,
            header_end: header.end,
            sequence: self::joined(bytes, &sequence, joined),
            quality: None,
        });
        at = next;
    }
    Ok(at)
}
