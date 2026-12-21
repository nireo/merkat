//! The genome that the reads of CRAM files were compressed against, read from
//! a FASTA file a part at a time.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use crate::files::about;
use crate::pargz::read_full_at;
use crate::{invalid, lock};

/// Bytes of a sequence that are read at a time to check all of it.
const CHECKED: u64 = 4 << 20;

/// A sequence of the file: its lines have as many bases each, but for the last.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Sequence {
    length: u64,
    offset: u64,
    bases: u64,
    /// Bytes of a line, with what ends it.
    bytes: u64,
}

/// The FASTA file of a reference genome, which CRAM files need to be read
/// with: they have only where reads differ from it. It must not be compressed.
/// What is needed of it is read when it is needed, by its index (`.fai`), if
/// there is one beside it, or after looking through all of it once.
pub struct Reference {
    file: File,
    path: PathBuf,
    sequences: HashMap<Vec<u8>, Sequence>,
    /// Those that were compared with their checksums, and are right.
    checked: Mutex<HashSet<Vec<u8>>>,
}

impl Reference {
    /// Open the FASTA file at `path`.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::open_file(path).map_err(about(path))
    }

    fn open_file(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let mut first = [0; 1];
        if read_full_at(&file, &mut first, 0)? == 0 || first[0] != b'>' {
            return Err(invalid("a reference must be a FASTA file that is not compressed"));
        }
        let mut index = path.as_os_str().to_owned();
        index.push(".fai");
        let index = PathBuf::from(index);
        let sequences = match File::open(&index) {
            Ok(file) => read_index(BufReader::new(file)).map_err(about(&index))?,
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                look_through(BufReader::with_capacity(1 << 20, File::open(path)?))?
            }
            Err(error) => return Err(about(&index)(error)),
        };
        Ok(Self { file, path: path.to_owned(), sequences, checked: Mutex::default() })
    }

    fn sequence(&self, name: &[u8]) -> io::Result<Sequence> {
        self.sequences.get(name).copied().ok_or_else(|| {
            let (name, path) = (String::from_utf8_lossy(name), self.path.display());
            invalid(format!("the reference {path} has no sequence '{name}'"))
        })
    }

    /// Bases of the sequence `name`.
    pub(super) fn length(&self, name: &[u8]) -> io::Result<u64> {
        Ok(self.sequence(name)?.length)
    }

    /// Append the bases of the sequence `name` from `start` to `end`, which must
    /// not be after its last, to `bases`, in upper case.
    pub(super) fn read(&self, name: &[u8], start: u64, end: u64, bases: &mut Vec<u8>) -> io::Result<()> {
        let sequence = self.sequence(name)?;
        if start >= end {
            return Ok(());
        }
        let at = |base: u64| sequence.offset + base / sequence.bases * sequence.bytes + base % sequence.bases;
        let (from, to) = (at(start), at(end - 1) + 1);
        let before = bases.len();
        bases.resize(before + (to - from) as usize, 0);
        let read = read_full_at(&self.file, &mut bases[before..], from).map_err(about(&self.path))?;
        // Move the lines together.
        let mut kept = before;
        let mut line = before;
        let mut left = sequence.bases - start % sequence.bases;
        while line < bases.len() {
            let end = (line + left as usize).min(bases.len());
            bases.copy_within(line..end, kept);
            kept += end - line;
            line = end + (sequence.bytes - sequence.bases) as usize;
            left = sequence.bases;
        }
        bases.truncate(kept);
        let whole = (kept - before) as u64 == end - start && read as u64 == to - from;
        if !whole || bases[before..].iter().any(|base| !base.is_ascii_graphic()) {
            let (name, path) = (String::from_utf8_lossy(name), self.path.display());
            return Err(invalid(format!("the index of {path} is wrong about '{name}': make it again")));
        }
        bases[before..].make_ascii_uppercase();
        Ok(())
    }

    /// Whether the sequence `name` has this checksum. It is read only once.
    pub(super) fn is(&self, name: &[u8], checksum: [u8; 16]) -> io::Result<bool> {
        // Others that want to know wait.
        let mut checked = lock(&self.checked);
        if checked.contains(name) {
            return Ok(true);
        }
        let length = self.length(name)?;
        let mut md5 = Md5::default();
        let mut bases = Vec::new();
        for start in (0..length).step_by(CHECKED as usize) {
            bases.clear();
            self.read(name, start, (start + CHECKED).min(length), &mut bases)?;
            md5.add(&bases);
        }
        let same = md5.finish() == checksum;
        if same {
            checked.insert(name.to_vec());
        }
        Ok(same)
    }
}

/// The name of a sequence, the first word of its header.
fn name_of(header: &[u8]) -> Vec<u8> {
    header.split(u8::is_ascii_whitespace).next().unwrap_or_default().to_vec()
}

/// Read a `.fai` file: the name, length, offset, and bases and bytes of a line
/// of every sequence.
fn read_index(mut reader: impl BufRead) -> io::Result<HashMap<Vec<u8>, Sequence>> {
    let mut sequences = HashMap::new();
    let mut text = String::new();
    reader.read_to_string(&mut text)?;
    for (number, line) in text.lines().enumerate() {
        let mut fields = line.split('\t');
        let name = fields.next().unwrap_or_default().as_bytes().to_vec();
        let mut number_of = || fields.next()?.parse::<u64>().ok();
        let sequence = (|| {
            let (length, offset, bases, bytes) = (number_of()?, number_of()?, number_of()?, number_of()?);
            let ends = bytes.checked_sub(bases)?;
            (length == 0 || bases > 0 && ends <= 2 && length < 1 << 40 && offset < 1 << 60)
                .then_some(Sequence { length, offset, bases, bytes })
        })();
        let sequence = sequence.ok_or_else(|| invalid(format!("line {}: not of a FASTA index", number + 1)))?;
        sequences.entry(name).or_insert(sequence);
    }
    Ok(sequences)
}

/// Find the sequences of a FASTA file.
fn look_through(mut reader: impl BufRead) -> io::Result<HashMap<Vec<u8>, Sequence>> {
    let mut sequences = HashMap::new();
    let mut current: Option<(Vec<u8>, Sequence)> = None;
    // Whether a line shorter than those before it has been seen, which has to
    // be the last.
    let mut ended = false;
    let (mut line, mut offset, mut number) = (Vec::new(), 0_u64, 0_u64);
    loop {
        line.clear();
        let read = reader.read_until(b'\n', &mut line)? as u64;
        (offset, number) = (offset + read, number + 1);
        if read == 0 || line[0] == b'>' {
            if let Some((name, sequence)) = current.take() {
                sequences.entry(name).or_insert(sequence);
            }
            if read == 0 {
                return Ok(sequences);
            }
            let sequence = Sequence { length: 0, offset, bases: 0, bytes: 0 };
            current = Some((name_of(&line[1..]), sequence));
            ended = false;
            continue;
        }
        let bases = line.trim_ascii_end().len() as u64;
        let Some((_, sequence)) = &mut current else { continue };
        if bases == 0 {
            ended = true;
            continue;
        }
        if sequence.length == 0 && !ended {
            (sequence.bases, sequence.bytes) = (bases, read.max(bases + 1));
        } else if ended || bases > sequence.bases {
            return Err(invalid(format!("line {number}: the lines of a sequence must be of one length")));
        }
        ended = bases < sequence.bases || read != sequence.bytes;
        sequence.length += bases;
    }
}

/// MD5, which CRAM has checksums of the reference in.
pub(super) struct Md5 {
    state: [u32; 4],
    length: u64,
    /// What there is of a block that is not complete.
    rest: Vec<u8>,
}

impl Default for Md5 {
    fn default() -> Self {
        let state = [0x6745_2301, 0xefcd_ab89, 0x98ba_dcfe, 0x1032_5476];
        Self { state, length: 0, rest: Vec::new() }
    }
}

impl Md5 {
    const SHIFTS: [[u32; 4]; 4] = [[7, 12, 17, 22], [5, 9, 14, 20], [4, 11, 16, 23], [6, 10, 15, 21]];
    /// The first 32 bits of the sines of 1 to 64, after the point.
    const SINES: [u32; 64] = [
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
        0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
        0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
        0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
        0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
        0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
        0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
        0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
    ];

    pub(super) fn of(bytes: &[u8]) -> [u8; 16] {
        let mut md5 = Self::default();
        md5.add(bytes);
        md5.finish()
    }

    fn add(&mut self, mut bytes: &[u8]) {
        self.length += bytes.len() as u64;
        if !self.rest.is_empty() {
            let more = bytes.len().min(64 - self.rest.len());
            self.rest.extend_from_slice(&bytes[..more]);
            bytes = &bytes[more..];
            if self.rest.len() < 64 {
                return;
            }
            let block = std::mem::take(&mut self.rest);
            self.block(block.as_slice().try_into().expect("a block"));
        }
        let (blocks, rest) = bytes.as_chunks();
        blocks.iter().for_each(|block| self.block(block));
        self.rest.extend_from_slice(rest);
    }

    fn finish(mut self) -> [u8; 16] {
        let bits = self.length.wrapping_mul(8);
        let mut end = vec![0x80];
        end.resize(1 + (119 - self.length as usize % 64) % 64, 0);
        end.extend(bits.to_le_bytes());
        self.add(&end);
        let mut checksum = [0; 16];
        for (bytes, word) in checksum.chunks_mut(4).zip(self.state) {
            bytes.copy_from_slice(&word.to_le_bytes());
        }
        checksum
    }

    fn block(&mut self, block: &[u8; 64]) {
        let word = |at: usize| u32::from_le_bytes(block[4 * at..4 * at + 4].try_into().expect("four"));
        let [mut a, mut b, mut c, mut d] = self.state;
        for step in 0..64 {
            let (mixed, at) = match step / 16 {
                0 => (b & c | !b & d, step),
                1 => (d & b | !d & c, 5 * step + 1),
                2 => (b ^ c ^ d, 3 * step + 5),
                _ => (c ^ (b | !d), 7 * step),
            };
            let sum = a.wrapping_add(mixed).wrapping_add(Self::SINES[step]).wrapping_add(word(at % 16));
            let turned = sum.rotate_left(Self::SHIFTS[step / 16][step % 4]);
            (a, d, c, b) = (d, c, b, b.wrapping_add(turned));
        }
        for (state, new) in self.state.iter_mut().zip([a, b, c, d]) {
            *state = state.wrapping_add(new);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{Random, TempDir, random_of};

    #[test]
    fn checksums_are_those_of_md5() {
        let hex = |bytes: &[u8]| -> String {
            Md5::of(bytes).iter().map(|byte| format!("{byte:02x}")).collect()
        };
        assert_eq!(hex(b""), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(hex(b"abc"), "900150983cd24fb0d6963f7d28e17f72");
        let digits = b"1234567890".repeat(8);
        assert_eq!(hex(&digits), "57edf4a22be3c955ac49da2e2107b67a");
        // However it is added.
        let mut random = Random(5);
        let bytes = random_of(b"ACGT", 1000, &mut 6);
        for length in 0..bytes.len() {
            let (mut md5, mut rest) = (Md5::default(), &bytes[..length]);
            while !rest.is_empty() {
                let (some, others) = rest.split_at(1 + random.below(rest.len().min(150)));
                md5.add(some);
                rest = others;
            }
            assert_eq!(md5.finish(), Md5::of(&bytes[..length]), "{length}");
        }
    }

    #[test]
    fn any_part_of_a_sequence_is_read_with_an_index_or_without() {
        let directory = TempDir::new();
        let mut random = Random(7);
        let genome: Vec<Vec<u8>> =
            [1, 59, 60, 61, 120, 1000, 0, 7].map(|length| random_of(b"ACGTacgtN", length, &mut random.0)).into();
        for end in ["\n", "\r\n"] {
            let (mut text, mut index) = (Vec::new(), String::new());
            for (number, bases) in genome.iter().enumerate() {
                text.extend(format!(">s{number} described{end}").into_bytes());
                let bytes = 60 + end.len();
                index += &format!("s{number}\t{}\t{}\t60\t{bytes}\n", bases.len(), text.len());
                for line in bases.chunks(60) {
                    text.extend(line);
                    text.extend(end.as_bytes());
                }
            }
            // The last line need not end.
            text.truncate(text.len() - end.len());
            let without = Reference::open(directory.file("a.fa", &text)).unwrap();
            directory.file("b.fa.fai", index.as_bytes());
            let with = Reference::open(directory.file("b.fa", &text)).unwrap();
            for reference in [with, without] {
                for (number, bases) in genome.iter().enumerate() {
                    let name = format!("s{number}").into_bytes();
                    let bases = bases.to_ascii_uppercase();
                    assert_eq!(reference.length(&name).unwrap(), bases.len() as u64);
                    for _ in 0..200 {
                        let end = random.below(bases.len() + 1);
                        let start = random.below(end + 1);
                        let mut read = b"before".to_vec();
                        reference.read(&name, start as u64, end as u64, &mut read).unwrap();
                        assert_eq!(read, [b"before", &bases[start..end]].concat());
                    }
                    assert!(reference.is(&name, Md5::of(&bases)).unwrap());
                }
                assert!(!reference.is(b"s8", [0; 16]).is_ok_and(|same| same));
                assert!(reference.length(b"s8").unwrap_err().to_string().contains("no sequence 's8'"));
            }
        }
    }

    #[test]
    fn what_is_no_reference_is_refused() {
        let directory = TempDir::new();
        let error = |bytes: &[u8]| Reference::open(directory.file("a.fa", bytes)).err().unwrap().to_string();
        assert!(error(b"").contains("must be a FASTA file"));
        assert!(error(b"\x1f\x8b").contains("not compressed"));
        assert!(error(b">a\nAC\nACG\n").contains("line 3: the lines of a sequence"));
        assert!(error(b">a\nACG\nA\nACG\n").contains("line 4: the lines of a sequence"));
        // An index of something else.
        directory.file("a.fa.fai", b"a\t10\t3\t4\t5\n");
        let path = directory.file("a.fa", b">a\nACGTACGT\nAC\n");
        let read = Reference::open(path).unwrap().read(b"a", 0, 10, &mut Vec::new());
        assert!(read.unwrap_err().to_string().contains("is wrong about 'a'"));
        directory.file("a.fa.fai", b"a\t10\tx\t4\t5\n");
        assert!(error(b">a\nAC\n").contains("line 1: not of a FASTA index"));
    }
}
