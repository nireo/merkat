//! The reads of CRAM files, of version 3.
//!
//! CRAM has reads as where they are in a reference genome and how they differ
//! from it there, each kind of number and each kind of byte in a stream of its
//! own. Most of a file is quality scores, and most of the rest names, which
//! have streams, and blocks that are compressed separately, of their own:
//! those are neither decompressed nor checked.
//!
//! As of BAM files (see [`crate::bam`]), every read is taken once, as it was
//! sequenced: secondary and supplementary alignments are left out, and reads
//! that were aligned to the reverse strand are turned back.
//!
//! Reads mostly are what the reference is, and at any depth of coverage the
//! same k-mers of it many times over. Where both strands count as one, those
//! need not be taken from every read ([`Depth`]): each stretch of a read that
//! is as the reference only adds one to how often the k-mers there occur, and
//! the reference is counted once for a slice, by these weights. What is left
//! of a read is what is around its differences, and of most there is nothing,
//! nor are their bases ever put together. That is exact wherever a read was
//! aligned to: only bases that are the same are taken to be.
//!
//! A file is a header and then containers of some ten thousand reads, which can
//! be decoded in any order: the threads that count do that ([`Container`]). A
//! slice, which is most often all of a container, has a checksum of the part
//! of the reference that it needs, so another one is an error, not other
//! reads. Where a slice has reads of several sequences of the reference, which
//! have no checksum there, all of each such sequence is compared with the one
//! in the header, once.

mod arithmetic;
mod rans;
mod reference;
#[cfg(test)]
mod tests;

use std::io::{self, Read};
use std::ops::Range;
use std::sync::{Arc, Condvar, Mutex};

use crate::gzip::{self, GzDecoder};
use crate::{invalid, lock, wait};

pub use reference::Reference;
use reference::Md5;

/// How a file starts.
pub(crate) const MAGIC: [u8; 4] = *b"CRAM";
/// The magic, two bytes of version, and a name.
const DEFINITION: usize = 26;
/// The container that ends every file, but for the checksums of its parts: it
/// has no reads, and starts at this position, "EOF" in ASCII.
pub(crate) const END: [u8; 38] = [
    0x0f, 0, 0, 0, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0, 0, 0, 0, 1, 0, 5, 0xbd, 0xd9, 0x4f,
    0, 1, 0, 6, 6, 1, 0, 1, 0, 1, 0, 0xee, 0x63, 0x01, 0x4b,
];

/// Alignments other than the one that has the read: secondary, supplementary.
const REPEATS: i32 = 0x100 | 0x800;
const UNMAPPED: i32 = 0x4;
const REVERSE: i32 = 0x10;

// What a record has, by the bits of a number of its own.
const HAS_QUALITIES: i32 = 1;
const DETACHED: i32 = 2;
const MATE_FOLLOWS: i32 = 4;
const NO_BASES: i32 = 8;

/// The sequence of the reference that a slice is of, if its reads are of several.
const SEVERAL: i32 = -2;

/// The least mean depth of a container for which the reference is weighted: for
/// less, looking through it takes longer than it saves.
const LEAST_DEPTH: u64 = if cfg!(test) { 0 } else { 2 };
/// The fewest k-mers of a stretch that are left out of a read for it. The k-mers
/// on both sides of one are cut apart, which takes some time too.
const LEAST_LEFT_OUT: usize = if cfg!(test) { 1 } else { 8 };

/// Bases of a read at most, and of all of a slice.
const MOST_BASES: usize = 1 << 31;

/// Bytes that are read from the front.
#[derive(Clone, Copy)]
struct Bytes<'a>(&'a [u8]);

impl<'a> Bytes<'a> {
    fn ended() -> io::Error {
        invalid("data ends too early")
    }

    fn take(&mut self, length: usize) -> io::Result<&'a [u8]> {
        let (taken, rest) = self.0.split_at_checked(length).ok_or_else(Self::ended)?;
        self.0 = rest;
        Ok(taken)
    }

    #[inline(always)]
    fn byte(&mut self) -> io::Result<u8> {
        let (&byte, rest) = self.0.split_first().ok_or_else(Self::ended)?;
        self.0 = rest;
        Ok(byte)
    }

    fn array<const N: usize>(&mut self) -> io::Result<[u8; N]> {
        Ok(self.take(N)?.try_into().expect("as many"))
    }

    fn number(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.array()?))
    }

    /// A number whose first byte says, by the bits it starts with, how many
    /// follow (ITF8).
    #[inline(always)]
    fn int(&mut self) -> io::Result<i32> {
        let first = i32::from(self.byte()?);
        if first < 0x80 {
            return Ok(first);
        }
        self.long_int(first)
    }

    fn long_int(&mut self, first: i32) -> io::Result<i32> {
        let mut next = || self.byte().map(i32::from);
        Ok(match first {
            ..=0xbf => (first & 0x3f) << 8 | next()?,
            0xc0..=0xdf => (first & 0x1f) << 16 | next()? << 8 | next()?,
            0xe0..=0xef => (first & 0x0f) << 24 | next()? << 16 | next()? << 8 | next()?,
            _ => (first & 0x0f) << 28 | next()? << 20 | next()? << 12 | next()? << 4 | next()? & 0x0f,
        })
    }

    /// A number that is a length.
    fn size(&mut self) -> io::Result<usize> {
        usize::try_from(self.int()?).map_err(|_| invalid("negative length"))
    }

    /// A number of up to 64 bits whose first byte says, by the bits it starts
    /// with, how many bytes follow (LTF8).
    fn long(&mut self) -> io::Result<u64> {
        let first = self.byte()?;
        let more = first.leading_ones();
        let start = u64::from(first) & (0x7f >> more.min(7));
        Ok(self.take(more as usize)?.iter().fold(start, |number, &byte| number << 8 | u64::from(byte)))
    }

    /// A number of 7 bits a byte, the first bits first, all bytes but the last
    /// with their top bit set.
    fn seven(&mut self) -> io::Result<usize> {
        let mut number = 0;
        for _ in 0..5 {
            let byte = self.byte()?;
            number = number << 7 | usize::from(byte & 127);
            if byte < 128 {
                return Ok(number);
            }
        }
        Err(invalid("corrupt number"))
    }

    /// A list of numbers.
    fn ints(&mut self) -> io::Result<Vec<i32>> {
        let number = self.size()?;
        // (Each takes a byte at least.)
        if number > self.0.len() {
            return Err(Self::ended());
        }
        (0..number).map(|_| self.int()).collect()
    }
}

/// Part of a container: a header, or the data of one or more streams.
struct Block<'a> {
    method: u8,
    kind: u8,
    id: i32,
    length: usize,
    data: &'a [u8],
    /// The block but for its checksum, and that.
    all: &'a [u8],
    checksum: u32,
}

const COMPRESSION_HEADER: u8 = 1;
const SLICE_HEADER: u8 = 2;
const EXTERNAL: u8 = 4;
const CORE: u8 = 5;

impl<'a> Block<'a> {
    fn read(bytes: &mut Bytes<'a>) -> io::Result<Self> {
        let start = bytes.0;
        let (method, kind, id) = (bytes.byte()?, bytes.byte()?, bytes.int()?);
        let (compressed, length) = (bytes.size()?, bytes.size()?);
        let data = bytes.take(compressed)?;
        let all = &start[..start.len() - bytes.0.len()];
        Ok(Self { method, kind, id, length, data, all, checksum: bytes.number()? })
    }

    fn of_kind(bytes: &mut Bytes<'a>, kind: u8) -> io::Result<Self> {
        let block = Self::read(bytes)?;
        match block.kind == kind {
            true => Ok(block),
            false => Err(invalid("a block is missing")),
        }
    }

    /// What the block holds, decompressed.
    fn contents(&self, unzip: &mut Unzip) -> io::Result<Vec<u8>> {
        if crc32fast::hash(self.all) != self.checksum {
            return Err(invalid("wrong checksum of a block"));
        }
        if self.length > rans::MOST {
            return Err(invalid("a block is too large"));
        }
        let mut bytes = Bytes(self.data);
        let contents = match self.method {
            0 => self.data.to_vec(),
            1 => unzip.unzip(self.data, self.length)?,
            4 => rans::decode_4x8(&mut bytes, self.length)?,
            5 => rans::decode_nx16(&mut bytes, self.length)?,
            6 => arithmetic::decode(&mut bytes, self.length)?,
            method => {
                let method = match method {
                    2 => "bzip2",
                    3 => "lzma",
                    7 => "fqzcomp",
                    8 => "a tokeniser of names",
                    _ => "an unknown method",
                };
                return Err(invalid(format!(
                    "bases are compressed with {method}, which merkat does not read: \
                     'samtools view -C -O cram,version=3.0' writes a file that it does"
                )));
            }
        };
        match contents.len() == self.length {
            true => Ok(contents),
            false => Err(invalid("a block has another length than it should")),
        }
    }
}

/// Decompresses gzip, one block after the other.
struct Unzip {
    decoder: GzDecoder<io::Cursor<Vec<u8>>>,
    chunk: Vec<u8>,
}

impl Default for Unzip {
    fn default() -> Self {
        Self { decoder: GzDecoder::new(io::Cursor::default()), chunk: Vec::new() }
    }
}

impl Unzip {
    fn unzip(&mut self, compressed: &[u8], length: usize) -> io::Result<Vec<u8>> {
        let mut input = self.decoder.take_reader().into_inner();
        input.clear();
        input.extend_from_slice(compressed);
        self.decoder.reset(io::Cursor::new(input));
        let chunk = gzip::WINDOW + length + 1 + gzip::SLACK;
        if self.chunk.len() < chunk {
            self.chunk.resize(chunk, 0);
        }
        let mut output = Vec::with_capacity(length);
        loop {
            let read = self.decoder.read_chunk(&mut self.chunk[..chunk])?;
            if read == 0 || output.len() + read > length {
                // (One that is too long does not have the right length either.)
                output.resize(output.len() + read, 0);
                return Ok(output);
            }
            output.extend_from_slice(&self.chunk[gzip::WINDOW..gzip::WINDOW + read]);
        }
    }
}

/// How a kind of number, or of byte, is written.
#[derive(Debug, Clone)]
enum Encoding {
    /// As it is, in the stream of this place among those of the header.
    External(usize),
    /// In as few bits as it is frequent: the numbers and how long their codes
    /// are, by length, which gives the codes.
    Huffman(Vec<(u32, i32)>),
    /// So many bits, of the number and an offset.
    Beta { offset: i32, bits: u32 },
    Subexponential { offset: i32, k: u32 },
    Gamma { offset: i32 },
}

impl Encoding {
    /// Read an encoding of numbers or bytes. The ids of streams go to `ids`.
    fn read(bytes: &mut Bytes, ids: &mut Vec<i32>) -> io::Result<Self> {
        let (codec, size) = (bytes.int()?, bytes.size()?);
        let mut bytes = Bytes(bytes.take(size)?);
        Self::of(codec, &mut bytes, ids)
    }

    fn of(codec: i32, bytes: &mut Bytes, ids: &mut Vec<i32>) -> io::Result<Self> {
        let bits = |bits: i32| {
            u32::try_from(bits).ok().filter(|&bits| bits <= 32).ok_or_else(|| invalid("corrupt encoding"))
        };
        Ok(match codec {
            1 => Self::External(place(bytes.int()?, ids)),
            3 => {
                let (numbers, lengths) = (bytes.ints()?, bytes.ints()?);
                if numbers.len() != lengths.len() || numbers.is_empty() {
                    return Err(invalid("corrupt encoding"));
                }
                let lengths = lengths.into_iter().map(bits).collect::<io::Result<Vec<_>>>()?;
                let mut codes: Vec<_> = lengths.into_iter().zip(numbers).collect();
                codes.sort_unstable();
                Self::Huffman(codes)
            }
            6 => Self::Beta { offset: bytes.int()?, bits: bits(bytes.int()?)? },
            7 => Self::Subexponential { offset: bytes.int()?, k: bits(bytes.int()?)? },
            9 => Self::Gamma { offset: bytes.int()? },
            _ => return Err(invalid(format!("unknown encoding {codec}"))),
        })
    }

    /// The stream it is in, if it is in one of its own, or whether it is in
    /// that of bits.
    fn stream(&self) -> Option<Stream> {
        match self {
            Self::External(place) => Some(Stream::External(*place)),
            // A number that is always the same takes no bits.
            Self::Huffman(codes) if codes.len() == 1 && codes[0].0 == 0 => None,
            Self::Beta { bits: 0, .. } => None,
            _ => Some(Stream::Bits),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Stream {
    External(usize),
    Bits,
}

/// The place of a stream among those of a header.
fn place(id: i32, ids: &mut Vec<i32>) -> usize {
    ids.iter().position(|&other| other == id).unwrap_or_else(|| {
        ids.push(id);
        ids.len() - 1
    })
}

/// How a kind of text is written.
#[derive(Debug, Clone)]
enum TextEncoding {
    /// Its length, and then its bytes.
    Length(Encoding, Encoding),
    /// Up to this byte, in the stream of this place.
    Stop(u8, usize),
}

impl TextEncoding {
    fn read(bytes: &mut Bytes, ids: &mut Vec<i32>) -> io::Result<Self> {
        let (codec, size) = (bytes.int()?, bytes.size()?);
        let mut bytes = Bytes(bytes.take(size)?);
        match codec {
            4 => Ok(Self::Length(Encoding::read(&mut bytes, ids)?, Encoding::read(&mut bytes, ids)?)),
            5 => Ok(Self::Stop(bytes.byte()?, place(bytes.int()?, ids))),
            _ => Err(invalid(format!("unknown encoding {codec} of text"))),
        }
    }

    fn streams(&self) -> [Option<Stream>; 2] {
        match self {
            Self::Length(length, bytes) => [length.stream(), bytes.stream()],
            Self::Stop(_, place) => [Some(Stream::External(*place)), None],
        }
    }
}

/// The data that records are made of, in the order of `NUMBERS` and `TEXTS`.
#[derive(Clone, Copy)]
enum Of {
    Flags,
    Kind,
    Sequence,
    Length,
    Position,
    Differences,
    Difference,
    Place,
    Base,
    Substitution,
    Deleted,
    Skipped,
    // Those before are what the bases of reads need; the rest is only read
    // where it shares a stream with them.
    Group,
    MateFlags,
    MateSequence,
    MatePosition,
    TemplateLength,
    MateDistance,
    Tags,
    Padding,
    Clipped,
    MappingQuality,
    Quality,
}

const NUMBERS: [&[u8; 2]; 23] = [
    b"BF", b"CF", b"RI", b"RL", b"AP", b"FN", b"FC", b"FP", b"BA", b"BS", b"DL", b"RS", b"RG", b"MF", b"NS", b"NP",
    b"TS", b"NF", b"TL", b"PD", b"HC", b"MQ", b"QS",
];
/// How many of `NUMBERS` are needed for the bases.
const NEEDED_NUMBERS: usize = 12;

#[derive(Clone, Copy)]
enum Text {
    Inserted,
    SoftClipped,
    Bases,
    Name,
    Qualities,
}

const TEXTS: [&[u8; 2]; 5] = [b"IN", b"SC", b"BB", b"RN", b"QQ"];
const NEEDED_TEXTS: usize = 3;

/// How the records of a container are written.
struct Scheme {
    names: bool,
    /// Whether positions are relative to the read before.
    relative: bool,
    /// Whether reads that differ from it need the reference.
    referenced: bool,
    /// The base that is there instead of each of A, C, G, T and others, by
    /// four codes.
    substitutions: [[u8; 4]; 5],
    /// The tags that a record of each kind has.
    tags: Vec<Vec<i32>>,
    numbers: [Option<Encoding>; NUMBERS.len()],
    texts: [Option<TextEncoding>; TEXTS.len()],
    tag_values: Vec<(i32, TextEncoding)>,
    /// Which of them are read: what is needed, and what shares a stream with
    /// something that is read.
    read: Chosen,
    /// The ids of the streams, by their place.
    ids: Vec<i32>,
    /// Whether to decompress each of them.
    needed: Vec<bool>,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
struct Chosen {
    numbers: [bool; NUMBERS.len()],
    texts: [bool; TEXTS.len()],
    tags: Vec<bool>,
    /// Whether anything is that is not needed, and of what comes after the
    /// bases of a record.
    others: bool,
    last: bool,
}

impl Scheme {
    fn read(contents: &[u8]) -> io::Result<Self> {
        let mut bytes = Bytes(contents);
        let mut scheme = Self {
            names: true,
            relative: true,
            referenced: true,
            substitutions: [[b'N'; 4]; 5],
            tags: vec![Vec::new()],
            numbers: Default::default(),
            texts: Default::default(),
            tag_values: Vec::new(),
            read: Chosen::default(),
            ids: Vec::new(),
            needed: Vec::new(),
        };
        let size = bytes.size()?;
        let mut map = Bytes(bytes.take(size)?);
        for _ in 0..map.int()? {
            match &map.array()? {
                b"RN" => scheme.names = map.byte()? != 0,
                b"AP" => scheme.relative = map.byte()? != 0,
                b"RR" => scheme.referenced = map.byte()? != 0,
                b"SM" => scheme.substitutions = substitutions(map.array()?),
                b"TD" => {
                    let size = map.size()?;
                    let mut text = map.take(size)?;
                    text = text.strip_suffix(b"\0").unwrap_or(text);
                    let ids = |tags: &[u8]| {
                        let (tags, _) = tags.as_chunks();
                        tags.iter().map(|&[a, b, kind]| i32::from_be_bytes([0, a, b, kind])).collect()
                    };
                    scheme.tags = text.split(|&byte| byte == 0).map(ids).collect();
                }
                _ => return Err(invalid("unknown entry of a compression header")),
            }
        }
        let size = bytes.size()?;
        let mut map = Bytes(bytes.take(size)?);
        for _ in 0..map.int()? {
            let key = map.array()?;
            if let Some(number) = NUMBERS.iter().position(|name| **name == key) {
                scheme.numbers[number] = Some(Encoding::read(&mut map, &mut scheme.ids)?);
            } else if let Some(text) = TEXTS.iter().position(|name| **name == key) {
                scheme.texts[text] = Some(TextEncoding::read(&mut map, &mut scheme.ids)?);
            } else {
                // Of versions before, and never used.
                map.int()?;
                let size = map.size()?;
                map.take(size)?;
            }
        }
        let size = bytes.size()?;
        let mut map = Bytes(bytes.take(size)?);
        for _ in 0..map.int()? {
            let tag = map.int()?;
            scheme.tag_values.push((tag, TextEncoding::read(&mut map, &mut scheme.ids)?));
        }
        scheme.choose();
        Ok(scheme)
    }

    /// Find out what to read, and which streams that takes. What is chosen
    /// already stays so.
    fn choose(&mut self) {
        let read = &mut self.read;
        read.numbers[..NEEDED_NUMBERS].fill(true);
        read.texts[..NEEDED_TEXTS].fill(true);
        read.tags.resize(self.tag_values.len(), false);
        let mut needed = Vec::new();
        let mut choose = |streams: [Option<Stream>; 2], read: &mut bool| {
            let streams = streams.into_iter().flatten();
            *read |= streams.clone().any(|stream| needed.contains(&stream));
            if *read {
                needed.extend(streams);
            }
            needed.sort_unstable();
            needed.dedup();
            needed.len()
        };
        let mut before = usize::MAX;
        loop {
            let mut number = 0;
            for (text, read) in self.texts.iter().zip(&mut read.texts) {
                number = choose(text.as_ref().map_or([None; 2], TextEncoding::streams), read);
            }
            for ((_, text), read) in self.tag_values.iter().zip(&mut read.tags) {
                number = choose(text.streams(), read);
            }
            // Which tags a record has is one of the numbers.
            read.numbers[Of::Tags as usize] |= read.tags.contains(&true);
            for (encoding, read) in self.numbers.iter().zip(&mut read.numbers) {
                number = choose([encoding.as_ref().and_then(Encoding::stream), None], read);
            }
            if number == before {
                break;
            }
            before = number;
        }
        self.needed = (0..self.ids.len()).map(|place| needed.contains(&Stream::External(place))).collect();
        read.others = read.numbers[NEEDED_NUMBERS..].contains(&true) || read.texts[NEEDED_TEXTS..].contains(&true);
        read.last = read.numbers[Of::MappingQuality as usize] || read.numbers[Of::Quality as usize];
    }

    /// Get past a number, if it is in the way.
    #[inline(always)]
    fn skip(&self, of: Of, streams: &mut Streams) -> io::Result<()> {
        match &self.numbers[of as usize] {
            Some(encoding) if self.read.numbers[of as usize] => streams.int(encoding).map(drop),
            _ => Ok(()),
        }
    }

    /// Get past a text, if it is in the way.
    fn skip_text(&self, of: Text, streams: &mut Streams, skipped: &mut Vec<u8>) -> io::Result<()> {
        match &self.texts[of as usize] {
            Some(encoding) if self.read.texts[of as usize] => streams.text(encoding, skipped).map(drop),
            _ => Ok(()),
        }
    }

    /// Get past qualities, if they are in the way.
    fn skip_qualities(&self, number: usize, streams: &mut Streams, skipped: &mut Vec<u8>) -> io::Result<()> {
        match &self.numbers[Of::Quality as usize] {
            Some(encoding) if self.read.numbers[Of::Quality as usize] => streams.bytes(encoding, number, skipped),
            _ => Ok(()),
        }
    }
}

/// Which base a code says that a read has where the reference has another. For
/// each of A, C, G, T and N there is a byte with the codes of the four others,
/// in that order.
fn substitutions(codes: [u8; 5]) -> [[u8; 4]; 5] {
    const BASES: [u8; 5] = *b"ACGTN";
    std::array::from_fn(|reference| {
        let mut bases = [b'N'; 4];
        let others = BASES.into_iter().filter(|&base| base != BASES[reference]);
        for (other, base) in others.enumerate() {
            bases[usize::from(codes[reference] >> (6 - 2 * other) & 3)] = base;
        }
        bases
    })
}

/// Which of the substitutions are those of a base of the reference.
const REFERENCE_CODES: [u8; 256] = {
    let mut codes = [4; 256];
    codes[b'A' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes
};

/// The streams of a slice, as far as they have been read.
struct Streams<'a> {
    external: Vec<Bytes<'a>>,
    /// Bits, the first of a byte in its top bit, and how many are read.
    bits: &'a [u8],
    read: usize,
}

impl<'a> Streams<'a> {
    fn bit(&mut self) -> io::Result<u32> {
        let byte = self.bits.get(self.read / 8).ok_or_else(Bytes::ended)?;
        let bit = byte >> (7 - self.read % 8) & 1;
        self.read += 1;
        Ok(u32::from(bit))
    }

    /// A number of so many bits, up to 32.
    fn number(&mut self, bits: u32) -> io::Result<u32> {
        (0..bits).try_fold(0, |number, _| Ok(number << 1 | self.bit()?))
    }

    /// A number that is written in bits.
    fn packed(&mut self, encoding: &Encoding) -> io::Result<i32> {
        let corrupt = || invalid("corrupt bits");
        Ok(match encoding {
            Encoding::External(_) => unreachable!("it has a stream of its own"),
            Encoding::Huffman(codes) => {
                // Codes of a length are consecutive, and follow those that are
                // shorter.
                let (mut code, mut length, mut next) = (0_u64, 0, 0_u64);
                for &(bits, number) in codes {
                    while length < bits {
                        code = code << 1 | u64::from(self.bit()?);
                        next <<= 1;
                        length += 1;
                    }
                    if code == next {
                        return Ok(number);
                    }
                    next += 1;
                }
                return Err(corrupt());
            }
            &Encoding::Beta { offset, bits } => (self.number(bits)? as i32).wrapping_sub(offset),
            &Encoding::Subexponential { offset, k } => {
                let mut ones = 0;
                while self.bit()? == 1 {
                    ones += 1;
                }
                let number = match ones {
                    0 => self.number(k)?,
                    _ if ones + k > 32 => return Err(corrupt()),
                    _ => 1 << (ones + k - 1) | self.number(ones + k - 1)?,
                };
                (number as i32).wrapping_sub(offset)
            }
            &Encoding::Gamma { offset } => {
                let mut zeros = 0;
                while self.bit()? == 0 {
                    zeros += 1;
                }
                if zeros > 31 {
                    return Err(corrupt());
                }
                ((1 << zeros | self.number(zeros)?) as i32).wrapping_sub(offset)
            }
        })
    }

    #[inline(always)]
    fn int(&mut self, encoding: &Encoding) -> io::Result<i32> {
        match encoding {
            &Encoding::External(place) => self.external[place].int(),
            packed => self.packed(packed),
        }
    }

    #[inline(always)]
    fn byte(&mut self, encoding: &Encoding) -> io::Result<u8> {
        match encoding {
            &Encoding::External(place) => self.external[place].byte(),
            packed => Ok(self.packed(packed)? as u8),
        }
    }

    /// Append text to `output`, and say how long it is.
    fn text(&mut self, encoding: &TextEncoding, output: &mut Vec<u8>) -> io::Result<usize> {
        match encoding {
            TextEncoding::Length(length, bytes) => {
                let length = usize::try_from(self.int(length)?).map_err(|_| invalid("negative length"))?;
                self.bytes(bytes, length, output)?;
                Ok(length)
            }
            &TextEncoding::Stop(stop, place) => {
                let stream = &mut self.external[place];
                let length = memchr::memchr(stop, stream.0).ok_or_else(Bytes::ended)?;
                output.extend_from_slice(stream.take(length)?);
                stream.byte()?;
                Ok(length)
            }
        }
    }

    /// Append so many bytes to `output`.
    fn bytes(&mut self, encoding: &Encoding, length: usize, output: &mut Vec<u8>) -> io::Result<()> {
        match encoding {
            &Encoding::External(place) => output.extend_from_slice(self.external[place].take(length)?),
            encoding => {
                if length > MOST_BASES {
                    return Err(invalid("a read is too long"));
                }
                for _ in 0..length {
                    output.push(self.byte(encoding)?);
                }
            }
        }
        Ok(())
    }
}

/// A sequence of the reference, as the header of a file names it.
struct Target {
    name: Vec<u8>,
    checksum: Option<[u8; 16]>,
}

/// What all containers of a file need.
struct Header {
    targets: Vec<Target>,
    reference: Option<Arc<Reference>>,
}

impl Header {
    fn read(text: &[u8], reference: Option<Arc<Reference>>) -> Self {
        let of = |line: &[u8]| {
            let mut target = Target { name: Vec::new(), checksum: None };
            for field in line.split(|&byte| byte == b'\t') {
                if let Some(name) = field.strip_prefix(b"SN:") {
                    target.name = name.to_vec();
                } else if let Some(checksum) = field.strip_prefix(b"M5:") {
                    target.checksum = checksum_of(checksum);
                }
            }
            target
        };
        let lines = text.split(|&byte| byte == b'\n').map(|line| line.strip_suffix(b"\r").unwrap_or(line));
        let targets = lines.filter(|line| line.starts_with(b"@SQ\t")).map(of).collect();
        Self { targets, reference }
    }

    fn target(&self, id: i32) -> io::Result<(&Target, &Reference)> {
        let target = usize::try_from(id).ok().and_then(|id| self.targets.get(id));
        let target = target.ok_or_else(|| invalid("a read is of a sequence that the header does not name"))?;
        let reference = self.reference.as_deref().ok_or_else(|| {
            invalid("CRAM has only how reads differ from a reference genome, whose FASTA file is needed (--reference)")
        })?;
        Ok((target, reference))
    }
}

/// A checksum of hexadecimal digits.
fn checksum_of(digits: &[u8]) -> Option<[u8; 16]> {
    let digits = std::str::from_utf8(digits).ok()?;
    let number = u128::from_str_radix(digits, 16).ok().filter(|_| digits.len() == 32)?;
    Some(number.to_be_bytes())
}

/// The part of the reference that reads are compared with.
#[derive(Default)]
struct Window {
    /// The sequence it is of, or `None` if it came with the slice, or if there
    /// is none.
    id: Option<i32>,
    /// Whether all of the sequence was compared with its checksum, and not only
    /// the part that the slice needs.
    checked: bool,
    /// Whether it is the part that the slice needs, and stays that.
    fixed: bool,
    start: u64,
    /// The length of the whole sequence.
    length: u64,
    bases: Vec<u8>,
}

impl Window {
    /// Bases read at a time where reads are of several sequences: few, as the
    /// next read may be anywhere.
    const SIZE: u64 = if cfg!(test) { 64 } else { 4 * 1024 };

    /// Have no reference, for which all bases are 'N'.
    fn clear(&mut self) {
        self.bases.clear();
        *self = Self { bases: std::mem::take(&mut self.bases), ..Self::default() };
    }

    /// Append the bases of the sequence from `start` to `end` to `output`, and
    /// 'N' for those after its last.
    #[inline(always)]
    fn copy(&mut self, header: &Header, start: u64, end: u64, output: &mut Vec<u8>) -> io::Result<()> {
        if let Some(from) = start.checked_sub(self.start)
            && let Some(bases) = self.bases.get(from as usize..(end - self.start) as usize)
        {
            output.extend_from_slice(bases);
            return Ok(());
        }
        self.copy_more(header, start, end, output)
    }

    #[cold]
    fn copy_more(&mut self, header: &Header, start: u64, end: u64, output: &mut Vec<u8>) -> io::Result<()> {
        let last = end.min(self.length);
        if start < last {
            if start < self.start || last > self.start + self.bases.len() as u64 {
                let id = self.id.ok_or_else(|| invalid("a read is outside of the reference that its slice has"))?;
                self.check(id, header)?;
                let (target, reference) = header.target(id)?;
                if self.fixed {
                    // (Slices should have all that their reads need.)
                    reference.read(&target.name, start, last, output)?;
                    output.resize(output.len() + (end - last) as usize, b'N');
                    return Ok(());
                }
                self.bases.clear();
                self.start = start;
                let end = last.max(start + Self::SIZE).min(self.length);
                reference.read(&target.name, start, end, &mut self.bases)?;
            }
            output.extend_from_slice(&self.bases[(start - self.start) as usize..(last - self.start) as usize]);
        }
        output.resize(output.len() + (end - start.max(last)) as usize, b'N');
        Ok(())
    }

    /// Move to another sequence.
    fn move_to(&mut self, id: i32, header: &Header) -> io::Result<()> {
        if self.id != Some(id) {
            let (target, reference) = header.target(id)?;
            self.clear();
            (self.id, self.length) = (Some(id), reference.length(&target.name)?);
        }
        Ok(())
    }

    /// Compare all of the sequence with its checksum, if that is known.
    fn check(&mut self, id: i32, header: &Header) -> io::Result<()> {
        let (target, reference) = header.target(id)?;
        if !self.checked
            && let Some(checksum) = target.checksum
            && !reference.is(&target.name, checksum)?
        {
            return Err(other_reference(target));
        }
        self.checked = true;
        Ok(())
    }
}

#[cold]
fn other_reference(target: &Target) -> io::Error {
    let name = String::from_utf8_lossy(&target.name);
    invalid(format!("the file was made with another reference genome: '{name}' differs"))
}

/// How often the k-mers of the part of the reference that a slice needs occur in
/// its reads, where those are as the reference.
struct Depth {
    k: usize,
    /// Whether the slice is counted like this.
    on: bool,
    /// For every base, how many more reads have the k-mer that starts there than
    /// have the one before it.
    changes: Vec<i32>,
    /// Those of the read at hand: where one starts in the read and in the
    /// reference, and how many k-mers it has.
    stretches: Vec<(usize, u64, usize)>,
    /// The bases of that read, if it has any difference.
    read: Vec<u8>,
    /// How many reads have each k-mer, zero for those that are not only of A, C,
    /// G and T, and where there are k-mers with more, one after the other.
    weights: Vec<u32>,
    weighted: Vec<Range<usize>>,
}

impl Depth {
    fn new(k: usize) -> Self {
        Self {
            k,
            on: false,
            changes: Vec::new(),
            stretches: Vec::new(),
            read: Vec::new(),
            weights: Vec::new(),
            weighted: Vec::new(),
        }
    }

    /// Start with a slice that needs `window` of the reference, if the depth of
    /// its container makes that worthwhile.
    fn start(&mut self, window: &Window, enough: bool) {
        self.on = enough && window.bases.len() >= self.k;
        self.weights.clear();
        self.weighted.clear();
        self.changes.clear();
        if self.on {
            self.changes.resize(window.bases.len() + 1, 0);
        }
    }

    /// The k-mers of `length` bases of a read that are those of the reference
    /// from `from` on: where they start in the window, and how many there are.
    #[inline(always)]
    fn kmers(&self, window: &Window, from: u64, length: usize) -> Option<(usize, usize)> {
        let start = usize::try_from(from.checked_sub(window.start)?).ok()?;
        let end = start.checked_add(length)?;
        (length >= self.k && end <= window.bases.len()).then(|| (start, length - self.k + 1))
    }

    #[inline(always)]
    fn add(&mut self, start: usize, kmers: usize) {
        self.changes[start] += 1;
        self.changes[start + kmers] -= 1;
    }

    /// Have a stretch of the read at hand counted by the reference, if that has
    /// all of it and it is long enough.
    fn add_stretch(&mut self, window: &Window, start: usize, from: u64, length: usize) {
        if let Some((at, kmers)) = self.kmers(window, from, length)
            && kmers >= LEAST_LEFT_OUT
        {
            self.add(at, kmers);
            self.stretches.push((start, from, kmers));
        }
    }

    /// Append what is left of the read at hand to `bases`, as reads of their
    /// own, which end at `ends`: all its k-mers but those of its stretches.
    fn leave_out(&mut self, bases: &mut Vec<u8>, ends: &mut Vec<usize>) {
        let Some(kmers) = (self.read.len() + 1).checked_sub(self.k) else {
            return;
        };
        let mut next = 0;
        let all = self.stretches.iter().map(|&(start, _, kmers)| (start, start + kmers));
        for (start, end) in all.chain([(kmers, kmers)]) {
            if start > next {
                bases.extend_from_slice(&self.read[next..start + self.k - 1]);
                ends.push(bases.len());
            }
            next = end;
        }
    }

    /// Find the weights, once all reads of the slice have been added.
    fn finish(&mut self, window: &Window) {
        if !self.on {
            return;
        }
        let (bases, k) = (&window.bases, self.k);
        let is_base = |base: u8| REFERENCE_CODES[usize::from(base)] < 4;
        // The first k-mer that has only bases since the last that is none.
        let mut first = bases[..k - 1].iter().rposition(|&base| !is_base(base)).map_or(0, |at| at + 1);
        let (mut depth, mut start) = (0, None);
        for (at, &last) in bases[k - 1..].iter().enumerate() {
            depth += self.changes[at];
            if !is_base(last) {
                first = at + k;
            }
            let weight = if first <= at { depth as u32 } else { 0 };
            self.weights.push(weight);
            match (weight, start) {
                (1.., None) => start = Some(at),
                (0, Some(from)) => {
                    self.weighted.push(from..at);
                    start = None;
                }
                _ => {}
            }
        }
        self.weighted.extend(start.map(|from| from..self.weights.len()));
    }
}

/// What a thread decodes containers with, one after the other.
#[derive(Default)]
pub(crate) struct Decoder {
    unzip: Unzip,
    window: Window,
    /// The bases of the reads of a slice, and where each ends.
    bases: Vec<u8>,
    ends: Vec<usize>,
    /// How many reads the slice has, and their bases, also those that are not
    /// among those above but counted by the reference.
    counted: (u64, u64),
    depth: Option<Depth>,
    /// What is read only to skip it.
    skipped: Vec<u8>,
    /// Bytes of the streams of the last slice that no read had.
    #[cfg(test)]
    left: usize,
}

impl Decoder {
    /// One for the reads of files as they are, or if `weighted` says the length
    /// of k-mers, of both strands, for what [`Self::reads`] and
    /// [`Self::weighted`] have together.
    pub(crate) fn new(weighted: Option<usize>) -> Self {
        Self { depth: weighted.map(Depth::new), ..Self::default() }
    }

    /// Stretches of the reference whose k-mers the slice that was decoded last
    /// has beside those of its reads, and how often it has each.
    pub(crate) fn weighted(&self) -> impl Iterator<Item = (&[u8], &[u32])> {
        let depth = self.depth.iter().filter(|depth| depth.on);
        depth.flat_map(|depth| {
            depth.weighted.iter().map(|range| {
                (&self.window.bases[range.start..range.end + depth.k - 1], &depth.weights[range.clone()])
            })
        })
    }

    /// The reads that were decoded last.
    pub(crate) fn reads(&self) -> impl Iterator<Item = &[u8]> {
        let mut start = 0;
        self.ends.iter().map(move |&end| &self.bases[std::mem::replace(&mut start, end)..end])
    }

    /// Decode the next slice of a container into [`Self::reads`].
    fn slice(&mut self, bytes: &mut Bytes, scheme: &Scheme, container: &Container) -> io::Result<()> {
        let header = &*container.header;
        self.bases.clear();
        self.ends.clear();
        self.counted = (0, 0);
        let contents = Block::of_kind(bytes, SLICE_HEADER)?.contents(&mut self.unzip)?;
        let mut slice = Bytes(&contents);
        let (sequence, start, span) = (slice.int()?, slice.int()?, slice.int()?);
        let records = slice.size()?;
        slice.long()?;
        let blocks = slice.size()?;
        slice.ints()?;
        let embedded = slice.int()?;
        let checksum: [u8; 16] = slice.array()?;

        let mut core = Vec::new();
        let mut streams = vec![Vec::new(); scheme.ids.len()];
        let mut reference = None;
        for _ in 0..blocks {
            let block = Block::read(bytes)?;
            match block.kind {
                CORE => core = block.contents(&mut self.unzip)?,
                EXTERNAL => {
                    if embedded >= 0 && block.id == embedded {
                        reference = Some(block.contents(&mut self.unzip)?);
                    } else if let Some(place) = scheme.ids.iter().position(|&id| id == block.id)
                        && scheme.needed[place]
                    {
                        streams[place] = block.contents(&mut self.unzip)?;
                    }
                }
                _ => return Err(invalid("a block is missing")),
            }
        }
        self.window.clear();
        if let Some(bases) = reference {
            // (Reads do not go beyond it, or have 'N' there.)
            let start = u64::from(start.unsigned_abs().saturating_sub(1));
            let length = start + bases.len() as u64;
            self.window = Window { start, length, bases: bases.to_ascii_uppercase(), ..Window::default() };
        } else if sequence >= 0 && scheme.referenced {
            let window = &mut self.window;
            window.move_to(sequence, header)?;
            if checksum == [0; 16] {
                window.check(sequence, header)?;
            }
            let negative = |_| invalid("a slice is nowhere in the reference");
            let start = u64::try_from(i64::from(start) - 1).map_err(negative)?;
            let end = start + u64::try_from(span).map_err(negative)?;
            let (target, reference) = header.target(sequence)?;
            (window.start, window.fixed) = (start, true);
            reference.read(&target.name, start, end.min(window.length), &mut window.bases)?;
            if checksum != [0; 16] && Md5::of(&window.bases) != checksum {
                return Err(other_reference(target));
            }
        }
        if let Some(depth) = &mut self.depth {
            let all = self.window.bases.len() as u64 * container.slices as u64;
            depth.start(&self.window, sequence != SEVERAL && container.bases >= LEAST_DEPTH * all);
        }
        let mut streams = Streams {
            external: streams.iter().map(|stream| Bytes(stream)).collect(),
            bits: &core,
            read: 0,
        };
        let mut position = i64::from(start);
        for _ in 0..records {
            self.record(&mut streams, scheme, header, sequence, &mut position)?;
        }
        if let Some(depth) = &mut self.depth {
            depth.finish(&self.window);
        }
        #[cfg(test)]
        {
            self.left = streams.external.iter().map(|stream| stream.0.len()).sum();
        }
        Ok(())
    }

    /// Decode a record, whose read starts after `position`, or there.
    fn record(
        &mut self,
        streams: &mut Streams,
        scheme: &Scheme,
        header: &Header,
        sequence: i32,
        position: &mut i64,
    ) -> io::Result<()> {
        let number = |of: Of| {
            scheme.numbers[of as usize].as_ref().ok_or_else(|| {
                let name = String::from_utf8_lossy(NUMBERS[of as usize]);
                invalid(format!("there is no encoding of {name}"))
            })
        };
        let text = |of: Text| {
            scheme.texts[of as usize].as_ref().ok_or_else(|| {
                let name = String::from_utf8_lossy(TEXTS[of as usize]);
                invalid(format!("there is no encoding of {name}"))
            })
        };
        let skipped = &mut self.skipped;
        skipped.clear();

        let flags = streams.int(number(Of::Flags)?)?;
        let kind = streams.int(number(Of::Kind)?)?;
        let several = sequence == SEVERAL;
        let sequence = match several {
            true => streams.int(number(Of::Sequence)?)?,
            false => sequence,
        };
        let length = usize::try_from(streams.int(number(Of::Length)?)?).map_err(|_| invalid("negative length"))?;
        let at = i64::from(streams.int(number(Of::Position)?)?);
        *position = if scheme.relative { *position + at } else { at };
        if scheme.read.others {
            scheme.skip(Of::Group, streams)?;
            if scheme.names {
                scheme.skip_text(Text::Name, streams, skipped)?;
            }
            if kind & DETACHED != 0 {
                scheme.skip(Of::MateFlags, streams)?;
                if !scheme.names {
                    scheme.skip_text(Text::Name, streams, skipped)?;
                }
                scheme.skip(Of::MateSequence, streams)?;
                scheme.skip(Of::MatePosition, streams)?;
                scheme.skip(Of::TemplateLength, streams)?;
            } else if kind & MATE_FOLLOWS != 0 {
                scheme.skip(Of::MateDistance, streams)?;
            }
            if scheme.read.numbers[Of::Tags as usize] {
                let tags = streams.int(number(Of::Tags)?)?;
                let tags = usize::try_from(tags).ok().and_then(|tags| scheme.tags.get(tags));
                for tag in tags.ok_or_else(|| invalid("unknown tags"))? {
                    let value = scheme.tag_values.iter().position(|(other, _)| other == tag);
                    let value = value.ok_or_else(|| invalid("there is no encoding of a tag"))?;
                    if scheme.read.tags[value] {
                        streams.text(&scheme.tag_values[value].1, skipped)?;
                    }
                }
            }
        }

        let first = self.bases.len();
        if length > MOST_BASES - first.min(MOST_BASES) {
            return Err(invalid("a read is too long"));
        }
        let kept = flags & REPEATS == 0;
        let has_bases = kind & NO_BASES == 0;
        if kept {
            self.counted.0 += 1;
            self.counted.1 += if has_bases { length as u64 } else { 0 };
        }
        // Whether to only count what is as the reference, and where that starts.
        let mut depth = self.depth.as_mut().filter(|depth| depth.on);
        let weighted = depth.is_some();
        depth = depth.filter(|_| kept && has_bases && flags & UNMAPPED == 0);
        let mut same = 0;
        let mut read = Vec::new();
        let bases = match &mut depth {
            Some(depth) => {
                read = std::mem::take(&mut depth.read);
                read.clear();
                depth.stretches.clear();
                &mut read
            }
            None => &mut self.bases,
        };
        if flags & UNMAPPED != 0 {
            if kind & NO_BASES == 0 {
                streams.bytes(number(Of::Base)?, length, bases)?;
            }
        } else {
            let window = &mut self.window;
            match several {
                true if sequence >= 0 && scheme.referenced => window.move_to(sequence, header)?,
                true => window.clear(),
                false => {}
            }
            // Where in the reference, and which base of the read, comes next.
            let mut from = u64::try_from(*position - 1).map_err(|_| invalid("a read has no position"))?;
            let mut done = 0;
            // With no reference at all, bases are all given.
            let copy = |window: &mut Window, from: u64, number: usize, bases: &mut Vec<u8>| match window.length {
                0 => {
                    bases.resize(bases.len() + number, b'N');
                    Ok(())
                }
                _ => window.copy(header, from, from + number as u64, bases),
            };
            let mut place = 0;
            let differences = streams.int(number(Of::Differences)?)?;
            if differences == 0
                && !scheme.read.last
                && let Some(depth) = &mut depth
                && let Some((at, kmers)) = depth.kmers(window, from, length)
            {
                depth.add(at, kmers);
                depth.read = read;
                return Ok(());
            }
            for _ in 0..differences {
                let what = streams.byte(number(Of::Difference)?)?;
                place += i64::from(streams.int(number(Of::Place)?)?);
                let gap = usize::try_from(place - 1).ok().and_then(|place| match place.checked_sub(done) {
                    // Qualities may be those of bases that were given before.
                    None if matches!(what, b'Q' | b'q') => Some(0),
                    gap => gap,
                });
                let gap = gap.filter(|gap| gap + done <= length).ok_or_else(|| invalid("corrupt read"))?;
                copy(window, from, gap, bases)?;
                (from, done) = (from + gap as u64, done + gap);
                let is_other = !matches!(what, b'P' | b'H' | b'Q' | b'q');
                if is_other && let Some(depth) = &mut depth {
                    depth.add_stretch(window, same, from - (done - same) as u64, done - same);
                }
                let size = |size: i32| u64::try_from(size).map_err(|_| invalid("corrupt read"));
                match what {
                    b'X' => {
                        let code = usize::from(streams.byte(number(Of::Substitution)?)?);
                        copy(window, from, 1, bases)?;
                        let base = bases.last_mut().expect("one was copied");
                        let others = &scheme.substitutions[usize::from(REFERENCE_CODES[usize::from(*base)])];
                        *base = *others.get(code).ok_or_else(|| invalid("corrupt read"))?;
                        (from, done) = (from + 1, done + 1);
                    }
                    b'B' => {
                        bases.push(streams.byte(number(Of::Base)?)?);
                        scheme.skip_qualities(1, streams, skipped)?;
                        (from, done) = (from + 1, done + 1);
                    }
                    b'I' => done += streams.text(text(Text::Inserted)?, bases)?,
                    b'S' => done += streams.text(text(Text::SoftClipped)?, bases)?,
                    b'i' => {
                        bases.push(streams.byte(number(Of::Base)?)?);
                        done += 1;
                    }
                    b'b' => {
                        let number = streams.text(text(Text::Bases)?, bases)?;
                        (from, done) = (from + number as u64, done + number);
                    }
                    b'D' => from += size(streams.int(number(Of::Deleted)?)?)?,
                    b'N' => from += size(streams.int(number(Of::Skipped)?)?)?,
                    // What is left says nothing of bases.
                    b'P' => scheme.skip(Of::Padding, streams)?,
                    b'H' => scheme.skip(Of::Clipped, streams)?,
                    b'Q' => scheme.skip_qualities(1, streams, skipped)?,
                    b'q' => scheme.skip_text(Text::Qualities, streams, skipped)?,
                    _ => return Err(invalid("unknown difference of a read")),
                }
                if is_other {
                    same = done;
                }
            }
            let left = length.checked_sub(done).ok_or_else(|| invalid("corrupt read"))?;
            copy(window, from, left, bases)?;
            if let Some(depth) = &mut depth {
                depth.add_stretch(window, same, from - (done - same) as u64, length - same);
            }
            scheme.skip(Of::MappingQuality, streams)?;
        }
        if kind & HAS_QUALITIES != 0 {
            scheme.skip_qualities(length, streams, skipped)?;
        }
        if let Some(depth) = depth {
            depth.read = read;
            depth.leave_out(&mut self.bases, &mut self.ends);
            return Ok(());
        }
        if !kept {
            self.bases.truncate(first);
            return Ok(());
        }
        if !has_bases {
            self.bases.truncate(first);
        }
        // (Which strand it is of does not matter for weights.)
        if flags & REVERSE != 0 && !weighted {
            turn_around(&mut self.bases[first..]);
        }
        self.ends.push(self.bases.len());
        Ok(())
    }
}

/// Make bases their reverse complement. What is none of A, C, G and T becomes
/// something else that is none.
fn turn_around(bases: &mut [u8]) {
    // A and T differ in the bits of 0x15, and C and G in that of 4; of the four,
    // C and G have that of 2.
    for base in &mut *bases {
        *base ^= if *base & 2 == 0 { 0x15 } else { 4 };
    }
    bases.reverse();
}

/// Some thousands of reads, as they are in the file.
pub(crate) struct Container {
    header: Arc<Header>,
    bytes: Vec<u8>,
    /// Which one of the file it is, counted from one.
    number: u64,
    /// Bases of its reads, and how many slices they are in.
    bases: u64,
    slices: usize,
}

impl Container {
    /// Have `visit` take the reads that `decoder` has after each slice.
    pub(crate) fn decode(
        &self,
        decoder: &mut Decoder,
        mut visit: impl FnMut(&Decoder) -> io::Result<()>,
    ) -> io::Result<()> {
        let about = |error| on_container(self.number, error);
        let mut bytes = Bytes(&self.bytes);
        let scheme = Block::of_kind(&mut bytes, COMPRESSION_HEADER)
            .and_then(|block| block.contents(&mut decoder.unzip))
            .and_then(|contents| Scheme::read(&contents))
            .map_err(about)?;
        while !bytes.0.is_empty() {
            decoder.slice(&mut bytes, &scheme, self).map_err(about)?;
            visit(decoder)?;
        }
        Ok(())
    }
}

/// An error about a container, counted from one.
#[cold]
fn on_container(number: u64, error: io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("CRAM container {number}: {error}"))
}

/// The containers of a file.
pub(crate) struct Containers<R> {
    reader: R,
    header: Arc<Header>,
    number: u64,
}

impl<R: Read> Containers<R> {
    /// Read the header of a file, whose reads need `reference`, unless they
    /// come without one.
    pub(crate) fn new(mut reader: R, reference: Option<Arc<Reference>>) -> io::Result<Self> {
        let mut definition = [0; DEFINITION];
        let read = reader.read_exact(&mut definition);
        read.map_err(|error| match error.kind() {
            io::ErrorKind::UnexpectedEof => invalid("unexpected end of the CRAM header"),
            _ => error,
        })?;
        if definition[..4] != MAGIC {
            return Err(invalid(crate::input::NO_HEADER));
        }
        let (major, minor) = (definition[4], definition[5]);
        if major != 3 {
            return Err(invalid(format!("CRAM version {major}.{minor} is not supported, only 3.0 and 3.1")));
        }
        let empty = Header { targets: Vec::new(), reference: None };
        let mut containers = Self { reader, header: Arc::new(empty), number: 0 };
        let (first, _) = containers.container()?.ok_or_else(|| invalid("unexpected end of the CRAM header"))?;
        let read = Block::of_kind(&mut Bytes(&first.bytes), 0).and_then(|block| block.contents(&mut Unzip::default()));
        let text = read.map_err(|error| invalid(format!("the CRAM header: {error}")))?;
        // It starts with its length, and there may be room after it.
        let mut text = Bytes(&text);
        let length = text.number()? as usize;
        let text = text.0.get(..length).ok_or_else(|| invalid("the CRAM header is cut short"))?;
        containers.header = Arc::new(Header::read(text, reference));
        Ok(containers)
    }

    /// The next container that has reads, or `None` after the last.
    pub(crate) fn next(&mut self) -> io::Result<Option<Container>> {
        loop {
            self.number += 1;
            let number = self.number;
            let Some((container, records)) = self.container().map_err(|error| on_container(number, error))? else {
                return Ok(None);
            };
            // The last has none.
            if records > 0 {
                return Ok(Some(container));
            }
        }
    }

    /// The next container, and how many records it has.
    fn container(&mut self) -> io::Result<Option<(Container, i32)>> {
        // Its header is a few numbers, the first of which is the length of what
        // comes after it.
        let mut head = Vec::with_capacity(64);
        self.read(4, &mut head)?;
        if head.is_empty() {
            return Ok(None);
        }
        // Where its reads are, and how many.
        for _ in 0..3 {
            self.int(&mut head)?;
        }
        let records = self.int(&mut head)?;
        // Reads before it, and its bases, of up to 64 bits; then its blocks, and
        // where slices start.
        self.long(&mut head, 8)?;
        let start = self.long(&mut head, 8)?;
        let bases = Bytes(&head[start..]).long()?;
        self.int(&mut head)?;
        let slices = self.int(&mut head)?;
        for _ in 0..slices {
            self.int(&mut head)?;
        }
        let sum = crc32fast::hash(&head);
        let mut bytes = Vec::new();
        self.read(4, &mut bytes)?;
        if Bytes(&bytes).number()? != sum {
            return Err(invalid("wrong checksum of its header"));
        }
        let length = usize::try_from(Bytes(&head).number()?).unwrap_or(usize::MAX);
        bytes.clear();
        self.read(length, &mut bytes)?;
        match bytes.len() == length {
            true => {
                let (header, slices) = (Arc::clone(&self.header), slices.max(0) as usize);
                Ok(Some((Container { header, bytes, number: self.number, bases, slices }, records)))
            }
            false => Err(Bytes::ended()),
        }
    }

    /// Append a number to `bytes`, and return it.
    fn int(&mut self, bytes: &mut Vec<u8>) -> io::Result<i32> {
        let start = self.long(bytes, 4)?;
        Bytes(&bytes[start..]).int()
    }

    /// Append a number of up to `most` bytes and one, the first of which says
    /// how many there are. Returns where it starts.
    fn long(&mut self, bytes: &mut Vec<u8>, most: u32) -> io::Result<usize> {
        let start = bytes.len();
        self.read(1, bytes)?;
        let more = bytes.get(start).ok_or_else(Bytes::ended)?.leading_ones().min(most);
        self.read(more as usize, bytes)?;
        Ok(start)
    }

    /// Append so many bytes to `bytes`, or fewer if there are no more.
    fn read(&mut self, length: usize, bytes: &mut Vec<u8>) -> io::Result<()> {
        // (Not allocated before it is read: a length may be wrong.)
        (&mut self.reader).take(length as u64).read_to_end(bytes).map(|_| ())
    }
}

/// What became of the containers that other threads decode.
#[derive(Default)]
pub(crate) struct Progress {
    state: Mutex<ProgressState>,
    done: Condvar,
}

#[derive(Default)]
struct ProgressState {
    pending: usize,
    records: u64,
    bases: u64,
    /// Of the first container that could not be decoded.
    error: Option<(u64, io::Error)>,
}

impl Progress {
    /// Records and bases that were counted, or `None` if a container could not
    /// be decoded.
    pub(crate) fn counted(&self) -> Option<(u64, u64)> {
        let state = lock(&self.state);
        state.error.is_none().then_some((state.records, state.bases))
    }

    /// Wait for all containers. What was counted, or what is wrong.
    pub(crate) fn finish(&self) -> io::Result<(u64, u64)> {
        let mut state = lock(&self.state);
        while state.pending > 0 {
            state = wait(&self.done, state);
        }
        match state.error.take() {
            Some((_, error)) => Err(error),
            None => Ok((state.records, state.bases)),
        }
    }
}

/// A container for another thread to decode. However that ends, also if it
/// fails, [`Progress`] knows once this is dropped.
pub(crate) struct Task {
    container: Container,
    progress: Arc<Progress>,
}

impl Task {
    pub(crate) fn new(container: Container, progress: &Arc<Progress>) -> Self {
        lock(&progress.state).pending += 1;
        Self { container, progress: Arc::clone(progress) }
    }

    /// Have `count` take the reads of each slice. Fails only if that does.
    pub(crate) fn run<E>(
        self,
        decoder: &mut Decoder,
        mut count: impl FnMut(&Decoder) -> Result<(), E>,
    ) -> Result<(), E> {
        if self.progress.counted().is_none() {
            return Ok(());
        }
        let mut failed = None;
        let decoded = self.container.decode(decoder, |decoder| {
            if let Err(error) = count(decoder) {
                failed = Some(error);
                return Err(invalid("not counted"));
            }
            let mut state = lock(&self.progress.state);
            state.records += decoder.counted.0;
            state.bases += decoder.counted.1;
            Ok(())
        });
        if let Some(error) = failed {
            return Err(error);
        }
        if let Err(error) = decoded {
            let mut state = lock(&self.progress.state);
            if state.error.as_ref().is_none_or(|(number, _)| self.container.number < *number) {
                state.error = Some((self.container.number, error));
            }
        }
        Ok(())
    }
}

impl Drop for Task {
    fn drop(&mut self) {
        lock(&self.progress.state).pending -= 1;
        self.progress.done.notify_all();
    }
}
