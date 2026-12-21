//! Decoding the adaptive arithmetic coding of CRAM 3.1, which its smallest
//! files have: symbols take a part of a range that is as large as they have
//! been frequent so far.

use std::io;

use super::Bytes;
use super::rans::{MOST, unpacked};
use crate::invalid;

fn corrupt() -> io::Error {
    invalid("corrupt arithmetic coding")
}

/// What a symbol adds to its frequency, and the most that all may have.
const STEP: u32 = 16;
const LIMIT: u32 = (1 << 16) - 17;

/// How frequent symbols have been, more or less by how much.
#[derive(Clone)]
struct Model {
    total: u32,
    symbols: Vec<(u32, u8)>,
}

impl Model {
    fn new(symbols: usize) -> Self {
        Self { total: symbols as u32, symbols: (0..symbols).map(|symbol| (1, symbol as u8)).collect() }
    }

    fn next(&mut self, range: &mut Range, bytes: &mut Bytes) -> io::Result<u8> {
        let wanted = range.frequency(self.total);
        let (mut before, mut at) = (0, 0);
        loop {
            let (frequency, _) = *self.symbols.get(at).ok_or_else(corrupt)?;
            if before + frequency > wanted {
                break;
            }
            before += frequency;
            at += 1;
        }
        let (frequency, symbol) = self.symbols[at];
        range.take(before, frequency, bytes);
        self.symbols[at].0 += STEP;
        self.total += STEP;
        if self.total > LIMIT {
            self.symbols.iter_mut().for_each(|(frequency, _)| *frequency -= *frequency / 2);
            self.total = self.symbols.iter().map(|(frequency, _)| frequency).sum();
        }
        if at > 0 && self.symbols[at].0 > self.symbols[at - 1].0 {
            self.symbols.swap(at, at - 1);
        }
        Ok(symbol)
    }
}

/// The range, and where in it the data is.
struct Range {
    range: u32,
    code: u32,
}

impl Range {
    fn new(bytes: &mut Bytes) -> io::Result<Self> {
        bytes.byte()?;
        Ok(Self { range: u32::MAX, code: u32::from_be_bytes(bytes.array()?) })
    }

    fn frequency(&mut self, total: u32) -> u32 {
        self.range /= total;
        self.code / self.range
    }

    fn take(&mut self, before: u32, frequency: u32, bytes: &mut Bytes) {
        self.code = self.code.wrapping_sub(before * self.range);
        self.range *= frequency;
        while self.range < 1 << 24 {
            self.range <<= 8;
            // (Nothing follows the last symbols.)
            self.code = self.code << 8 | u32::from(bytes.byte().unwrap_or(0));
        }
    }
}

// What was done to a block, by the bits of its first byte.
const ORDER: u8 = 1;
const EXTERNAL: u8 = 4;
const STRIPED: u8 = 8;
const NO_LENGTH: u8 = 16;
const STORED: u8 = 32;
const RUNS: u8 = 64;
const PACKED: u8 = 128;

/// Decode what must be `length` bytes.
pub(super) fn decode(bytes: &mut Bytes, length: usize) -> io::Result<Vec<u8>> {
    decode_within(bytes, length, 0)
}

fn decode_within(bytes: &mut Bytes, length: usize, depth: usize) -> io::Result<Vec<u8>> {
    let flags = bytes.byte()?;
    let has = |flag: u8| flags & flag != 0;
    if (!has(NO_LENGTH) && bytes.seven()? != length) || length > MOST {
        return Err(corrupt());
    }
    if has(STRIPED) {
        let stripes = usize::from(bytes.byte()?);
        if stripes == 0 || depth > 0 {
            return Err(corrupt());
        }
        let sizes: Vec<usize> = (0..stripes).map(|_| bytes.seven()).collect::<io::Result<_>>()?;
        let mut output = vec![0; length];
        for (stripe, size) in sizes.into_iter().enumerate() {
            let length = (length + stripes - 1 - stripe) / stripes;
            let decoded = decode_within(&mut Bytes(bytes.take(size)?), length, depth + 1)?;
            let to = output.iter_mut().skip(stripe).step_by(stripes);
            to.zip(decoded).for_each(|(to, byte)| *to = byte);
        }
        return Ok(output);
    }
    let mut left = length;
    let packed = match has(PACKED) {
        true => {
            let symbols = usize::from(bytes.byte()?);
            let symbols = bytes.take(symbols)?;
            Some((symbols, std::mem::replace(&mut left, bytes.seven()?)))
        }
        false => None,
    };
    if left > MOST {
        return Err(corrupt());
    }
    let mut output = if has(STORED) {
        bytes.take(left)?.to_vec()
    } else if has(EXTERNAL) {
        return Err(invalid("bases are compressed with bzip2, which merkat does not read"));
    } else if left == 0 {
        Vec::new()
    } else {
        symbols(bytes, left, has(ORDER), has(RUNS))?
    };
    if let Some((symbols, length)) = packed {
        output = unpacked(&output, symbols, length)?;
    }
    Ok(output)
}

/// Decode symbols, each by those that followed the one before it if they do
/// `follow`, and by how often it is repeated if there are `runs`.
fn symbols(bytes: &mut Bytes, length: usize, follow: bool, runs: bool) -> io::Result<Vec<u8>> {
    let number = match bytes.byte()? {
        0 => 256,
        number => usize::from(number),
    };
    let mut models = vec![Model::new(number); if follow { number } else { 1 }];
    // Lengths of runs are written as digits of up to 3, the last of which is
    // less, by the symbol first, and then by which digit it is.
    let mut digits = vec![Model::new(4); if runs { 258 } else { 0 }];
    let mut range = Range::new(bytes)?;
    let mut output = Vec::with_capacity(length);
    let mut last = 0;
    while output.len() < length {
        let model = models.get_mut(if follow { usize::from(last) } else { 0 }).ok_or_else(corrupt)?;
        last = model.next(&mut range, bytes)?;
        let mut more = 0;
        if runs {
            let mut context = usize::from(last);
            loop {
                let digit = digits[context].next(&mut range, bytes)?;
                more += usize::from(digit);
                context = if context < 256 { 256 } else { 257 };
                if digit < 3 || more > length {
                    break;
                }
            }
        }
        if more >= length - output.len() {
            return Err(corrupt());
        }
        output.resize(output.len() + 1 + more, last);
    }
    Ok(output)
}
