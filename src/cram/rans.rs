//! Decoding rANS, which CRAM compresses most of its blocks with: that of CRAM
//! 3.0, four states that take a byte at a time ("4x8"), and that of CRAM 3.1,
//! 4 or 32 states that take two, with steps that come after it ("Nx16").
//!
//! A state holds a number whose lowest bits say which symbol comes next, by
//! ranges of as many numbers as the symbol is frequent. What decodes a symbol
//! is looked up at once, in a table of all those numbers.

use std::io;

use super::Bytes;
use crate::invalid;

/// Bits of frequencies: they add up to `1 << BITS`.
const BITS: u32 = 12;
const TOTAL: usize = 1 << BITS;
/// Decoded bytes of a block at most, which is far more than files have.
pub(super) const MOST: usize = 1 << 30;

fn corrupt() -> io::Error {
    invalid("corrupt rANS data")
}

/// What the lowest bits of a state stand for.
#[derive(Clone, Copy, Default)]
struct Symbol {
    frequency: u16,
    /// Which of the numbers of the symbol it is.
    offset: u16,
    symbol: u8,
}

/// The symbols that follow in one context, by the lowest bits of a state.
type Symbols = Vec<Symbol>;

/// A table of so many numbers of every symbol, `total` in all.
fn symbols(frequencies: &[u32; 256], total: usize) -> io::Result<Symbols> {
    let mut symbols = Vec::with_capacity(total);
    for (symbol, &frequency) in frequencies.iter().enumerate() {
        if frequency as usize > total - symbols.len() {
            return Err(corrupt());
        }
        symbols.extend((0..frequency).map(|offset| Symbol {
            // (4096 is the most.)
            frequency: frequency as u16,
            offset: offset as u16,
            symbol: symbol as u8,
        }));
    }
    match symbols.len() == total {
        true => Ok(symbols),
        false => Err(corrupt()),
    }
}

/// Symbols are listed in ascending order. After two in a row comes how many
/// more there are in that row.
struct Listed {
    symbol: u8,
    row: u8,
}

impl Listed {
    fn first(bytes: &mut Bytes) -> io::Result<Self> {
        Ok(Self { symbol: bytes.byte()?, row: 0 })
    }

    /// Whether there is another, which `self` then is.
    fn next(&mut self, bytes: &mut Bytes) -> io::Result<bool> {
        if self.row > 0 {
            self.row -= 1;
            self.symbol = self.symbol.checked_add(1).ok_or_else(corrupt)?;
            return Ok(true);
        }
        let before = self.symbol;
        self.symbol = bytes.byte()?;
        if self.symbol != 0 && Some(self.symbol) == before.checked_add(1) {
            self.row = bytes.byte()?;
        }
        Ok(self.symbol != 0)
    }
}

/// Decode what the rANS of CRAM 3.0 made, which must be `length` bytes.
pub(super) fn decode_4x8(bytes: &mut Bytes, length: usize) -> io::Result<Vec<u8>> {
    let order = bytes.byte()?;
    let _compressed = bytes.number()?;
    if bytes.number()? as usize != length || length > MOST {
        return Err(corrupt());
    }
    if length == 0 {
        return Ok(Vec::new());
    }
    match order {
        0 => {
            let table = table_4x8(bytes, false)?;
            order_0::<4, false>(bytes, &table, length)
        }
        1 => {
            let mut tables = Tables::new(BITS);
            let mut context = Listed::first(bytes)?;
            loop {
                tables.add(context.symbol, table_4x8(bytes, true)?);
                if !context.next(bytes)? {
                    break;
                }
            }
            order_1::<4, false>(bytes, &tables, length)
        }
        _ => Err(corrupt()),
    }
}

/// The frequencies of symbols in one context. Those that follow others say
/// with none that there is no other symbol.
fn table_4x8(bytes: &mut Bytes, follow: bool) -> io::Result<Symbols> {
    let mut frequencies = [0_u32; 256];
    let mut listed = Listed::first(bytes)?;
    loop {
        let mut frequency = u32::from(bytes.byte()?);
        if frequency >= 128 {
            frequency = (frequency & 127) << 8 | u32::from(bytes.byte()?);
        }
        if frequency == 0 && follow {
            frequency = TOTAL as u32;
        }
        frequencies[usize::from(listed.symbol)] = frequency;
        if !listed.next(bytes)? {
            break;
        }
    }
    // Most encoders make them add up to one less. The last number is then never
    // used, and the frequencies are what they are.
    if frequencies.iter().sum::<u32>() == TOTAL as u32 - 1 {
        let mut symbols = symbols(&frequencies, TOTAL - 1)?;
        symbols.push(Symbol::default());
        return Ok(symbols);
    }
    symbols(&frequencies, TOTAL)
}

/// Tables of what follows each symbol, of those that have one.
struct Tables {
    bits: u32,
    /// Where the table of a symbol starts in `symbols`. Those without one have
    /// the first, which decodes to nothing.
    starts: [usize; 256],
    symbols: Symbols,
}

impl Tables {
    fn new(bits: u32) -> Self {
        Self { bits, starts: [0; 256], symbols: vec![Symbol::default(); 1 << bits] }
    }

    fn add(&mut self, context: u8, symbols: Symbols) {
        self.starts[usize::from(context)] = self.symbols.len();
        self.symbols.extend(symbols);
    }
}

/// `N` states, and what they take more bits from: two bytes at a time if they
/// are `WIDE`, or one.
struct States<'a, 'b, const N: usize, const WIDE: bool> {
    states: [u32; N],
    bytes: &'b [u8],
    left: &'a mut Bytes<'b>,
}

impl<'a, 'b, const N: usize, const WIDE: bool> States<'a, 'b, N, WIDE> {
    fn new(left: &'a mut Bytes<'b>) -> io::Result<Self> {
        let mut states = [0; N];
        for state in &mut states {
            *state = left.number()?;
        }
        Ok(Self { states, bytes: left.0, left })
    }

    /// Take the next symbol of a state by the `1 << bits` of `symbols`.
    #[inline(always)]
    fn next(&mut self, state: usize, symbols: &[Symbol], bits: u32) -> u8 {
        let value = self.states[state];
        let found = symbols[(value & ((1 << bits) - 1)) as usize];
        // (No frequency is over 4096 of 12 bits, so this cannot overflow.)
        let mut value = u32::from(found.frequency) * (value >> bits) + u32::from(found.offset);
        // At the end of the data, states take nothing any more, as the last
        // symbols need nothing; for corrupt data any result will do.
        if WIDE {
            if value < 1 << 15
                && let Some((two, rest)) = self.bytes.split_first_chunk()
            {
                value = value << 16 | u32::from(u16::from_le_bytes(*two));
                self.bytes = rest;
            }
        } else {
            while value < 1 << 23
                && let Some((&byte, rest)) = self.bytes.split_first()
            {
                value = value << 8 | u32::from(byte);
                self.bytes = rest;
            }
        }
        self.states[state] = value;
        found.symbol
    }

    fn finish(self) {
        self.left.0 = self.bytes;
    }
}

/// Decode `length` bytes that do not depend on those before them. The states
/// take turns.
fn order_0<const N: usize, const WIDE: bool>(
    bytes: &mut Bytes,
    symbols: &[Symbol],
    length: usize,
) -> io::Result<Vec<u8>> {
    let symbols: &[Symbol; TOTAL] = symbols.try_into().map_err(|_| corrupt())?;
    let mut output = vec![0; length];
    let mut states = States::<N, WIDE>::new(bytes)?;
    for turn in output.chunks_mut(N) {
        for (state, byte) in turn.iter_mut().enumerate() {
            *byte = states.next(state, symbols, BITS);
        }
    }
    states.finish();
    Ok(output)
}

/// Decode `length` bytes that depend on the one before them. Each state has
/// its own part of the output, all of the same length, and the last what is
/// left after them.
fn order_1<const N: usize, const WIDE: bool>(
    bytes: &mut Bytes,
    tables: &Tables,
    length: usize,
) -> io::Result<Vec<u8>> {
    let mut output = vec![0; length];
    let mut states = States::<N, WIDE>::new(bytes)?;
    let (bits, size) = (tables.bits, 1 << tables.bits);
    let part = length / N;
    let mut last = [0_u8; N];
    let mut next = |state: usize, last: &mut u8| {
        let start = tables.starts[usize::from(*last)];
        *last = states.next(state, &tables.symbols[start..start + size], bits);
        *last
    };
    for index in 0..part {
        for (state, last) in last.iter_mut().enumerate() {
            output[state * part + index] = next(state, last);
        }
    }
    for byte in &mut output[N * part..] {
        *byte = next(N - 1, &mut last[N - 1]);
    }
    states.finish();
    Ok(output)
}

// What was done to a block of Nx16, by the bits of its first byte.
const ORDER: u8 = 1;
const STATES_32: u8 = 4;
const STRIPED: u8 = 8;
const NO_LENGTH: u8 = 16;
const STORED: u8 = 32;
const RUNS: u8 = 64;
const PACKED: u8 = 128;

/// Decode what the rANS of CRAM 3.1 made, which must be `length` bytes.
pub(super) fn decode_nx16(bytes: &mut Bytes, length: usize) -> io::Result<Vec<u8>> {
    decode_within(bytes, length, 0)
}

fn decode_within(bytes: &mut Bytes, length: usize, depth: usize) -> io::Result<Vec<u8>> {
    let flags = bytes.byte()?;
    let has = |flag: u8| flags & flag != 0;
    if (!has(NO_LENGTH) && bytes.seven()? != length) || length > MOST {
        return Err(corrupt());
    }
    if has(STRIPED) {
        // Every n-th byte is compressed separately. (Not within each other.)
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
    let runs = match has(RUNS) {
        true => {
            let size = bytes.seven()?;
            let length = std::mem::replace(&mut left, bytes.seven()?);
            let runs = match size & 1 {
                1 => bytes.take(size / 2)?.to_vec(),
                _ => {
                    let compressed = bytes.seven()?;
                    let mut bytes = Bytes(bytes.take(compressed)?);
                    if size / 2 > MOST {
                        return Err(corrupt());
                    }
                    let table = table_nx16(&mut bytes)?;
                    match has(STATES_32) {
                        true => order_0::<32, true>(&mut bytes, &table, size / 2)?,
                        false => order_0::<4, true>(&mut bytes, &table, size / 2)?,
                    }
                }
            };
            Some((runs, length))
        }
        false => None,
    };
    if left > MOST {
        return Err(corrupt());
    }
    let mut output = if has(STORED) {
        bytes.take(left)?.to_vec()
    } else if left == 0 {
        Vec::new()
    } else if has(ORDER) {
        let tables = tables_nx16(bytes)?;
        match has(STATES_32) {
            true => order_1::<32, true>(bytes, &tables, left)?,
            false => order_1::<4, true>(bytes, &tables, left)?,
        }
    } else {
        let table = table_nx16(bytes)?;
        match has(STATES_32) {
            true => order_0::<32, true>(bytes, &table, left)?,
            false => order_0::<4, true>(bytes, &table, left)?,
        }
    };
    if let Some((runs, length)) = runs {
        output = with_runs(&output, &mut Bytes(&runs), length)?;
    }
    if let Some((symbols, length)) = packed {
        output = unpacked(&output, symbols, length)?;
    }
    Ok(output)
}

/// Which symbols there are.
fn alphabet(bytes: &mut Bytes) -> io::Result<[bool; 256]> {
    let mut alphabet = [false; 256];
    let mut listed = Listed::first(bytes)?;
    loop {
        alphabet[usize::from(listed.symbol)] = true;
        if !listed.next(bytes)? {
            return Ok(alphabet);
        }
    }
}

/// Make frequencies add up to `1 << bits`, if they are a power of two less.
fn scale(frequencies: &mut [u32; 256], bits: u32) -> io::Result<()> {
    let total: u64 = frequencies.iter().map(|&frequency| u64::from(frequency)).sum();
    if total == 0 || total > 1 << bits {
        return Err(corrupt());
    }
    let shift = bits - total.ilog2();
    frequencies.iter_mut().for_each(|frequency| *frequency <<= shift);
    Ok(())
}

fn table_nx16(bytes: &mut Bytes) -> io::Result<Symbols> {
    let mut frequencies = [0; 256];
    for (frequency, listed) in frequencies.iter_mut().zip(alphabet(bytes)?) {
        if listed {
            *frequency = bytes.seven()? as u32;
        }
    }
    scale(&mut frequencies, BITS)?;
    symbols(&frequencies, TOTAL)
}

fn tables_nx16(bytes: &mut Bytes) -> io::Result<Tables> {
    let first = bytes.byte()?;
    let bits = u32::from(first >> 4);
    if bits > BITS {
        return Err(corrupt());
    }
    if first & 1 == 0 {
        return tables_of(bytes, bits);
    }
    // They are compressed themselves.
    let (length, compressed) = (bytes.seven()?, bytes.seven()?);
    if length > 256 * 256 * 5 {
        return Err(corrupt());
    }
    let mut bytes = Bytes(bytes.take(compressed)?);
    let table = table_nx16(&mut bytes)?;
    let plain = order_0::<4, true>(&mut bytes, &table, length)?;
    tables_of(&mut Bytes(&plain), bits)
}

fn tables_of(bytes: &mut Bytes, bits: u32) -> io::Result<Tables> {
    let alphabet = alphabet(bytes)?;
    let mut tables = Tables::new(bits);
    for context in (0..=255_u8).filter(|&context| alphabet[usize::from(context)]) {
        let mut frequencies = [0; 256];
        // Symbols that do not follow, after one of those.
        let mut none = 0;
        for (frequency, _) in frequencies.iter_mut().zip(alphabet).filter(|(_, listed)| *listed) {
            if none > 0 {
                none -= 1;
                continue;
            }
            *frequency = bytes.seven()? as u32;
            if *frequency == 0 {
                none = bytes.byte()?;
            }
        }
        if frequencies.iter().any(|&frequency| frequency > 0) {
            scale(&mut frequencies, bits)?;
            tables.add(context, symbols(&frequencies, 1 << bits)?);
        }
    }
    Ok(tables)
}

/// Repeat the symbols that have runs, of the lengths that `runs` says after
/// which symbols those are.
fn with_runs(symbols: &[u8], runs: &mut Bytes, length: usize) -> io::Result<Vec<u8>> {
    let mut repeats = [false; 256];
    let number = match runs.byte()? {
        0 => 256,
        number => usize::from(number),
    };
    for &symbol in runs.take(number)? {
        repeats[usize::from(symbol)] = true;
    }
    let mut output = Vec::with_capacity(length);
    for &symbol in symbols {
        let more = match repeats[usize::from(symbol)] {
            true => runs.seven()?,
            false => 0,
        };
        if more >= length - output.len() {
            return Err(corrupt());
        }
        output.resize(output.len() + 1 + more, symbol);
    }
    match output.len() == length {
        true => Ok(output),
        false => Err(corrupt()),
    }
}

/// Several symbols of up to 16 are in each byte, the first in the lowest bits.
pub(super) fn unpacked(packed: &[u8], symbols: &[u8], length: usize) -> io::Result<Vec<u8>> {
    let bits = match symbols.len() {
        0 => return Err(corrupt()),
        1 => return Ok(vec![symbols[0]; length]),
        2 => 1,
        3..=4 => 2,
        5..=16 => 4,
        _ => return Err(corrupt()),
    };
    let each = 8 / bits;
    if packed.len() < length.div_ceil(each) {
        return Err(corrupt());
    }
    let mut all = [0; 16];
    all[..symbols.len()].copy_from_slice(symbols);
    let mut output = Vec::with_capacity(length + each);
    for &byte in &packed[..length.div_ceil(each)] {
        output.extend((0..each).map(|at| all[usize::from(byte >> (at * bits)) & ((1 << bits) - 1)]));
    }
    output.truncate(length);
    Ok(output)
}
