//! The records of a database, in blocks of some two hundred.
//!
//! A block holds every record whose value (a hash; see `crate::database`) is
//! in some range of `2^bits` values, so which block a value is in follows from
//! the value. It stores the values less the start of the range, which spread
//! evenly. Each is cut in two: the low bits are stored as they are, all of the
//! same width, and what is left above them ascends in steps of about one,
//! which is written in unary (an Elias-Fano code). That takes two bits per
//! value more than the width, half a bit from the least possible, and a value
//! can be found without decoding those before it.
//!
//! Most counts of a read set are one, and take one bit; the others are stored
//! in as many bits as suit the block, and the few that need more are listed
//! after them. Keys of which the value is only a part have the rest of it
//! stored beside them, `extra` bytes each.
//!
//! All integers are little-endian, and fields of bits fill each byte from its
//! lowest bit. With `n` records, `steps` the least power of two that is at
//! least `n`, and `low = bits - log2(steps)`, a block is:
//!
//! | bytes | |
//! |---|---|
//! | 2 | `n`: at least one, at most 4096 |
//! | 1 | the number of the block among those of its section |
//! | 1 | `width`, that of the counts other than one: at most 64 |
//! | 1 | `exceptions`, the number of counts that do not fit it |
//! | 1 | bytes of an exception: 4 or 8 (0 if there is none) |
//! | 2 | `counted`, the bytes of the next four parts but the first |
//! | 8 `ceil((n + steps) / 64)` | for the `i`-th value, `i` from zero: the bit `(value >> low) + i` is set, and no other |
//! | `ceil(n / 8)` | a bit for every record, set if its count is one |
//! | | every other count less two, or the largest number of `width` bits if that is less: `width` bits each, or 64 if that is above 56; whole bytes in all |
//! | 2 `exceptions` | which records have the counts that do not fit, ascending |
//! | | those counts less two, 4 or 8 bytes each |
//! | | zeros, so that the block has a multiple of eight bytes |
//! | | the low bits of every value: `low` bits each, or 64 if that is above 56; whole bytes in all |
//! | `n extra` | the rest of every key |
//!
//! What a lookup needs first is together at the start, and where the low bits
//! are follows from the end of the block and `n`, so that both can be fetched
//! at the same time.
//!
//! Encoding is written for processors that do many things at once: what is
//! stored is cut into streams that do not depend on each other, and little
//! branches on a value.

use std::hint::select_unpredictable;
use std::mem::MaybeUninit;
use std::ptr::NonNull;

/// Records of a block, at most. There are a few more than
/// [`TARGET_RECORDS`] in some, and no more than that in practice: values are
/// hashes.
pub(crate) const MAX_RECORDS: usize = 4096;
/// Records of a block that are aimed at: up to this many, on average.
pub(crate) const TARGET_RECORDS: u64 = 224;
/// Bytes before the parts of a block.
pub(crate) const HEADER: usize = 8;
/// Bytes after a block that must be readable to decode it.
pub(crate) const SLACK: usize = 8;
/// Exceptions there may be where they do not save space, as the width of the
/// block before was kept: this many, and one for every so many other counts.
const FEW_EXCEPTIONS: usize = 4;
const PER_EXCEPTION: usize = 16;

/// Fields wider than this do not fit a word together with the bits of the
/// byte they start in, and take whole words.
const MAX_FIELD: u32 = 56;
/// Bits of the unary part of any block, at most; a power of two.
const UNARY: usize = 2 * MAX_RECORDS;
const _: () = assert!(UNARY.is_power_of_two() && UNARY.is_multiple_of(64));

/// Bytes of a block of `n` records with `extra` more bytes each, at most, and
/// how many are written to store any.
pub(crate) const fn max_bytes(n: usize, extra: usize) -> usize {
    let exceptions = FEW_EXCEPTIONS + n / PER_EXCEPTION;
    // Counts take at most a word each, or that and the exceptions that were
    // few enough to keep the width.
    let counts = n.div_ceil(64) * 8 + 8 * n + 10 * exceptions;
    HEADER + 8 * (3 * n).div_ceil(64) + 8 + counts + 8 * n + n * extra + 4 * SLACK
}

/// The bits between the starts of two fields of `bits` bits.
#[inline(always)]
const fn stride(bits: u32) -> usize {
    if bits > MAX_FIELD { 64 } else { bits as usize }
}

#[inline(always)]
pub(crate) const fn mask(bits: u32) -> u64 {
    // Two shifts, as one by 64 is none.
    !(u64::MAX << (bits / 2) << (bits - bits / 2))
}

/// What is above the low `low` bits of `value`, of which there may be 64.
#[inline(always)]
const fn above(value: u64, low: u32) -> usize {
    (value >> (low / 2) >> (low - low / 2)) as usize
}

/// How the values of a block of `n` records of `bits` bits are cut: the width
/// of their low bits, and the words of the unary part.
#[inline(always)]
const fn shape(n: usize, bits: u32) -> (u32, usize) {
    let log = usize::BITS - (n - 1).leading_zeros();
    (bits - log, (n + (1 << log)).div_ceil(64))
}

/// The low bits of eight bytes that are zero or one, the first lowest.
#[inline(always)]
pub(crate) fn squeeze(bytes: &[u8; 64]) -> u64 {
    let mut word = 0;
    for (index, eight) in bytes.as_chunks::<8>().0.iter().enumerate() {
        // Every product of a set byte and a set bit of the factor is in a
        // place of its own; the ones wanted are those of the top byte.
        let top = u64::from_le_bytes(*eight).wrapping_mul(0x0102_0408_1020_4080) >> 56;
        word |= top << (8 * index);
    }
    word
}

/// Writes fields of bits one after the other.
struct Fields {
    at: *mut u8,
    pending: u64,
    filled: u32,
}

impl Fields {
    #[inline(always)]
    fn new(at: *mut u8) -> Self {
        Self {
            at,
            pending: 0,
            filled: 0,
        }
    }

    /// Append the low `bits` bits of `value`, which has no others.
    ///
    /// # Safety
    /// Eight bytes from the byte the field starts in must be writable.
    #[inline(always)]
    unsafe fn push(&mut self, value: u64, bits: u32) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            if bits > MAX_FIELD {
                self.at.cast::<u64>().write_unaligned(value.to_le());
                self.at = self.at.add(8);
                return;
            }
            // Buffer up to 63 bits in registers before flushing whole bytes,
            // avoiding an overlapping 8-byte store on every small field.
            if self.filled + bits >= 64 {
                self.at.cast::<u64>().write_unaligned(self.pending.to_le());
                let whole = self.filled >> 3;
                self.at = self.at.add(whole as usize);
                self.pending >>= 8 * whole;
                self.filled &= 7;
            }
            self.pending |= value << self.filled;
            self.filled += bits;
        }
    }

    /// Flush any buffered bits and return where the next byte goes after the
    /// last field.
    ///
    /// # Safety
    /// Eight bytes at `self.at` must be writable when `self.filled > 0`.
    #[inline(always)]
    unsafe fn end(self) -> *mut u8 {
        if self.filled > 0 {
            // SAFETY: guaranteed by the caller.
            unsafe {
                self.at.cast::<u64>().write_unaligned(self.pending.to_le());
                return self.at.add(self.filled.div_ceil(8) as usize);
            }
        }
        self.at
    }
}

/// Field `index` of those of `bits` bits that start at `fields`.
///
/// # Safety
/// Eight bytes from the byte the field starts in must be readable.
#[inline(always)]
unsafe fn field(fields: *const u8, index: usize, bits: u32) -> u64 {
    let start = index * stride(bits);
    // SAFETY: guaranteed by the caller.
    let word = unsafe { fields.add(start / 8).cast::<u64>().read_unaligned() };
    (u64::from_le(word) >> (start % 8)) & mask(bits)
}

/// Encodes blocks, and remembers what suited the last.
pub(crate) struct Encoder {
    /// The width of counts other than one, if a block has been encoded.
    width: Option<u32>,
    /// A byte for every bit of the unary part, zero in between.
    unary: [u8; UNARY],
    marks: [u64; MAX_RECORDS / 64],
    /// Which records have a count that does not fit, as far as it is written.
    places: [u16; MAX_RECORDS],
}

/// The records of a block that is to be encoded.
pub(crate) struct Records<'a> {
    /// Values, which ascend, and what is subtracted from them: what is left
    /// has no more than `bits` bits.
    pub(crate) values: &'a [u64],
    pub(crate) base: u64,
    pub(crate) bits: u32,
    /// Counts, none of them zero.
    pub(crate) counts: &'a [u64],
    /// The rest of the keys.
    pub(crate) extra: &'a [u8],
    /// The number of the block in its section.
    pub(crate) number: u8,
}

impl Encoder {
    pub(crate) fn new() -> Box<Self> {
        Box::new(Self {
            width: None,
            unary: [0; UNARY],
            marks: [0; MAX_RECORDS / 64],
            places: [0; MAX_RECORDS],
        })
    }

    /// Forget the blocks before the next: it is encoded as a first one.
    pub(crate) fn restart(&mut self) {
        self.width = None;
    }

    /// Encode a block to the start of `out`, which has [`max_bytes`]. Returns
    /// its length, a multiple of eight, all of which has been written. `seen`
    /// is called with counts and how many records have them: with one, and
    /// with each of the others.
    #[inline(always)]
    pub(crate) fn encode(
        &mut self,
        records: &Records<'_>,
        out: &mut [MaybeUninit<u8>],
        seen: impl FnMut(u64, u64),
    ) -> usize {
        let Records {
            values,
            base,
            bits,
            counts,
            extra,
            number,
        } = *records;
        let n = values.len();
        assert!((1..=MAX_RECORDS).contains(&n) && counts.len() == n);
        assert!(extra.len().is_multiple_of(n) && out.len() >= max_bytes(n, extra.len() / n));
        let (low, words) = shape(n, bits);
        assert!(64 * words <= UNARY);
        let start = out.as_mut_ptr().cast::<u8>();
        // SAFETY: the parts of a block, and what the last store of each may
        // run past it, fit in `max_bytes`.
        unsafe {
            // Which bits of the unary part are set, a byte for each: stores
            // to bytes do not wait for each other, as bits of a word would.
            let unary = &mut self.unary;
            if low < 64 {
                let mut set = |value: u64, index: usize| {
                    let bit = (value.wrapping_sub(base) >> low) as usize + index;
                    debug_assert!(bit < 64 * words);
                    // (None is too large, if the values are in range.)
                    *unary.get_unchecked_mut(bit % UNARY) = 1;
                };
                for (chunk, values) in values.as_chunks::<8>().0.iter().enumerate() {
                    for (index, &value) in values.iter().enumerate() {
                        set(value, 8 * chunk + index);
                    }
                }
                // Those that are left, and some once more: that goes without a
                // loop that would be mispredicted.
                let last = values.last_chunk::<8>().map_or(values, |last| last);
                for (index, &value) in last.iter().enumerate() {
                    set(value, n - last.len() + index);
                }
            } else {
                // There is one record.
                unary[0] = 1;
            }
            let bytes = unary.as_chunks_mut::<64>().0.iter_mut();
            for (word, bytes) in bytes.take(words).enumerate() {
                start
                    .add(HEADER + 8 * word)
                    .cast::<u64>()
                    .write_unaligned(squeeze(bytes).to_le());
                // All are zero for the next block.
                *bytes = [0; 64];
            }
            let counted = HEADER + 8 * words;
            let end = self.encode_counts(counts, start, start.add(counted), seen);
            let front = end.offset_from(start) as usize;
            let lows = (n * stride(low)).div_ceil(8);
            let length = (front + lows + extra.len()).next_multiple_of(8);
            let lows_at = length - lows - extra.len();
            // Zeros up to the low bits, at most seven bytes.
            end.cast::<u64>().write_unaligned(0);
            pack_lows(values, base, low, start.add(lows_at));
            if !extra.is_empty() {
                let extra_at = start.add(length - extra.len());
                std::ptr::copy_nonoverlapping(extra.as_ptr(), extra_at, extra.len());
            }
            start.cast::<u16>().write_unaligned((n as u16).to_le());
            start.add(2).write(number);
            let counted = (front - counted) as u16;
            start.add(6).cast::<u16>().write_unaligned(counted.to_le());
            length
        }
    }

    /// Write the counts of a block at `at`, and what there is to know of them
    /// to its header at `start`. Returns where they end.
    ///
    /// # Safety
    /// What [`max_bytes`] has for counts must be writable at `at`, and the
    /// header.
    #[inline(always)]
    unsafe fn encode_counts(
        &mut self,
        counts: &[u64],
        start: *mut u8,
        at: *mut u8,
        mut seen: impl FnMut(u64, u64),
    ) -> *mut u8 {
        let n = counts.len();
        let marks = &mut self.marks[..n.div_ceil(64)];
        let mut ones = 0;
        let mark_of = |counts: &[u64; 64]| {
            let mut bytes = [0_u8; 64];
            for (byte, &count) in bytes.iter_mut().zip(counts) {
                *byte = u8::from(count == 1);
            }
            squeeze(&bytes)
        };
        let (chunks, rest) = counts.as_chunks::<64>();
        for (chunk, mark) in chunks.iter().zip(marks.iter_mut()) {
            *mark = mark_of(chunk);
            ones += mark.count_ones();
        }
        if !rest.is_empty() {
            let mark = match counts.last_chunk::<64>() {
                // Some of those have been looked at before.
                Some(chunk) => mark_of(chunk) >> (64 - rest.len()),
                None => rest
                    .iter()
                    .rev()
                    .fold(0, |mark, &count| mark << 1 | u64::from(count == 1)),
            };
            marks[n / 64] = mark;
            ones += mark.count_ones();
        }
        // SAFETY: guaranteed by the caller.
        unsafe {
            for (word, mark) in marks.iter().enumerate() {
                at.add(8 * word).cast::<u64>().write_unaligned(mark.to_le());
            }
            let at = at.add(n.div_ceil(8));
            seen(1, u64::from(ones));
            let others = n - ones as usize;
            // Blocks are alike, so the width of the last most often suits this
            // one, and choosing it anew takes longer than using it.
            let mut width = self.width.unwrap_or_else(|| choose_width(counts));
            let places = &mut self.places;
            let mut packed = pack_counts(counts, marks, width, at, places, |count| seen(count, 1));
            let widest = 64 - packed.all.leading_zeros();
            if packed.exceptions > FEW_EXCEPTIONS + others / PER_EXCEPTION
                || (widest + 1 < width && others > 0)
            {
                let better = choose_width(counts);
                if better != width {
                    width = better;
                    packed = pack_counts(counts, marks, width, at, places, |_| ());
                }
            }
            self.width = Some(width);
            let (end, kind) = if packed.exceptions == 0 {
                (packed.end, 0)
            } else {
                list_exceptions(counts, &places[..packed.exceptions], &packed)
            };
            start.add(3).write(width as u8);
            start.add(4).write(packed.exceptions as u8);
            start.add(5).write(kind as u8);
            end
        }
    }
}

/// Write the low bits of the values at `at`.
///
/// # Safety
/// The bytes they take and seven more must be writable.
#[inline(always)]
unsafe fn pack_lows(values: &[u64], base: u64, low: u32, at: *mut u8) {
    let value = |value: &u64| value.wrapping_sub(base) & mask(low);
    // SAFETY: guaranteed by the caller.
    unsafe {
        let mut fields = Fields::new(at);
        let last = match values.last_chunk::<8>() {
            Some(last) if low <= MAX_FIELD => last,
            _ => {
                values.iter().for_each(|of| fields.push(value(of), low));
                fields.end();
                return;
            }
        };
        // Eight take whole bytes, so they do not wait for the eight before.
        // (Those have written past their end, which these write over.)
        let kept = mask(low);
        for (index, values) in values.as_chunks::<8>().0.iter().enumerate() {
            let mut fields = Fields::new(at.add(index * low as usize));
            for value in values {
                fields.push(value.wrapping_sub(base) & kept, low);
            }
            fields.end();
        }
        // The last eight once more, some of which may have been written: that
        // goes without a loop for the rest, which would be mispredicted.
        let start = (values.len() - 8) * low as usize;
        let mut fields = Fields {
            at: at.add(start / 8),
            pending: u64::from(*at.add(start / 8)) & mask(start as u32 % 8),
            filled: start as u32 % 8,
        };
        for value in last {
            fields.push(value.wrapping_sub(base) & kept, low);
        }
        fields.end();
    }
}

/// Counts other than one as they have been stored.
struct PackedCounts {
    /// Every count less two, or-ed together.
    all: u64,
    /// How many do not fit.
    exceptions: usize,
    /// Where the fields end.
    end: *mut u8,
}

/// Write the counts that are not marked at `at`, less two, `width` bits each,
/// calling `seen` with each, and which records have those that do not fit to
/// `places`.
///
/// # Safety
/// Eight bytes for each count and eight more must be writable.
#[inline(always)]
unsafe fn pack_counts(
    counts: &[u64],
    marks: &[u64],
    width: u32,
    at: *mut u8,
    places: &mut [u16; MAX_RECORDS],
    mut seen: impl FnMut(u64),
) -> PackedCounts {
    let mut exceptions = 0;
    let mut fields = Fields::new(at);
    let mut all = 0;
    let (kept, past) = (mask(width), !mask(width));
    for (word, (chunk, &mark)) in counts.chunks(64).zip(marks).enumerate() {
        let mut bits = !mark & mask(chunk.len() as u32);
        while bits != 0 {
            let bit = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            // SAFETY: the mask leaves bits of counts there are.
            let count = unsafe { *chunk.get_unchecked(bit) };
            seen(count);
            let less = count.wrapping_sub(2);
            all |= less;
            // SAFETY: there are no more exceptions than counts before this
            // one; room for the field is guaranteed by the caller.
            unsafe {
                *places.get_unchecked_mut(exceptions) = (64 * word + bit) as u16;
                fields.push(less.min(kept), width);
            }
            exceptions += usize::from(less & past != 0);
        }
    }
    PackedCounts {
        all,
        exceptions,
        // SAFETY: `pack_counts` caller guarantees 8 bytes of slack past the end.
        end: unsafe { fields.end() },
    }
}

/// Write the exceptions, of the records at `places`, after the fields. Returns
/// where they end, and the bytes of each.
///
/// # Safety
/// Ten bytes for each must be writable.
#[inline(never)]
unsafe fn list_exceptions(
    counts: &[u64],
    places: &[u16],
    packed: &PackedCounts,
) -> (*mut u8, usize) {
    let size = if packed.all >> 32 != 0 { 8 } else { 4 };
    // SAFETY: guaranteed by the caller.
    unsafe {
        let values = packed.end.add(2 * places.len());
        for (index, &place) in places.iter().enumerate() {
            let at = packed.end.add(2 * index).cast::<u16>();
            at.write_unaligned(place.to_le());
            let count = counts[usize::from(place)] - 2;
            let value = values.add(index * size);
            if size == 8 {
                value.cast::<u64>().write_unaligned(count.to_le());
            } else {
                value.cast::<u32>().write_unaligned((count as u32).to_le());
            }
        }
        (values.add(places.len() * size), size)
    }
}

/// The width for the counts other than one that takes the least space.
#[inline(never)]
fn choose_width(counts: &[u64]) -> u32 {
    let mut lengths = [0_usize; 65];
    let (mut all, mut others) = (0, 0);
    for count in counts.iter().filter(|&&count| count != 1) {
        let count = count.wrapping_sub(2);
        lengths[64 - count.leading_zeros() as usize] += 1;
        all |= count;
        others += 1;
    }
    let widest = 64 - all.leading_zeros();
    let size = if widest > 32 { 80 } else { 48 };
    let (mut best, mut least) = (widest, others * stride(widest));
    let mut exceptions = 0;
    for width in (0..widest).rev() {
        exceptions += lengths[width as usize + 1];
        let bits = others * stride(width) + exceptions * size;
        if exceptions > 255 {
            break;
        }
        if bits < least {
            (least, best) = (bits, width);
        }
    }
    best
}

/// Where the parts of an encoded block are.
#[derive(Clone, Copy)]
pub(crate) struct Block<'a> {
    /// The block, and at least [`SLACK`] bytes after it.
    bytes: &'a [u8],
    records: usize,
    bits: u32,
    low: u32,
    words: usize,
    /// Where the marks of counts, the low bits and the rest of the keys are,
    /// and the block ends.
    counted: usize,
    lows: usize,
    extra: usize,
    length: usize,
}

impl<'a> Block<'a> {
    /// The block that `bytes` start with, of values of `bits` bits and keys
    /// with `extra` bytes besides. `None` if that is not a block, or not
    /// followed by [`SLACK`] more bytes.
    #[inline(always)]
    pub(crate) fn new(bytes: &'a [u8], bits: u32, extra: usize) -> Option<Self> {
        let header = bytes.first_chunk::<HEADER>()?;
        let records = usize::from(u16::from_le_bytes([header[0], header[1]]));
        if !(1..=MAX_RECORDS).contains(&records) || bits > 64 || records as u128 > 1 << bits {
            return None;
        }
        let (low, words) = shape(records, bits);
        let counted = HEADER + 8 * words;
        let front = counted + usize::from(u16::from_le_bytes([header[6], header[7]]));
        let lows = (records * stride(low)).div_ceil(8);
        let extra = records.checked_mul(extra)?;
        let length = (front + lows).checked_add(extra)?.next_multiple_of(8);
        let valid = header[3] <= 64
            && matches!((header[4], header[5]), (0, 0) | (1.., 4 | 8))
            && front >= counted + records.div_ceil(8)
            && length.checked_add(SLACK)? <= bytes.len();
        valid.then_some(Self {
            bytes,
            records,
            bits,
            low,
            words,
            counted,
            lows: length - extra - lows,
            extra: length - extra,
            length,
        })
    }

    pub(crate) fn records(&self) -> usize {
        self.records
    }

    /// The number of the block in its section.
    pub(crate) fn number(&self) -> usize {
        usize::from(self.bytes[2])
    }

    /// The bytes it takes.
    pub(crate) fn length(&self) -> usize {
        self.length
    }

    /// The rest of the keys.
    pub(crate) fn extra(&self) -> &'a [u8] {
        &self.bytes[self.extra..self.length]
    }

    /// Decode the values, adding `base` to each. Returns how many there are,
    /// or `None` unless they ascend and are in range. Values may be equal if
    /// keys have more to them.
    #[inline(always)]
    pub(crate) fn values(&self, base: u64, values: &mut [u64; MAX_RECORDS]) -> Option<usize> {
        let (n, low) = (self.records, self.low);
        let mut index = 0;
        // SAFETY: `new` found the unary part and the low bits within the
        // block, and eight bytes after it are readable.
        unsafe {
            let unary = self.bytes.as_ptr().add(HEADER);
            let lows = self.bytes.as_ptr().add(self.lows);
            let values = values.as_mut_ptr();
            for word in 0..self.words {
                let mut bits = u64::from_le(unary.add(8 * word).cast::<u64>().read_unaligned());
                if index + bits.count_ones() as usize > n {
                    return None;
                }
                while bits != 0 {
                    // The clear bits before this one.
                    let steps = 64 * word + bits.trailing_zeros() as usize - index;
                    // (There are none if the low bits are all of them.)
                    let above = (steps as u64) << (low % 64);
                    let value = above | field(lows, index, low);
                    values.add(index).write(value.wrapping_add(base));
                    index += 1;
                    bits &= bits - 1;
                }
            }
        }
        // Low bits of one step that descend, and values beyond the range,
        // which may have wrapped around.
        let mut descends = index != n;
        for index in 1..n {
            descends |= values[index] < values[index - 1];
        }
        let last = values[n - 1].wrapping_sub(base);
        (!descends && last <= mask(self.bits) && values[0] >= base).then_some(n)
    }

    /// Visit the value and the count of every record in order, with what the
    /// visit before returned, `state` at first: faster than decoding both, but
    /// they are not checked to be in range. Returns what the last visit did, or
    /// `None` if the block is damaged in a way that shows.
    #[inline(always)]
    pub(crate) fn visit<T>(&self, mut state: T, visit: impl Fn(T, u64, u64) -> T) -> Option<T> {
        let (n, low) = (self.records, self.low);
        let width = u32::from(self.bytes[3]);
        let (exceptions, size) = (usize::from(self.bytes[4]), usize::from(self.bytes[5]));
        let others: usize = self.marks().map(|bits| bits.count_ones() as usize).sum();
        let larger = self.counted + n.div_ceil(8);
        let listed = larger + (others * stride(width)).div_ceil(8);
        let counted = usize::from(u16::from_le_bytes([self.bytes[6], self.bytes[7]]));
        if listed + exceptions * (2 + size) != self.counted + counted {
            return None;
        }
        let (places, values) = self.bytes[listed..self.counted + counted].split_at(2 * exceptions);
        let places = places.as_chunks::<2>().0.iter();
        let mut excepted = places.zip(values.chunks_exact(size.max(1))).peekable();
        let most = if exceptions > 0 { mask(width) } else { u64::MAX };
        let (mut index, mut other) = (0, 0);
        // SAFETY: `new` found the unary part, the marks and the low bits within
        // the block, the fields are as was just checked, and eight bytes after
        // the block are readable.
        unsafe {
            let start = self.bytes.as_ptr();
            let (unary, marks) = (start.add(HEADER), start.add(self.counted));
            let (lows, fields) = (start.add(self.lows), start.add(larger));
            for word in 0..self.words {
                let mut bits = u64::from_le(unary.add(8 * word).cast::<u64>().read_unaligned());
                if index + bits.count_ones() as usize > n {
                    return None;
                }
                while bits != 0 {
                    let steps = 64 * word + bits.trailing_zeros() as usize - index;
                    // (There are none if the low bits are all of them.)
                    let value = (steps as u64) << (low % 64) | field(lows, index, low);
                    let one = *marks.add(index / 8) >> (index % 8) & 1 != 0;
                    // (Of a record that has one, that is of the next that has not.)
                    let less = field(fields, other, width);
                    let mut count = select_unpredictable(one, 1, less.wrapping_add(2));
                    if less == most && !one {
                        let place = (index as u16).to_le_bytes();
                        if let Some((_, value)) = excepted.next_if(|(own, _)| **own == place) {
                            let mut word = [0; 8];
                            word[..size].copy_from_slice(value);
                            count = u64::from_le_bytes(word).checked_add(2)?;
                        }
                    }
                    state = visit(state, value, count);
                    other += usize::from(!one);
                    index += 1;
                    bits &= bits - 1;
                }
            }
        }
        (index == n).then_some(state)
    }

    /// Whether every count is one.
    #[inline(always)]
    pub(crate) fn only_ones(&self) -> bool {
        self.marks().all(|unmarked| unmarked == 0)
    }

    /// The records whose counts are not one, as bits of words.
    #[inline(always)]
    fn marks(&self) -> impl Iterator<Item = u64> + '_ {
        let n = self.records;
        (0..n.div_ceil(64)).map(move |word| {
            // SAFETY: `new` found the marks within the block, and eight bytes
            // after it are readable.
            let bits = unsafe {
                let marks = self.bytes.as_ptr().add(self.counted + 8 * word);
                u64::from_le(marks.cast::<u64>().read_unaligned())
            };
            !bits & mask((n - 64 * word).min(64) as u32)
        })
    }

    /// Decode the counts, one for every record, and return how many there
    /// are, or `None` if they are not valid.
    #[inline(always)]
    pub(crate) fn counts(&self, counts: &mut [u64; MAX_RECORDS]) -> Option<usize> {
        let n = self.records;
        counts[..n].fill(1);
        let width = u32::from(self.bytes[3]);
        let others: usize = self.marks().map(|bits| bits.count_ones() as usize).sum();
        let larger = self.counted + n.div_ceil(8);
        let listed = larger + (others * stride(width)).div_ceil(8);
        let (exceptions, size) = (usize::from(self.bytes[4]), usize::from(self.bytes[5]));
        let end = listed + exceptions * (2 + size);
        let counted = usize::from(u16::from_le_bytes([self.bytes[6], self.bytes[7]]));
        if end != self.counted + counted || exceptions > others {
            return None;
        }
        let mut index = 0;
        // Counts of two less than zero are found where they are made.
        let mut wrapped = false;
        for (word, mut bits) in self.marks().enumerate() {
            while bits != 0 {
                let place = 64 * word + bits.trailing_zeros() as usize;
                // SAFETY: the fields are within the block, which is followed
                // by slack, and `place` is below the number of records.
                unsafe {
                    let less = field(self.bytes.as_ptr().add(larger), index, width);
                    *counts.get_unchecked_mut(place) = less.wrapping_add(2);
                    wrapped |= less >= u64::MAX - 1;
                }
                index += 1;
                bits &= bits - 1;
            }
        }
        if wrapped {
            return None;
        }
        if exceptions > 0 {
            self.replace_exceptions(listed, exceptions, size, counts)?;
        }
        Some(n)
    }

    #[inline(never)]
    fn replace_exceptions(
        &self,
        listed: usize,
        exceptions: usize,
        size: usize,
        counts: &mut [u64; MAX_RECORDS],
    ) -> Option<()> {
        let (places, values) = self.bytes[listed..].split_at(2 * exceptions);
        let mut after = 0;
        for (place, value) in places.chunks_exact(2).zip(values.chunks_exact(size)) {
            let place = usize::from(u16::from_le_bytes([place[0], place[1]]));
            if place < after || place >= self.records || counts[place] == 1 {
                return None;
            }
            after = place + 1;
            let mut word = [0; 8];
            word[..size].copy_from_slice(value);
            counts[place] = u64::from_le_bytes(word).checked_add(2)?;
        }
        Some(())
    }
}

/// A block that a value is to be found in, of which nothing has been read: what
/// is known of it follows from where it starts and ends and its `n`.
#[derive(Clone, Copy)]
pub(crate) struct Place {
    start: NonNull<u8>,
    end: *const u8,
    /// The low bits.
    lows: *const u8,
    records: u32,
    low: u32,
    words: u32,
}

/// Bytes after a block that must be readable to look something up in it.
pub(crate) const LOOKUP_SLACK: usize = 128;

/// Words of the unary part, and records, of a block for which that can be done
/// without a branch. Few have more.
const QUICK_WORDS: u32 = 8;
const QUICK_RECORDS: u32 = 256;
/// Records of one high part that are compared at once.
const QUICK_RUN: usize = 4;

/// Instead of a count: the block is damaged, or it is the largest there can be.
/// Which of them [`Place::count`] says.
pub(crate) const UNCERTAIN: u64 = u64::MAX;

impl Place {
    /// The block of `n` records that is the `room` bytes at `start`, of values
    /// of `bits` bits and keys with `extra` bytes besides. `None` if a block
    /// of so many does not fit there.
    ///
    /// # Safety
    /// Those, and [`LOOKUP_SLACK`] bytes after them, must be readable for as
    /// long as the place is used.
    #[inline(always)]
    pub(crate) unsafe fn new(
        start: *const u8,
        room: usize,
        n: usize,
        bits: u32,
        extra: usize,
    ) -> Option<Self> {
        // Values of fewer bits than tell the records apart are of a damaged
        // block, and have no shape.
        let n_bits = usize::BITS - (n.clamp(1, MAX_RECORDS) - 1).leading_zeros();
        if !(n_bits..=64).contains(&bits) {
            return None;
        }
        let (low, words) = shape(n.clamp(1, MAX_RECORDS), bits);
        let lows = (n * stride(low)).div_ceil(8);
        let extras = n * extra;
        let least = HEADER + 8 * words + n.div_ceil(8) + lows + extras;
        let end = start.wrapping_add(room);
        let valid = (1..=MAX_RECORDS).contains(&n) && least <= room;
        valid.then_some(Self {
            start: NonNull::new(start.cast_mut())?,
            end,
            lows: end.wrapping_sub(extras + lows),
            records: n as u32,
            low,
            words: words as u32,
        })
    }

    /// The bytes that are going to be needed to find `value`: the start of the
    /// block, and where its low bits should be, as values are spread evenly.
    #[inline(always)]
    pub(crate) fn needed(&self, value: u64) -> [*const u8; 3] {
        let log = u32::BITS - (self.records - 1).leading_zeros();
        // The place among the records that the value's high part suggests.
        let rank = (above(value, self.low) * self.records as usize) >> log;
        let at = self.lows.wrapping_add(rank * stride(self.low) / 8);
        let start = self.start();
        [start, start.wrapping_add(128), at]
    }

    #[inline(always)]
    fn start(&self) -> *const u8 {
        self.start.as_ptr()
    }

    /// The count of the record with `value`, zero if there is none, or
    /// [`UNCERTAIN`]. Keys must have nothing besides their values. `GUESS` is
    /// whether to leave it to the processor to guess if the record is there,
    /// and more than once; if those are random it does better without.
    #[inline(always)]
    pub(crate) fn count_of<const GUESS: bool>(&self, value: u64) -> u64 {
        let quick = self.words <= QUICK_WORDS && self.records <= QUICK_RECORDS;
        if !quick || self.low > MAX_FIELD {
            return self.slow_count_of(value);
        }
        let (first, run) = self.find_quickly(value);
        if run > QUICK_RUN as u32 {
            return self.slow_count_of(value);
        }
        // SAFETY: the low bits of the records, and of four more, are within
        // the block and its slack.
        let equal = unsafe { self.equal_lows(value, first.min(self.records as usize)) };
        let equal = equal & ((1 << run) - 1);
        if GUESS && equal == 0 {
            return 0;
        }
        // (If none is equal, the count of some record is found for nothing.)
        let rank = first.wrapping_add((equal | 1 << QUICK_RUN).trailing_zeros() as usize);
        let rank = rank.min(self.records as usize - 1);
        let (own, less, certain) = self.count_quickly(rank);
        if GUESS {
            return match (own, certain) {
                (true, _) => 1,
                (false, true) => less + 2,
                (false, false) => self.count(rank).unwrap_or(UNCERTAIN),
            };
        }
        let count = select_unpredictable(own, 1, less.wrapping_add(2));
        let count = select_unpredictable(equal == 0, 0, count);
        if own | certain | (equal == 0) {
            count
        } else {
            self.count(rank).unwrap_or(UNCERTAIN)
        }
    }

    /// Which of the records from `first` on have the low bits of `value`, as
    /// bits.
    ///
    /// # Safety
    /// Their low bits are in the block or its slack.
    #[inline(always)]
    unsafe fn equal_lows(&self, value: u64, first: usize) -> u32 {
        let (low, start) = (self.low as usize, first * self.low as usize);
        let mut equal = 0;
        for index in 0..QUICK_RUN {
            let start = start + index * low;
            // SAFETY: guaranteed by the caller.
            let word = unsafe { self.lows.add(start / 8).cast::<u64>().read_unaligned() };
            // Where they differ, and of that the bits of the field, at the top.
            let differ = (u64::from_le(word) >> (start % 8)) ^ value;
            equal |= u32::from(differ << (63 - low) << 1 == 0) << index;
        }
        equal
    }

    #[cold]
    #[inline(never)]
    fn slow_count_of(&self, value: u64) -> u64 {
        match self.rank(value) {
            Some(rank) => self.count(rank).unwrap_or(UNCERTAIN),
            None => 0,
        }
    }

    /// The first record with the high part of `value`, and how many follow
    /// that have it.
    #[inline(always)]
    fn find_quickly(&self, value: u64) -> (usize, u32) {
        // Values with this many steps come after that many clear bits.
        let steps = above(value, self.low);
        // SAFETY: eight words from the start of the unary part are within the
        // block and its slack, and so is one more after any bit of them.
        unsafe {
            let unary = self.start().add(HEADER);
            // Which word has the last of those clear bits, and how many of
            // them are before it.
            let (index, before) = skip_clear(unary, steps as u32);
            let word = u64::from_le(unary.add(8 * index).cast::<u64>().read_unaligned());
            let bit = select(!word, (steps as u32).wrapping_sub(before + 1) & 63);
            let at = if steps == 0 {
                0
            } else {
                64 * index + bit as usize + 1
            };
            // The set bits from there on are the values with that high part.
            let bits = unary.add(at / 8).cast::<u64>().read_unaligned();
            let run = (!(u64::from_le(bits) >> (at % 8))).trailing_zeros();
            let run = if at < 64 * self.words as usize {
                run
            } else {
                0
            };
            // (Less than nothing only if the block is damaged, which the
            // caller's clamping makes a wrong count.)
            (at.wrapping_sub(steps), run)
        }
    }

    /// Whether a record of a block with few of them has a count of one, and if
    /// not, two less than it, and whether that is right, as it is except for
    /// a few of the largest.
    #[inline(always)]
    fn count_quickly(&self, rank: usize) -> (bool, u64, bool) {
        let n = self.records as usize;
        // SAFETY: the marks are within the block; what follows them is checked
        // to be, or may be read past its end.
        unsafe {
            let marks = self.start().add(HEADER + 8 * self.words as usize);
            let own = *marks.add(rank / 8) >> (rank % 8) & 1 != 0;
            let index = rank - ones_before(marks, rank);
            let width = u32::from(*self.start().add(3));
            let fields = marks.add(n.div_ceil(8));
            // However wide they are, the field starts in the block.
            let offset = index * stride(width) / 8;
            if width > MAX_FIELD || fields as usize + offset > self.lows as usize {
                // Of a record that has one, the field may well be none.
                return (own, 0, false);
            }
            let less = field(fields, index, width);
            let listed = *self.start().add(4) != 0 && less == mask(width);
            (own, less, !listed)
        }
    }

    /// The first record with `value`, if there is one.
    #[inline]
    pub(crate) fn rank(&self, value: u64) -> Option<usize> {
        self.run(value).find(|&rank| self.matches(rank, value))
    }

    /// The records with the high part of `value`.
    #[inline]
    pub(crate) fn run(&self, value: u64) -> std::ops::Range<usize> {
        let steps = above(value, self.low);
        let (mut before, mut index) = (0, 0);
        let words = self.words as usize;
        // SAFETY: the unary part is within the block.
        let word = |index: usize| unsafe {
            let at = self.start().add(HEADER + 8 * index).cast::<u64>();
            u64::from_le(at.read_unaligned())
        };
        let mut at = 0;
        if steps > 0 {
            loop {
                let clear = word(index).count_zeros() as usize;
                if before + clear >= steps || index + 1 >= words {
                    break;
                }
                before += clear;
                index += 1;
            }
            at = 64 * index + select(!word(index), (steps - before - 1) as u32 & 63) as usize + 1;
        }
        // The set bits from there on are the values with that high part.
        let first = at - steps.min(at);
        let mut end = first;
        while at < 64 * words && word(at / 64) >> (at % 64) & 1 != 0 {
            at += 1;
            end += 1;
        }
        first..end.min(self.records as usize)
    }

    /// The rest of the key of a record.
    ///
    /// # Safety
    /// There are `extra` bytes of it, and that many records.
    #[inline(always)]
    pub(crate) unsafe fn extra(&self, rank: usize, extra: usize) -> &[u8] {
        let before_end = (self.records as usize - rank) * extra;
        // SAFETY: guaranteed by the caller.
        unsafe { std::slice::from_raw_parts(self.end.sub(before_end), extra) }
    }

    /// Whether the low bits of record `rank` are those of `value`.
    #[inline(always)]
    pub(crate) fn matches(&self, rank: usize, value: u64) -> bool {
        // SAFETY: the rank is checked, and the low bits are in the block.
        rank < self.records as usize
            && unsafe { field(self.lows, rank, self.low) } == value & mask(self.low)
    }

    /// The count of a record, unless the block is damaged.
    #[inline]
    pub(crate) fn count(&self, rank: usize) -> Option<u64> {
        let n = self.records as usize;
        // SAFETY: `new` found room for the header, the unary part and the
        // marks; the rest is checked against where the low bits start.
        unsafe {
            let marks = self.start().add(HEADER + 8 * self.words as usize);
            let mark =
                |word: usize| u64::from_le(marks.add(8 * word).cast::<u64>().read_unaligned());
            let own = mark(rank / 64);
            if own >> (rank % 64) & 1 != 0 {
                return Some(1);
            }
            let mut ones = (own & mask(rank as u32 % 64)).count_ones() as usize;
            for word in 0..rank / 64 {
                ones += mark(word).count_ones() as usize;
            }
            let width = u32::from(*self.start().add(3));
            let larger = n.div_ceil(8);
            let index = rank - ones;
            let room = self.lows as usize - marks as usize;
            if width > 64 || larger + (index * stride(width)) / 8 > room {
                return None;
            }
            let less = field(marks.add(larger), index, width);
            if less == mask(width) && *self.start().add(4) != 0 {
                return self.exception(rank, less);
            }
            less.checked_add(2)
        }
    }

    /// The count of a record whose field is the largest that can be, which may
    /// stand for one that is listed.
    #[cold]
    #[inline(never)]
    fn exception(&self, rank: usize, less: u64) -> Option<u64> {
        // SAFETY: `new` found room for the header.
        let header = unsafe { std::slice::from_raw_parts(self.start(), HEADER) };
        let (exceptions, size) = (usize::from(header[4]), usize::from(header[5]));
        let counted = usize::from(u16::from_le_bytes([header[6], header[7]]));
        // They are the last of what there is of counts.
        let marks = HEADER + 8 * self.words as usize;
        let room = self.lows as usize - self.start() as usize;
        let listed = counted.checked_sub(exceptions * (2 + size));
        let (Some(listed), true, 4 | 8) = (listed, marks + counted <= room, size) else {
            return None;
        };
        // SAFETY: the parts of counts end before the low bits start.
        let bytes = unsafe { std::slice::from_raw_parts(self.start().add(marks), counted) };
        let (places, values) = bytes[listed..].split_at(2 * exceptions);
        for (place, value) in places.chunks_exact(2).zip(values.chunks_exact(size)) {
            if usize::from(u16::from_le_bytes([place[0], place[1]])) == rank {
                let mut word = [0; 8];
                word[..size].copy_from_slice(value);
                return u64::from_le_bytes(word).checked_add(2);
            }
        }
        less.checked_add(2)
    }
}

/// In which of the eight words at `words` the clear bit number `steps` is, from
/// one (or the first, of none), and how many clear bits are before that word.
///
/// # Safety
/// The words must be readable.
#[cfg(target_arch = "aarch64")]
#[inline(always)]
unsafe fn skip_clear(words: *const u8, steps: u32) -> (usize, u32) {
    use core::arch::aarch64::*;
    // SAFETY: guaranteed by the caller; NEON is mandatory on aarch64.
    unsafe {
        let set = |index: usize| vcntq_u8(vld1q_u8(words.add(16 * index)));
        // The set bits of bytes, added to those of words.
        let sums = vpaddq_u8(vpaddq_u8(set(0), set(1)), vpaddq_u8(set(2), set(3)));
        let sums = vget_low_u8(vpaddq_u8(sums, sums));
        let clear = vmovl_u8(vsub_u8(vdup_n_u8(64), sums));
        // The clear bits up to the end of every word.
        let none = vdupq_n_u16(0);
        let up_to = vaddq_u16(clear, vextq_u16::<7>(none, clear));
        let up_to = vaddq_u16(up_to, vextq_u16::<6>(none, up_to));
        let up_to = vaddq_u16(up_to, vextq_u16::<4>(none, up_to));
        let passed = vcltq_u16(up_to, vdupq_n_u16(steps as u16));
        let index = vaddvq_u16(vshrq_n_u16::<15>(passed));
        let before = vmaxvq_u16(vandq_u16(up_to, passed));
        // (The unary part has the bit, so that the last word is not passed
        // unless it is damaged.)
        (usize::from(index & 7), u32::from(before))
    }
}

#[cfg(not(target_arch = "aarch64"))]
#[inline(always)]
unsafe fn skip_clear(words: *const u8, steps: u32) -> (usize, u32) {
    let (mut index, mut before, mut up_to) = (0, 0, 0);
    for word in 0..8 {
        // SAFETY: guaranteed by the caller.
        let word = unsafe { words.add(8 * word).cast::<u64>().read_unaligned() };
        up_to += word.count_zeros();
        let passed = up_to < steps;
        index += usize::from(passed);
        before = if passed { up_to } else { before };
    }
    (index & 7, before)
}

/// How many of the first `rank` bits at `marks` are set, of up to 256.
///
/// # Safety
/// 32 bytes must be readable.
#[cfg(target_arch = "aarch64")]
#[inline(always)]
unsafe fn ones_before(marks: *const u8, rank: usize) -> usize {
    use core::arch::aarch64::*;
    // Bytes that count, then ones that do not.
    static WINDOW: [u8; 64] = {
        let mut window = [0; 64];
        let mut index = 0;
        while index < 32 {
            window[index] = 0xff;
            index += 1;
        }
        window
    };
    // SAFETY: guaranteed by the caller; the rank is below 256, and NEON is
    // mandatory on aarch64.
    unsafe {
        let byte = (rank / 8) & 31;
        let kept = vld1q_u8_x2(WINDOW.as_ptr().add(32 - byte));
        let bits = vld1q_u8_x2(marks);
        let whole = vaddq_u8(
            vcntq_u8(vandq_u8(bits.0, kept.0)),
            vcntq_u8(vandq_u8(bits.1, kept.1)),
        );
        let part = *marks.add(byte) & !(0xff << (rank % 8));
        usize::from(vaddvq_u8(vaddq_u8(
            whole,
            vcntq_u8(vsetq_lane_u8::<0>(part, vdupq_n_u8(0))),
        )))
    }
}

#[cfg(not(target_arch = "aarch64"))]
#[inline(always)]
unsafe fn ones_before(marks: *const u8, rank: usize) -> usize {
    let mut ones = 0;
    for word in 0..4 {
        // SAFETY: guaranteed by the caller.
        let bits = unsafe { marks.add(8 * word).cast::<u64>().read_unaligned() };
        let kept = mask(rank.saturating_sub(64 * word).min(64) as u32);
        ones += (u64::from_le(bits) & kept).count_ones() as usize;
    }
    ones
}

/// For every byte and number, which of its bits is the set one of that number.
static SELECT: [[u8; 8]; 256] = {
    let mut table = [[0; 8]; 256];
    let mut byte = 0;
    while byte < 256 {
        let (mut bit, mut found) = (0, 0);
        while bit < 8 {
            if byte >> bit & 1 != 0 {
                table[byte][found] = bit;
                found += 1;
            }
            bit += 1;
        }
        byte += 1;
    }
    table
};

/// Which bit of `word` is the set one number `number`, from zero, or 63 or
/// less if there are not so many.
#[inline(always)]
fn select(word: u64, number: u32) -> u32 {
    const ONES: u64 = 0x0101_0101_0101_0101;
    // How many are set in every byte, then up to and with every byte.
    let pairs = word - (word >> 1 & (0x55 * ONES));
    let fours = (pairs & (0x33 * ONES)) + (pairs >> 2 & (0x33 * ONES));
    let sums = ((fours + (fours >> 4)) & (0x0f * ONES)).wrapping_mul(ONES);
    // The top bit of every byte up to which there are no more than that many.
    let passed = ((u64::from(number) * ONES) | (0x80 * ONES)).wrapping_sub(sums) & (0x80 * ONES);
    let byte = ((passed >> 7).wrapping_mul(ONES) >> 56).min(7) as u32;
    let before = ((sums << 8) >> (8 * byte)) as u32 & 0xff;
    let eight = (word >> (8 * byte)) as u8;
    8 * byte + u32::from(SELECT[usize::from(eight)][(number.wrapping_sub(before) & 7) as usize])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::random;

    /// A block of these records, its length, and slack.
    fn check(
        encoder: &mut Encoder,
        bits: u32,
        base: u64,
        values: &[u64],
        counts: &[u64],
        extra: usize,
    ) -> Vec<u8> {
        let n = values.len();
        let extras: Vec<u8> = (0..n * extra).map(|index| (index * 7) as u8).collect();
        let mut out = vec![MaybeUninit::new(0xaa); max_bytes(n, extra)];
        let mut seen = Vec::new();
        let mut note = |count, times| seen.extend(std::iter::repeat_n(count, times as usize));
        let records = Records {
            values,
            base,
            bits,
            counts,
            extra: &extras,
            number: 17,
        };
        let length = encoder.encode(&records, &mut out, &mut note);
        assert!(length.is_multiple_of(8));
        // SAFETY: all of it was initialized before it was written.
        let bytes = out[..length]
            .iter()
            .map(|byte| unsafe { byte.assume_init() });
        let bytes: Vec<u8> = bytes.chain([0x55; LOOKUP_SLACK]).collect();
        let block = Block::new(&bytes, bits, extra).unwrap();
        assert_eq!(
            (block.records(), block.number(), block.length()),
            (n, 17, length)
        );
        assert_eq!(block.extra(), extras);
        let (mut decoded, mut decoded_counts) = (vec![0; MAX_RECORDS], vec![0; MAX_RECORDS]);
        let decoded: &mut [u64; MAX_RECORDS] = decoded.as_mut_slice().try_into().unwrap();
        let decoded_counts: &mut [u64; MAX_RECORDS] =
            decoded_counts.as_mut_slice().try_into().unwrap();
        assert_eq!(block.values(base, decoded), Some(n));
        assert_eq!(block.counts(decoded_counts), Some(n));
        assert_eq!(&decoded[..n], values);
        assert_eq!(&decoded_counts[..n], counts);
        let visited = block.visit(0, |index, value, count| {
            assert_eq!((value.wrapping_add(base), count), (values[index], counts[index]));
            index + 1
        });
        assert_eq!(visited, Some(n));
        assert_eq!(block.only_ones(), counts.iter().all(|&count| count == 1));
        let mut expected = counts.to_vec();
        expected.sort_unstable();
        seen.sort_unstable();
        assert_eq!(seen, expected);
        // Every value is found, and what is next to it is not.
        let start = bytes.as_ptr();
        // SAFETY: the block is followed by slack.
        let place = unsafe { Place::new(start, length, n, bits, extra) }.unwrap();
        for (rank, &value) in values.iter().enumerate() {
            let value = value - base;
            assert_eq!(place.rank(value), Some(rank), "{value} of {n} in {bits}");
            assert!(place.matches(rank, value));
            assert_eq!(place.count(rank), Some(counts[rank]));
            if extra == 0 {
                assert_eq!(
                    place.count_of::<true>(value),
                    counts[rank],
                    "{value} of {n} in {bits}"
                );
            }
            // SAFETY: there is such a record.
            assert_eq!(
                unsafe { place.extra(rank, extra) },
                &extras[rank * extra..][..extra]
            );
            for other in [
                value.wrapping_add(1),
                value.wrapping_sub(1),
                value ^ 1 << (bits / 2),
            ] {
                if other <= mask(bits) && !values.contains(&other.wrapping_add(base)) {
                    assert_eq!(place.rank(other), None);
                    assert_eq!(place.count_of::<true>(other), 0);
                }
            }
        }
        for value in [
            0,
            1,
            mask(bits),
            mask(bits) / 2,
            mask(bits) - mask(bits) / 3,
        ] {
            let there = values.binary_search(&value.wrapping_add(base)).ok();
            assert_eq!(place.rank(value), there);
        }
        bytes
    }

    #[test]
    fn blocks_hold_any_values_and_counts_and_find_them() {
        let mut state = 99_u64;
        // One encoder for all, which has to notice that blocks are not alike.
        let mut encoder = Encoder::new();
        for n in [1, 2, 64, 65, 256, 257, 300] {
            for bits in (0..=64).step_by(if n > 100 { 5 } else { 1 }) {
                let mut values: Vec<u64> =
                    (0..n).map(|_| random(&mut state) & mask(bits)).collect();
                values.sort_unstable();
                values.dedup();
                for (count_bits, rare) in
                    [(0, 0), (2, 1), (6, 0), (31, 1), (33, 7), (57, 0), (64, 1)]
                {
                    let counts: Vec<u64> = values
                        .iter()
                        .map(|_| match random(&mut state) % 10 {
                            0..5 => 1,
                            _ if random(&mut state) % 30 < rare => random(&mut state).max(1),
                            _ => (random(&mut state) & mask(count_bits)).max(1),
                        })
                        .collect();
                    let base = if bits < 60 { 0xabc << bits } else { 0 };
                    let values: Vec<u64> = values.iter().map(|value| value + base).collect();
                    let extra = [0, 2, 9][random(&mut state) as usize % 3];
                    check(&mut encoder, bits, base, &values, &counts, extra);
                }
            }
        }
    }

    #[test]
    fn blocks_may_be_full_and_values_uneven() {
        let mut encoder = Encoder::new();
        let most = vec![u64::MAX; MAX_RECORDS];
        let ones = vec![1; MAX_RECORDS];
        // All values there are, one by one, and all at either end.
        let every: Vec<u64> = (0..MAX_RECORDS as u64).collect();
        let last: Vec<u64> = every.iter().map(|value| mask(40) - 4095 + value).collect();
        for (bits, values, counts) in [(12, &every, &most), (40, &every, &ones), (40, &last, &most)] {
            for n in [MAX_RECORDS, 64] {
                let from = MAX_RECORDS - n;
                check(&mut encoder, bits, 0, &values[from..], &counts[from..], 0);
            }
        }
        check(&mut encoder, 64, 0, &[0, u64::MAX], &[u64::MAX, 1], 3);
        check(&mut encoder, 64, 0, &[u64::MAX], &[2], 0);
        check(&mut encoder, 0, 5, &[5], &[7], 0);
    }

    #[test]
    fn equal_values_are_told_apart_by_the_rest_of_their_keys() {
        let mut encoder = Encoder::new();
        let values = [3, 9, 9, 9, 12];
        let extra: Vec<u8> = vec![1, 1, 2, 3, 1];
        let mut out = vec![MaybeUninit::new(0); max_bytes(5, 1)];
        let records = Records {
            values: &values,
            base: 0,
            bits: 10,
            counts: &[1, 2, 3, 4, 5],
            extra: &extra,
            number: 0,
        };
        let length = encoder.encode(&records, &mut out, |_, _| ());
        // SAFETY: all of it was initialized.
        let bytes = out[..length]
            .iter()
            .map(|byte| unsafe { byte.assume_init() });
        let bytes: Vec<u8> = bytes.chain([0; LOOKUP_SLACK]).collect();
        let start = bytes.as_ptr();
        // SAFETY: the block is followed by slack.
        let place = unsafe { Place::new(start, length, 5, 10, 1) }.unwrap();
        let first = place.rank(9).unwrap();
        assert_eq!(first, 1);
        for rank in 1..4 {
            assert!(place.matches(rank, 9));
            // SAFETY: there is such a record.
            assert_eq!(unsafe { place.extra(rank, 1) }, [rank as u8]);
        }
        assert!(!place.matches(4, 9) && !place.matches(5, 9));
    }

    #[test]
    fn the_set_bits_of_words_are_selected() {
        let mut state = 4_u64;
        for round in 0..20_000 {
            let mut word = random(&mut state);
            if round % 3 == 0 {
                word &= random(&mut state) & random(&mut state);
            }
            if round % 5 == 0 {
                word |= random(&mut state) | random(&mut state);
            }
            let places: Vec<u32> = (0..64).filter(|bit| word >> bit & 1 != 0).collect();
            for (number, &place) in places.iter().enumerate() {
                assert_eq!(select(word, number as u32), place, "{word:x} {number}");
            }
            for number in places.len()..64 {
                assert!(select(word, number as u32) < 64);
            }
        }
        assert_eq!(select(u64::MAX, 63), 63);
    }

    #[test]
    fn small_counts_and_even_values_take_the_bits_they_should() {
        let values: Vec<u64> = (0..256).map(|index| (index << 40) + 12345).collect();
        let bytes = check(&mut Encoder::new(), 48, 0, &values, &[1; 256], 0);
        // 40 bits and two per value, a bit per count, and the header.
        assert_eq!(bytes.len() - LOOKUP_SLACK, 8 + 8 * 8 + 256 * 5 + 32);
        // Half the counts are 2 to 5, but for one.
        let mut counts = [1; 256];
        for (index, count) in counts.iter_mut().enumerate().step_by(2) {
            *count = 2 + index as u64 / 2 % 4;
        }
        counts[100] = 1000;
        let bytes = check(&mut Encoder::new(), 48, 0, &values, &counts, 0);
        assert_eq!(
            bytes.len() - LOOKUP_SLACK,
            8 + 8 * 8 + 256 * 5 + 32 + 32 + 8
        );
        assert_eq!(bytes[3..6], [2, 1, 4]);
    }

    #[test]
    fn damaged_blocks_are_refused_or_decode_to_something() {
        let mut state = 11_u64;
        let mut values: Vec<u64> = (0..200).map(|_| random(&mut state) >> 10).collect();
        values.sort_unstable();
        let counts: Vec<u64> = (0..200)
            .map(|_| match random(&mut state) % 64 {
                0 => random(&mut state),
                1..40 => 1,
                _ => random(&mut state) % 30 + 1,
            })
            .collect();
        let bytes = check(&mut Encoder::new(), 54, 0, &values, &counts, 1);
        let length = bytes.len() - LOOKUP_SLACK;
        let mut decoded = Box::new(([0; MAX_RECORDS], [0; MAX_RECORDS]));
        let mut decode = |bytes: &[u8], state: &mut u64| {
            // Looking something up reads nothing that is not there (which
            // Miri and sanitizers see) and does not panic.
            let start = bytes.as_ptr();
            if let Some(end) = bytes.len().checked_sub(LOOKUP_SLACK) {
                let n = 1 + random(state) as usize % 300;
                for n in [200, n] {
                    // SAFETY: there is slack.
                    let place = unsafe { Place::new(start, end, n, 54, 1) };
                    if let Some(place) = place {
                        let value = random(state) >> 10;
                        if let Some(rank) = place.rank(value) {
                            place.count(rank);
                        }
                        place.count_of::<true>(value);
                        place.count(random(state) as usize % n);
                    }
                }
            }
            let block = Block::new(bytes, 54, 1)?;
            let (values, counts) = &mut *decoded;
            let n = block.values(5, values)?;
            assert!(values[..n].is_sorted());
            assert_eq!(block.counts(counts)?, n);
            assert!(!counts[..n].contains(&0));
            Some(n)
        };
        for at in 0..length {
            for bit in 0..8 {
                let mut damaged = bytes.clone();
                damaged[at] ^= 1 << bit;
                decode(&damaged, &mut state);
            }
        }
        for end in 0..length + SLACK {
            assert!(decode(&bytes[..end], &mut state).is_none(), "{end}");
        }
        for _ in 0..20_000 {
            let mut damaged = bytes.clone();
            for _ in 0..3 {
                let most = if random(&mut state) & 1 == 0 {
                    8
                } else {
                    damaged.len()
                };
                let at = random(&mut state) as usize % most;
                damaged[at] = random(&mut state) as u8;
            }
            decode(&damaged, &mut state);
        }
    }
}
