//! The records of a database, in blocks of up to 256.
//!
//! A block holds the keys of its records and their counts, in two parts that
//! can be read without each other.
//!
//! Keys of k <= 32 are values that ascend (hashes or k-mers; see
//! `crate::database`). Random ones spread evenly, so each is cut in two: the
//! low bits are stored as they are, all of the same width, and what is left
//! above them ascends in steps of about one, which is written in unary (an
//! Elias-Fano code). That takes two bits per value more than the width, half a
//! bit from the least possible, and a value can be found or read without
//! decoding those before it. Longer keys are stored whole.
//!
//! Most counts of a read set are one, and take one bit; the others are stored
//! in as many bits as suit the block, and the few that need more are listed
//! after them.
//!
//! All integers are little-endian, and fields of bits fill each byte from its
//! lowest bit. A block of `n` records whose first value is `first`:
//!
//! | bytes | |
//! |---|---|
//! | 1 | `n - 1` |
//! | 1 | `low`, the width of the low bits: at most 63 |
//! | 1 | `words`, the number of words of the unary part: at most 12 |
//! | 1 | `width`, that of the counts other than one: at most 64 |
//! | 1 | `exceptions`, the number of counts that do not fit it |
//! | 1 | bytes of an exception: 4 or 8 (0 if there is none) |
//! | 2 | zero |
//! | 8 `words` | for the `i`-th value after the first, `i` from zero: the bit `((value - first) >> low) + i` is set, and no other |
//! | | for every value after the first, the low bits of `value - first`: `low` bits each, or 64 if `low` is above 56; whole bytes in all |
//! | `ceil(n / 8)` | a bit for every record, set if its count is one |
//! | | for every other count, its low `width` bits less two: `width` bits each, or 64 if that is above 56; whole bytes in all |
//! | `exceptions` | which records have the counts that do not fit, ascending |
//! | | those counts less two, 4 or 8 bytes each |
//!
//! If keys are stored whole, they take the place of the unary part and the
//! low bits, `ceil(k / 4)` bytes each, and `low` and `words` are zero.
//!
//! Encoding is written for processors that do many things at once: what is
//! stored is cut into streams that do not depend on each other, and nothing
//! branches on a value.

use std::mem::MaybeUninit;

/// Records of a block, at most.
pub(crate) const BLOCK: usize = 256;
/// Bytes before the parts of a block.
const HEADER: usize = 8;
/// Words of the unary part, at most: a set bit for every value after the
/// first, and fewer than twice as many clear ones.
const MAX_WORDS: usize = (3 * (BLOCK - 1)).div_ceil(64);
/// Bytes at most of the counts of a block, with the seven that the last store
/// of a part may run past it. Exceptions are made where they save space, or
/// where they were few: up to this many.
const MAX_COUNTS: usize = BLOCK / 8 + 8 * BLOCK + FEW_EXCEPTIONS * 9 + 16;
const FEW_EXCEPTIONS: usize = 4 + BLOCK / 16;
/// Bytes of a block of values at most, and how many are written to store any.
pub(crate) const MAX_BLOCK: usize = HEADER + 8 * MAX_WORDS + 8 * BLOCK + MAX_COUNTS;
/// Bytes after a block that must be readable to decode it.
pub(crate) const SLACK: usize = 8;

/// Bytes of a block of whole keys, which take `key_bytes` in all, at most.
pub(crate) const fn max_raw_block(key_bytes: usize) -> usize {
    HEADER + key_bytes + MAX_COUNTS
}

/// Fields wider than this do not fit a word together with the bits of the
/// byte they start in, and take whole words.
const MAX_FIELD: u32 = 56;
/// Streams the low bits of a full block are packed in, values of each, and the
/// narrowest width for which half a stream covers the last word of another.
const STREAMS: usize = 8;
const STREAM: usize = BLOCK / STREAMS;
const MIN_STREAMED: u32 = 16;

/// The bits between the starts of two fields of `bits` bits.
#[inline(always)]
const fn stride(bits: u32) -> usize {
    if bits > MAX_FIELD { 64 } else { bits as usize }
}

#[inline(always)]
const fn mask(bits: u32) -> u64 {
    // Two shifts, as one by 64 is none.
    !(u64::MAX << (bits / 2) << (bits - bits / 2))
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
            // Less than a byte is pending, so the field fits above it.
            self.pending |= value << self.filled;
            self.at.cast::<u64>().write_unaligned(self.pending.to_le());
            self.filled += bits;
            let whole = self.filled / 8;
            self.at = self.at.add(whole as usize);
            self.pending >>= 8 * whole;
            self.filled %= 8;
        }
    }

    /// Where the next byte goes after the last field.
    #[inline(always)]
    fn end(self) -> *mut u8 {
        // (The byte begun has been written with the last field.)
        self.at.wrapping_add(usize::from(self.filled > 0))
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
}

impl Encoder {
    pub(crate) fn new() -> Self {
        Self { width: None }
    }

    /// Forget the blocks before the next: it is encoded as a first one.
    pub(crate) fn restart(&mut self) {
        self.width = None;
    }

    /// Encode a block of 1 to [`BLOCK`] records to the start of `out`, which
    /// is at least [`MAX_BLOCK`] long. Values ascend and counts are not zero.
    /// Returns the length of the block, all of which has been written. `seen`
    /// is called with counts and how many records have them: with one, and
    /// with each of the others.
    #[inline(always)]
    pub(crate) fn encode(
        &mut self,
        values: &[u64],
        counts: &[u64],
        out: &mut [MaybeUninit<u8>],
        seen: impl FnMut(u64, u64),
    ) -> usize {
        let n = values.len();
        assert!((1..=BLOCK).contains(&n) && counts.len() == n && out.len() >= MAX_BLOCK);
        let first = values[0];
        let range = values[n - 1] - first;
        // The width that leaves one to two steps per value, or none.
        let low = range
            .checked_div(n as u64 - 1)
            .unwrap_or(0)
            .checked_ilog2()
            .unwrap_or(0);
        let words = if n == 1 {
            0
        } else {
            ((range >> low) as usize + n - 2) / 64 + 1
        };
        assert!(words <= MAX_WORDS);
        let start = out.as_mut_ptr().cast::<u8>();
        // SAFETY: the parts of a block and what the last store of each may
        // run past it fit in `MAX_BLOCK` bytes.
        unsafe {
            // Which bits of the unary part are set, a byte for each: stores
            // to bytes do not wait for each other, as bits of a word would.
            let mut unary = [0_u8; 64 * MAX_WORDS];
            for (index, &value) in values[1..].iter().enumerate() {
                let bit = ((value - first) >> low) as usize + index;
                debug_assert!(bit < 64 * words);
                // Values ascend, so no bit is past the last one's. (If they
                // did not, the bit would still be taken to be in the array.)
                *unary.get_unchecked_mut(bit.min(64 * MAX_WORDS - 1)) = 1;
            }
            let at = start.add(HEADER);
            for (word, bytes) in unary.as_chunks::<64>().0[..words].iter().enumerate() {
                at.add(8 * word)
                    .cast::<u64>()
                    .write_unaligned(squeeze(bytes).to_le());
            }
            let at = at.add(8 * words);
            let at = if n == BLOCK && (MIN_STREAMED..=MAX_FIELD).contains(&low) {
                pack_streams(values, low, at)
            } else {
                let mut fields = Fields::new(at);
                for &value in &values[1..] {
                    fields.push((value - first) & mask(low), low);
                }
                fields.end()
            };
            let end = self.encode_counts(counts, start, at, seen);
            start.write((n - 1) as u8);
            start.add(1).write(low as u8);
            start.add(2).write(words as u8);
            end.offset_from(start) as usize
        }
    }

    /// Encode a block of records with whole keys, of `keys.len() /
    /// counts.len()` bytes, to the start of `out`, which is at least
    /// [`max_raw_block`] long; otherwise as [`Self::encode`].
    pub(crate) fn encode_raw(
        &mut self,
        keys: &[u8],
        counts: &[u64],
        out: &mut [MaybeUninit<u8>],
        seen: impl FnMut(u64, u64),
    ) -> usize {
        let n = counts.len();
        assert!((1..=BLOCK).contains(&n) && keys.len().is_multiple_of(n));
        assert!(out.len() >= max_raw_block(keys.len()));
        out[HEADER..HEADER + keys.len()].write_copy_of_slice(keys);
        let start = out.as_mut_ptr().cast::<u8>();
        // SAFETY: the parts of a block fit in `max_raw_block` bytes.
        unsafe {
            let at = start.add(HEADER + keys.len());
            let end = self.encode_counts(counts, start, at, seen);
            start.write((n - 1) as u8);
            start.add(1).cast::<u16>().write_unaligned(0);
            end.offset_from(start) as usize
        }
    }

    /// Write the counts of a block at `at`, and what there is to know of them
    /// to its header at `start`. Returns where they end.
    ///
    /// # Safety
    /// `MAX_COUNTS` bytes at `at` and the header must be writable.
    #[inline(always)]
    unsafe fn encode_counts(
        &mut self,
        counts: &[u64],
        start: *mut u8,
        at: *mut u8,
        mut seen: impl FnMut(u64, u64),
    ) -> *mut u8 {
        let n = counts.len();
        let mut marks = [0_u64; BLOCK / 64];
        let mut ones = 0;
        for (chunk, mark) in counts.chunks(64).zip(&mut marks) {
            let mut bytes = [0_u8; 64];
            for (byte, &count) in bytes.iter_mut().zip(chunk) {
                *byte = u8::from(count == 1);
            }
            *mark = squeeze(&bytes);
            ones += mark.count_ones();
        }
        // SAFETY: guaranteed by the caller.
        unsafe {
            for (word, mark) in marks[..n.div_ceil(64)].iter().enumerate() {
                at.add(8 * word).cast::<u64>().write_unaligned(mark.to_le());
            }
            let at = at.add(n.div_ceil(8));
            seen(1, u64::from(ones));
            let others = n - ones as usize;
            // Blocks are alike, so the width of the last most often suits this
            // one, and choosing it anew takes longer than using it.
            let width = self.width.unwrap_or_else(|| choose_width(counts).0);
            self.width = Some(width);
            let mut places: Places = [MaybeUninit::uninit(); BLOCK];
            let mut packed =
                pack_counts(counts, &marks, width, at, &mut places, |count| seen(count, 1));
            let widest = 64 - packed.all.leading_zeros();
            if packed.exceptions > 4 + others / 16 || (widest + 1 < width && others > 0) {
                let (better, _) = choose_width(counts);
                if better != width {
                    self.width = Some(better);
                    packed = pack_counts(counts, &marks, better, at, &mut places, |_| ());
                }
            }
            let width = self.width.unwrap_or(0);
            let (end, kind) = if packed.exceptions == 0 {
                (packed.end, 0)
            } else {
                list_exceptions(counts, &places, &packed)
            };
            start.add(3).write(width as u8);
            start.add(4).write(packed.exceptions as u8);
            start.add(5).write(kind as u8);
            start.add(6).cast::<u16>().write_unaligned(0);
            end
        }
    }
}

/// Write the low bits of the values after the first at `at`, and return where
/// they end. The same as writing one after the other, but every [`STREAM`]
/// values, which take whole bytes, are written next to the others.
///
/// # Safety
/// There are [`BLOCK`] values, `low` is from [`MIN_STREAMED`] to
/// [`MAX_FIELD`], and eight bytes for each value are writable.
#[inline(always)]
unsafe fn pack_streams(values: &[u64], low: u32, at: *mut u8) -> *mut u8 {
    debug_assert!(values.len() == BLOCK && (MIN_STREAMED..=MAX_FIELD).contains(&low));
    let first = values[0];
    let stream_bytes = STREAM / 8 * low as usize;
    // SAFETY: the streams take `STREAM` values each (the last one less), and
    // a store reaches seven bytes past its field.
    unsafe {
        let values = values.as_ptr().add(1);
        let mut fields: [Fields; STREAMS] =
            std::array::from_fn(|stream| Fields::new(at.wrapping_add(stream * stream_bytes)));
        let value = |stream: usize, index: usize| {
            (*values.add(stream * STREAM + index) - first) & mask(low)
        };
        for index in 0..STREAM / 2 {
            for (stream, fields) in fields.iter_mut().enumerate() {
                fields.push(value(stream, index), low);
            }
        }
        // The last stores of a stream run into the next one's first word,
        // which is complete by now and is put back afterwards.
        let heads: [u64; STREAMS] = std::array::from_fn(|stream| {
            at.add(stream * stream_bytes).cast::<u64>().read_unaligned()
        });
        for index in STREAM / 2..STREAM - 1 {
            for (stream, fields) in fields.iter_mut().enumerate() {
                fields.push(value(stream, index), low);
            }
        }
        for (stream, fields) in fields[..STREAMS - 1].iter_mut().enumerate() {
            fields.push(value(stream, STREAM - 1), low);
        }
        for (stream, head) in heads.iter().enumerate().skip(1) {
            at.add(stream * stream_bytes)
                .cast::<u64>()
                .write_unaligned(*head);
        }
        let [.., last] = fields;
        last.end()
    }
}

/// Which records have a count that does not fit, as far as it is written.
type Places = [MaybeUninit<u8>; BLOCK];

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
    marks: &[u64; BLOCK / 64],
    width: u32,
    at: *mut u8,
    places: &mut Places,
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
                places
                    .get_unchecked_mut(exceptions)
                    .write((64 * word + bit) as u8);
                fields.push(less & kept, width);
            }
            exceptions += usize::from(less & past != 0);
        }
    }
    PackedCounts {
        all,
        exceptions,
        end: fields.end(),
    }
}

/// Write the exceptions at `at`, with the first `exceptions` of `places`.
/// Returns where they end, and the bytes of each.
///
/// # Safety
/// Nine bytes for each must be writable, and that many places written.
#[inline(never)]
unsafe fn list_exceptions(
    counts: &[u64],
    places: &Places,
    packed: &PackedCounts,
) -> (*mut u8, usize) {
    let size = if packed.all >> 32 != 0 { 8 } else { 4 };
    // SAFETY: guaranteed by the caller.
    unsafe {
        let places = std::slice::from_raw_parts(places.as_ptr().cast::<u8>(), packed.exceptions);
        std::ptr::copy_nonoverlapping(places.as_ptr(), packed.end, places.len());
        let values = packed.end.add(places.len());
        for (index, &place) in places.iter().enumerate() {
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

/// The width for the counts other than one that takes the least space, and
/// how many do not fit it.
#[inline(never)]
fn choose_width(counts: &[u64]) -> (u32, usize) {
    let mut lengths = [0_usize; 65];
    let (mut all, mut others) = (0, 0);
    for count in counts.iter().filter(|&&count| count != 1) {
        let count = count.wrapping_sub(2);
        lengths[64 - count.leading_zeros() as usize] += 1;
        all |= count;
        others += 1;
    }
    let widest = 64 - all.leading_zeros();
    let size = if widest > 32 { 72 } else { 40 };
    let mut best = (widest, 0);
    let mut least = others * stride(widest);
    let mut exceptions = 0;
    for width in (0..widest).rev() {
        exceptions += lengths[width as usize + 1];
        let bits = others * stride(width) + exceptions * size;
        if exceptions > 255 {
            break;
        }
        if bits < least {
            (least, best) = (bits, (width, exceptions));
        }
    }
    best
}

/// How the keys of a block are stored.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Keys {
    /// As values that ascend.
    Values,
    /// Whole, of this many bytes.
    Raw(usize),
}

/// Where the parts of an encoded block are.
#[derive(Clone, Copy)]
pub(crate) struct Block<'a> {
    /// The block, and [`SLACK`] bytes after it.
    bytes: &'a [u8],
    records: usize,
    keys: Keys,
    low: u32,
    words: usize,
    width: u32,
    exceptions: usize,
    exception: usize,
    ones: usize,
    larger: usize,
}

impl<'a> Block<'a> {
    /// The block that `bytes` hold, followed by [`SLACK`] more that are
    /// readable. `None` if that is not a block.
    #[inline(always)]
    pub(crate) fn new(bytes: &'a [u8], keys: Keys) -> Option<Self> {
        let length = bytes.len().checked_sub(SLACK)?;
        if length < HEADER {
            return None;
        }
        let records = usize::from(bytes[0]) + 1;
        let (low, words) = (u32::from(bytes[1]), usize::from(bytes[2]));
        let (width, exceptions) = (u32::from(bytes[3]), usize::from(bytes[4]));
        let exception = usize::from(bytes[5]);
        let ones = HEADER
            + match keys {
                Keys::Values => 8 * words + ((records - 1) * stride(low)).div_ceil(8),
                Keys::Raw(size) => records.checked_mul(size)?,
            };
        let larger = ones.checked_add(records.div_ceil(8))?;
        let valid = low < 64
            && words <= MAX_WORDS
            && (keys == Keys::Values || (low, words) == (0, 0))
            && width <= 64
            && matches!((exceptions, exception), (0, 0) | (1.., 4 | 8))
            && bytes[6..8] == [0, 0]
            && larger <= length;
        if !valid {
            return None;
        }
        Some(Self {
            bytes,
            records,
            keys,
            low,
            words,
            width,
            exceptions,
            exception,
            ones,
            larger,
        })
    }

    pub(crate) fn records(&self) -> usize {
        self.records
    }

    /// Decode the values, of which the first is `first`. Returns how many
    /// there are, or `None` unless each is greater than the one before it.
    #[inline(always)]
    pub(crate) fn values(&self, first: u64, values: &mut [u64; BLOCK]) -> Option<usize> {
        let (n, low) = (self.records, self.low);
        assert!(self.keys == Keys::Values);
        // SAFETY: `new` found the unary part and the low bits within the
        // block, and eight bytes after it are readable.
        unsafe {
            let unary = self.bytes.as_ptr().add(HEADER);
            let lows = unary.add(8 * self.words);
            let values = values.as_mut_ptr();
            values.write(first);
            let mut index = 0;
            for word in 0..self.words {
                let mut bits = u64::from_le(unary.add(8 * word).cast::<u64>().read_unaligned());
                if index + bits.count_ones() as usize > n - 1 {
                    return None;
                }
                while bits != 0 {
                    // The clear bits before this one.
                    let steps = 64 * word + bits.trailing_zeros() as usize - index;
                    let offset = ((steps as u64) << low) | field(lows, index, low);
                    index += 1;
                    values.add(index).write(first.wrapping_add(offset));
                    bits &= bits - 1;
                }
            }
            if index != n - 1 {
                return None;
            }
        }
        // Low bits of one step that descend, and values that wrapped around.
        let mut descends = false;
        for index in 1..n {
            descends |= values[index] <= values[index - 1];
        }
        (!descends).then_some(n)
    }

    /// The whole keys.
    pub(crate) fn raw(&self) -> &'a [u8] {
        assert!(matches!(self.keys, Keys::Raw(_)));
        &self.bytes[HEADER..self.ones]
    }

    /// Whether every count is one.
    #[inline(always)]
    pub(crate) fn only_ones(&self) -> bool {
        self.larger == self.bytes.len() - SLACK
            && self.marks().all(|unmarked| unmarked == 0)
    }

    /// The records whose counts are not one, as bits of words.
    #[inline(always)]
    fn marks(&self) -> impl Iterator<Item = u64> + '_ {
        let n = self.records;
        (0..n.div_ceil(64)).map(move |word| {
            // SAFETY: `new` found the marks within the block, and eight bytes
            // after it are readable.
            let bits = unsafe {
                let marks = self.bytes.as_ptr().add(self.ones + 8 * word);
                u64::from_le(marks.cast::<u64>().read_unaligned())
            };
            !bits & mask((n - 64 * word).min(64) as u32)
        })
    }

    /// Decode the counts, one for every record, and return how many there
    /// are, or `None` if they are not valid.
    #[inline(always)]
    pub(crate) fn counts(&self, counts: &mut [u64; BLOCK]) -> Option<usize> {
        let n = self.records;
        counts[..n].fill(1);
        let others: usize = self.marks().map(|bits| bits.count_ones() as usize).sum();
        let listed = self.larger + (others * stride(self.width)).div_ceil(8);
        let end = listed + self.exceptions * (1 + self.exception);
        if end != self.bytes.len() - SLACK || self.exceptions > others {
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
                    let less = field(self.bytes.as_ptr().add(self.larger), index, self.width);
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
        if self.exceptions > 0 {
            self.replace_exceptions(listed, counts)?;
        }
        Some(n)
    }

    #[inline(never)]
    fn replace_exceptions(&self, listed: usize, counts: &mut [u64; BLOCK]) -> Option<()> {
        let (places, values) = self.bytes[listed..].split_at(self.exceptions);
        let mut after = 0;
        for (&place, value) in places.iter().zip(values.chunks_exact(self.exception)) {
            let place = usize::from(place);
            if place < after || place >= self.records || counts[place] == 1 {
                return None;
            }
            after = place + 1;
            let mut word = [0; 8];
            word[..self.exception].copy_from_slice(value);
            counts[place] = u64::from_le_bytes(word).checked_add(2)?;
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    fn padded(out: &[MaybeUninit<u8>], length: usize) -> Vec<u8> {
        // SAFETY: all of it was initialized before it was written.
        let bytes = out[..length].iter().map(|byte| unsafe { byte.assume_init() });
        bytes.chain([0x55; SLACK]).collect()
    }

    fn check(encoder: &mut Encoder, values: &[u64], counts: &[u64]) -> Vec<u8> {
        let mut out = vec![MaybeUninit::new(0xaa); MAX_BLOCK];
        let mut seen = Vec::new();
        let mut note = |count, times| seen.extend(std::iter::repeat_n(count, times as usize));
        let length = encoder.encode(values, counts, &mut out, &mut note);
        let bytes = padded(&out, length);
        let block = Block::new(&bytes, Keys::Values).unwrap();
        assert_eq!(block.records(), values.len());
        let (mut decoded, mut decoded_counts) = ([0; BLOCK], [0; BLOCK]);
        assert_eq!(block.values(values[0], &mut decoded), Some(values.len()));
        assert_eq!(block.counts(&mut decoded_counts), Some(values.len()));
        assert_eq!(&decoded[..values.len()], values);
        assert_eq!(&decoded_counts[..values.len()], counts);
        assert_eq!(block.only_ones(), counts.iter().all(|&count| count == 1));
        let mut expected = counts.to_vec();
        expected.sort_unstable();
        seen.sort_unstable();
        assert_eq!(seen, expected);
        bytes
    }

    #[test]
    fn blocks_hold_any_values_and_counts() {
        let mut state = 99_u64;
        // One encoder for all, which has to notice that blocks are not alike.
        let mut encoder = Encoder::new();
        for n in [1, 2, 3, 63, 64, 65, 127, 200, 255, 256, 256] {
            for bits in 0..=64 {
                let mut values: Vec<u64> =
                    (0..n).map(|_| random(&mut state) & mask(bits)).collect();
                values.sort_unstable();
                values.dedup();
                for count_bits in [0, 1, 2, 6, 31, 33, 57, 64] {
                    for rare in [0, 1, 7] {
                        let counts: Vec<u64> = values
                            .iter()
                            .map(|_| match random(&mut state) % 10 {
                                0..5 => 1,
                                _ if random(&mut state) % 30 < rare => random(&mut state).max(1),
                                _ => (random(&mut state) & mask(count_bits)).max(1),
                            })
                            .collect();
                        check(&mut encoder, &values, &counts);
                    }
                }
            }
        }
        let most = vec![u64::MAX; 256];
        check(&mut encoder, &(0..256).collect::<Vec<_>>(), &most);
        check(&mut encoder, &[0, u64::MAX], &[u64::MAX, 1]);
        // The values as far from even as they can be.
        let mut skewed: Vec<u64> = (0..255).collect();
        skewed.push(u64::MAX);
        check(&mut encoder, &skewed, &most);
        let spread: Vec<u64> = (0..256).map(|index| index << 56).collect();
        check(&mut encoder, &spread, &most);
    }

    #[test]
    fn blocks_hold_whole_keys() {
        let mut state = 7_u64;
        for key_bytes in [9, 16, 33] {
            for n in [1, 64, 255, 256] {
                let keys: Vec<u8> = (0..n * key_bytes)
                    .map(|_| random(&mut state) as u8)
                    .collect();
                let counts: Vec<u64> = (0..n).map(|_| random(&mut state) % 5 + 1).collect();
                let mut out = vec![MaybeUninit::new(0xaa); max_raw_block(keys.len())];
                let length = Encoder::new().encode_raw(&keys, &counts, &mut out, |_, _| ());
                let bytes = padded(&out, length);
                let block = Block::new(&bytes, Keys::Raw(key_bytes)).unwrap();
                assert_eq!(block.raw(), keys);
                let mut decoded = [0; BLOCK];
                assert_eq!(block.counts(&mut decoded), Some(n));
                assert_eq!(&decoded[..n], counts);
            }
        }
    }

    #[test]
    fn streams_are_packed_as_one() {
        let mut state = 3_u64;
        for low in MIN_STREAMED..=MAX_FIELD {
            let mut values: Vec<u64> = (0..BLOCK as u64)
                .map(|index| (index << low) + (random(&mut state) & mask(low)))
                .collect();
            values.sort_unstable();
            let mut streams = vec![0; 8 * BLOCK + 8];
            let mut one = streams.clone();
            // SAFETY: there is room for eight bytes per value and eight more.
            unsafe {
                let end = pack_streams(&values, low, streams.as_mut_ptr());
                let mut fields = Fields::new(one.as_mut_ptr());
                for value in &values[1..] {
                    fields.push((value - values[0]) & mask(low), low);
                }
                let length = end.offset_from(streams.as_ptr());
                assert_eq!(length, fields.end().offset_from(one.as_ptr()));
                assert_eq!(length as usize, (255 * low as usize).div_ceil(8));
                assert!(streams[..length as usize] == one[..length as usize], "{low}");
            }
        }
    }

    #[test]
    fn small_counts_and_even_values_take_the_bits_they_should() {
        let values: Vec<u64> = (0..256).map(|index| (index << 40) + 12345).collect();
        let bytes = check(&mut Encoder::new(), &values, &[1; 256]);
        // 40 bits and one step per value, a bit per count, and the header.
        assert_eq!(bytes.len() - SLACK, 8 + 8 * 8 + 255 * 5 + 32);
        // Half the counts are 2 to 5, but for one.
        let mut counts = [1; 256];
        for (index, count) in counts.iter_mut().enumerate().step_by(2) {
            *count = 2 + index as u64 / 2 % 4;
        }
        counts[100] = 1000;
        let bytes = check(&mut Encoder::new(), &values, &counts);
        assert_eq!(bytes.len() - SLACK, 8 + 8 * 8 + 255 * 5 + 32 + 32 + 1 + 4);
        assert_eq!(bytes[3..6], [2, 1, 4]);
    }

    #[test]
    fn damaged_blocks_are_refused_or_decode_to_something() {
        let mut state = 11_u64;
        let mut values: Vec<u64> = (0..256).map(|_| random(&mut state) >> 10).collect();
        values.sort_unstable();
        let counts: Vec<u64> = (0..256)
            .map(|_| match random(&mut state) % 64 {
                0 => random(&mut state),
                1..40 => 1,
                _ => random(&mut state) % 30 + 1,
            })
            .collect();
        let bytes = check(&mut Encoder::new(), &values, &counts);
        let decode = |bytes: &[u8]| {
            let block = Block::new(bytes, Keys::Values)?;
            let (mut values, mut counts) = ([0; BLOCK], [0; BLOCK]);
            let n = block.values(5, &mut values)?;
            assert!(values[..n].is_sorted_by(|a, b| a < b));
            assert_eq!(block.counts(&mut counts)?, n);
            assert!(!counts[..n].contains(&0));
            Some(n)
        };
        for at in 0..bytes.len() - SLACK {
            for bit in 0..8 {
                let mut damaged = bytes.clone();
                damaged[at] ^= 1 << bit;
                decode(&damaged);
            }
        }
        for length in 0..bytes.len() {
            assert!(decode(&bytes[..length]).is_none(), "{length}");
        }
        for _ in 0..20_000 {
            let mut damaged = bytes.clone();
            for _ in 0..3 {
                let at = random(&mut state) as usize % (if random(&mut state) & 1 == 0 { 8 } else { damaged.len() });
                damaged[at] = random(&mut state) as u8;
            }
            decode(&damaged);
        }
    }
}
