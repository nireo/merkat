//! A streaming gzip decoder built for throughput.
//!
//! Decompression is sequential, so on compressed input one thread per file
//! sets the pace of the whole counter. This decoder follows the design of
//! libdeflate's: a 64-bit bit buffer refilled without branches, decode tables
//! whose entries carry everything a symbol needs (so a symbol costs one
//! lookup), and matches copied a vector at a time. Unlike libdeflate it
//! streams: input is read through a bounded buffer and output is produced in
//! chunks.
//!
//! Compressed reads are mostly short matches: bases and qualities repeat, but
//! only for a few bytes. A decoder that looks up a match's length and then
//! its distance spends its time waiting for one table load after the other,
//! and guessing whether a literal or a match comes next. Here one lookup of a
//! [`FUSED_BITS`]-bit index gives up to three literals and the match after
//! them, length and distance (see [`fuse`]). That leaves one load per step for
//! the next step to wait for. What is mostly literals, such as the packed bases
//! of BAM files, has steps of nothing else in a row: those do without all that a
//! match takes, up to four for every time that bits are loaded.
//!
//! Such steps are short, and wait for each other's loads. Two streams that are
//! decoded at once by one thread do not (see [`advance_two`]): of BGZF, which is
//! made of many small ones, there are always two.
//!
//! The output is made of units: bytes, or 16-bit words that can also stand
//! for a byte of the unknown output before the decoder's starting point,
//! which is how `crate::pargz` decodes the middle of a stream.
//!
//! Output goes straight into the caller's chunk. A match may reach back
//! [`WINDOW`] bytes, so each chunk starts with that much room, into which the
//! end of the previous chunk is copied; matches then never leave the chunk.
//! A chunk also ends with [`SLACK`] spare bytes: decoding stops at the first
//! symbol boundary past the chunk's nominal end, and a match is copied in
//! whole words that may run past its own end.
//!
//! Near the end of the buffered input the decoder switches to a careful loop
//! that takes one symbol at a time. The input buffer is followed by zeros,
//! so a symbol can always be decoded; if it turns out to have used bits that
//! have not arrived, it is undone. Everything that can be decoded from the
//! bytes at hand is therefore delivered before the decoder waits for more,
//! which matters when input arrives slowly through a pipe.
//!
//! Concatenated members are decoded as one stream, and each member's CRC-32
//! and length are verified.

use crate::invalid;
use crate::simd::{Simd, vectorized};
use std::io::{self, Read};

/// Bytes a match may reach back, and the room at the start of every chunk.
pub(crate) const WINDOW: usize = 32 * 1024;
/// Spare bytes at the end of every chunk: the longest match, the literals
/// decoded with it, twice, and the overshoot of a vector copy.
pub(crate) const SLACK: usize = 640;

/// Compressed bytes buffered at a time.
const INPUT: usize = 256 * 1024;
/// Zero bytes kept after the buffered input. A block header (at most 571
/// bytes) or a symbol is decoded from them before it is known to be whole.
const PADDING: usize = 1024;
/// Buffered bytes the fast loop needs at the start of an iteration, which
/// loads at most 23.
const FAST_INPUT: usize = 64;
/// The largest input buffer, reached only by an oversized gzip header.
const MAX_INPUT: usize = 64 * 1024 * 1024;

const LITLEN_BITS: u32 = 11;
const OFFSET_BITS: u32 = 8;
const PRECODE_BITS: u32 = 7;
/// Index bits of the fused table: 32 KiB where the L1 cache is large (128 KiB
/// on Apple's cores), 16 KiB elsewhere (32 to 64 KiB on x86 and other Arm
/// cores).
const FUSED_BITS: u32 = if cfg!(all(target_arch = "aarch64", target_vendor = "apple")) {
    12
} else {
    11
};
/// Table sizes that hold any complete code: the root table and the largest
/// possible set of subtables (zlib's `enough 288 11 15` and `enough 32 8 15`).
const LITLEN_ENOUGH: usize = 2342;
const OFFSET_ENOUGH: usize = 402;
const PRECODE_ENOUGH: usize = 1 << PRECODE_BITS;
const FUSED: usize = 1 << FUSED_BITS;

// A table entry. The low byte is the number of bits to take from the bit
// buffer. For a literal, bits 16..24 hold the byte. For a length or an
// offset, bits 16..32 hold the base value, bits 8..12 the length of the
// codeword (within this table), and the low byte also counts the extra bits
// that follow the codeword. For a subtable pointer, bits 16..32 hold the
// subtable's first index and bits 8..12 the number of bits that index it.
const LITERAL: u32 = 1 << 31;
const EXCEPTIONAL: u32 = 1 << 15;
const SUBTABLE: u32 = 1 << 14;
const END_OF_BLOCK: u32 = 1 << 13;
const INVALID: u32 = 1 << 12;

/// Per-symbol entries of the literal/length code, without codeword lengths.
const LITLEN_RESULTS: [u32; 288] = {
    const BASES: [u16; 29] = [
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
        131, 163, 195, 227, 258,
    ];
    const EXTRA: [u8; 29] = [
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
    ];
    let mut results = [EXCEPTIONAL | INVALID; 288];
    let mut symbol = 0;
    while symbol < 256 {
        results[symbol] = LITERAL | ((symbol as u32) << 16);
        symbol += 1;
    }
    results[256] = EXCEPTIONAL | END_OF_BLOCK;
    let mut index = 0;
    while index < 29 {
        results[257 + index] = ((BASES[index] as u32) << 16) | EXTRA[index] as u32;
        index += 1;
    }
    results
};

/// Per-symbol entries of the offset code.
const OFFSET_RESULTS: [u32; 32] = {
    let mut results = [EXCEPTIONAL | INVALID; 32];
    let mut symbol = 0;
    let mut base = 1_u32;
    while symbol < 30 {
        let extra = if symbol < 4 { 0 } else { symbol as u32 / 2 - 1 };
        results[symbol] = (base << 16) | extra;
        base += 1 << extra;
        symbol += 1;
    }
    results
};

/// Per-symbol entries of the code that encodes codeword lengths.
const PRECODE_RESULTS: [u32; 19] = {
    let mut results = [0; 19];
    let mut symbol = 0;
    while symbol < 19 {
        results[symbol] = (symbol as u32) << 16;
        symbol += 1;
    }
    results
};

/// The order in which a block header lists the precode's codeword lengths.
const PRECODE_ORDER: [u8; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

#[inline(always)]
fn low_bits(count: u32) -> u64 {
    (1_u64 << count) - 1
}

/// Build the decode table of a canonical Huffman code from its codeword
/// lengths (at most `max_len`). The first `2^table_bits` entries are indexed
/// by the next bits of input; longer codewords go through subtables.
///
/// Rejects any code that is not complete, except an empty one and (with
/// `allow_single`) a single one-bit codeword, as zlib does; unused codewords
/// of those decode to an invalid entry.
fn build_table(
    table: &mut [u32],
    lens: &[u8],
    results: &[u32],
    table_bits: u32,
    max_len: usize,
    allow_single: bool,
) -> Result<(), &'static str> {
    let root = 1_usize << table_bits;
    let mut counts = [0_u16; 16];
    for &len in lens {
        counts[usize::from(len)] += 1;
    }
    // Symbols sorted by codeword length, then by value: the order in which
    // a canonical code assigns its codewords.
    let mut starts = [0_u16; 17];
    for len in 1..=max_len {
        starts[len + 1] = starts[len] + counts[len];
    }
    let used = usize::from(starts[max_len + 1]);
    let mut sorted = [0_u16; 288];
    let mut next = starts;
    for (symbol, &len) in lens.iter().enumerate() {
        if len != 0 {
            sorted[usize::from(next[usize::from(len)])] = symbol as u16;
            next[usize::from(len)] += 1;
        }
    }
    let space: u32 = (1..=max_len)
        .map(|len| u32::from(counts[len]) << (max_len - len))
        .sum();
    let full = 1_u32 << max_len;
    if space > full {
        return Err("oversubscribed code");
    }
    if space < full {
        let invalid = EXCEPTIONAL | INVALID | 1;
        if used == 0 {
            table[..root].fill(invalid);
            return Ok(());
        }
        if allow_single && used == 1 && counts[1] == 1 {
            let entry = results[usize::from(sorted[0])] + (1 << 8) + 1;
            for (index, slot) in table[..root].iter_mut().enumerate() {
                *slot = if index & 1 == 0 { entry } else { invalid };
            }
            return Ok(());
        }
        return Err("incomplete code");
    }

    let (mut code, mut index, mut free) = (0_u32, 0, root);
    // The subtable being filled: the root index that leads to it, its first
    // entry, and the number of bits that index it.
    let (mut prefix, mut start, mut bits) = (usize::MAX, 0, 0);
    for len in 1..=max_len {
        for placed in 0..counts[len] {
            let symbol = usize::from(sorted[index]);
            index += 1;
            // Input bits arrive least significant first; codewords are
            // defined most significant bit first.
            let reversed = (code.reverse_bits() >> (32 - len)) as usize;
            code += 1;
            if len as u32 <= table_bits {
                let entry = results[symbol] + ((len as u32) << 8) + len as u32;
                for slot in table[reversed..root].iter_mut().step_by(1 << len) {
                    *slot = entry;
                }
                continue;
            }
            if reversed & (root - 1) != prefix {
                prefix = reversed & (root - 1);
                start = free;
                // A codeword `n` bits longer than the root needs 2^n entries.
                // If fewer codewords of this length remain, longer ones
                // share the subtable, which must then be indexed by more
                // bits; the code is complete, so it fills up eventually.
                bits = len - table_bits as usize;
                let mut filled = u32::from(counts[len] - placed);
                while filled < (1_u32 << bits) {
                    bits += 1;
                    if table_bits as usize + bits > max_len {
                        return Err("invalid code");
                    }
                    filled = (filled << 1) + u32::from(counts[table_bits as usize + bits]);
                }
                free += 1 << bits;
                if free > table.len() {
                    return Err("invalid code");
                }
                table[prefix] = EXCEPTIONAL
                    | SUBTABLE
                    | ((start as u32) << 16)
                    | ((bits as u32) << 8)
                    | table_bits;
            }
            let rest = len as u32 - table_bits;
            let entry = results[symbol] + (rest << 8) + rest;
            for slot in table[start..start + (1 << bits)]
                .iter_mut()
                .skip(reversed >> table_bits)
                .step_by(1_usize << rest)
            {
                *slot = entry;
            }
        }
        code <<= 1;
    }
    Ok(())
}

// A fused entry describes up to three literals and then a match, or no match
// as one of length and distance zero, without `MATCH`. Bits 0..6 hold all the bits to take
// from the bit buffer and bits 8..14 those before the distance's extra bits;
// bits 14..29 the base distance, 29..38 the length, 38..40 the number of
// literals, and 40..64 the literals. A step that does not fit in the index,
// or is not all literals and lengths, is marked as unfused and decoded with
// the two separate tables.
const UNFUSED: u64 = 1 << 7;
/// Set if there is a match.
const MATCH: u64 = 1 << 6;
const FUSED_USED: u32 = 8;
const FUSED_DISTANCE: u32 = 14;
const FUSED_LENGTH: u32 = 29;
const FUSED_COUNT: u32 = 38;
const FUSED_LITERALS: u32 = 40;

/// Combine the two tables of a block into the fused one. Returns whether
/// enough entries contain a match to use the branchless match-first loop.
fn fuse(fused: &mut [u64; FUSED], litlen: &[u32], offsets: &[u32]) -> bool {
    const _: () = assert!(LITLEN_BITS <= FUSED_BITS && OFFSET_BITS <= FUSED_BITS);
    // Taking `used` more bits before the distance adds this many times `used`.
    const TAKE: u64 = 1 | (1 << FUSED_USED);
    const REST: u64 = (1 << FUSED_COUNT) - 1;
    let litlen = &litlen[..1 << LITLEN_BITS];
    // Distances as parts of an entry. One that cannot be fused takes more bits
    // than there are.
    const NEVER: u64 = 63 << FUSED_USED;
    let mut distances = [NEVER; 1 << OFFSET_BITS];
    for (part, &entry) in distances.iter_mut().zip(offsets) {
        if entry & EXCEPTIONAL == 0 {
            *part = MATCH
                | u64::from(entry & 0xff)
                | (u64::from((entry >> 8) & 0xf) << FUSED_USED)
                | (u64::from(entry >> 16) << FUSED_DISTANCE);
        }
    }
    let mut matches = 0usize;
    let litlen_mask = (1 << LITLEN_BITS) - 1;
    let offset_mask = (1 << OFFSET_BITS) - 1;
    let half = 1 << LITLEN_BITS;
    // Pass 1: fill the lower half (`0..2048`), which is all that any
    // `index >> used` lookup can ever reference (since `used >= 1`).
    for index in 0..half {
        // SAFETY: `index < half == litlen.len()` and `index >> used < FUSED`.
        let entry = unsafe { *litlen.get_unchecked(index) };
        let value = if entry & LITERAL != 0 {
            let used = entry & 0xff;
            let rest = unsafe { *fused.get_unchecked(index >> used) };
            let literals = (rest >> FUSED_COUNT) & 3;
            let byte = u64::from(entry >> 16) & 0xff;
            let fits = (index != 0)
                & (rest & UNFUSED == 0)
                & ((rest >> FUSED_USED) & 63 <= u64::from(FUSED_BITS - used))
                & (literals < 3);
            let alone = (u64::from(used) * TAKE) | (1 << FUSED_COUNT) | (byte << FUSED_LITERALS);
            let joined = ((rest & REST) + u64::from(used) * TAKE)
                | ((literals + 1) << FUSED_COUNT)
                | ((((rest >> FUSED_LITERALS) << 8) | byte) << FUSED_LITERALS);
            if fits { joined } else { alone }
        } else if entry & EXCEPTIONAL == 0 && entry & 0xff < FUSED_BITS {
            let used = entry & 0xff;
            let extra = (index & ((1 << used) - 1)) >> ((entry >> 8) & 0xf);
            let length = u64::from(entry >> 16) + extra as u64;
            let distance = unsafe { *distances.get_unchecked((index >> used) & offset_mask) };
            let fits = (distance >> FUSED_USED) & 63 <= u64::from(FUSED_BITS - used);
            let joined = distance + u64::from(used) * TAKE + (length << FUSED_LENGTH);
            if fits { joined } else { UNFUSED }
        } else {
            UNFUSED
        };
        unsafe { *fused.get_unchecked_mut(index) = value };
        matches += usize::from(value & MATCH != 0);
    }
    // Pass 2: if `FUSED > 2048` (Apple `FUSED_BITS = 12`), fill `2048..4096`.
    // Every `index >> used` is strictly `< 2048`, so this pass has zero
    // loop-carried dependencies.
    for index in half..FUSED {
        let entry = unsafe { *litlen.get_unchecked(index & litlen_mask) };
        let value = if entry & LITERAL != 0 {
            let used = entry & 0xff;
            let rest = unsafe { *fused.get_unchecked(index >> used) };
            let literals = (rest >> FUSED_COUNT) & 3;
            let byte = u64::from(entry >> 16) & 0xff;
            let fits = (rest & UNFUSED == 0)
                & ((rest >> FUSED_USED) & 63 <= u64::from(FUSED_BITS - used))
                & (literals < 3);
            let alone = (u64::from(used) * TAKE) | (1 << FUSED_COUNT) | (byte << FUSED_LITERALS);
            let joined = ((rest & REST) + u64::from(used) * TAKE)
                | ((literals + 1) << FUSED_COUNT)
                | ((((rest >> FUSED_LITERALS) << 8) | byte) << FUSED_LITERALS);
            if fits { joined } else { alone }
        } else if entry & EXCEPTIONAL == 0 && entry & 0xff < FUSED_BITS {
            let used = entry & 0xff;
            let extra = (index & ((1 << used) - 1)) >> ((entry >> 8) & 0xf);
            let length = u64::from(entry >> 16) + extra as u64;
            let distance = unsafe { *distances.get_unchecked((index >> used) & offset_mask) };
            let fits = (distance >> FUSED_USED) & 63 <= u64::from(FUSED_BITS - used);
            let joined = distance + u64::from(used) * TAKE + (length << FUSED_LENGTH);
            if fits { joined } else { UNFUSED }
        } else {
            UNFUSED
        };
        unsafe { *fused.get_unchecked_mut(index) = value };
        matches += usize::from(value & MATCH != 0);
    }
    matches * 5 >= FUSED
}

/// What a decoder writes: bytes, or (see the module documentation) 16-bit
/// words.
pub(crate) trait Unit: Copy + Default + 'static {
    /// The bytes these units are, if they are bytes, to compute a checksum of.
    fn bytes(units: &[Self]) -> &[u8];

    fn literal(byte: u8) -> Self;

    /// Write four literals, the first in the low byte.
    ///
    /// # Safety
    /// Four units at `target` must be writable.
    unsafe fn write_literals(target: *mut Self, literals: u32);

    /// Copy `length` units to `target` from `distance` before it, where a
    /// distance smaller than the length repeats them. Writes at least 32
    /// units, and up to 31 beyond the length. A distance of zero copies
    /// nothing useful but is otherwise fine.
    ///
    /// # Safety
    /// `length + 32` units at `target` must be writable, and the `distance`
    /// before it, and the 16 before it, part of the same allocation.
    unsafe fn copy_match(
        simd: impl Simd,
        target: *mut Self,
        distance: usize,
        length: usize,
    );
}

/// Vectors of 16 bytes, for copying matches: an unaligned load and store and
/// a byte shuffle, where the target has one.
#[cfg(target_arch = "aarch64")]
mod vector {
    use super::Simd;
    use core::arch::aarch64::*;
    #[inline(always)]
    pub(super) const fn shuffles<S: Simd>() -> bool {
        true
    }
    pub(super) type Vector = uint8x16_t;
    #[inline(always)]
    pub(super) unsafe fn load(from: *const u8) -> Vector {
        // SAFETY: guaranteed by the caller.
        unsafe { vld1q_u8(from) }
    }
    #[inline(always)]
    pub(super) unsafe fn store(to: *mut u8, vector: Vector) {
        // SAFETY: guaranteed by the caller.
        unsafe { vst1q_u8(to, vector) }
    }
    #[inline(always)]
    pub(super) unsafe fn shuffle<S: Simd>(vector: Vector, indices: *const u8) -> Vector {
        // SAFETY: guaranteed by the caller; NEON is part of the baseline.
        unsafe { vqtbl1q_u8(vector, vld1q_u8(indices)) }
    }
}

#[cfg(target_arch = "x86_64")]
mod vector {
    use super::Simd;
    use core::arch::x86_64::*;
    #[inline(always)]
    pub(super) const fn shuffles<S: Simd>() -> bool {
        S::AVX2 || cfg!(target_feature = "ssse3")
    }
    pub(super) type Vector = __m128i;
    #[inline(always)]
    pub(super) unsafe fn load(from: *const u8) -> Vector {
        // SAFETY: guaranteed by the caller; SSE2 is part of the baseline.
        unsafe { _mm_loadu_si128(from.cast()) }
    }
    #[inline(always)]
    pub(super) unsafe fn store(to: *mut u8, vector: Vector) {
        // SAFETY: guaranteed by the caller.
        unsafe { _mm_storeu_si128(to.cast(), vector) }
    }
    #[inline(always)]
    pub(super) unsafe fn shuffle<S: Simd>(vector: Vector, indices: *const u8) -> Vector {
        if !shuffles::<S>() {
            return vector;
        }
        // SAFETY: guaranteed by the caller, and there is SSSE3.
        unsafe { _mm_shuffle_epi8(vector, _mm_loadu_si128(indices.cast())) }
    }
}

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
mod vector {
    use super::Simd;
    #[inline(always)]
    pub(super) const fn shuffles<S: Simd>() -> bool {
        false
    }
    pub(super) type Vector = [u8; 16];
    #[inline(always)]
    pub(super) unsafe fn load(from: *const u8) -> Vector {
        // SAFETY: guaranteed by the caller.
        unsafe { from.cast::<Vector>().read_unaligned() }
    }
    #[inline(always)]
    pub(super) unsafe fn store(to: *mut u8, vector: Vector) {
        // SAFETY: guaranteed by the caller.
        unsafe { to.cast::<Vector>().write_unaligned(vector) }
    }
    #[inline(always)]
    pub(super) unsafe fn shuffle<S: Simd>(vector: Vector, _: *const u8) -> Vector {
        vector
    }
}

/// Byte indices that repeat the first `distance` bytes of a vector, or leave
/// it as it is (for zero, and 16 for anything longer).
static REPEATS: [[u8; 16]; 17] = {
    let mut indices = [[0; 16]; 17];
    let mut distance = 0;
    while distance <= 16 {
        let mut index = 0;
        while index < 16 {
            indices[distance][index] = if distance == 0 {
                index
            } else {
                index % distance
            } as u8;
            index += 1;
        }
        distance += 1;
    }
    indices
};

/// The smallest multiple of a distance that is at least 16: how far back to
/// copy a whole vector from once the first one has been written.
static STRIDES: [u8; 17] = {
    let mut strides = [0; 17];
    let mut distance = 1;
    while distance <= 16 {
        strides[distance] = 16_usize.next_multiple_of(distance) as u8;
        distance += 1;
    }
    strides
};

/// Slow path for overlapping short-distance copies (`1 <= distance < 16` bytes).
#[cold]
#[inline(never)]
unsafe fn copy_bytes_short<S: Simd>(
    _simd: S,
    target: *mut u8,
    distance: usize,
    length: usize,
) {
    // SAFETY: guaranteed by the caller (`1 <= distance < 16`).
    unsafe {
        let first = if vector::shuffles::<S>() {
            let first = vector::load(target.sub(distance));
            vector::shuffle::<S>(first, REPEATS.get_unchecked(distance).as_ptr())
        } else {
            let mut bytes = [0; 16];
            for (byte, &index) in bytes.iter_mut().zip(REPEATS.get_unchecked(distance)) {
                *byte = *target.sub(distance).add(usize::from(index));
            }
            vector::load(bytes.as_ptr())
        };
        vector::store(target, first);
        let stride = usize::from(*STRIDES.get_unchecked(distance));
        let mut done = 16;
        while done < length {
            let next = vector::load(target.add(done).sub(stride));
            vector::store(target.add(done), next);
            done += 16;
        }
    }
}

/// [`Unit::copy_match`] in bytes for `u8`: fast path for non-overlapping or
/// zero-length copies (`distance == 0 || distance >= 16`), which cover >97% of
/// matches and 100% of literal-only fused steps.
#[inline(always)]
unsafe fn copy_bytes_u8<S: Simd>(
    simd: S,
    target: *mut u8,
    distance: usize,
    length: usize,
) {
    // SAFETY: `length + 32` bytes (and 64 bytes when `length == 0`, within SLACK)
    // at `target` are writable, and `distance` before `target` is in bounds.
    unsafe {
        if distance.wrapping_sub(1) >= 15 {
            // For distance == 0 (length == 0), read 32 bytes ahead (in SLACK)
            // so the dummy load never stalls on store-to-load forwarding from
            // the literals just written at `target - count`.
            let src = if distance == 0 {
                target.add(32)
            } else {
                target.sub(distance)
            };
            vector::store(target, vector::load(src));
            if length > 16 {
                let mut done = 16;
                while done < length {
                    vector::store(target.add(done), vector::load(src.add(done)));
                    done += 16;
                }
            }
        } else {
            copy_bytes_short(simd, target, distance, length);
        }
    }
}

/// [`Unit::copy_match`] in bytes for `u16`: copies 32 bytes (16 units) in two
/// non-overlapping vector loads/stores whenever `distance == 0 || distance >= 16`.
#[inline(always)]
unsafe fn copy_bytes_u16<S: Simd>(
    simd: S,
    target: *mut u8,
    distance_units: usize,
    length_units: usize,
) {
    let distance = 2 * distance_units;
    let length = 2 * length_units;
    // SAFETY: `length + 64` bytes (and 96 bytes when `length == 0`, within SLACK)
    // at `target` are writable, and `distance` before `target` is in bounds.
    unsafe {
        if distance_units.wrapping_sub(1) >= 15 {
            let src = if distance == 0 {
                target.add(64)
            } else {
                target.sub(distance)
            };
            let v0 = vector::load(src);
            let v1 = vector::load(src.add(16));
            vector::store(target, v0);
            vector::store(target.add(16), v1);
            if length > 32 {
                let mut done = 32;
                while done < length {
                    vector::store(target.add(done), vector::load(src.add(done)));
                    done += 16;
                }
            }
        } else if distance >= 16 {
            // 8 <= distance_units <= 15: first 16 bytes don't overlap, second may.
            let src = target.sub(distance);
            vector::store(target, vector::load(src));
            let mut done = 16;
            while done < length {
                vector::store(target.add(done), vector::load(target.add(done).sub(distance)));
                done += 16;
            }
        } else {
            copy_bytes_short(simd, target, distance, length);
        }
    }
}

impl Unit for u8 {
    fn bytes(units: &[Self]) -> &[u8] {
        units
    }

    #[inline(always)]
    fn literal(byte: u8) -> Self {
        byte
    }

    #[inline(always)]
    unsafe fn write_literals(target: *mut Self, literals: u32) {
        // SAFETY: guaranteed by the caller.
        unsafe { target.cast::<u32>().write_unaligned(literals.to_le()) }
    }

    #[inline(always)]
    unsafe fn copy_match(simd: impl Simd, target: *mut Self, distance: usize, length: usize) {
        // SAFETY: guaranteed by the caller.
        unsafe { copy_bytes_u8(simd, target, distance, length) }
    }
}

impl Unit for u16 {
    fn bytes(_: &[Self]) -> &[u8] {
        unreachable!("checksums are computed of bytes")
    }

    #[inline(always)]
    fn literal(byte: u8) -> Self {
        u16::from(byte)
    }

    #[inline(always)]
    unsafe fn write_literals(target: *mut Self, literals: u32) {
        let spread = u64::from(literals);
        let spread = (spread | (spread << 16)) & 0x0000_ffff_0000_ffff;
        let spread = (spread | (spread << 8)) & 0x00ff_00ff_00ff_00ff;
        // SAFETY: guaranteed by the caller.
        unsafe { target.cast::<u64>().write_unaligned(spread.to_le()) }
    }

    #[inline(always)]
    unsafe fn copy_match(simd: impl Simd, target: *mut Self, distance: usize, length: usize) {
        // SAFETY: guaranteed by the caller.
        unsafe { copy_bytes_u16(simd, target.cast(), distance, length) }
    }
}

pub(crate) const BAD_CHECKSUM: &str = "corrupt gzip stream does not have a matching checksum";
pub(crate) const BAD_DISTANCE: &str = "invalid distance too far back";

/// The length of the gzip member header at the start of `bytes`, or `None`
/// if more bytes are needed to tell.
fn header_length(bytes: &[u8]) -> io::Result<Option<usize>> {
    const BAD: &str = "invalid gzip header";
    if !bytes.starts_with(&[0x1f, 0x8b, 8][..bytes.len().min(3)]) {
        return Err(invalid(BAD));
    }
    if bytes.len() < 10 {
        return Ok(None);
    }
    let flags = bytes[3];
    if flags & 0xe0 != 0 {
        return Err(invalid(BAD));
    }
    let mut at = 10;
    // FEXTRA: a length and that many bytes.
    if flags & 4 != 0 {
        let Some(length) = bytes.get(at..at + 2) else {
            return Ok(None);
        };
        at += 2 + usize::from(u16::from_le_bytes([length[0], length[1]]));
    }
    // FNAME and FCOMMENT: zero-terminated strings.
    for flag in [8, 16] {
        if flags & flag != 0 {
            let Some(rest) = bytes.get(at..) else {
                return Ok(None);
            };
            let Some(end) = rest.iter().position(|&byte| byte == 0) else {
                return Ok(None);
            };
            at += end + 1;
        }
    }
    // FHCRC: a checksum of the header, not verified.
    if flags & 2 != 0 {
        at += 2;
    }
    Ok((at <= bytes.len()).then_some(at))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum State {
    /// Before a member's header, or at the end of the input.
    Member,
    /// Before a block's header.
    Block,
    /// In a stored block with this many bytes left.
    Stored(usize),
    /// In a Huffman-coded block whose tables are built.
    Coded,
    /// After a member's last block, before its checksum and length.
    Trailer,
    /// After the last member.
    End,
}

/// What stopped decoding.
pub(crate) enum Step {
    /// The chunk is full.
    Full,
    /// A block begins at or after the position to stop at.
    Stop,
    /// Nothing more can be decoded from the buffered input.
    NeedInput,
    /// The input has ended after a complete member.
    End,
}

/// The end of a member whose checksum was not verified: where its output
/// ends, and what its trailer says.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Member {
    pub(crate) end: usize,
    pub(crate) checksum: u32,
    pub(crate) length: u32,
}

/// How a run of the fast loop ended.
enum Fast {
    /// Too little input is buffered, or the chunk is full.
    Pause,
    EndOfBlock,
}

/// A decoder of one or more concatenated gzip members read from `R`.
pub(crate) struct GzDecoder<R, T = u8> {
    reader: R,
    /// Buffered input: `filled` bytes, then at least `PADDING` zeros.
    input: Vec<u8>,
    /// The next input byte to load into the bit buffer.
    position: usize,
    filled: usize,
    /// The reader has reported its end.
    ended: bool,
    /// Input bits, the next one in bit zero. Bits above `count` are zero or
    /// equal the input bits that follow.
    bits: u64,
    count: u32,
    state: State,
    /// The current block is the member's last.
    last_block: bool,
    litlen: Vec<u32>,
    offsets: Vec<u32>,
    fused: Box<[u64; FUSED]>,
    /// Whether the current block has enough matches to skip the literal-only branch.
    match_heavy: bool,
    /// The end of the previous chunk: `history` bytes at the end.
    window: Vec<T>,
    history: usize,
    /// In the current chunk: the earliest byte a match may copy, and the
    /// first byte not yet included in the member's checksum.
    floor: usize,
    checked: usize,
    checksum: crc32fast::Hasher,
    /// The member's decoded length, modulo 2^32.
    length: u32,
    /// Where in the compressed input, in bytes, the buffered part starts.
    base: u64,
    /// Stop before a block that starts at this bit of the input or later.
    stop: u64,
    /// Do not verify checksums, but note where members ended.
    noting: bool,
    members: Vec<Member>,
}

impl<R: Read, T: Unit> GzDecoder<R, T> {
    pub(crate) fn new(reader: R) -> Self {
        Self {
            reader,
            input: vec![0; INPUT + PADDING],
            position: 0,
            filled: 0,
            ended: false,
            bits: 0,
            count: 0,
            state: State::Member,
            last_block: false,
            litlen: vec![0; LITLEN_ENOUGH],
            offsets: vec![0; OFFSET_ENOUGH],
            fused: Box::new([0; FUSED]),
            match_heavy: false,
            window: vec![T::default(); WINDOW],
            history: 0,
            floor: WINDOW,
            checked: WINDOW,
            checksum: crc32fast::Hasher::new(),
            length: 0,
            base: 0,
            stop: u64::MAX,
            noting: false,
            members: Vec::new(),
        }
    }

    /// The reader, which is replaced by an empty one.
    pub(crate) fn take_reader(&mut self) -> R
    where
        R: Default,
    {
        std::mem::take(&mut self.reader)
    }

    /// Start decoding `reader` as a new decoder would, but keep the
    /// allocations of earlier use.
    pub(crate) fn reset(&mut self, reader: R) {
        self.reader = reader;
        (self.position, self.filled, self.ended) = (0, 0, false);
        (self.bits, self.count) = (0, 0);
        self.state = State::Member;
        self.last_block = false;
        (self.floor, self.checked, self.history) = (WINDOW, WINDOW, 0);
        self.checksum = crc32fast::Hasher::new();
        (self.length, self.base, self.stop) = (0, 0, u64::MAX);
        self.noting = false;
        self.members.clear();
    }

    /// Start decoding `reader`, which supplies the input from the byte that
    /// holds bit `bit`. If that is not zero, a block starts there, of a
    /// member some way in, so that its checksum cannot be verified: the caller
    /// is to look at [`Self::members`]. Keeps the allocations of earlier use.
    pub(crate) fn restart(&mut self, reader: R, bit: u64) -> io::Result<()> {
        self.reader = reader;
        self.base = bit / 8;
        (self.position, self.filled, self.ended) = (0, 0, false);
        (self.bits, self.count) = (0, 0);
        (self.floor, self.checked, self.history) = (0, 0, 0);
        self.stop = u64::MAX;
        self.noting = true;
        self.members.clear();
        self.state = State::Member;
        if bit > 0 {
            self.fill()?;
            self.refill();
            self.take((bit % 8) as u32);
            if self.overread() {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            self.state = State::Block;
        }
        Ok(())
    }

    /// Stop, with [`Step::Stop`], before the first block that starts at `bit`
    /// or later.
    pub(crate) fn stop_at(&mut self, bit: u64) {
        self.stop = bit;
    }

    /// The earliest unit a match may copy: the start of the current member,
    /// if that is in the chunk.
    pub(crate) fn floor(&self) -> usize {
        self.floor
    }

    /// Let matches copy from `at` on.
    pub(crate) fn set_floor(&mut self, at: usize) {
        self.floor = at;
    }

    /// Members that ended since the decoder was last restarted.
    pub(crate) fn members(&self) -> &[Member] {
        &self.members
    }

    /// Whether the reader has reported its end.
    pub(crate) fn ended(&self) -> bool {
        self.ended
    }

    /// Decode the next bytes of the stream into `chunk[WINDOW..]`, returning
    /// how many: zero only at the end of the stream, and otherwise at least
    /// one and less than `chunk.len() - WINDOW`. The first `WINDOW` bytes of
    /// the chunk are overwritten too.
    ///
    /// Returns as soon as the chunk is full, or with whatever the input read
    /// so far decodes to: it waits for more input only with nothing to
    /// return. Fails on damaged or truncated input.
    pub(crate) fn read_chunk(&mut self, chunk: &mut [T]) -> io::Result<usize> {
        assert!(chunk.len() > WINDOW + SLACK);
        let history = self.history;
        chunk[WINDOW - history..WINDOW].copy_from_slice(&self.window[WINDOW - history..]);
        self.floor = WINDOW - history;
        self.checked = WINDOW;
        let limit = chunk.len() - SLACK;
        let mut out = WINDOW;
        loop {
            match self.advance(chunk, &mut out, limit)? {
                Step::Full | Step::Stop | Step::End => break,
                Step::NeedInput if out > WINDOW => break,
                Step::NeedInput if self.ended => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "unexpected end of gzip stream",
                    ));
                }
                Step::NeedInput => self.fill()?,
            }
        }
        self.check(chunk, out);
        let kept = (out - self.floor).min(WINDOW);
        self.window[WINDOW - kept..].copy_from_slice(&chunk[out - kept..out]);
        self.history = kept;
        Ok(out - WINDOW)
    }

    /// Include the member's bytes decoded so far in its checksum.
    fn check(&mut self, chunk: &[T], out: usize) {
        if !self.noting {
            let bytes = T::bytes(&chunk[self.checked..out]);
            self.checksum.update(bytes);
            self.length = self.length.wrapping_add(bytes.len() as u32);
        }
        self.checked = out;
    }

    /// Read more input, keeping what has not been consumed.
    pub(crate) fn fill(&mut self) -> io::Result<()> {
        self.unload();
        self.input.copy_within(self.position..self.filled, 0);
        self.filled -= self.position;
        self.base += self.position as u64;
        self.position = 0;
        if self.filled + PADDING == self.input.len() {
            // Only a header can fill the buffer without being consumed.
            if self.input.len() >= MAX_INPUT {
                return Err(invalid("gzip header too long"));
            }
            self.input.resize(2 * self.input.len() - PADDING, 0);
        }
        let end = self.input.len() - PADDING;
        let read = loop {
            match self.reader.read(&mut self.input[self.filled..end]) {
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                result => break result?,
            }
        };
        self.ended = read == 0;
        self.filled += read;
        self.input[self.filled..self.filled + PADDING].fill(0);
        Ok(())
    }

    /// Return the whole bytes in the bit buffer to the input, leaving only
    /// the unused bits of a byte that has been started.
    fn unload(&mut self) {
        self.position -= (self.count / 8) as usize;
        self.count %= 8;
        self.bits &= low_bits(self.count);
    }

    /// Load input bytes until the bit buffer holds at least 56 bits.
    #[inline(always)]
    fn refill(&mut self) {
        let word: [u8; 8] = self.input[self.position..self.position + 8]
            .try_into()
            .unwrap();
        self.bits |= u64::from_le_bytes(word) << self.count;
        self.position += ((63 - self.count) >> 3) as usize;
        self.count |= 56;
    }

    #[inline(always)]
    fn take(&mut self, count: u32) -> u64 {
        let value = self.bits & low_bits(count);
        self.bits >>= count;
        self.count -= count;
        value
    }

    /// The next bit of the compressed input.
    pub(crate) fn bit_position(&self) -> u64 {
        (self.base + self.position as u64) * 8 - u64::from(self.count)
    }

    /// Whether more bits have been taken than the input has supplied; the
    /// excess came from the zeros after it.
    #[inline(always)]
    fn overread(&self) -> bool {
        self.position * 8 - self.count as usize > self.filled * 8
    }

    /// Decode as far as the buffered input and the chunk allow.
    pub(crate) fn advance(
        &mut self,
        chunk: &mut [T],
        out: &mut usize,
        limit: usize,
    ) -> io::Result<Step> {
        loop {
            if let Some(step) = self.advance_once(chunk, out, limit)? {
                return Ok(step);
            }
        }
    }

    /// Decode the next part of a member, such as a header or what is buffered
    /// of a block, or say why not.
    fn advance_once(
        &mut self,
        chunk: &mut [T],
        out: &mut usize,
        limit: usize,
    ) -> io::Result<Option<Step>> {
        match self.state {
            State::End => return Ok(Some(Step::End)),
            State::Member => {
                let buffered = &self.input[self.position..self.filled];
                if buffered.is_empty() && self.ended {
                    self.state = State::End;
                    return Ok(Some(Step::End));
                }
                let Some(length) = header_length(buffered)? else {
                    return Ok(Some(Step::NeedInput));
                };
                self.position += length;
                self.checksum = crc32fast::Hasher::new();
                self.length = 0;
                // A member cannot refer to the one before it.
                self.floor = *out;
                self.checked = *out;
                self.state = State::Block;
            }
            State::Block => {
                if self.bit_position() >= self.stop {
                    return Ok(Some(Step::Stop));
                }
                let saved = (self.bits, self.count, self.position);
                let result = self.block_header();
                if self.overread() {
                    (self.bits, self.count, self.position) = saved;
                    self.state = State::Block;
                    return Ok(Some(Step::NeedInput));
                }
                result.map_err(invalid)?;
            }
            State::Stored(left) => {
                if *out >= limit {
                    return Ok(Some(Step::Full));
                }
                let length = left.min(self.filled - self.position).min(limit - *out);
                let bytes = &self.input[self.position..self.position + length];
                for (unit, &byte) in chunk[*out..*out + length].iter_mut().zip(bytes) {
                    *unit = T::literal(byte);
                }
                self.position += length;
                *out += length;
                if length == left {
                    self.state = self.after_block();
                } else {
                    self.state = State::Stored(left - length);
                    if *out < limit {
                        return Ok(Some(Step::NeedInput));
                    }
                }
            }
            State::Coded => {
                if *out >= limit {
                    return Ok(Some(Step::Full));
                }
                if self.is_fast(*out, limit) {
                    if let Fast::EndOfBlock =
                        self.coded_fast(chunk, out, limit).map_err(invalid)?
                    {
                        self.state = self.after_block();
                    }
                } else if let Some(step) = self.coded_careful(chunk, out, limit)? {
                    return Ok(Some(step));
                }
            }
            State::Trailer => {
                // The rest of the last byte is padding.
                self.position -= (self.count / 8) as usize;
                (self.bits, self.count) = (0, 0);
                let Some(trailer) =
                    self.input[..self.filled].get(self.position..self.position + 8)
                else {
                    return Ok(Some(Step::NeedInput));
                };
                let checksum = u32::from_le_bytes(trailer[..4].try_into().unwrap());
                let length = u32::from_le_bytes(trailer[4..].try_into().unwrap());
                self.position += 8;
                if self.noting {
                    self.members.push(Member {
                        end: *out,
                        checksum,
                        length,
                    });
                } else {
                    self.check(chunk, *out);
                    if std::mem::take(&mut self.checksum).finalize() != checksum
                        || self.length != length
                    {
                        return Err(invalid(BAD_CHECKSUM));
                    }
                }
                self.floor = *out;
                self.state = State::Member;
            }
        }
        Ok(None)
    }

    fn after_block(&self) -> State {
        if self.last_block {
            State::Trailer
        } else {
            State::Block
        }
    }

    /// Read a block header and prepare to decode the block. The caller
    /// checks for an overread, which makes any result meaningless.
    fn block_header(&mut self) -> Result<(), &'static str> {
        self.refill();
        self.last_block = self.take(1) != 0;
        match self.take(2) {
            0 => {
                // Stored: the rest of the byte is skipped, then come the
                // length and its complement.
                self.take(self.count % 8);
                self.refill();
                let length = self.take(16) as u16;
                if length != !(self.take(16) as u16) {
                    return Err("invalid stored block lengths");
                }
                // The bytes themselves are copied from the input buffer.
                self.position -= (self.count / 8) as usize;
                (self.bits, self.count) = (0, 0);
                self.state = State::Stored(usize::from(length));
            }
            1 => {
                let mut lens = [8_u8; 288 + 32];
                lens[144..256].fill(9);
                lens[256..280].fill(7);
                lens[288..].fill(5);
                self.build(&lens, 288, 32)?;
            }
            2 => {
                let literals = self.take(5) as usize + 257;
                let offsets = self.take(5) as usize + 1;
                let precodes = self.take(4) as usize + 4;
                if literals > 286 || offsets > 30 {
                    return Err("too many length or distance symbols");
                }
                let mut lens = [0_u8; 19];
                for &symbol in &PRECODE_ORDER[..precodes] {
                    self.refill();
                    lens[usize::from(symbol)] = self.take(3) as u8;
                }
                let mut precode = [0_u32; PRECODE_ENOUGH];
                build_table(
                    &mut precode,
                    &lens,
                    &PRECODE_RESULTS,
                    PRECODE_BITS,
                    7,
                    false,
                )
                .map_err(|_| "invalid code lengths set")?;
                let mut lens = [0_u8; 288 + 32];
                let mut index = 0;
                while index < literals + offsets {
                    self.refill();
                    let entry = precode[(self.bits & low_bits(PRECODE_BITS)) as usize];
                    if entry & EXCEPTIONAL != 0 {
                        return Err("invalid code lengths set");
                    }
                    self.take(entry & 0xff);
                    let symbol = (entry >> 16) as u8;
                    let (value, repeat) = match symbol {
                        0..=15 => (symbol, 1),
                        16 if index == 0 => return Err("invalid bit length repeat"),
                        16 => (lens[index - 1], 3 + self.take(2) as usize),
                        17 => (0, 3 + self.take(3) as usize),
                        _ => (0, 11 + self.take(7) as usize),
                    };
                    if index + repeat > literals + offsets {
                        return Err("invalid bit length repeat");
                    }
                    lens[index..index + repeat].fill(value);
                    index += repeat;
                }
                if lens[256] == 0 {
                    return Err("invalid code -- missing end-of-block");
                }
                self.build(&lens, literals, offsets)?;
            }
            _ => return Err("invalid block type"),
        }
        Ok(())
    }

    /// Build both decode tables from the codeword lengths of a block.
    fn build(&mut self, lens: &[u8], literals: usize, offsets: usize) -> Result<(), &'static str> {
        build_table(
            &mut self.litlen,
            &lens[..literals],
            &LITLEN_RESULTS,
            LITLEN_BITS,
            15,
            true,
        )
        .map_err(|_| "invalid literal/lengths set")?;
        build_table(
            &mut self.offsets,
            &lens[literals..literals + offsets],
            &OFFSET_RESULTS,
            OFFSET_BITS,
            15,
            true,
        )
        .map_err(|_| "invalid distances set")?;
        self.match_heavy = fuse(&mut self.fused, &self.litlen, &self.offsets);
        self.state = State::Coded;
        Ok(())
    }

    /// Decode symbols one at a time, undoing a symbol that used bits beyond
    /// the buffered input. Returns `None` at the end of the block.
    fn coded_careful(
        &mut self,
        chunk: &mut [T],
        out: &mut usize,
        limit: usize,
    ) -> io::Result<Option<Step>> {
        while *out < limit {
            let saved = (self.bits, self.count, self.position);
            let symbol = self.symbol();
            if self.overread() {
                (self.bits, self.count, self.position) = saved;
                return Ok(Some(Step::NeedInput));
            }
            match symbol.map_err(invalid)? {
                Symbol::Literal(byte) => {
                    chunk[*out] = T::literal(byte);
                    *out += 1;
                }
                Symbol::EndOfBlock => {
                    self.state = self.after_block();
                    return Ok(None);
                }
                Symbol::Match { length, distance } => {
                    if distance > *out - self.floor {
                        return Err(invalid(BAD_DISTANCE));
                    }
                    for at in *out..*out + length {
                        chunk[at] = chunk[at - distance];
                    }
                    *out += length;
                }
            }
        }
        Ok(Some(Step::Full))
    }

    /// Decode one literal, match or end of block. The caller checks for an
    /// overread, which makes any result meaningless.
    fn symbol(&mut self) -> Result<Symbol, &'static str> {
        self.refill();
        let mut entry = self.litlen[(self.bits & low_bits(LITLEN_BITS)) as usize];
        if entry & (EXCEPTIONAL | SUBTABLE) == EXCEPTIONAL | SUBTABLE {
            self.take(entry & 0xff);
            let index = self.bits & low_bits((entry >> 8) & 0xf);
            entry = self.litlen[(entry >> 16) as usize + index as usize];
        }
        let extra = self.take(entry & 0xff) >> ((entry >> 8) & 0xf);
        if entry & LITERAL != 0 {
            return Ok(Symbol::Literal((entry >> 16) as u8));
        }
        if entry & EXCEPTIONAL != 0 {
            return if entry & END_OF_BLOCK != 0 {
                Ok(Symbol::EndOfBlock)
            } else {
                Err("invalid literal/length code")
            };
        }
        let length = (entry >> 16) as usize + extra as usize;
        self.refill();
        let mut entry = self.offsets[(self.bits & low_bits(OFFSET_BITS)) as usize];
        if entry & (EXCEPTIONAL | SUBTABLE) == EXCEPTIONAL | SUBTABLE {
            self.take(entry & 0xff);
            let index = self.bits & low_bits((entry >> 8) & 0xf);
            entry = self.offsets[(entry >> 16) as usize + index as usize];
        }
        let extra = self.take(entry & 0xff) >> ((entry >> 8) & 0xf);
        if entry & EXCEPTIONAL != 0 {
            return Err("invalid distance code");
        }
        Ok(Symbol::Match {
            length,
            distance: (entry >> 16) as usize + extra as usize,
        })
    }

    /// Decode symbols while at least `FAST_INPUT` bytes are buffered and the
    /// chunk has room, without checking either again within an iteration.
    #[inline(never)]
    fn coded_fast(
        &mut self,
        chunk: &mut [T],
        out: &mut usize,
        limit: usize,
    ) -> Result<Fast, &'static str> {
        let mut lane = Lane::new(self, chunk, *out, limit);
        let result = if self.match_heavy {
            vectorized!(simd => loop {
                // SAFETY: the decoder's buffers and the chunk are not used meanwhile.
                if let Some(end) = unsafe { lane.iteration::<true>(simd) } {
                    break end;
                }
            })
        } else {
            vectorized!(simd => loop {
                // SAFETY: the decoder's buffers and the chunk are not used meanwhile.
                if let Some(end) = unsafe { lane.iteration::<false>(simd) } {
                    break end;
                }
            })
        };
        lane.leave(self, out);
        result
    }

    /// Whether [`Self::coded_fast`] may be called.
    fn is_fast(&self, out: usize, limit: usize) -> bool {
        self.state == State::Coded
            && out < limit
            && self.filled - self.position.min(self.filled) >= FAST_INPUT
    }
}

/// Decode as [`GzDecoder::advance`] does, but two streams at once, each into a
/// chunk of its own, until one of them stops: which, and why.
///
/// A step of the fast loop mostly waits for a table load that the one before
/// gave the index of, while the processor could do several times as much. The
/// steps of two streams do not wait for each other.
pub(crate) fn advance_two<R: Read, T: Unit>(
    decoders: [&mut GzDecoder<R, T>; 2],
    chunks: [&mut [T]; 2],
    outs: [&mut usize; 2],
    limits: [usize; 2],
) -> io::Result<(usize, Step)> {
    let [first, second] = decoders;
    let [first_chunk, second_chunk] = chunks;
    let [first_out, second_out] = outs;
    loop {
        // Whatever is not in the fast loop is done one after the other.
        while !first.is_fast(*first_out, limits[0]) {
            if let Some(step) = first.advance_once(first_chunk, first_out, limits[0])? {
                return Ok((0, step));
            }
        }
        while !second.is_fast(*second_out, limits[1]) {
            if let Some(step) = second.advance_once(second_chunk, second_out, limits[1])? {
                return Ok((1, step));
            }
        }
        let match_heavy = first.match_heavy && second.match_heavy;
        let mut one = Lane::new(first, first_chunk, *first_out, limits[0]);
        let mut two = Lane::new(second, second_chunk, *second_out, limits[1]);
        let (ended, result) = if match_heavy {
            vectorized!(simd => loop {
                // SAFETY: the decoders' buffers and the chunks are not used
                // meanwhile.
                unsafe {
                    if let Some(end) = one.iteration::<true>(simd) {
                        break (0, end);
                    }
                    if let Some(end) = two.iteration::<true>(simd) {
                        break (1, end);
                    }
                }
            })
        } else {
            vectorized!(simd => loop {
                // SAFETY: the decoders' buffers and the chunks are not used
                // meanwhile.
                unsafe {
                    if let Some(end) = one.iteration::<false>(simd) {
                        break (0, end);
                    }
                    if let Some(end) = two.iteration::<false>(simd) {
                        break (1, end);
                    }
                }
            })
        };
        if let Fast::EndOfBlock = result.map_err(invalid)? {
            let ended = if ended == 0 { &mut *first } else { &mut *second };
            ended.state = ended.after_block();
        }
        one.leave(first, first_out);
        two.leave(second, second_out);
    }
}

/// The state of a decoder in the fast loop, so that it is in registers.
struct Lane<T> {
    bits: u64,
    count: u32,
    position: usize,
    at: usize,
    /// The last position at which an iteration may start.
    last: usize,
    limit: usize,
    floor: usize,
    input: *const u8,
    base: *mut T,
    litlen: *const u32,
    offsets: *const u32,
    fused: *const u64,
}

impl<T: Unit> Lane<T> {
    fn new<R: Read>(
        decoder: &GzDecoder<R, T>,
        chunk: &mut [T],
        out: usize,
        limit: usize,
    ) -> Self {
        assert!(decoder.is_fast(out, limit) && limit + SLACK <= chunk.len());
        Self {
            bits: decoder.bits,
            count: decoder.count,
            position: decoder.position,
            at: out,
            last: decoder.filled - FAST_INPUT,
            limit,
            floor: decoder.floor,
            input: decoder.input.as_ptr(),
            base: chunk.as_mut_ptr(),
            litlen: decoder.litlen.as_ptr(),
            offsets: decoder.offsets.as_ptr(),
            fused: decoder.fused.as_ptr().cast(),
        }
    }

    fn leave<R>(self, decoder: &mut GzDecoder<R, T>, out: &mut usize) {
        (decoder.bits, decoder.count) = (self.bits, self.count);
        (decoder.position, *out) = (self.position, self.at);
    }

    /// Decode a few symbols, unless there is too little input or room, or the
    /// block ends.
    ///
    /// # Safety
    /// The buffers of the decoder and the chunk are still where they were, and
    /// nothing else uses them.
    #[inline(always)]
    unsafe fn iteration<const MATCH_HEAVY: bool>(
        &mut self,
        simd: impl Simd,
    ) -> Option<Result<Fast, &'static str>> {
        // SAFETY (for all of the below): `position <= last` at the start of
        // an iteration, and an iteration refills at most twice, moving
        // `position` by at most 7 bytes each time; every 8-byte read is
        // therefore inside the buffered input. `at < limit` at the start of
        // an iteration, which takes at most four steps: each writes at most
        // three literals, and the last a match of at most 258 units, and up
        // to 31 units beyond either, all within the `SLACK` units that follow
        // `limit`. A match is copied only from `floor` or later, which is
        // inside the chunk. Table indices are bounded by the sizes checked
        // when the tables were built: a complete code fills its root table
        // and every subtable it points to.
        macro_rules! refill {
            () => {
                let word = unsafe { self.input.add(self.position).cast::<u64>().read_unaligned() };
                self.bits |= u64::from_le(word) << self.count;
                self.position += ((63 - self.count) >> 3) as usize;
                self.count |= 56;
            };
        }
        macro_rules! take {
            ($entry:expr) => {
                self.bits >>= $entry & 0xff;
                self.count -= $entry & 0xff;
            };
        }
        macro_rules! lookup {
            () => {
                unsafe { *self.fused.add((self.bits & low_bits(FUSED_BITS)) as usize) }
            };
        }
        if self.position > self.last || self.at >= self.limit {
            return Some(Ok(Fast::Pause));
        }
        refill!();
        let mut entry = lookup!();
        macro_rules! step {
            () => {
                let literals = (entry >> FUSED_LITERALS) as u32;
                unsafe { T::write_literals(self.base.add(self.at), literals) };
                self.at += ((entry >> FUSED_COUNT) & 3) as usize;
                let all = (entry & 63) as u32;
                let extra = (self.bits & low_bits(all)) >> ((entry >> FUSED_USED) & 63);
                self.bits >>= all;
                self.count -= all;
                let distance = ((entry >> FUSED_DISTANCE) & 0x7fff) as usize + extra as usize;
                let length = ((entry >> FUSED_LENGTH) & 0x1ff) as usize;
                if distance > self.at - self.floor {
                    return Some(Err(BAD_DISTANCE));
                }
                unsafe { T::copy_match(simd, self.base.add(self.at), distance, length) };
                self.at += length;
            };
        }
        // Only literals: at most FUSED_BITS bits, so a refill serves four.
        macro_rules! literals {
            () => {
                let literals = (entry >> FUSED_LITERALS) as u32;
                unsafe { T::write_literals(self.base.add(self.at), literals) };
                self.at += ((entry >> FUSED_COUNT) & 3) as usize;
                let all = (entry & 63) as u32;
                self.bits >>= all;
                self.count -= all;
            };
        }
        if MATCH_HEAVY {
            // Two fused steps per refill: after `refill!()`, `count >= 56`
            // bits, and a fused step uses at most `FUSED_BITS + 13 <= 25`
            // bits, leaving at least 31 bits for a second fused step without
            // putting `position -> load(input)` on every step's critical path.
            if entry & UNFUSED == 0 {
                step!();
                entry = lookup!();
                if entry & UNFUSED == 0 {
                    step!();
                    return None;
                }
                refill!();
            }
        } else {
            if entry & (UNFUSED | MATCH) == 0 {
                literals!();
                entry = lookup!();
                if entry & (UNFUSED | MATCH) == 0 {
                    literals!();
                    entry = lookup!();
                    if entry & (UNFUSED | MATCH) == 0 {
                        literals!();
                        entry = lookup!();
                        if entry & (UNFUSED | MATCH) == 0 {
                            literals!();
                            return None;
                        }
                    }
                }
                refill!();
            }
            // At most 25 bits.
            if entry & UNFUSED == 0 {
                step!();
                return None;
            }
        }
        // One symbol, or a length and its distance, the long way: at
        // most 20 bits for a length and 28 for the distance, of the 56 a
        // refill guarantees.
        let index = (self.bits & low_bits(LITLEN_BITS)) as usize;
        let mut entry = unsafe { *self.litlen.add(index) };
        if entry & (LITERAL | EXCEPTIONAL | SUBTABLE) == EXCEPTIONAL | SUBTABLE {
            take!(entry);
            let index = self.bits & low_bits((entry >> 8) & 0xf);
            entry = unsafe { *self.litlen.add((entry >> 16) as usize + index as usize) };
        }
        let extra = (self.bits & low_bits(entry & 0xff)) >> ((entry >> 8) & 0xf);
        take!(entry);
        if entry & LITERAL != 0 {
            unsafe { *self.base.add(self.at) = T::literal((entry >> 16) as u8) };
            self.at += 1;
            return None;
        }
        if entry & EXCEPTIONAL != 0 {
            return Some(if entry & END_OF_BLOCK != 0 {
                Ok(Fast::EndOfBlock)
            } else {
                Err("invalid literal/length code")
            });
        }
        let length = (entry >> 16) as usize + extra as usize;
        let index = (self.bits & low_bits(OFFSET_BITS)) as usize;
        let mut entry = unsafe { *self.offsets.add(index) };
        if entry & (EXCEPTIONAL | SUBTABLE) == EXCEPTIONAL | SUBTABLE {
            take!(entry);
            let index = self.bits & low_bits((entry >> 8) & 0xf);
            entry = unsafe { *self.offsets.add((entry >> 16) as usize + index as usize) };
        }
        let extra = (self.bits & low_bits(entry & 0xff)) >> ((entry >> 8) & 0xf);
        take!(entry);
        if entry & EXCEPTIONAL != 0 {
            return Some(Err("invalid distance code"));
        }
        let distance = (entry >> 16) as usize + extra as usize;
        if distance > self.at - self.floor {
            return Some(Err(BAD_DISTANCE));
        }
        unsafe { T::copy_match(simd, self.base.add(self.at), distance, length) };
        self.at += length;
        None
    }
}

/// Whether a block with a code of its own may start at bit `bit` of `bytes`:
/// whether what is there is the header of one, with complete codes. That is
/// true of where such a block starts, and almost never of anywhere else.
pub(crate) fn is_block_header(bytes: &[u8], bit: usize) -> bool {
    // The header is at most 17 + 19 * 3 + 320 * 14 bits long.
    let mut padded = [0; 8];
    let mut at = bit;
    let mut peek = |at: usize| -> u64 {
        let byte = at / 8;
        let word: [u8; 8] = match bytes.get(byte..byte + 8) {
            Some(word) => word.try_into().unwrap(),
            None => {
                padded = [0; 8];
                let rest = bytes.get(byte..).unwrap_or(&[]);
                padded[..rest.len()].copy_from_slice(rest);
                padded
            }
        };
        u64::from_le_bytes(word) >> (at % 8)
    };
    let fields = peek(at);
    let (kind, literals) = (fields >> 1 & 3, (fields >> 3 & 31) as usize + 257);
    let (offsets, precodes) = (
        (fields >> 8 & 31) as usize + 1,
        (fields >> 13 & 15) as usize + 4,
    );
    if kind != 2 || literals > 286 || offsets > 30 {
        return false;
    }
    at += 17;
    let mut lens = [0; 19];
    let codes = peek(at);
    for (index, &symbol) in PRECODE_ORDER[..precodes].iter().enumerate() {
        lens[usize::from(symbol)] = (codes >> (3 * index) & 7) as u8;
    }
    at += 3 * precodes;
    let mut precode = [0; PRECODE_ENOUGH];
    let built = build_table(&mut precode, &lens, &PRECODE_RESULTS, PRECODE_BITS, 7, false);
    if built.is_err() {
        return false;
    }
    let mut lens = [0_u8; 288 + 32];
    let mut index = 0;
    while index < literals + offsets {
        let bits = peek(at);
        let entry = precode[(bits & low_bits(PRECODE_BITS)) as usize];
        if entry & EXCEPTIONAL != 0 {
            return false;
        }
        let used = entry & 0xff;
        let bits = bits >> used;
        let symbol = (entry >> 16) as u8;
        let (value, repeat, extra) = match symbol {
            0..=15 => (symbol, 1, 0),
            16 if index == 0 => return false,
            16 => (lens[index - 1], 3 + (bits & 3), 2),
            17 => (0, 3 + (bits & 7), 3),
            _ => (0, 11 + (bits & 127), 7),
        };
        at += used as usize + extra;
        let end = index + repeat as usize;
        if end > literals + offsets {
            return false;
        }
        lens[index..end].fill(value);
        index = end;
    }
    // Codes of the lengths found must use up all the codewords there are;
    // only one of a single distance may not.
    let space = |lens: &[u8]| -> u32 {
        lens.iter()
            .filter(|&&len| len > 0)
            .map(|&len| 1 << (15 - len))
            .sum()
    };
    let (litlen, distance) = (&lens[..literals], &lens[literals..literals + offsets]);
    let used = distance.iter().filter(|&&len| len > 0).count();
    at <= 8 * bytes.len()
        && lens[256] != 0
        && space(litlen) == 1 << 15
        && (space(distance) == 1 << 15 || used == 0 || (used == 1 && space(distance) == 1 << 14))
}

enum Symbol {
    Literal(u8),
    EndOfBlock,
    Match { length: usize, distance: usize },
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{Random, gzip};
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;

    /// A reader that returns at most `step` bytes per call.
    struct Slow<'a>(&'a [u8], usize);

    impl Read for Slow<'_> {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            let length = self.0.len().min(self.1).min(buffer.len());
            buffer[..length].copy_from_slice(&self.0[..length]);
            self.0 = &self.0[length..];
            Ok(length)
        }
    }

    /// Decode everything, in chunks of at most `chunk` bytes.
    fn decode(reader: impl Read, chunk: usize) -> io::Result<Vec<u8>> {
        let mut decoder = GzDecoder::new(reader);
        let mut buffer = vec![0xa5; WINDOW + chunk + SLACK];
        let mut decoded = Vec::new();
        loop {
            let length = decoder.read_chunk(&mut buffer)?;
            if length == 0 {
                // The end is reported again, not an error.
                assert_eq!(decoder.read_chunk(&mut buffer)?, 0);
                return Ok(decoded);
            }
            assert!(length < chunk + SLACK);
            decoded.extend_from_slice(&buffer[WINDOW..WINDOW + length]);
        }
    }

    /// Inputs that exercise stored, fixed and dynamic blocks, long and short
    /// codewords, matches at every distance, and runs.
    fn samples() -> Vec<(&'static str, Vec<u8>)> {
        let mut random = Random(0x1234_5678_9abc_def1);
        let mut samples = vec![
            ("empty", Vec::new()),
            ("one byte", vec![b'x']),
            ("short", b"ACGTACGTNNNN".to_vec()),
            ("run", vec![b'A'; 100_000]),
        ];
        // Incompressible bytes: stored blocks.
        samples.push((
            "random",
            (0..300_000).map(|_| random.next() as u8).collect(),
        ));
        // Reads with qualities and headers, like the real input.
        let mut fastq = Vec::new();
        let genome: Vec<u8> = (0..20_000).map(|_| b"ACGT"[random.below(4)]).collect();
        for read in 0..6_000 {
            let start = random.below(genome.len() - 100);
            fastq.extend_from_slice(
                format!("@SRR065390.{read} HWUSI-EAS687:8:1:{start}/1\n").as_bytes(),
            );
            fastq.extend_from_slice(&genome[start..start + 100]);
            fastq.extend_from_slice(b"\n+\n");
            fastq.extend((0..100).map(|_| b'!' + (random.below(40) * random.below(2)) as u8));
            fastq.push(b'\n');
        }
        samples.push(("fastq", fastq));
        // A skewed alphabet of all byte values: codewords of many lengths.
        samples.push((
            "skewed",
            (0..400_000)
                .map(|_| (random.next().trailing_zeros() * 7 + random.below(5) as u32) as u8)
                .collect(),
        ));
        // Copies of random lengths from random distances up to the window.
        let mut copies: Vec<u8> = (0..40_000).map(|_| random.next() as u8).collect();
        while copies.len() < 600_000 {
            let distance = 1 + random.below(WINDOW.min(copies.len()));
            let length = 3 + random.below(300);
            for _ in 0..length {
                copies.push(copies[copies.len() - distance]);
            }
            if random.below(3) == 0 {
                copies.push(random.next() as u8);
            }
        }
        samples.push(("copies", copies));
        // Short periods: overlapping copies at distances below a word.
        let mut periods = Vec::new();
        for period in 1..40 {
            let unit: Vec<u8> = (0..period).map(|_| random.next() as u8).collect();
            for _ in 0..(700 / period + 3) {
                periods.extend_from_slice(&unit);
            }
        }
        samples.push(("periods", periods));
        samples
    }

    #[test]
    fn decodes_what_flate2_encodes_at_every_level_and_chunk_size() {
        for (name, data) in samples() {
            for level in [0, 1, 6, 9] {
                let compressed = gzip(&data, level);
                for (chunk, step) in [(1 << 20, usize::MAX), (4096, 1000), (1, 7), (70_000, 1)] {
                    // A reader of one byte at a time is slow on large input.
                    if step == 1 && data.len() > 150_000 {
                        continue;
                    }
                    let decoded = decode(Slow(&compressed, step), chunk)
                        .unwrap_or_else(|error| panic!("{name} level {level}: {error}"));
                    assert!(
                        decoded == data,
                        "{name} level {level} chunk {chunk} step {step}"
                    );
                }
            }
        }
    }

    #[test]
    fn decodes_concatenated_members_and_optional_header_fields() {
        let mut random = Random(77);
        let parts: Vec<Vec<u8>> = (0..40)
            .map(|index| {
                let length = [0, 1, 5, 300, 40_000, 70_000][index % 6];
                (0..length).map(|_| b"ACGTN\n"[random.below(6)]).collect()
            })
            .collect();
        let mut compressed = Vec::new();
        for (index, part) in parts.iter().enumerate() {
            let mut member = gzip(part, (index % 10) as u32);
            if index % 3 == 1 {
                // Extra field, name, comment and header checksum.
                member[3] = 4 | 8 | 16 | 2;
                let fields = b"\x05\x00ex\x00raname\x00a comment\x00\x12\x34";
                // (The extra field holds a zero byte.)
                member.splice(10..10, fields.iter().copied());
            }
            compressed.extend_from_slice(&member);
        }
        let expected = parts.concat();
        for (chunk, step) in [(1 << 20, usize::MAX), (1000, 333), (65_536, 1)] {
            assert!(decode(Slow(&compressed, step), chunk).unwrap() == expected);
        }
    }

    #[test]
    fn reports_truncated_and_damaged_streams() {
        let data = &samples()[5].1[..3000];
        for level in [0, 6] {
            let compressed = gzip(data, level);
            for length in 1..compressed.len() {
                let error = decode(Slow(&compressed[..length], 100), 500)
                    .expect_err("truncated input must fail");
                assert_eq!(
                    error.kind(),
                    io::ErrorKind::UnexpectedEof,
                    "length {length}"
                );
            }
            // Any damaged bit is either reported or changes nothing (unused
            // header fields); it never panics or returns other data.
            for bit in 0..compressed.len() * 8 {
                let mut damaged = compressed.clone();
                damaged[bit / 8] ^= 1 << (bit % 8);
                match decode(Slow(&damaged, 97), 300) {
                    Ok(decoded) => assert!(decoded == *data, "level {level} bit {bit}"),
                    Err(error) => assert!(matches!(
                        error.kind(),
                        io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof
                    )),
                }
            }
            // Bytes after the last member are not another member.
            let mut trailing = compressed.clone();
            trailing.extend_from_slice(b"more");
            assert_eq!(
                decode(Slow(&trailing, 100), 500).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    fn random_bytes_never_panic() {
        let mut random = Random(5);
        let header = [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3];
        for _ in 0..3000 {
            let mut bytes = header.to_vec();
            let length = random.below(400);
            bytes.extend((0..length).map(|_| random.next() as u8));
            // Favour coded blocks, where most of the decoder is.
            if length > 0 && random.below(4) != 0 {
                bytes[10] = (bytes[10] & !6) | [2, 4][random.below(2)];
            }
            assert!(decode(Slow(&bytes, 64), 1000).is_err());
        }
    }

    #[test]
    fn returns_what_is_decodable_before_waiting_for_more_input() {
        /// Fails the test if asked for more than it was given.
        struct Stalled<'a>(&'a [u8]);
        impl Read for Stalled<'_> {
            fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
                assert!(!self.0.is_empty(), "waited for input with output pending");
                let length = self.0.len().min(buffer.len());
                buffer[..length].copy_from_slice(&self.0[..length]);
                self.0 = &self.0[length..];
                Ok(length)
            }
        }
        for data in [b"@x\nAC GT\n+\n!!!!!\n".to_vec(), samples()[5].1.clone()] {
            for level in [1, 6] {
                // A sync flush ends a block without ending the stream.
                let mut encoder = GzEncoder::new(Vec::new(), Compression::new(level));
                encoder.write_all(&data).unwrap();
                // (A second flush completes one that ran out of room.)
                encoder.flush().unwrap();
                encoder.flush().unwrap();
                let mut decoder = GzDecoder::new(Stalled(encoder.get_ref()));
                let mut buffer = vec![0; WINDOW + (1 << 20) + SLACK];
                let mut decoded = Vec::new();
                while decoded.len() < data.len() {
                    let length = decoder.read_chunk(&mut buffer).unwrap();
                    decoded.extend_from_slice(&buffer[WINDOW..WINDOW + length]);
                }
                assert!(decoded == data);
            }
        }
    }

    #[test]
    fn tables_decode_every_codeword_of_extreme_codes() {
        // The most lopsided complete code: lengths 1, 2, ..., 14, 15, 15.
        let mut lens = [0_u8; 288];
        for (symbol, len) in (1..=15).chain([15]).enumerate() {
            lens[symbol * 17] = len;
        }
        let mut table = vec![0; LITLEN_ENOUGH];
        build_table(&mut table, &lens, &LITLEN_RESULTS, LITLEN_BITS, 15, true).unwrap();
        // Walk the canonical code: each codeword must decode to its symbol.
        let mut code = 0_u32;
        for len in 1..=15_u32 {
            for symbol in (0..288).filter(|&symbol| u32::from(lens[symbol]) == len) {
                let bits = u64::from(code.reverse_bits() >> (32 - len));
                let mut entry = table[(bits & low_bits(LITLEN_BITS)) as usize];
                let mut taken = 0;
                if entry & SUBTABLE != 0 && entry & EXCEPTIONAL != 0 {
                    taken = entry & 0xff;
                    let index = (bits >> taken) & low_bits((entry >> 8) & 0xf);
                    entry = table[(entry >> 16) as usize + index as usize];
                }
                assert_eq!(taken + ((entry >> 8) & 0xf), len, "symbol {symbol}");
                assert_eq!(entry & !0xffff, LITLEN_RESULTS[symbol] & !0xffff);
                code += 1;
            }
            code <<= 1;
        }
        // Over- and undersubscribed codes are rejected.
        let mut over = lens;
        over[5] = 1;
        assert!(build_table(&mut table, &over, &LITLEN_RESULTS, LITLEN_BITS, 15, true).is_err());
        let mut under = lens;
        under[0] = 0;
        assert!(build_table(&mut table, &under, &LITLEN_RESULTS, LITLEN_BITS, 15, true).is_err());
    }
}
