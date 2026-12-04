//! K-mers as words, as they pass from what is read to what is written.
//!
//! A k-mer of k bases is a number of 2k bits, two a base (A, C, G and T are 0
//! to 3), the first base highest: in `ceil(k / 32)` words, the most significant
//! first, and the first holding what is left over, lowest. In that order the
//! words of k-mers compare as the k-mers do.

use crate::database::{Keys, hash_whole};
use crate::query::revcomp64;
use crate::table_wide::{HighKey, mix_lo, unmix_lo};

/// Words of a k-mer of `k` bases.
#[inline(always)]
pub(super) fn words_of(k: usize) -> usize {
    k.div_ceil(32).max(1)
}

/// Bits of k-mers of `k` bases that the first word holds.
#[inline(always)]
pub(super) fn first_bits(k: usize) -> u32 {
    (2 * (k - 32 * (words_of(k) - 1))) as u32
}

/// The bits of the first word that a k-mer of `k` bases has.
#[inline(always)]
pub(super) fn first_mask(k: usize) -> u64 {
    u64::MAX >> (64 - first_bits(k))
}

/// Make `words` the number that `bytes` are, big-endian.
#[inline]
pub(super) fn from_be(bytes: &[u8], words: &mut [u64]) {
    let mut end = bytes.len();
    for word in words.iter_mut().rev() {
        let start = end.saturating_sub(8);
        let mut eight = [0; 8];
        eight[8 - (end - start)..].copy_from_slice(&bytes[start..end]);
        *word = u64::from_be_bytes(eight);
        end = start;
    }
    debug_assert_eq!(end, 0);
}

/// Add `value` to the number of `words` at bit `at` from its lowest.
#[inline]
pub(super) fn add_at(words: &mut [u64], value: u64, at: usize) {
    let (index, shift) = (words.len() - 1 - at / 64, at % 64);
    words[index] |= value << shift;
    if shift > 0 && index > 0 {
        words[index - 1] |= value >> (64 - shift);
    }
}

/// The `bits` bits (up to 64) of the number of `words` from bit `at` of it up.
#[inline]
pub(super) fn bits_at(words: &[u64], at: usize, bits: u32) -> u64 {
    let (index, shift) = (words.len() - 1 - at / 64, at % 64);
    if bits == 0 {
        return 0;
    }
    let mut value = words[index] >> shift;
    if shift > 0 && index > 0 {
        value |= words[index - 1] << (64 - shift);
    }
    value & (u64::MAX >> (64 - bits))
}

/// Append the lowest `bytes` bytes of the number of `words`, big-endian.
#[inline]
pub(super) fn push_be(words: &[u64], bytes: usize, buffer: &mut Vec<u8>) {
    if bytes == 0 {
        return;
    }
    let skip = 8 * words.len() - bytes;
    let (whole, part) = (skip / 8, skip % 8);
    buffer.extend_from_slice(&words[whole].to_be_bytes()[part..]);
    for word in &words[whole + 1..] {
        buffer.extend_from_slice(&word.to_be_bytes());
    }
}

/// Shift a base (0 to 3) into a k-mer, of which the first base goes; `mask`
/// is [`first_mask`].
#[inline(always)]
pub(super) fn shift_in(words: &mut [u64], base: u64, mask: u64) {
    let last = words.len() - 1;
    for index in 0..last {
        words[index] = words[index] << 2 | words[index + 1] >> 62;
    }
    words[last] = words[last] << 2 | base;
    words[0] &= mask;
}

/// Make `reverse` the reverse complement of the k-mer of `k` bases that
/// `words` are.
pub(super) fn reverse_complement(words: &[u64], k: usize, reverse: &mut [u64]) {
    let n = words.len();
    if n == 1 {
        reverse[0] = revcomp64(words[0], k);
        return;
    }
    // That of all the bases of the words, of which the bases beyond k (A, so
    // T) are the last, and go.
    for (to, &word) in reverse.iter_mut().zip(words.iter().rev()) {
        *to = revcomp64(word, 32);
    }
    let shift = (64 * n - 2 * k) as u32;
    if shift > 0 {
        for index in (1..n).rev() {
            reverse[index] = reverse[index] >> shift | reverse[index - 1] << (64 - shift);
        }
        reverse[0] >>= shift;
    }
}

/// Make the k-mer of `k` bases that `words` are the lesser of itself and its
/// reverse complement, with `scratch` to work in.
#[inline]
pub(super) fn canonicalize(words: &mut [u64], k: usize, scratch: &mut [u64]) {
    if words.len() == 1 {
        words[0] = words[0].min(revcomp64(words[0], k));
        return;
    }
    reverse_complement(words, k, scratch);
    if *scratch < *words {
        words.copy_from_slice(scratch);
    }
}

/// How a key of a merkat database of k > 32 is made from the words of its
/// k-mer, and back.
#[derive(Clone, Copy)]
pub(super) struct LongKeys {
    pub(super) k: usize,
    pub(super) keys: Keys,
    /// Bytes beside the value, and the words they are as a record.
    pub(super) size: usize,
}

impl LongKeys {
    pub(super) fn new(k: usize, keys: Keys, size: usize) -> Self {
        debug_assert!(k > 32 && keys != Keys::Packed);
        Self { k, keys, size }
    }

    /// Words beside the value in a record: what keys of 33 to 128 bases have
    /// above their lowest 64 bits, as a number; the bytes of longer ones, as
    /// big-endian numbers, so that records compare as their keys do in a
    /// database ([`crate::database::compare`]).
    pub(super) fn extra_words(&self) -> usize {
        self.size.div_ceil(8)
    }

    /// Make `record` the value of the k-mer of `words` and what its key has
    /// beside it, `1 + self.extra_words()` words, with `bytes` to work in.
    #[inline]
    pub(super) fn record(&self, words: &[u64], record: &mut [u64], bytes: &mut Vec<u8>) {
        fn wide<H: HighKey>(words: &[u64], size: usize, record: &mut [u64]) {
            let n = words.len();
            let mut extra = [0; 24];
            for (index, &word) in words[..n - 1].iter().rev().enumerate() {
                extra[8 * index..8 * index + 8].copy_from_slice(&word.to_le_bytes());
            }
            let hi = H::from_extra(&extra[..size]);
            record[0] = mix_lo(hi, words[n - 1]);
            // The words above the lowest, as they are.
            record[1..].copy_from_slice(&words[..n - 1]);
        }
        match self.keys {
            Keys::Wide => match self.k {
                ..=40 => wide::<u16>(words, self.size, record),
                41..=48 => wide::<u32>(words, self.size, record),
                49..=64 => wide::<u64>(words, self.size, record),
                65..=96 => wide::<[u64; 2]>(words, self.size, record),
                _ => wide::<[u64; 3]>(words, self.size, record),
            },
            _ => {
                // The bytes of the key are those of the number, little-endian.
                bytes.clear();
                for &word in words.iter().rev() {
                    bytes.extend_from_slice(&word.to_le_bytes());
                }
                bytes.truncate(self.size);
                let (value, rest) = record.split_first_mut().expect("records have a value");
                *value = hash_whole(bytes);
                for (to, eight) in rest.iter_mut().zip(bytes.chunks(8)) {
                    let mut key = [0; 8];
                    key[..eight.len()].copy_from_slice(eight);
                    *to = u64::from_be_bytes(key);
                }
            }
        }
    }

    /// Append what the key of a record has beside its value to `extra`.
    #[inline]
    pub(super) fn push_extra(&self, record: &[u64], extra: &mut Vec<u8>) {
        let start = extra.len();
        match self.keys {
            Keys::Wide => {
                for &word in record[1..].iter().rev() {
                    extra.extend_from_slice(&word.to_le_bytes());
                }
            }
            _ => {
                for &word in &record[1..] {
                    extra.extend_from_slice(&word.to_be_bytes());
                }
            }
        }
        extra.truncate(start + self.size);
    }

    /// Append the words of the k-mer of which a key has that value and that
    /// beside it.
    #[inline]
    pub(super) fn push_words(&self, value: u64, extra: &[u8], words: &mut Vec<u64>) {
        fn wide<H: HighKey>(value: u64, extra: &[u8], words: &mut [u64]) {
            let hi = H::from_extra(extra);
            let n = words.len();
            words[n - 1] = unmix_lo(hi, value);
            let mut bytes = [0; 24];
            bytes[..extra.len()].copy_from_slice(extra);
            for (index, word) in words[..n - 1].iter_mut().rev().enumerate() {
                *word = u64::from_le_bytes(bytes[8 * index..8 * index + 8].try_into().unwrap());
            }
        }
        let start = words.len();
        words.resize(start + words_of(self.k), 0);
        let words = &mut words[start..];
        match self.keys {
            Keys::Wide => match self.k {
                ..=40 => wide::<u16>(value, extra, words),
                41..=48 => wide::<u32>(value, extra, words),
                49..=64 => wide::<u64>(value, extra, words),
                65..=96 => wide::<[u64; 2]>(value, extra, words),
                _ => wide::<[u64; 3]>(value, extra, words),
            },
            _ => {
                for (word, eight) in words.iter_mut().rev().zip(extra.chunks(8)) {
                    let mut bytes = [0; 8];
                    bytes[..eight.len()].copy_from_slice(eight);
                    *word = u64::from_le_bytes(bytes);
                }
            }
        }
    }
}
