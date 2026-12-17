//! Cutting sequence into super-k-mers: runs of consecutive k-mers that share
//! a minimizer, the smallest hash among a k-mer's canonical m-mers.
//!
//! Finding minimizers base by base takes a dozen cycles per base, most of
//! them spent mispredicting where the minimum changes. Here hundreds of
//! bases are taken at a time, and every step is the same for each of them, so
//! that it can be done on vectors:
//!
//! 1. The bases are packed, four to a byte, twice: as they are, the first
//!    base in a byte's top bits, and complemented, the first base in its low
//!    bits. An m-mer is then a big-endian word of the first, shifted and
//!    masked, and its reverse complement a little-endian word of the second.
//! 2. The smaller of the two is hashed.
//! 3. The minimum over a window of `w` hashes is found by doubling: minima
//!    over two, then four, and so on, are each the smaller of two minima over
//!    half as many, and the last step lets two windows overlap.
//! 4. Minima are compared with their neighbours, which gives a bit mask of
//!    the places where one super-k-mer ends and the next begins.
//!
//! A super-k-mer and its reverse complement hold the same canonical k-mers.
//! The low bit of a hash says which strand its m-mer was smaller on, and
//! follows it through the minimum, so in canonical counting a super-k-mer is
//! stored on the strand its minimizer was smaller on. The reads of both
//! strands then make equal records (except where a window holds its smallest
//! m-mer on both strands), which merging finds; see `crate::sortcount`.
//!
//! A record is one header byte, `kmers - 1`, then the `kmers + k - 1` bases,
//! four to a byte, the first in the top bits. The unused bits of the last
//! byte are arbitrary.
//!
//! Any k up to [`MAX_K`] is cut the same way. Longer k-mers have longer
//! windows, and are cut in longer blocks, so that the bases a block shares
//! with the next are a small part of it.

#[cfg(target_arch = "x86_64")]
use crate::simd::Avx2;

/// Bins that super-k-mers are divided into; a power of two.
pub(crate) const BINS: usize = 2048;
/// Longest minimizer. Shorter k use half their length.
const MINIMIZER: usize = 11;
/// The minimizers that tell which k-mers may be looked up (see
/// [`LookupCutter`]): as many bases as fit a hash, or all of a shorter
/// k-mer. The eleven of a bin's would not do: there are so few that a set of
/// millions of k-mers has every one that is likely to be the least.
const LOOKUP_MINIMIZER: usize = 16;
/// Minimizers longer than this do not fit a word of four bytes that starts at
/// any base of the first, and are put together from five.
const WORD_MINIMIZER: usize = 13;
/// Most k-mers in one super-k-mer, so that its bases fit in three words for
/// k <= 32.
pub(crate) const MAX_RUN: usize = 64;
/// Bytes of the longest record of k <= 32, and how many are written to store
/// any.
pub(crate) const MAX_RECORD: usize = 1 + (MAX_RUN + 31).div_ceil(4);
pub(crate) const RECORD_ROOM: usize = 32;
const _: () = assert!(MAX_RECORD <= 25 && 25 <= RECORD_ROOM);
/// The longest k-mers that are cut.
pub(crate) const MAX_K: usize = 256;

/// Bases cut at once, for k <= 32 and for longer k.
const BLOCK: usize = 512;
pub(crate) const LONG_BLOCK: usize = 2048;
/// Elements kept after a block's, which vector loads and stores run into.
const SLACK: usize = 320;
const PACKED: usize = LONG_BLOCK / 4 + SLACK;
const HASHES: usize = LONG_BLOCK + SLACK;
/// Bytes kept before the complemented bases; reversing them loads from there.
const LEAD: usize = 16;
/// Most hashes in a window that `Minimizers` finds the least of: k = 32 with
/// the longest minimizer, or less.
const MAX_WINDOW: usize = 22;
/// Most hashes in the window of any k that is cut.
const LONGEST_WINDOW: usize = MAX_K - MINIMIZER + 1;
const _: () = assert!(LONGEST_WINDOW + 16 <= SLACK);
// A block must leave room for progress past what it shares with the next.
const _: () = assert!(MAX_K + MAX_RUN < LONG_BLOCK / 2);

/// Bytes of the longest record of `k`-mers.
#[inline]
pub(crate) fn max_record(k: usize) -> usize {
    record_bytes(MAX_RUN, k)
}

/// Bytes that [`Run::write`] (k <= 32) or [`Run::write_long`] writes to store
/// any record of `k`-mers.
#[inline]
pub(crate) fn record_room(k: usize) -> usize {
    match k {
        ..=32 => RECORD_ROOM,
        _ => 1 + 8 * (MAX_RUN + k - 1).div_ceil(32),
    }
}

/// XORed into an m-mer before it is mixed: `mix` takes this to the largest
/// hash, so that poly-A, which is zero, is the last choice for a minimizer.
/// Otherwise every k-mer with eleven As in it would fall into one bin.
const SEED: u32 = unmix(u32::MAX);
const C1: u32 = 0x7feb_352d;
const C2: u32 = 0x846c_a68b;

/// A bijective 32-bit mix, giving minimizers a pseudo-random order. The
/// vector kernels have their own version of it.
#[inline(always)]
const fn mix(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(C1);
    x ^= x >> 15;
    x = x.wrapping_mul(C2);
    x ^ (x >> 16)
}

const fn unmix(mut x: u32) -> u32 {
    /// The inverse of an odd number modulo 2^32, by Newton's method.
    const fn inverse(odd: u32) -> u32 {
        let mut inverse = odd;
        let mut step = 0;
        while step < 5 {
            inverse = inverse.wrapping_mul(2_u32.wrapping_sub(odd.wrapping_mul(inverse)));
            step += 1;
        }
        inverse
    }
    x ^= x >> 16;
    x = x.wrapping_mul(inverse(C2));
    x ^= (x >> 15) ^ (x >> 30);
    x = x.wrapping_mul(inverse(C1));
    x ^ (x >> 16)
}

/// The length of the minimizers of k-mers.
#[inline(always)]
const fn minimizer(k: usize) -> usize {
    if k >= 2 * MINIMIZER {
        MINIMIZER
    } else {
        k.div_ceil(2)
    }
}

/// The bin of a k-mer of any length, given as its bases (A, C, G and T, of
/// either case), or `None` if it has others: what cutting it would find.
pub(crate) fn bin_of(kmer: &[u8]) -> Option<usize> {
    let m = minimizer(kmer.len());
    let mask = u32::MAX >> (32 - 2 * m);
    let high = 2 * (m - 1);
    let (mut forward, mut reverse) = (0_u32, 0_u32);
    let mut least = u32::MAX;
    for (index, &base) in kmer.iter().enumerate() {
        let code = crate::DNA_BASES[usize::from(base)];
        if code == u8::MAX {
            return None;
        }
        let code = u32::from(code);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((code ^ 3) << high);
        if index + 1 >= m {
            // The bit below the bin says the strand, which does not matter.
            least = least.min(mix(forward.min(reverse) ^ SEED) >> 1);
        }
    }
    Some(least as usize & (BINS - 1))
}

/// Vectors of four m-mers that those of any k-mer fit in.
const VECTORS: usize = MAX_WINDOW.div_ceil(4);
/// Vectors of eight, for AVX2.
#[cfg(target_arch = "x86_64")]
const WIDE_VECTORS: usize = MAX_WINDOW.div_ceil(8);

/// Finds the bins of k-mers, one at a time.
///
/// What differs between lengths of k-mers is which bytes to take the m-mers
/// from, and is prepared. An m-mer starts at one of four places in a byte, so
/// the k-mer is shifted to each, and m-mer `i`, numbered from the end, is the
/// word from byte `i / 4` on of the one shifted by `2 (i % 4)`.
#[repr(align(16))]
#[derive(Clone)]
pub(crate) struct Minimizers {
    /// For every four m-mers: the bytes they are in, of the four shifted
    /// k-mers; the bytes their reverse complements are in, of the four shifted
    /// reverse complements; and ones where there is no m-mer.
    forward: [[u8; 16]; VECTORS],
    backward: [[u8; 16]; VECTORS],
    past: [[u32; 4]; VECTORS],
    /// For every eight m-mers, how far right the k-mer and its reverse
    /// complement are shifted to bring each to the bottom: the even ones in
    /// the first four, the odd ones in the others. 64 where there is none.
    #[cfg(target_arch = "x86_64")]
    shifts: [[[u64; 4]; 4]; WIDE_VECTORS],
    /// Ones where there is no m-mer, for every eight.
    #[cfg(target_arch = "x86_64")]
    wide_past: [[u32; 8]; WIDE_VECTORS],
    mask: u32,
    /// How many m-mers there are.
    #[cfg(any(test, not(target_arch = "aarch64")))]
    window: usize,
}

impl Minimizers {
    /// For `k` from 1 to 32.
    pub(crate) fn new(k: usize) -> Self {
        Self::of_length(k, minimizer(k))
    }

    /// Finds the hashes that [`LookupCutter`] gives the k-mers of runs.
    pub(crate) fn of_lookups(k: usize) -> Self {
        Self::of_length(k, k.min(LOOKUP_MINIMIZER))
    }

    /// For minimizers of `m` bases, at most 16, of `k` from `m` to 32.
    fn of_length(k: usize, m: usize) -> Self {
        let window = k - m + 1;
        debug_assert!(window <= MAX_WINDOW);
        let mut this = Self {
            forward: [[0xff; 16]; VECTORS],
            backward: [[0xff; 16]; VECTORS],
            past: [[u32::MAX; 4]; VECTORS],
            #[cfg(target_arch = "x86_64")]
            shifts: [[[64; 4]; 4]; WIDE_VECTORS],
            #[cfg(target_arch = "x86_64")]
            wide_past: [[u32::MAX; 8]; WIDE_VECTORS],
            mask: u32::MAX >> (32 - 2 * m),
            #[cfg(any(test, not(target_arch = "aarch64")))]
            window,
        };
        for number in 0..window {
            let (vector, lane) = (number / 4, number % 4);
            this.past[vector][lane] = 0;
            // The reverse complement of an m-mer is as far from one end as the
            // m-mer is from the other.
            let other = window - 1 - number;
            for (bytes, number) in [(&mut this.forward, number), (&mut this.backward, other)] {
                for byte in (0..4).filter(|byte| number / 4 + byte < 8) {
                    bytes[vector][4 * lane + byte] = (8 * (number % 4) + number / 4 + byte) as u8;
                }
            }
            #[cfg(target_arch = "x86_64")]
            {
                let (vector, lane) = (number / 8, number % 8);
                let half = lane % 2;
                this.shifts[vector][half][lane / 2] = 2 * (window - 1 - number) as u64;
                this.shifts[vector][2 + half][lane / 2] = 2 * number as u64;
                this.wide_past[vector][lane] = 0;
            }
        }
        this
    }

    /// The bin of a k-mer, the first base most significant, whose reverse
    /// complement is given as well.
    #[inline(always)]
    pub(crate) fn bin(&self, kmer: u64, reverse: u64) -> usize {
        self.hash(kmer, reverse) as usize & (BINS - 1)
    }

    /// The hash of the minimizer of a k-mer, given as [`Self::bin`] has it:
    /// what [`Lookups::hash`] is of the same k-mer in a sequence.
    #[inline(always)]
    pub(crate) fn hash(&self, kmer: u64, reverse: u64) -> u32 {
        #[cfg(target_arch = "aarch64")]
        let least = neon::least_hash(self, kmer, reverse);
        #[cfg(target_arch = "x86_64")]
        let least = match Avx2::detect() {
            // SAFETY: the processor has AVX2.
            Some(_) => unsafe { avx2::least_hash(self, kmer, reverse) },
            None => self.least_hash(kmer, reverse),
        };
        #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
        let least = self.least_hash(kmer, reverse);
        least >> 1
    }

    /// The smallest hash of the canonical m-mers of a k-mer.
    #[cfg(any(test, not(target_arch = "aarch64")))]
    #[inline(always)]
    fn least_hash(&self, kmer: u64, reverse: u64) -> u32 {
        let window = self.window;
        let mut hashes = [u32::MAX; MAX_WINDOW];
        for (index, hash) in hashes[..window].iter_mut().enumerate() {
            let forward = (kmer >> (2 * (window - 1 - index))) as u32 & self.mask;
            let backward = (reverse >> (2 * index)) as u32 & self.mask;
            *hash = mix(forward.min(backward) ^ SEED);
        }
        hashes.iter().fold(u32::MAX, |least, &hash| least.min(hash))
    }
}

/// How sequence is cut: the k-mer length, and whether both strands count as
/// one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Cutter {
    k: usize,
    minimizer: usize,
    canonical: bool,
    /// Bases cut at once.
    block: usize,
    /// The bits of the smallest hashes of two k-mers that are the same if
    /// they are in one run.
    same: u32,
    #[cfg(target_arch = "x86_64")]
    avx2: bool,
}

/// What was found out about a block of bases.
pub(crate) struct Scratch {
    /// The bases, the first in the top bits of each byte.
    packed: [u8; PACKED],
    /// After `LEAD` bytes, their complements, the first in the low bits.
    complement: [u8; LEAD + PACKED],
    /// `complement` from its last byte to its first: the reverse complement
    /// of the bases, the first in the top bits, after any padding.
    reversed: [u8; PACKED],
    /// First every m-mer's hash, then every k-mer's smallest.
    hashes: [u32; HASHES],
    /// Where super-k-mers end: the index of the k-mer after the last.
    ends: [u16; HASHES],
}

impl Scratch {
    pub(crate) fn new() -> Box<Self> {
        Box::new(Self {
            packed: [0; PACKED],
            complement: [0; LEAD + PACKED],
            reversed: [0; PACKED],
            hashes: [0; HASHES],
            ends: [0; HASHES],
        })
    }
}

/// Two scratches, for the blocks of sequences in turn: what was found out
/// about a block is there to be read until the block after the next.
pub(crate) struct Scratches {
    both: [Box<Scratch>; 2],
    /// Which of them the next block is packed in.
    next: usize,
    /// How many runs the block before it has, in the other: none if there
    /// is no such block.
    runs: usize,
}

impl Scratches {
    pub(crate) fn new() -> Self {
        Self {
            both: [Scratch::new(), Scratch::new()],
            next: 0,
            runs: 0,
        }
    }

    /// Have no block be the one before the next.
    pub(crate) fn clear(&mut self) {
        self.runs = 0;
    }
}

/// Where the blocks of sequences are packed.
trait Packed {
    /// Where the next block is.
    fn scratch(&mut self) -> &mut Scratch;
}

impl Packed for Scratch {
    #[inline(always)]
    fn scratch(&mut self) -> &mut Scratch {
        self
    }
}

impl Packed for Scratches {
    #[inline(always)]
    fn scratch(&mut self) -> &mut Scratch {
        &mut self.both[self.next]
    }
}

/// A super-k-mer of the block in a [`Scratch`]: where its bases start, in
/// which of the packed copies, and how many k-mers it has.
pub(crate) struct Run<'a> {
    pub(crate) bin: usize,
    pub(crate) kmers: usize,
    packed: &'a [u8; PACKED],
    at: usize,
}

impl Run<'_> {
    /// Store the record, given room for [`RECORD_ROOM`] bytes.
    ///
    /// # Safety
    /// That many bytes at `target` must be writable.
    #[inline(always)]
    pub(crate) unsafe fn write(&self, target: *mut u8) {
        debug_assert!(self.at / 4 + 25 <= PACKED);
        // SAFETY: the run lies in the block, so its first base is in the
        // first `BLOCK / 4` bytes of `packed`, with `SLACK` more after them;
        // the rest is guaranteed by the caller.
        unsafe {
            let source = self.packed.as_ptr().add(self.at / 4);
            let shift = 2 * (self.at % 4) as u32;
            *target = (self.kmers - 1) as u8;
            let bases = target.add(1);
            // >99% of super-k-mers for k <= 32 have at most 33 k-mers (<= 64
            // bases = 16 bytes), avoiding a 3rd word load/shift/store.
            if self.kmers <= 33 {
                let packed = u128::from_be(source.cast::<u128>().read_unaligned());
                let last = u128::from(*source.add(16)) >> (8 - shift);
                bases
                    .cast::<u128>()
                    .write_unaligned(((packed << shift) | last).to_be());
                return;
            }
            let word =
                |index: usize| u64::from_be(source.add(8 * index).cast::<u64>().read_unaligned());
            let (first, second, third) = (word(0), word(1), word(2));
            // A shift by 64 in two steps, for when there is none to do.
            let joined = |high: u64, low: u64| (high << shift) | ((low >> 1) >> (63 - shift));
            let last = u64::from(*source.add(24)) >> (8 - shift);
            let store = |index: usize, word: u64| {
                bases.add(8 * index).cast::<u64>().write_unaligned(word.to_be())
            };
            store(0, joined(first, second));
            store(1, joined(second, third));
            store(2, (third << shift) | last);
        }
    }
}

impl Run<'_> {
    /// Store the record of k-mers of `k` bases, more than 32, given room for
    /// [`record_room`] bytes.
    ///
    /// # Safety
    /// That many bytes at `target` must be writable.
    #[inline(always)]
    pub(crate) unsafe fn write_long(&self, target: *mut u8, k: usize) {
        let words = (self.kmers + k - 1).div_ceil(32);
        debug_assert!(self.at / 4 + 8 * (words + 1) <= PACKED);
        // SAFETY: the run lies in the block, so its first base is in the first
        // `LONG_BLOCK / 4` bytes of `packed`, and a word past its last is in
        // the `SLACK` after them; the rest is guaranteed by the caller.
        unsafe {
            let source = self.packed.as_ptr().add(self.at / 4);
            let word =
                |index: usize| u64::from_be(source.add(8 * index).cast::<u64>().read_unaligned());
            let shift = 2 * (self.at % 4) as u32;
            *target = (self.kmers - 1) as u8;
            let bases = target.add(1);
            let mut high = word(0);
            for index in 0..words {
                let low = word(index + 1);
                // A shift by 64 in two steps, for when there is none to do.
                let joined = (high << shift) | ((low >> 1) >> (63 - shift));
                bases
                    .add(8 * index)
                    .cast::<u64>()
                    .write_unaligned(joined.to_be());
                high = low;
            }
        }
    }
}

/// The k-mers of a block of bases in a [`Scratch`], in the order they are in
/// the sequence, as runs of those that have the same minimizer.
pub(crate) struct Lookups<'a> {
    scratch: &'a Scratch,
    runs: usize,
    k: usize,
}

impl Lookups<'_> {
    /// How many runs there are: at least one.
    #[inline(always)]
    pub(crate) fn runs(&self) -> usize {
        self.runs
    }

    /// The k-mer after the last of a run. The first run starts with k-mer 0,
    /// and each of the others where the one before it ends.
    #[inline(always)]
    pub(crate) fn end(&self, run: usize) -> usize {
        debug_assert!(run < self.runs);
        // SAFETY: there are no more runs than there is room for their ends.
        usize::from(unsafe { *self.scratch.ends.get_unchecked(run) })
    }

    /// The hash of the minimizer of a k-mer, which all of its run have: what
    /// [`Minimizers::hash`] is of the k-mer by itself.
    #[inline(always)]
    pub(crate) fn hash(&self, kmer: usize) -> u32 {
        debug_assert!(kmer < HASHES);
        // SAFETY: a block has fewer k-mers than there is room for hashes.
        unsafe { *self.scratch.hashes.get_unchecked(kmer) >> 1 }
    }

    /// A k-mer of up to 32 bases, the first base most significant, and its
    /// reverse complement.
    #[inline(always)]
    pub(crate) fn kmer(&self, kmer: usize) -> (u64, u64) {
        debug_assert!(self.k <= 32);
        let spare = 64 - 2 * self.k;
        // SAFETY: the k-mer is of the block.
        unsafe { (self.forward(kmer) >> spare, self.backward(kmer) & (u64::MAX >> spare)) }
    }

    /// A k-mer of more than 32 bases and its reverse complement, as words:
    /// the most significant first, each of 32 bases but the first, which has
    /// the others in its low bits (see `crate::convert::words`).
    #[inline(always)]
    pub(crate) fn words(&self, kmer: usize, forward: &mut [u64], reverse: &mut [u64]) {
        let words = forward.len();
        debug_assert!(self.k > 32 && words == self.k.div_ceil(32) && reverse.len() == words);
        let first = self.k - 32 * (words - 1);
        let spare = 64 - 2 * first;
        // SAFETY: every word is of bases of the k-mer, which is of the block,
        // but for what is taken off the first.
        unsafe {
            forward[0] = self.forward(kmer) >> spare;
            reverse[0] = self.backward(kmer + self.k - first) & (u64::MAX >> spare);
            for word in 1..words {
                forward[word] = self.forward(kmer + first + 32 * (word - 1));
                reverse[word] = self.backward(kmer + self.k - first - 32 * word);
            }
        }
    }

    /// The 32 bases from base `at`, the first most significant.
    ///
    /// # Safety
    /// Base `at` is of the block.
    #[inline(always)]
    unsafe fn forward(&self, at: usize) -> u64 {
        debug_assert!(at / 4 + 9 <= PACKED);
        let shift = 2 * (at % 4) as u32;
        // SAFETY: the base is in the first `LONG_BLOCK / 4` bytes of the
        // packed bases, and `SLACK` more follow them.
        unsafe {
            let packed = self.scratch.packed.as_ptr().add(at / 4);
            let word = u64::from_be(packed.cast::<u64>().read_unaligned());
            let rest = u64::from(*packed.add(8)) >> (8 - shift);
            (word << shift) | rest
        }
    }

    /// The reverse complement of the 32 bases from base `at`.
    ///
    /// # Safety
    /// Base `at` is of the block.
    #[inline(always)]
    unsafe fn backward(&self, at: usize) -> u64 {
        debug_assert!(at / 4 + 9 <= PACKED);
        let shift = 2 * (at % 4) as u32;
        // SAFETY: as for `forward`. The complements have the first base
        // lowest, so they are the reverse complement as they are.
        unsafe {
            let complement = self.scratch.complement.as_ptr().add(LEAD + at / 4);
            let word = u64::from_le(complement.cast::<u64>().read_unaligned());
            // A shift by 64 in two steps, for when there is none to do.
            let rest = (u64::from(*complement.add(8)) << 1) << (63 - shift);
            (word >> shift) | rest
        }
    }
}

/// Bytes of a record of `kmers` k-mers.
#[inline(always)]
pub(crate) fn record_bytes(kmers: usize, k: usize) -> usize {
    1 + (kmers + k - 1).div_ceil(4)
}

/// Set in the first byte of a mark, which is that of no record: those have
/// their number of k-mers there, less one.
const MARK: u8 = 0x80;
const _: () = assert!(MAX_RUN <= MARK as usize);
/// Bytes of a mark.
pub(crate) const MARK_BYTES: usize = 5;

/// Store a mark that the records after it are of `sample`.
///
/// # Safety
/// [`MARK_BYTES`] bytes at `target` must be writable.
#[inline(always)]
pub(crate) unsafe fn write_mark(target: *mut u8, sample: u32) {
    // SAFETY: guaranteed by the caller.
    unsafe {
        target.write(MARK);
        target.add(1).cast::<u32>().write_unaligned(sample.to_le());
    }
}

/// The sample of the mark that `bytes` start with, if they do with one.
#[inline(always)]
pub(crate) fn read_mark(bytes: &[u8]) -> Option<u32> {
    let &[MARK, a, b, c, d, ..] = bytes else {
        return None;
    };
    Some(u32::from_le_bytes([a, b, c, d]))
}

impl Cutter {
    /// `k` must be from 1 to [`MAX_K`].
    pub(crate) fn new(k: usize, canonical: bool) -> Self {
        Self::of_minimizers(k, minimizer(k), canonical, BIN_MASK)
    }

    fn of_minimizers(k: usize, minimizer: usize, canonical: bool, same: u32) -> Self {
        assert!((1..=MAX_K).contains(&k));
        Self {
            k,
            minimizer,
            canonical,
            block: if k <= 32 { BLOCK } else { LONG_BLOCK },
            same,
            #[cfg(target_arch = "x86_64")]
            avx2: Avx2::detect().is_some(),
        }
    }

    /// Visit the super-k-mers of every valid stretch of `sequence`, in order.
    #[inline(always)]
    pub(crate) fn cut<E>(
        &self,
        sequence: &[u8],
        scratch: &mut Scratch,
        mut visit: impl FnMut(Run<'_>) -> Result<(), E>,
    ) -> Result<(), E> {
        self.blocks(sequence, scratch, |length, last, scratch| {
            // The super-k-mer left open starts the next block.
            self.cut_block(length, last, scratch, &mut visit)
        })
    }

    /// Pack every valid stretch of `sequence` a block at a time, and call
    /// `step` with the length of each and whether it is the `last` of its
    /// stretch. `step` returns the first base of the next block, which those
    /// before it are done with.
    #[inline(always)]
    fn blocks<S: Packed, E>(
        &self,
        sequence: &[u8],
        scratch: &mut S,
        mut step: impl FnMut(usize, bool, &mut S) -> Result<usize, E>,
    ) -> Result<(), E> {
        let mut rest = sequence;
        while rest.len() >= self.k {
            let length = rest.len().min(self.block);
            let block = &rest[..length];
            if self.pack(block, scratch.scratch()) {
                let last = length == rest.len();
                let next = step(length, last, scratch)?;
                if last {
                    break;
                }
                rest = &rest[next..];
            } else {
                // The bases up to the first invalid one; then those after.
                let valid = block
                    .iter()
                    .position(|&base| crate::DNA_BASES[usize::from(base)] == u8::MAX)
                    .unwrap_or(length);
                if valid >= self.k {
                    self.pack(&block[..valid], scratch.scratch());
                    step(valid, true, scratch)?;
                }
                rest = &rest[valid + 1..];
            }
        }
        Ok(())
    }

    /// Visit the super-k-mers of the `length` bases packed in `scratch`.
    /// Unless this is the `last` block of its stretch, the last super-k-mer
    /// may go on in the next block: it is left out, but for its whole runs of
    /// the longest length. Returns the first base of what was left out.
    #[inline(always)]
    fn cut_block<E>(
        &self,
        length: usize,
        last: bool,
        scratch: &mut Scratch,
        visit: &mut impl FnMut(Run<'_>) -> Result<(), E>,
    ) -> Result<usize, E> {
        let ends = self.find(length, scratch);
        let Scratch {
            packed,
            reversed,
            hashes,
            ends: positions,
            ..
        } = scratch;
        // The reversed bytes hold the bases of whole bytes, so those that do
        // not exist come first.
        let reversed_length = length.next_multiple_of(4);
        let mut start = 0;
        for (index, &end) in positions[..ends].iter().enumerate() {
            let end = usize::from(end);
            let least = hashes[start];
            let bin = (least >> 1) as usize & (BINS - 1);
            let flipped = self.canonical && least & 1 != 0;
            // The longest run that may be left out without losing progress.
            let open = if index + 1 == ends && !last { MAX_RUN } else { 0 };
            while end - start > open {
                let kmers = (end - start).min(MAX_RUN);
                let run = if flipped {
                    Run {
                        bin,
                        kmers,
                        packed: reversed,
                        at: reversed_length - start - (kmers + self.k - 1),
                    }
                } else {
                    Run {
                        bin,
                        kmers,
                        packed,
                        at: start,
                    }
                };
                visit(run)?;
                start += kmers;
            }
        }
        Ok(start)
    }

    /// Pack `bases` (at most `LONG_BLOCK`) into `scratch`. Returns false if
    /// any is not one of the four.
    #[inline(always)]
    fn pack(&self, bases: &[u8], scratch: &mut Scratch) -> bool {
        debug_assert!(bases.len() <= LONG_BLOCK);
        #[cfg(target_arch = "aarch64")]
        // SAFETY: NEON is part of the baseline.
        return unsafe { neon::pack(bases, scratch) };
        #[cfg(target_arch = "x86_64")]
        if self.avx2 {
            // SAFETY: the processor has the features.
            return unsafe { avx2::pack(bases, scratch) };
        }
        #[cfg(not(target_arch = "aarch64"))]
        portable::pack(bases, scratch)
    }

    /// Find the super-k-mers of the `length` bases packed in `scratch`:
    /// the smallest hash of every k-mer, and where the runs of equal bins
    /// (and strands) end. Returns the number of runs.
    #[inline(always)]
    fn find(&self, length: usize, scratch: &mut Scratch) -> usize {
        debug_assert!((self.k..=LONG_BLOCK).contains(&length));
        let shape = Shape {
            minimizer: self.minimizer,
            mmers: length - self.minimizer + 1,
            kmers: length - self.k + 1,
            window: self.k - self.minimizer + 1,
            bytes: length.div_ceil(4),
            strands: u32::from(self.canonical),
            same: self.same,
        };
        #[cfg(target_arch = "aarch64")]
        // SAFETY: NEON is part of the baseline.
        return unsafe { neon::find(&shape, scratch) };
        #[cfg(target_arch = "x86_64")]
        if self.avx2 {
            // SAFETY: the processor has the features.
            return unsafe { avx2::find(&shape, scratch) };
        }
        #[cfg(not(target_arch = "aarch64"))]
        portable::find(&shape, scratch)
    }
}

/// Cuts sequence into the runs of k-mers that [`Self::lookups`] visits: those
/// with the same minimizer, a longer one than the bins are made by, so that the
/// k-mers with one are few. A k-mer of either strand has the same.
pub(crate) struct LookupCutter(Cutter);

impl LookupCutter {
    pub(crate) fn new(k: usize) -> Self {
        Self(Cutter::of_minimizers(k, k.min(LOOKUP_MINIMIZER), false, u32::MAX))
    }

    /// Visit the k-mers of every valid stretch of `sequence` a block at a
    /// time, each once, as the runs of those that have the same minimizer.
    ///
    /// `visit` is given each block twice: as it has been cut, and then once
    /// more when the next has been, of this sequence or of another, or as
    /// [`Self::last`] if there is no other. What the first visit asked
    /// memory for may so have come by the second.
    #[inline(always)]
    pub(crate) fn lookups(
        &self,
        sequence: &[u8],
        scratches: &mut Scratches,
        mut visit: impl FnMut(Lookups<'_>, Option<Lookups<'_>>),
    ) {
        let cutter = &self.0;
        let done = cutter.blocks(sequence, scratches, |length, _, scratches| {
            let runs = cutter.find(length, scratches.scratch());
            let kmers = length - cutter.k + 1;
            let this = Lookups {
                scratch: &scratches.both[scratches.next],
                runs,
                k: self.0.k,
            };
            visit(this, self.last(scratches));
            scratches.next ^= 1;
            scratches.runs = runs;
            // The next block starts with the k-mer after the last of this.
            Ok::<_, std::convert::Infallible>(kmers)
        });
        match done {
            Ok(()) => (),
            Err(never) => match never {},
        }
    }

    /// The block that [`Self::lookups`] has visited once, if there is one
    /// and the scratches have not been cleared since.
    #[inline(always)]
    pub(crate) fn last<'a>(&self, scratches: &'a Scratches) -> Option<Lookups<'a>> {
        (scratches.runs > 0).then(|| Lookups {
            scratch: &scratches.both[scratches.next ^ 1],
            runs: scratches.runs,
            k: self.0.k,
        })
    }
}

/// The sizes of a block's arrays. No vector kernel reads or writes more than
/// `SLACK` elements beyond them.
struct Shape {
    minimizer: usize,
    mmers: usize,
    kmers: usize,
    /// Hashes a k-mer's minimizer is the smallest of, at most `LONGEST_WINDOW`.
    window: usize,
    /// Bytes of packed bases.
    bytes: usize,
    /// One if a hash's low bit says which strand it is from, or zero.
    strands: u32,
    /// Minima that differ in these bits belong to different runs.
    same: u32,
}

/// Minima that differ in these bits belong to different super-k-mers.
const BIN_MASK: u32 = 2 * BINS as u32 - 1;

/// The bit by which two neighbouring minima differ, as positions: for every
/// set bit of `mask`, store `base` plus its index. Returns the number stored.
///
/// # Safety
/// 64 more elements must fit at `ends`.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
unsafe fn store_ends(mut mask: u64, base: usize, ends: *mut u16) -> usize {
    let count = mask.count_ones() as usize;
    // Storing eight whether or not there are as many takes no branch; more
    // are rare.
    let mut stored = 0;
    loop {
        for index in stored..stored + 8 {
            // SAFETY: guaranteed by the caller: at most 64 are stored.
            unsafe { *ends.add(index) = (base as u32 + mask.trailing_zeros()) as u16 };
            mask &= mask.wrapping_sub(1);
        }
        stored += 8;
        if stored >= count {
            return count;
        }
    }
}

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::*;
    use core::arch::aarch64::*;

    /// As [`Minimizers::least_hash`].
    #[inline(always)]
    pub(super) fn least_hash(shape: &Minimizers, kmer: u64, reverse: u64) -> u32 {
        // SAFETY: NEON is mandatory on aarch64, and nothing is loaded but
        // the arrays of the shape.
        unsafe {
            let shifted = |kmer: u64| {
                let pair = |first: u64, second: u64| {
                    vreinterpretq_u8_u64(vcombine_u64(vcreate_u64(first), vcreate_u64(second)))
                };
                uint8x16x2_t(pair(kmer, kmer >> 2), pair(kmer >> 4, kmer >> 6))
            };
            let (kmer, reverse) = (shifted(kmer), shifted(reverse));
            let mask = vdupq_n_u32(shape.mask);
            let mut least = vdupq_n_u32(u32::MAX);
            for vector in 0..VECTORS {
                let mmers = |from: uint8x16x2_t, bytes: &[u8; 16]| {
                    let words = vqtbl2q_u8(from, vld1q_u8(bytes.as_ptr()));
                    vandq_u32(vreinterpretq_u32_u8(words), mask)
                };
                let forward = mmers(kmer, &shape.forward[vector]);
                let backward = mmers(reverse, &shape.backward[vector]);
                let x = veorq_u32(vminq_u32(forward, backward), vdupq_n_u32(SEED));
                let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                let x = vmulq_n_u32(x, C1);
                let x = veorq_u32(x, vshrq_n_u32::<15>(x));
                let x = vmulq_n_u32(x, C2);
                let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                let past = vld1q_u32(shape.past[vector].as_ptr());
                least = vminq_u32(least, vorrq_u32(x, past));
            }
            vminvq_u32(least)
        }
    }

    /// # Safety
    /// `bases` must be at most `LONG_BLOCK` long.
    #[inline(always)]
    pub(super) unsafe fn pack(bases: &[u8], scratch: &mut Scratch) -> bool {
        // SAFETY (for all of the below): 16 bytes are stored for every 64
        // bases begun, at most `LONG_BLOCK / 4`, and 64 loaded for every 64 whole.
        unsafe {
            let packed = scratch.packed.as_mut_ptr();
            let complement = scratch.complement.as_mut_ptr().add(LEAD);
            let letters = vreinterpretq_u8_u32(vdupq_n_u32(u32::from_le_bytes(*b"ACGT")));
            let gather = [
                0_u8, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60,
            ];
            let gather = vld1q_u8(gather.as_ptr());
            let mut wrong = vdupq_n_u8(0);
            // Four bases of each 32-bit lane become the lane's low byte.
            let mut quads = |bases: uint8x16_t| {
                let code = vandq_u8(vshrq_n_u8::<1>(bases), vdupq_n_u8(3));
                let code = veorq_u8(code, vshrq_n_u8::<1>(code));
                let upper = vandq_u8(bases, vdupq_n_u8(0xdf));
                wrong = vorrq_u8(wrong, veorq_u8(upper, vqtbl1q_u8(letters, code)));
                let code = vreinterpretq_u16_u8(code);
                let nibble = vdupq_n_u16(15);
                let pairs = vorrq_u16(vshlq_n_u16::<2>(code), vshrq_n_u16::<8>(code));
                let pairs = vreinterpretq_u32_u16(vandq_u16(pairs, nibble));
                let forward = vorrq_u32(vshlq_n_u32::<4>(pairs), vshrq_n_u32::<16>(pairs));
                let pairs = vorrq_u16(code, vshrq_n_u16::<6>(code));
                let pairs = vreinterpretq_u32_u16(vandq_u16(pairs, nibble));
                let backward = vorrq_u32(pairs, vshrq_n_u32::<12>(pairs));
                (vreinterpretq_u8_u32(forward), vreinterpretq_u8_u32(backward))
            };
            let mut step = |from: *const u8, at: usize| {
                let bases = vld1q_u8_x4(from);
                let (f0, b0) = quads(bases.0);
                let (f1, b1) = quads(bases.1);
                let (f2, b2) = quads(bases.2);
                let (f3, b3) = quads(bases.3);
                let forward = vqtbl4q_u8(uint8x16x4_t(f0, f1, f2, f3), gather);
                let backward = vqtbl4q_u8(uint8x16x4_t(b0, b1, b2, b3), gather);
                vst1q_u8(packed.add(at), forward);
                vst1q_u8(complement.add(at), vmvnq_u8(backward));
            };
            let mut done = 0;
            while done + 64 <= bases.len() {
                step(bases.as_ptr().add(done), done / 4);
                done += 64;
            }
            if done < bases.len() {
                // If the sequence is at least 64 bases and 4-base aligned
                // (e.g. 100 bp reads), an overlapping 64-base step finishes
                // the tail with zero stack copy or wasted lanes.
                if bases.len() >= 64 && bases.len().is_multiple_of(4) {
                    let start = bases.len() - 64;
                    step(bases.as_ptr().add(start), start / 4);
                } else {
                    let gather4 = vld1q_u8([0_u8, 4, 8, 12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0].as_ptr());
                    while done + 16 <= bases.len() {
                        let (f0, b0) = quads(vld1q_u8(bases.as_ptr().add(done)));
                        let forward = vqtbl1q_u8(f0, gather4);
                        let backward = vmvnq_u8(vqtbl1q_u8(b0, gather4));
                        packed
                            .add(done / 4)
                            .cast::<u32>()
                            .write_unaligned(vgetq_lane_u32::<0>(vreinterpretq_u32_u8(forward)));
                        complement
                            .add(done / 4)
                            .cast::<u32>()
                            .write_unaligned(vgetq_lane_u32::<0>(vreinterpretq_u32_u8(backward)));
                        done += 16;
                    }
                    if done < bases.len() {
                        let mut tail = [b'A'; 16];
                        tail[..bases.len() - done].copy_from_slice(&bases[done..]);
                        let (f0, b0) = quads(vld1q_u8(tail.as_ptr()));
                        let forward = vqtbl1q_u8(f0, gather4);
                        let backward = vmvnq_u8(vqtbl1q_u8(b0, gather4));
                        packed
                            .add(done / 4)
                            .cast::<u32>()
                            .write_unaligned(vgetq_lane_u32::<0>(vreinterpretq_u32_u8(forward)));
                        complement
                            .add(done / 4)
                            .cast::<u32>()
                            .write_unaligned(vgetq_lane_u32::<0>(vreinterpretq_u32_u8(backward)));
                    }
                }
            }
            vmaxvq_u8(wrong) == 0
        }
    }

    /// # Safety
    /// `shape` must describe a block of at most `LONG_BLOCK` bases.
    #[inline(always)]
    pub(super) unsafe fn find(shape: &Shape, scratch: &mut Scratch) -> usize {
        // SAFETY: the kernels stay within `SLACK` of what `shape` describes.
        unsafe {
            if shape.minimizer <= WORD_MINIMIZER && shape.window == 21 {
                if shape.strands != 0 {
                    hash_slide_21::<true>(shape, scratch);
                    reverse(shape, scratch);
                } else {
                    hash_slide_21::<false>(shape, scratch);
                }
            } else {
                if shape.minimizer > WORD_MINIMIZER {
                    hash::<true>(shape, scratch);
                } else {
                    hash::<false>(shape, scratch);
                }
                slide(shape, scratch.hashes.as_mut_ptr());
                if shape.strands != 0 {
                    reverse(shape, scratch);
                }
            }
            compare(shape, scratch)
        }
    }

    /// Fused m-mer hashing and 21-wide sliding minimum (k = 31, m = 11):
    /// keeps all raw hashes and 4-wide minima in NEON registers and writes
    /// only the final k-mer minima to `scratch.hashes`.
    #[inline(always)]
    unsafe fn hash_slide_21<const CANONICAL: bool>(shape: &Shape, scratch: &mut Scratch) {
        // SAFETY (for all of the below): `shape.window == 21` implies
        // `shape.mmers == shape.kmers + 20 >= 21`, so at least two 16-base
        // groups are read; all loads and stores stay within `SLACK`.
        unsafe {
            let packed = scratch.packed.as_ptr();
            let complement = scratch.complement.as_ptr().add(LEAD);
            let hashes = scratch.hashes.as_mut_ptr();
            let mask = vdupq_n_u32(u32::MAX >> (32 - 2 * shape.minimizer));
            let shift = 32 - 2 * shape.minimizer as i32;
            let forward_shifts = vld1q_s32([-shift, 2 - shift, 4 - shift, 6 - shift].as_ptr());
            let reverse_shifts = vld1q_s32([0, -2, -4, -6].as_ptr());
            let big = |byte: u32| {
                vreinterpretq_u8_u32(vdupq_n_u32(0x0001_0203 + byte * 0x0101_0101))
            };
            let little = |byte: u32| {
                vreinterpretq_u8_u32(vdupq_n_u32(0x0302_0100 + byte * 0x0101_0101))
            };
            let big = [big(0), big(1), big(2), big(3)];
            let little = [little(0), little(1), little(2), little(3)];
            let seed = vdupq_n_u32(SEED);
            let one = vdupq_n_u32(1);

            let hash4 = |forward: uint8x16_t, backward: uint8x16_t, byte: usize| -> uint32x4_t {
                let words = vreinterpretq_u32_u8(vqtbl1q_u8(forward, big[byte]));
                let mmer = vandq_u32(vshlq_u32(words, forward_shifts), mask);
                let words = vreinterpretq_u32_u8(vqtbl1q_u8(backward, little[byte]));
                let reverse = vandq_u32(vshlq_u32(words, reverse_shifts), mask);
                let x = veorq_u32(vminq_u32(mmer, reverse), seed);
                let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                let x = vmulq_n_u32(x, C1);
                let x = veorq_u32(x, vshrq_n_u32::<15>(x));
                let x = vmulq_n_u32(x, C2);
                let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                if CANONICAL {
                    vbslq_u32(one, vcgtq_u32(mmer, reverse), x)
                } else {
                    vbicq_u32(x, one)
                }
            };

            // Warm-up block 0 (hashes 0..16 -> m4[0], m4[1]).
            let f0 = vld1q_u8(packed);
            let b0 = vld1q_u8(complement);
            let h0 = hash4(f0, b0, 0);
            let h1 = hash4(f0, b0, 1);
            let h2 = hash4(f0, b0, 2);
            let h3 = hash4(f0, b0, 3);
            let m2_0 = vminq_u32(h0, vextq_u32::<1>(h0, h1));
            let m2_1 = vminq_u32(h1, vextq_u32::<1>(h1, h2));
            let m2_2 = vminq_u32(h2, vextq_u32::<1>(h2, h3));
            let mut v0 = vminq_u32(m2_0, vextq_u32::<2>(m2_0, m2_1));
            let mut v1 = vminq_u32(m2_1, vextq_u32::<2>(m2_1, m2_2));

            // Warm-up block 1 (hashes 16..32 -> m4[2..6] and first min21[0]).
            let f1 = vld1q_u8(packed.add(4));
            let b1 = vld1q_u8(complement.add(4));
            let h4 = hash4(f1, b1, 0);
            let h5 = hash4(f1, b1, 1);
            let h6 = hash4(f1, b1, 2);
            let h7 = hash4(f1, b1, 3);
            let m2_3 = vminq_u32(h3, vextq_u32::<1>(h3, h4));
            let m2_4 = vminq_u32(h4, vextq_u32::<1>(h4, h5));
            let m2_5 = vminq_u32(h5, vextq_u32::<1>(h5, h6));
            let m2_6 = vminq_u32(h6, vextq_u32::<1>(h6, h7));
            let mut v2 = vminq_u32(m2_2, vextq_u32::<2>(m2_2, m2_3));
            let mut v3 = vminq_u32(m2_3, vextq_u32::<2>(m2_3, m2_4));
            let mut v4 = vminq_u32(m2_4, vextq_u32::<2>(m2_4, m2_5));
            let v5 = vminq_u32(m2_5, vextq_u32::<2>(m2_5, m2_6));
            let first = vminq_u32(
                vminq_u32(vminq_u32(v0, v1), vminq_u32(v2, v3)),
                vminq_u32(v4, vextq_u32::<1>(v4, v5)),
            );
            vst1q_u32(hashes, first);
            v0 = v1;
            v1 = v2;
            v2 = v3;
            v3 = v4;
            v4 = v5;
            let mut prev_m2 = m2_6;
            let mut prev_h = h7;

            // Steady-state: each 4 hashes directly emit 4 final window-21 minima.
            let mut at = 32;
            let mut out = 4;
            while at < shape.mmers {
                let forward = vld1q_u8(packed.add(at / 4));
                let backward = vld1q_u8(complement.add(at / 4));
                for byte in 0..4 {
                    let h = hash4(forward, backward, byte);
                    let m2 = vminq_u32(prev_h, vextq_u32::<1>(prev_h, h));
                    let v5 = vminq_u32(prev_m2, vextq_u32::<2>(prev_m2, m2));
                    let min21 = vminq_u32(
                        vminq_u32(vminq_u32(v0, v1), vminq_u32(v2, v3)),
                        vminq_u32(v4, vextq_u32::<1>(v4, v5)),
                    );
                    vst1q_u32(hashes.add(out), min21);
                    v0 = v1;
                    v1 = v2;
                    v2 = v3;
                    v3 = v4;
                    v4 = v5;
                    prev_m2 = m2;
                    prev_h = h;
                    out += 4;
                }
                at += 16;
            }

            // Flush at most two remaining k-mer vectors from `prev_m2` and `prev_h`.
            if out < shape.kmers {
                let m2_last = vminq_u32(prev_h, vextq_u32::<1>(prev_h, prev_h));
                let v5 = vminq_u32(prev_m2, vextq_u32::<2>(prev_m2, m2_last));
                let min21 = vminq_u32(
                    vminq_u32(vminq_u32(v0, v1), vminq_u32(v2, v3)),
                    vminq_u32(v4, vextq_u32::<1>(v4, v5)),
                );
                vst1q_u32(hashes.add(out), min21);
                out += 4;
                if out < shape.kmers {
                    v0 = v1;
                    v1 = v2;
                    v2 = v3;
                    v3 = v4;
                    v4 = v5;
                    let v5 = vminq_u32(m2_last, vextq_u32::<2>(m2_last, m2_last));
                    let min21 = vminq_u32(
                        vminq_u32(vminq_u32(v0, v1), vminq_u32(v2, v3)),
                        vminq_u32(v4, vextq_u32::<1>(v4, v5)),
                    );
                    vst1q_u32(hashes.add(out), min21);
                }
            }
        }
    }

    /// `LONG` for m-mers of more than [`WORD_MINIMIZER`] bases, which are
    /// made of the word they start in and the byte after it.
    #[inline(always)]
    unsafe fn hash<const LONG: bool>(shape: &Shape, scratch: &mut Scratch) {
        // SAFETY (for all of the below): every 16 hashes begun load 16 bytes
        // from the fourth part of their index and store 16 hashes.
        unsafe {
            let packed = scratch.packed.as_ptr();
            let complement = scratch.complement.as_ptr().add(LEAD);
            let hashes = scratch.hashes.as_mut_ptr();
            let mask = vdupq_n_u32(u32::MAX >> (32 - 2 * shape.minimizer));
            let shift = 32 - 2 * shape.minimizer as i32;
            // Four m-mers start in each byte, two bits apart.
            let forward_shifts = [-shift, 2 - shift, 4 - shift, 6 - shift];
            let forward_shifts = vld1q_s32(forward_shifts.as_ptr());
            let reverse_shifts = vld1q_s32([0, -2, -4, -6].as_ptr());
            // The byte after a word, where it adds to the word's m-mers.
            let after_forward = vsubq_s32(forward_shifts, vdupq_n_s32(8));
            let after_reverse = vld1q_s32([32, 30, 28, 26].as_ptr());
            let after = |byte: u32| vreinterpretq_u8_u32(vdupq_n_u32(0xffff_ff04 + byte));
            let after = [after(0), after(1), after(2), after(3)];
            let big = |byte: u32| {
                vreinterpretq_u8_u32(vdupq_n_u32(0x0001_0203 + byte * 0x0101_0101))
            };
            let little = |byte: u32| {
                vreinterpretq_u8_u32(vdupq_n_u32(0x0302_0100 + byte * 0x0101_0101))
            };
            let (big, little) = (
                [big(0), big(1), big(2), big(3)],
                [little(0), little(1), little(2), little(3)],
            );
            let strand = vdupq_n_u32(shape.strands);
            let one = vdupq_n_u32(1);
            let seed = vdupq_n_u32(SEED);
            let mut at = 0;
            while at < shape.mmers {
                let forward = vld1q_u8(packed.add(at / 4));
                let backward = vld1q_u8(complement.add(at / 4));
                for byte in 0..4 {
                    let words = vreinterpretq_u32_u8(vqtbl1q_u8(forward, big[byte]));
                    let mut mmer = vshlq_u32(words, forward_shifts);
                    let words = vreinterpretq_u32_u8(vqtbl1q_u8(backward, little[byte]));
                    let mut reverse = vshlq_u32(words, reverse_shifts);
                    if LONG {
                        let next = vreinterpretq_u32_u8(vqtbl1q_u8(forward, after[byte]));
                        mmer = vorrq_u32(mmer, vshlq_u32(next, after_forward));
                        let next = vreinterpretq_u32_u8(vqtbl1q_u8(backward, after[byte]));
                        reverse = vorrq_u32(reverse, vshlq_u32(next, after_reverse));
                    }
                    let (mmer, reverse) = (vandq_u32(mmer, mask), vandq_u32(reverse, mask));
                    let x = veorq_u32(vminq_u32(mmer, reverse), seed);
                    let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                    let x = vmulq_n_u32(x, C1);
                    let x = veorq_u32(x, vshrq_n_u32::<15>(x));
                    let x = vmulq_n_u32(x, C2);
                    let x = veorq_u32(x, vshrq_n_u32::<16>(x));
                    let flipped = vandq_u32(vcgtq_u32(mmer, reverse), strand);
                    let x = vbslq_u32(one, flipped, x);
                    vst1q_u32(hashes.add(at + 4 * byte), x);
                }
                at += 16;
            }
        }
    }

    #[inline(always)]
    unsafe fn slide(shape: &Shape, hashes: *mut u32) {
        // SAFETY (for all of the below): `at < mmers` and each load is at
        // most `window` plus eight hashes beyond it.
        unsafe {
            let load = |at: usize| vld1q_u32(hashes.add(at));
            let mut width = 1;
            if shape.window >= 4 {
                // First doubling of 4 in registers: one aligned load per 4 hashes.
                let mut cur = load(0);
                let mut at = 0;
                while at < shape.mmers {
                    let next = load(at + 4);
                    let s1 = vextq_u32::<1>(cur, next);
                    let s2 = vextq_u32::<2>(cur, next);
                    let s3 = vextq_u32::<3>(cur, next);
                    let m4 = vminq_u32(vminq_u32(cur, s1), vminq_u32(s2, s3));
                    vst1q_u32(hashes.add(at), m4);
                    cur = next;
                    at += 4;
                }
                width = 4;
                // Common case: k = 31, m = 11 -> window = 21. Combine the five
                // aligned 4-wide minima and the shifted +17 minimum in a single
                // register-carried pass (one aligned load per 4 k-mers).
                if shape.window == 21 {
                    let mut v0 = load(0);
                    let mut v1 = load(4);
                    let mut v2 = load(8);
                    let mut v3 = load(12);
                    let mut v4 = load(16);
                    let mut at = 0;
                    while at < shape.kmers {
                        let v5 = load(at + 20);
                        let p01 = vminq_u32(v0, v1);
                        let p23 = vminq_u32(v2, v3);
                        let tail = vminq_u32(v4, vextq_u32::<1>(v4, v5));
                        vst1q_u32(hashes.add(at), vminq_u32(vminq_u32(p01, p23), tail));
                        v0 = v1;
                        v1 = v2;
                        v2 = v3;
                        v3 = v4;
                        v4 = v5;
                        at += 4;
                    }
                    return;
                }
            }
            // Two doublings at a time, while they fit.
            while width * 4 <= shape.window {
                let mut at = 0;
                while at < shape.mmers {
                    for half in [0, 4] {
                        let at = at + half;
                        let first = vminq_u32(load(at), load(at + width));
                        let second = vminq_u32(load(at + 2 * width), load(at + 3 * width));
                        vst1q_u32(hashes.add(at), vminq_u32(first, second));
                    }
                    at += 8;
                }
                width *= 4;
            }
            if width * 2 <= shape.window {
                let mut at = 0;
                while at < shape.mmers {
                    vst1q_u32(hashes.add(at), vminq_u32(load(at), load(at + width)));
                    at += 4;
                }
                width *= 2;
            }
            if width < shape.window {
                let offset = shape.window - width;
                let mut at = 0;
                while at < shape.kmers {
                    vst1q_u32(hashes.add(at), vminq_u32(load(at), load(at + offset)));
                    at += 4;
                }
            }
        }
    }

    #[inline(always)]
    unsafe fn compare(shape: &Shape, scratch: &mut Scratch) -> usize {
        // SAFETY (for all of the below): each step loads 65 minima from an
        // index below `kmers - 1`, and stores at most one end for each k-mer
        // plus eight.
        unsafe {
            let (hashes, ends) = (scratch.hashes.as_ptr(), scratch.ends.as_mut_ptr());
            let bits = vreinterpretq_u8_u64(vdupq_n_u64(0x8040_2010_0804_0201));
            let differ = |at: usize| {
                let changed = veorq_u32(vld1q_u32(hashes.add(at)), vld1q_u32(hashes.add(at + 1)));
                vreinterpretq_u16_u32(vtstq_u32(changed, vdupq_n_u32(shape.same)))
            };
            let sixteen = |at: usize| {
                let low = vuzp1q_u16(differ(at), differ(at + 4));
                let high = vuzp1q_u16(differ(at + 8), differ(at + 12));
                let bytes = vuzp1q_u8(vreinterpretq_u8_u16(low), vreinterpretq_u8_u16(high));
                vandq_u8(bytes, bits)
            };
            let borders = shape.kmers - 1;
            let (mut at, mut found) = (0, 0);
            while at + 64 <= borders {
                let low = vpaddq_u8(sixteen(at), sixteen(at + 16));
                let high = vpaddq_u8(sixteen(at + 32), sixteen(at + 48));
                let sums = vpaddq_u8(low, high);
                let sums = vreinterpretq_u64_u8(vpaddq_u8(sums, sums));
                let mask = vgetq_lane_u64::<0>(sums);
                found += store_ends(mask, at + 1, ends.add(found));
                at += 64;
            }
            while at < borders {
                let block = sixteen(at);
                let p1 = vpaddq_u8(block, block);
                let p2 = vpaddq_u8(p1, p1);
                let sums = vreinterpretq_u16_u8(vpaddq_u8(p2, p2));
                let left = borders - at;
                let valid = if left < 16 { (1u64 << left) - 1 } else { 0xffff };
                let mask = u64::from(vgetq_lane_u16::<0>(sums)) & valid;
                found += store_ends(mask, at + 1, ends.add(found));
                at += 16;
            }
            *ends.add(found) = shape.kmers as u16;
            found + 1
        }
    }

    #[inline(always)]
    unsafe fn reverse(shape: &Shape, scratch: &mut Scratch) {
        // SAFETY (for all of the below): loads begin at most 16 bytes before
        // the complemented bases, which is where `LEAD` starts.
        unsafe {
            let end = scratch.complement.as_ptr().add(LEAD + shape.bytes);
            let reversed = scratch.reversed.as_mut_ptr();
            let mut done = 0;
            while done < shape.bytes {
                let bytes = vld1q_u8(end.sub(done + 16));
                let bytes = vrev64q_u8(bytes);
                vst1q_u8(reversed.add(done), vextq_u8::<8>(bytes, bytes));
                done += 16;
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::*;
    use core::arch::x86_64::*;

    /// As [`Minimizers::least_hash`]. A lookup finds one bin at a time, in a
    /// loop that is compiled with AVX2 (see `crate::simd`), where this is
    /// inlined.
    ///
    /// # Safety
    /// The processor must have AVX2.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) unsafe fn least_hash(shape: &Minimizers, kmer: u64, reverse: u64) -> u32 {
        // SAFETY: nothing is loaded but the arrays of the shape.
        unsafe {
            let kmer = _mm256_set1_epi64x(kmer as i64);
            let reverse = _mm256_set1_epi64x(reverse as i64);
            let mask = _mm256_set1_epi32(shape.mask as i32);
            let seed = _mm256_set1_epi32(SEED as i32);
            let (c1, c2) = (_mm256_set1_epi32(C1 as i32), _mm256_set1_epi32(C2 as i32));
            let mut least = _mm256_set1_epi32(-1);
            for vector in 0..WIDE_VECTORS {
                let shifts = &shape.shifts[vector];
                let load = |index: usize| _mm256_loadu_si256(shifts[index].as_ptr().cast());
                // The even m-mers in the low halves of the lanes, the odd in
                // the high: m-mer `8 * vector + i` in lane `i`.
                let mmers = |from: __m256i, even: __m256i, odd: __m256i| {
                    let even = _mm256_srlv_epi64(from, even);
                    let odd = _mm256_slli_epi64::<32>(_mm256_srlv_epi64(from, odd));
                    _mm256_and_si256(_mm256_blend_epi32::<0b1010_1010>(even, odd), mask)
                };
                let forward = mmers(kmer, load(0), load(1));
                let backward = mmers(reverse, load(2), load(3));
                let x = _mm256_xor_si256(_mm256_min_epu32(forward, backward), seed);
                let x = _mm256_xor_si256(x, _mm256_srli_epi32::<16>(x));
                let x = _mm256_mullo_epi32(x, c1);
                let x = _mm256_xor_si256(x, _mm256_srli_epi32::<15>(x));
                let x = _mm256_mullo_epi32(x, c2);
                let x = _mm256_xor_si256(x, _mm256_srli_epi32::<16>(x));
                let past = _mm256_loadu_si256(shape.wide_past[vector].as_ptr().cast());
                least = _mm256_min_epu32(least, _mm256_or_si256(x, past));
            }
            let high = _mm256_extracti128_si256::<1>(least);
            let least = _mm_min_epu32(_mm256_castsi256_si128(least), high);
            let least = _mm_min_epu32(least, _mm_shuffle_epi32::<0b0100_1110>(least));
            let least = _mm_min_epu32(least, _mm_shuffle_epi32::<0b1011_0001>(least));
            _mm_cvtsi128_si32(least) as u32
        }
    }

    /// # Safety
    /// The processor must have AVX2; `bases` must be at most `LONG_BLOCK` long.
    #[target_feature(enable = "avx2,popcnt,bmi1")]
    pub(super) unsafe fn pack(bases: &[u8], scratch: &mut Scratch) -> bool {
        // SAFETY (for all of the below): eight bytes are stored for every 32
        // bases begun, at most `LONG_BLOCK / 4`, and 32 loaded for every 32 whole.
        unsafe {
            let packed = scratch.packed.as_mut_ptr();
            let complement = scratch.complement.as_mut_ptr().add(LEAD);
            let letters = _mm256_broadcastsi128_si256(_mm_setr_epi8(
                b'A' as i8, b'C' as i8, b'G' as i8, b'T' as i8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            ));
            let gather = _mm256_broadcastsi128_si256(_mm_setr_epi8(
                0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
            ));
            let halves = _mm256_setr_epi32(0, 4, 1, 1, 1, 1, 1, 1);
            let mut wrong = _mm256_setzero_si256();
            let mut step = |from: *const u8, at: usize| {
                let block = _mm256_loadu_si256(from.cast());
                let code = _mm256_and_si256(_mm256_srli_epi16::<1>(block), _mm256_set1_epi8(3));
                let high = _mm256_and_si256(_mm256_srli_epi16::<1>(code), _mm256_set1_epi8(1));
                let code = _mm256_xor_si256(code, high);
                let upper = _mm256_and_si256(block, _mm256_set1_epi8(0xdf_u8 as i8));
                let expected = _mm256_shuffle_epi8(letters, code);
                wrong = _mm256_or_si256(wrong, _mm256_xor_si256(upper, expected));
                // Four bases of each 32-bit lane become the lane's low byte,
                // and those of each half of the vector its low four bytes.
                let quads = |pairs: i16, quads: i32| {
                    let joined = _mm256_maddubs_epi16(code, _mm256_set1_epi16(pairs));
                    let joined = _mm256_madd_epi16(joined, _mm256_set1_epi32(quads));
                    let joined = _mm256_shuffle_epi8(joined, gather);
                    _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(joined, halves))
                };
                let forward = quads(0x0104, 0x0001_0010);
                let backward = quads(0x0401, 0x0010_0001);
                let backward = _mm_xor_si128(backward, _mm_set1_epi8(-1));
                _mm_storel_epi64(packed.add(at).cast(), forward);
                _mm_storel_epi64(complement.add(at).cast(), backward);
            };
            let mut done = 0;
            while done + 32 <= bases.len() {
                step(bases.as_ptr().add(done), done / 4);
                done += 32;
            }
            if done < bases.len() {
                if bases.len() >= 32 && bases.len().is_multiple_of(4) {
                    let start = bases.len() - 32;
                    step(bases.as_ptr().add(start), start / 4);
                } else {
                    let mut tail = [b'A'; 32];
                    tail[..bases.len() - done].copy_from_slice(&bases[done..]);
                    step(tail.as_ptr(), done / 4);
                }
            }
            _mm256_testz_si256(wrong, wrong) != 0
        }
    }

    /// # Safety
    /// The processor must have AVX2, BMI1 and POPCNT; `shape` must describe a
    /// block of at most `LONG_BLOCK` bases.
    #[target_feature(enable = "avx2,popcnt,bmi1")]
    pub(super) unsafe fn find(shape: &Shape, scratch: &mut Scratch) -> usize {
        // SAFETY: the kernels stay within `SLACK` of what `shape` describes.
        unsafe {
            if shape.minimizer > WORD_MINIMIZER {
                hash::<true>(shape, scratch);
            } else {
                hash::<false>(shape, scratch);
            }
            slide(shape, scratch.hashes.as_mut_ptr());
            if shape.strands != 0 {
                reverse(shape, scratch);
            }
            compare(shape, scratch)
        }
    }

    /// `LONG` for m-mers of more than [`WORD_MINIMIZER`] bases, which are
    /// made of the word they start in and the byte after it.
    #[target_feature(enable = "avx2")]
    #[inline]
    unsafe fn hash<const LONG: bool>(shape: &Shape, scratch: &mut Scratch) {
        // SAFETY (for all of the below): every 16 hashes begun load 16 bytes
        // from the fourth part of their index and store 16 hashes.
        unsafe {
            let packed = scratch.packed.as_ptr();
            let complement = scratch.complement.as_ptr().add(LEAD);
            let hashes = scratch.hashes.as_mut_ptr();
            let mask = _mm256_set1_epi32((u32::MAX >> (32 - 2 * shape.minimizer)) as i32);
            let shift = 32 - 2 * shape.minimizer as i32;
            // Four m-mers start in each byte, two bits apart.
            let forward_shifts = _mm256_broadcastsi128_si256(_mm_setr_epi32(
                shift,
                shift - 2,
                shift - 4,
                shift - 6,
            ));
            let reverse_shifts = _mm256_broadcastsi128_si256(_mm_setr_epi32(0, 2, 4, 6));
            let big = |byte: i32| {
                let low = _mm_set1_epi32(0x0001_0203 + byte * 0x0101_0101);
                let high = _mm_set1_epi32(0x0001_0203 + (byte + 1) * 0x0101_0101);
                _mm256_set_m128i(high, low)
            };
            let little = |byte: i32| {
                let low = _mm_set1_epi32(0x0302_0100 + byte * 0x0101_0101);
                let high = _mm_set1_epi32(0x0302_0100 + (byte + 1) * 0x0101_0101);
                _mm256_set_m128i(high, low)
            };
            let (big, little) = ([big(0), big(2)], [little(0), little(2)]);
            // The byte after a word, and how it and the word are shifted to
            // put a long m-mer together: the word left or right, by a count
            // that is zero for the other.
            let after = |byte: i32| {
                let low = _mm_set1_epi32(0x8080_8004_u32 as i32 + byte);
                let high = _mm_set1_epi32(0x8080_8005_u32 as i32 + byte);
                _mm256_set_m128i(high, low)
            };
            let after = [after(0), after(2)];
            let lanes = _mm256_broadcastsi128_si256(_mm_setr_epi32(0, 2, 4, 6));
            let left = _mm256_max_epi32(
                _mm256_sub_epi32(lanes, _mm256_set1_epi32(shift)),
                _mm256_setzero_si256(),
            );
            let right = _mm256_max_epi32(
                _mm256_sub_epi32(_mm256_set1_epi32(shift), lanes),
                _mm256_setzero_si256(),
            );
            let after_forward = _mm256_sub_epi32(_mm256_set1_epi32(8 + shift), lanes);
            let after_reverse = _mm256_sub_epi32(_mm256_set1_epi32(32), lanes);
            let seed = _mm256_set1_epi32(SEED as i32);
            let (c1, c2) = (_mm256_set1_epi32(C1 as i32), _mm256_set1_epi32(C2 as i32));
            let strand = _mm256_set1_epi32(shape.strands as i32);
            let mut at = 0;
            while at < shape.mmers {
                let forward = _mm_loadu_si128(packed.add(at / 4).cast());
                let forward = _mm256_broadcastsi128_si256(forward);
                let backward = _mm_loadu_si128(complement.add(at / 4).cast());
                let backward = _mm256_broadcastsi128_si256(backward);
                for half in 0..2 {
                    let words = _mm256_shuffle_epi8(forward, big[half]);
                    let mmer = if LONG {
                        let next = _mm256_shuffle_epi8(forward, after[half]);
                        let words = _mm256_srlv_epi32(_mm256_sllv_epi32(words, left), right);
                        _mm256_or_si256(words, _mm256_srlv_epi32(next, after_forward))
                    } else {
                        _mm256_srlv_epi32(words, forward_shifts)
                    };
                    let words = _mm256_shuffle_epi8(backward, little[half]);
                    let mut reverse = _mm256_srlv_epi32(words, reverse_shifts);
                    if LONG {
                        let next = _mm256_shuffle_epi8(backward, after[half]);
                        reverse = _mm256_or_si256(reverse, _mm256_sllv_epi32(next, after_reverse));
                    }
                    let mmer = _mm256_and_si256(mmer, mask);
                    let reverse = _mm256_and_si256(reverse, mask);
                    let x = _mm256_xor_si256(_mm256_min_epu32(mmer, reverse), seed);
                    let x = _mm256_xor_si256(x, _mm256_srli_epi32::<16>(x));
                    let x = _mm256_mullo_epi32(x, c1);
                    let x = _mm256_xor_si256(x, _mm256_srli_epi32::<15>(x));
                    let x = _mm256_mullo_epi32(x, c2);
                    let x = _mm256_xor_si256(x, _mm256_srli_epi32::<16>(x));
                    // An m-mer is below 2^31, so a signed comparison will do.
                    let flipped = _mm256_and_si256(_mm256_cmpgt_epi32(mmer, reverse), strand);
                    let x = _mm256_andnot_si256(_mm256_set1_epi32(1), x);
                    let x = _mm256_or_si256(x, flipped);
                    _mm256_storeu_si256(hashes.add(at + 8 * half).cast(), x);
                }
                at += 16;
            }
        }
    }

    #[target_feature(enable = "avx2")]
    #[inline]
    unsafe fn slide(shape: &Shape, hashes: *mut u32) {
        // SAFETY (for all of the below): `at < mmers` and each load is at
        // most `window` plus eight hashes beyond it.
        unsafe {
            let load = |at: usize| _mm256_loadu_si256(hashes.add(at).cast());
            let store = |at: usize, x| _mm256_storeu_si256(hashes.add(at).cast(), x);
            let mut width = 1;
            if shape.window >= 4 {
                // First doubling of 4 in registers: one load per 8 hashes.
                let mut cur = load(0);
                let mut at = 0;
                while at < shape.mmers {
                    let next = load(at + 8);
                    let mid = _mm256_permute2x128_si256::<0x21>(cur, next);
                    let s1 = _mm256_alignr_epi8::<4>(mid, cur);
                    let s2 = _mm256_alignr_epi8::<8>(mid, cur);
                    let s3 = _mm256_alignr_epi8::<12>(mid, cur);
                    let m4 = _mm256_min_epu32(_mm256_min_epu32(cur, s1), _mm256_min_epu32(s2, s3));
                    store(at, m4);
                    cur = next;
                    at += 8;
                }
                width = 4;
                // Common case: k = 31, m = 11 -> window = 21. Combine the five
                // 4-wide minima and the shifted +17 minimum in a single
                // register-carried pass (one load per 8 k-mers).
                if shape.window == 21 {
                    let mut w0 = load(0);
                    let mut w1 = load(8);
                    let mut w2 = load(16);
                    let mut at = 0;
                    while at < shape.kmers {
                        let w3 = load(at + 24);
                        let w01 = _mm256_permute2x128_si256::<0x21>(w0, w1);
                        let w12 = _mm256_permute2x128_si256::<0x21>(w1, w2);
                        let w23 = _mm256_permute2x128_si256::<0x21>(w2, w3);
                        let p01 = _mm256_min_epu32(w0, w01);
                        let p23 = _mm256_min_epu32(w1, w12);
                        let tail = _mm256_min_epu32(w2, _mm256_alignr_epi8::<4>(w23, w2));
                        store(at, _mm256_min_epu32(_mm256_min_epu32(p01, p23), tail));
                        w0 = w1;
                        w1 = w2;
                        w2 = w3;
                        at += 8;
                    }
                    return;
                }
            }
            while width * 4 <= shape.window {
                let mut at = 0;
                while at < shape.mmers {
                    let first = _mm256_min_epu32(load(at), load(at + width));
                    let second = _mm256_min_epu32(load(at + 2 * width), load(at + 3 * width));
                    store(at, _mm256_min_epu32(first, second));
                    at += 8;
                }
                width *= 4;
            }
            if width * 2 <= shape.window {
                let mut at = 0;
                while at < shape.mmers {
                    store(at, _mm256_min_epu32(load(at), load(at + width)));
                    at += 8;
                }
                width *= 2;
            }
            if width < shape.window {
                let offset = shape.window - width;
                let mut at = 0;
                while at < shape.kmers {
                    store(at, _mm256_min_epu32(load(at), load(at + offset)));
                    at += 8;
                }
            }
        }
    }

    #[target_feature(enable = "avx2,popcnt,bmi1")]
    #[inline]
    unsafe fn compare(shape: &Shape, scratch: &mut Scratch) -> usize {
        // SAFETY (for all of the below): each step loads 65 minima from an
        // index below `kmers - 1`, and stores at most one end for each k-mer
        // plus eight.
        unsafe {
            let (hashes, ends) = (scratch.hashes.as_ptr(), scratch.ends.as_mut_ptr());
            let bins = _mm256_set1_epi32(shape.same as i32);
            let borders = shape.kmers - 1;
            let (mut at, mut found) = (0, 0);
            while at + 64 <= borders {
                let mut same = 0_u64;
                for eight in 0..8 {
                    let here = _mm256_loadu_si256(hashes.add(at + 8 * eight).cast());
                    let next = _mm256_loadu_si256(hashes.add(at + 8 * eight + 1).cast());
                    let changed = _mm256_and_si256(_mm256_xor_si256(here, next), bins);
                    let equal = _mm256_cmpeq_epi32(changed, _mm256_setzero_si256());
                    let bits = _mm256_movemask_ps(_mm256_castsi256_ps(equal)) as u32;
                    same |= u64::from(bits) << (8 * eight);
                }
                found += store_ends(!same, at + 1, ends.add(found));
                at += 64;
            }
            while at < borders {
                let here = _mm256_loadu_si256(hashes.add(at).cast());
                let next = _mm256_loadu_si256(hashes.add(at + 1).cast());
                let changed = _mm256_and_si256(_mm256_xor_si256(here, next), bins);
                let equal = _mm256_cmpeq_epi32(changed, _mm256_setzero_si256());
                let same = u64::from(_mm256_movemask_ps(_mm256_castsi256_ps(equal)) as u32);
                let left = borders - at;
                let valid = if left < 8 { (1 << left) - 1 } else { 0xff };
                found += store_ends(!same & valid, at + 1, ends.add(found));
                at += 8;
            }
            *ends.add(found) = shape.kmers as u16;
            found + 1
        }
    }

    #[target_feature(enable = "avx2")]
    #[inline]
    unsafe fn reverse(shape: &Shape, scratch: &mut Scratch) {
        // SAFETY (for all of the below): loads begin at most 16 bytes before
        // the complemented bases, which is where `LEAD` starts.
        unsafe {
            let end = scratch.complement.as_ptr().add(LEAD + shape.bytes);
            let reversed = scratch.reversed.as_mut_ptr();
            let order = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
            let mut done = 0;
            while done < shape.bytes {
                let from = end.sub(done + 16);
                let bytes = _mm_shuffle_epi8(_mm_loadu_si128(from.cast()), order);
                _mm_storeu_si128(reversed.add(done).cast(), bytes);
                done += 16;
            }
        }
    }
}

/// For processors without the vector kernels, and to test those against.
#[cfg(any(test, not(target_arch = "aarch64")))]
mod portable {
    use super::*;

    pub(super) fn pack(bases: &[u8], scratch: &mut Scratch) -> bool {
        let mut valid = true;
        for (index, four) in bases.chunks(4).enumerate() {
            let (mut packed, mut complement) = (0, 0);
            for (at, &base) in four.iter().enumerate() {
                let code = crate::DNA_BASES[usize::from(base)];
                valid &= code != u8::MAX;
                packed |= (code & 3) << (6 - 2 * at);
                complement |= (code & 3 ^ 3) << (2 * at);
            }
            scratch.packed[index] = packed;
            scratch.complement[LEAD + index] = complement;
        }
        valid
    }

    pub(super) fn find(shape: &Shape, scratch: &mut Scratch) -> usize {
        let mask = u32::MAX >> (32 - 2 * shape.minimizer);
        let high = 2 * (shape.minimizer - 1);
        let (mut mmer, mut reverse) = (0, 0);
        for base in 0..shape.mmers + shape.minimizer - 1 {
            let code = u32::from(scratch.packed[base / 4] >> (6 - 2 * (base % 4))) & 3;
            mmer = ((mmer << 2) | code) & mask;
            reverse = (reverse >> 2) | ((code ^ 3) << high);
            if base + 1 >= shape.minimizer {
                let hash = mix(mmer.min(reverse) ^ SEED) & !1;
                let strand = u32::from(mmer > reverse) & shape.strands;
                scratch.hashes[base + 1 - shape.minimizer] = hash | strand;
            }
        }
        let hashes = &mut scratch.hashes;
        let mut width = 1;
        while width * 2 <= shape.window {
            for at in 0..shape.mmers - width {
                hashes[at] = hashes[at].min(hashes[at + width]);
            }
            width *= 2;
        }
        let offset = shape.window - width;
        for at in 0..shape.kmers {
            hashes[at] = hashes[at].min(hashes[at + offset]);
        }
        let mut found = 0;
        for at in 1..shape.kmers {
            scratch.ends[found] = at as u16;
            found += usize::from((hashes[at] ^ hashes[at - 1]) & shape.same != 0);
        }
        scratch.ends[found] = shape.kmers as u16;
        if shape.strands != 0 {
            for index in 0..shape.bytes {
                scratch.reversed[index] = scratch.complement[LEAD + shape.bytes - 1 - index];
            }
        }
        found + 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sequence(length: usize, invalid: u64, mut state: u64) -> Vec<u8> {
        let mut bases = Vec::with_capacity(length);
        while bases.len() < length {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let value = state >> 33;
            if invalid != 0 && value.is_multiple_of(invalid) {
                bases.push(b'N');
            } else if value.is_multiple_of(301) {
                // A long run of one base.
                bases.extend(std::iter::repeat_n(b'A', (value % 400) as usize));
            } else {
                bases.push(b"ACGTacgt"[(value % 8) as usize]);
            }
        }
        bases.truncate(length);
        bases
    }

    /// Records as (bin, bases), and the k-mers they hold.
    fn cut(cutter: &Cutter, sequence: &[u8]) -> Vec<(usize, Vec<u8>)> {
        let mut scratch = Scratch::new();
        let mut records = Vec::new();
        cutter
            .cut(sequence, &mut scratch, |run| {
                let mut record = vec![0xaa; record_room(cutter.k)];
                // SAFETY: there is room for a record.
                unsafe {
                    match cutter.k {
                        ..=32 => run.write(record.as_mut_ptr()),
                        k => run.write_long(record.as_mut_ptr(), k),
                    }
                }
                assert_eq!(usize::from(record[0]), run.kmers - 1);
                let bases = (0..run.kmers + cutter.k - 1)
                    .map(|at| record[1 + at / 4] >> (6 - 2 * (at % 4)) & 3)
                    .collect();
                records.push((run.bin, bases));
                Ok::<_, ()>(())
            })
            .unwrap();
        records
    }

    fn reverse_complement(codes: &[u8]) -> Vec<u8> {
        codes.iter().rev().map(|&code| code ^ 3).collect()
    }

    /// The bin a k-mer belongs to, found the slow way.
    fn bin_of(kmer: &[u8], m: usize) -> usize {
        let value = |mmer: &[u8]| {
            let bits = |codes: &[u8]| codes.iter().fold(0, |bits, &code| bits << 2 | u32::from(code));
            mix(bits(mmer).min(bits(&reverse_complement(mmer))) ^ SEED)
        };
        let least = kmer.windows(m).map(value).min().unwrap();
        (least >> 1) as usize & (BINS - 1)
    }

    #[test]
    fn the_bin_of_a_kmer_is_that_of_its_records() {
        for k in 1..=32 {
            let m = minimizer(k);
            for seed in 0..60 {
                let codes: Vec<u8> = sequence(k, 0, 1000 * k as u64 + seed)
                    .iter()
                    .map(|&base| crate::DNA_BASES[usize::from(base)])
                    .collect();
                let kmer = codes
                    .iter()
                    .fold(0, |kmer, &code| kmer << 2 | u64::from(code));
                let reverse = crate::query::revcomp64(kmer, k);
                let minimizers = Minimizers::new(k);
                assert_eq!(minimizers.bin(kmer, reverse), bin_of(&codes, m), "k={k}");
                assert_eq!(minimizers.bin(reverse, kmer), bin_of(&codes, m), "k={k}");
                #[cfg(target_arch = "aarch64")]
                assert_eq!(
                    neon::least_hash(&minimizers, kmer, reverse),
                    minimizers.least_hash(kmer, reverse)
                );
                #[cfg(target_arch = "x86_64")]
                if Avx2::detect().is_some() {
                    assert_eq!(
                        // SAFETY: the processor has AVX2.
                        unsafe { avx2::least_hash(&minimizers, kmer, reverse) },
                        minimizers.least_hash(kmer, reverse)
                    );
                }
            }
        }
    }

    #[test]
    fn mixing_is_undone_and_poly_a_comes_last() {
        for value in [0, 1, 77, 0xdead_beef, u32::MAX] {
            assert_eq!(unmix(mix(value)), value);
        }
        assert_eq!(mix(SEED), u32::MAX);
    }

    #[test]
    fn records_hold_every_kmer_once_in_its_own_bin() {
        for k in [1, 2, 21, 22, 31, 32, 33, 65, 129, 256] {
            for canonical in [false, true] {
                let cutter = Cutter::new(k, canonical);
                for (length, invalid) in [(k - 1, 0), (k, 0), (90, 0), (151, 41), (2000, 0), (3000, 97)] {
                    let sequence = sequence(length, invalid, (k * 1000 + length) as u64);
                    let codes: Vec<u8> = sequence
                        .iter()
                        .map(|&base| crate::DNA_BASES[usize::from(base)])
                        .collect();
                    let canonicalize = |kmer: &[u8]| {
                        let reverse = reverse_complement(kmer);
                        if canonical && reverse.as_slice() < kmer {
                            reverse
                        } else {
                            kmer.to_vec()
                        }
                    };
                    let mut expected: Vec<_> = codes
                        .windows(k)
                        .zip(sequence.windows(k))
                        .filter(|(kmer, _)| !kmer.contains(&u8::MAX))
                        .map(|(kmer, bases)| {
                            let bin = bin_of(kmer, cutter.minimizer);
                            assert_eq!(super::bin_of(bases), Some(bin), "k={k}");
                            (bin, canonicalize(kmer))
                        })
                        .collect();
                    let mut found = Vec::new();
                    for (bin, bases) in cut(&cutter, &sequence) {
                        assert!(bases.len() >= k && bases.len() < k + MAX_RUN);
                        found.extend(bases.windows(k).map(|kmer| (bin, canonicalize(kmer))));
                    }
                    expected.sort();
                    found.sort();
                    assert!(found == expected, "k={k} canonical={canonical} length={length}");
                }
            }
        }
    }

    #[test]
    fn kernels_agree_with_the_portable_one() {
        let cutters = [1, 7, 22, 31, 32, 33, 256].into_iter().flat_map(|k| {
            [false, true].map(|canonical| Cutter::new(k, canonical))
        });
        // Minimizers of fourteen bases and more are hashed in another way.
        let lookups = [1, 9, 13, 14, 15, 16, 17, 31, 32, 33, 100, 256].map(|k| LookupCutter::new(k).0);
        for cutter in cutters.chain(lookups) {
            let (k, canonical) = (cutter.k, cutter.canonical);
            {
                for length in (k..k + 200).chain([511, 512, 2047, 2048]) {
                    if length > cutter.block {
                        continue;
                    }
                    let sequence = sequence(length, 0, (7 * k + length) as u64);
                    let (mut one, mut other) = (Scratch::new(), Scratch::new());
                    assert!(cutter.pack(&sequence, &mut one));
                    assert!(portable::pack(&sequence, &mut other));
                    let shape = Shape {
                        minimizer: cutter.minimizer,
                        mmers: length - cutter.minimizer + 1,
                        kmers: length - k + 1,
                        window: k - cutter.minimizer + 1,
                        bytes: length.div_ceil(4),
                        strands: u32::from(canonical),
                        same: cutter.same,
                    };
                    let count = cutter.find(length, &mut one);
                    assert_eq!(count, portable::find(&shape, &mut other));
                    assert_eq!(one.ends[..count], other.ends[..count]);
                    assert_eq!(one.hashes[..shape.kmers], other.hashes[..shape.kmers]);
                    if canonical && length.is_multiple_of(4) {
                        let bytes = shape.bytes;
                        assert_eq!(one.reversed[..bytes], other.reversed[..bytes]);
                    }
                }
            }
        }
    }

    #[test]
    fn lookups_are_every_kmer_once_in_the_runs_of_its_minimizer() {
        for k in [1, 2, 9, 13, 14, 15, 16, 17, 21, 31, 32] {
            let m = k.min(LOOKUP_MINIMIZER);
            let cutter = LookupCutter::new(k);
            let minimizers = Minimizers::of_lookups(k);
            let number = |codes: &[u8]| codes.iter().fold(0, |bits, &code| bits << 2 | u64::from(code));
            for (length, invalid) in [(k - 1, 0), (k, 0), (90, 0), (151, 41), (2000, 0), (3000, 97)] {
                let sequence = sequence(length, invalid, (k * 1000 + length) as u64);
                let codes: Vec<u8> = sequence
                    .iter()
                    .map(|&base| crate::DNA_BASES[usize::from(base)])
                    .collect();
                // Every k-mer, its reverse complement and the hash of its
                // minimizer, found the slow way.
                let expected: Vec<_> = codes
                    .windows(k)
                    .filter(|kmer| !kmer.contains(&u8::MAX))
                    .map(|kmer| {
                        let hash = |mmer: &[u8]| {
                            let reverse = number(&reverse_complement(mmer));
                            mix((number(mmer).min(reverse)) as u32 ^ SEED) >> 1
                        };
                        let least = kmer.windows(m).map(hash).min().unwrap();
                        (number(kmer), number(&reverse_complement(kmer)), least)
                    })
                    .collect();
                let kmers = |lookups: Lookups<'_>| {
                    let mut kmers = Vec::new();
                    let mut start = 0;
                    let mut before = None;
                    for run in 0..lookups.runs() {
                        let end = lookups.end(run);
                        assert!(start < end);
                        let hash = lookups.hash(start);
                        // A run ends where the minimizer changes.
                        assert_ne!(before.replace(hash), Some(hash), "k={k}");
                        for kmer in start..end {
                            assert_eq!(lookups.hash(kmer), hash, "k={k}");
                            let (forward, reverse) = lookups.kmer(kmer);
                            assert_eq!(minimizers.hash(forward, reverse), hash, "k={k}");
                            assert_eq!(minimizers.hash(reverse, forward), hash, "k={k}");
                            kmers.push((forward, reverse, hash));
                        }
                        start = end;
                    }
                    kmers
                };
                // Each block is as it was when the next has been cut, and
                // the last of a sequence when another sequence has been.
                let mut scratches = Scratches::new();
                assert!(cutter.last(&scratches).is_none());
                for _ in 0..2 {
                    let mut found = Vec::new();
                    let mut last = cutter.last(&scratches).map(kmers);
                    cutter.lookups(&sequence, &mut scratches, |this, before| {
                        assert!(before.map(kmers) == last, "k={k} length={length}");
                        let block = found.len();
                        found.extend(kmers(this));
                        last = Some(found[block..].to_vec());
                    });
                    assert!(found == expected, "k={k} length={length}");
                    assert!(cutter.last(&scratches).map(kmers) == last);
                }
                scratches.clear();
                assert!(cutter.last(&scratches).is_none());
            }
        }
    }

    #[test]
    fn lookups_of_long_kmers_are_their_words() {
        let number = |codes: &[u8]| codes.iter().fold(0, |bits, &code| bits << 2 | u64::from(code));
        let words = |codes: &[u8]| -> Vec<u64> {
            let first = codes.len() - 32 * (codes.len().div_ceil(32) - 1);
            let (head, rest) = codes.split_at(first);
            std::iter::once(head).chain(rest.chunks(32)).map(number).collect()
        };
        for k in [33, 40, 48, 63, 64, 65, 96, 100, 128, 129, 200, 256] {
            let cutter = LookupCutter::new(k);
            for (length, invalid) in [(k, 0), (k + 37, 0), (2048, 0), (5000, 0), (6000, 1500)] {
                let sequence = sequence(length, invalid, (k * 1000 + length) as u64);
                let codes: Vec<u8> = sequence
                    .iter()
                    .map(|&base| crate::DNA_BASES[usize::from(base)])
                    .collect();
                let expected: Vec<_> = codes
                    .windows(k)
                    .filter(|kmer| !kmer.contains(&u8::MAX))
                    .map(|kmer| {
                        let hash = |mmer: &[u8]| {
                            let reverse = number(&reverse_complement(mmer));
                            mix((number(mmer).min(reverse)) as u32 ^ SEED) >> 1
                        };
                        let least = kmer.windows(LOOKUP_MINIMIZER).map(hash).min().unwrap();
                        (words(kmer), words(&reverse_complement(kmer)), least)
                    })
                    .collect();
                let mut scratches = Scratches::new();
                let mut found = Vec::new();
                cutter.lookups(&sequence, &mut scratches, |this, _| {
                    let mut start = 0;
                    for run in 0..this.runs() {
                        let end = this.end(run);
                        for kmer in start..end {
                            let mut both = [vec![0; k.div_ceil(32)], vec![0; k.div_ceil(32)]];
                            let [forward, reverse] = &mut both;
                            this.words(kmer, forward, reverse);
                            let [forward, reverse] = both;
                            found.push((forward, reverse, this.hash(start)));
                        }
                        start = end;
                    }
                });
                assert!(found == expected, "k={k} length={length}");
            }
        }
    }

    #[test]
    fn invalid_bases_are_found_wherever_they_are() {
        let cutter = Cutter::new(31, true);
        for length in [31, 64, 100, 151, 512] {
            for at in 0..length {
                for bad in [b'N', b'n', b'.', b'-', b'U', b'@', b'`', 0, 0xc1] {
                    let mut sequence = sequence(length, 0, 5);
                    sequence[at] = bad;
                    assert!(!cutter.pack(&sequence, &mut Scratch::new()), "{bad} at {at}");
                }
            }
        }
    }

    #[test]
    fn both_strands_make_the_same_records() {
        let cutter = Cutter::new(31, true);
        let bases = sequence(400, 0, 99);
        let codes: Vec<u8> = bases
            .iter()
            .map(|&base| crate::DNA_BASES[usize::from(base)])
            .collect();
        let backwards: Vec<u8> = reverse_complement(&codes)
            .into_iter()
            .map(|code| b"ACGT"[usize::from(code)])
            .collect();
        let mut forward = cut(&cutter, &bases);
        let mut reverse = cut(&cutter, &backwards);
        forward.sort();
        reverse.sort();
        // Runs of more than `MAX_RUN` k-mers are cut where they start, which
        // depends on the strand, so a few may differ.
        let same = forward.iter().filter(|record| reverse.contains(record)).count();
        assert!(same * 10 >= forward.len() * 8, "{same} of {}", forward.len());
    }
}
