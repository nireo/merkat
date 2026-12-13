//! Compact exact count tables for packed k-mers (k <= 32).
//!
//! Each 2k-bit key is first passed through an invertible mixing function, so
//! the mixed value `h` identifies the key exactly and `unmix(h)` recovers it.
//! The top bits of `h` select one of many partitions; a slot stores only the
//! remaining *quotient* bits plus a small count, all in one `u64`:
//!
//! ```text
//! slot = (remainder << count_bits) | small_count     (0 = empty)
//! ```
//!
//! For k = 31 with 1024 partitions this leaves 52 key bits and 12 count bits.
//! A small count equal to the field's maximum means the exact count lives in
//! a per-table overflow map, so counts remain exact, checked `u64` values.
//!
//! Slots are grouped into 64-byte buckets of eight, aligned to cache lines. A
//! key's home bucket is chosen by multiplying its remainder by the bucket
//! count (a monotone "fastrange"), and collisions spill to the next bucket.
//! Matching a whole bucket is one cache line and a few vector compares, so
//! callers can software-prefetch a key's bucket well before updating it.
//! Because the home bucket is monotone in the remainder, growing the table
//! visits old buckets in order and writes new buckets nearly sequentially.

use std::collections::HashMap;

use crate::histogram::Tally;
use crate::simd::{Built, Simd, vectorized};
use crate::{CountFilter, Error};

pub(crate) const C1: u64 = 0xbf58_476d_1ce4_e5b9;
pub(crate) const C2: u64 = 0x94d0_49bb_1331_11eb;

/// Multiplicative inverse modulo 2^64 of an odd constant (Newton iteration).
const fn inverse(value: u64) -> u64 {
    let mut inverse = value;
    let mut step = 0;
    while step < 6 {
        inverse = inverse.wrapping_mul(2_u64.wrapping_sub(value.wrapping_mul(inverse)));
        step += 1;
    }
    inverse
}

pub(crate) const C1_INVERSE: u64 = inverse(C1);
pub(crate) const C2_INVERSE: u64 = inverse(C2);

const _: () = assert!(C1.wrapping_mul(C1_INVERSE) == 1);
const _: () = assert!(C2.wrapping_mul(C2_INVERSE) == 1);

/// Bits of a packed key's two-bit bases.
pub(crate) fn key_bits(k: usize) -> u32 {
    debug_assert!((1..=32).contains(&k));
    2 * k as u32
}

/// An invertible mixing function on `bits`-bit values.
///
/// Each step is a bijection on `bits` bits: XOR with a seed, an xorshift by at
/// least half the width (its own inverse), and multiplication by an odd
/// constant modulo 2^bits.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Mixer {
    mask: u64,
    shift: u32,
    seed: u64,
}

impl Mixer {
    pub(crate) fn new(bits: u32, seed: u64) -> Self {
        let mask = u64::MAX >> (64 - bits);
        Self {
            mask,
            shift: bits.div_ceil(2),
            seed: seed & mask,
        }
    }

    #[inline(always)]
    pub(crate) fn mix(&self, key: u64) -> u64 {
        let mut x = key ^ self.seed;
        x ^= x >> self.shift;
        x = x.wrapping_mul(C1) & self.mask;
        x ^= x >> self.shift;
        x = x.wrapping_mul(C2) & self.mask;
        x ^ (x >> self.shift)
    }

    #[inline(always)]
    pub(crate) fn unmix(&self, mixed: u64) -> u64 {
        let mut x = mixed ^ (mixed >> self.shift);
        x = x.wrapping_mul(C2_INVERSE) & self.mask;
        x ^= x >> self.shift;
        x = x.wrapping_mul(C1_INVERSE) & self.mask;
        x ^= x >> self.shift;
        x ^ self.seed
    }
}

/// Bit widths shared by every table of one partitioned counter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Layout {
    /// Quotient bits stored in a slot.
    pub(crate) remainder_bits: u32,
    /// Small-count bits stored in a slot (`64 - remainder_bits`).
    pub(crate) count_bits: u32,
}

impl Layout {
    #[inline(always)]
    fn count_marker(self) -> u64 {
        u64::MAX >> self.remainder_bits
    }

    #[inline(always)]
    pub(crate) fn remainder_mask(self) -> u64 {
        u64::MAX >> self.count_bits
    }
}

/// Choose partition bits for `bits`-bit keys, as close to `desired` as the
/// constraints allow: at least 10 small-count bits per slot, and at least
/// half the key bits left as the stored quotient.
pub(crate) fn partition_bits(bits: u32, desired: u32) -> u32 {
    desired.max(bits.saturating_sub(54)).min(bits / 2)
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Bucket([u64; 8]);

/// Bucket storage that returns its memory to the OS as soon as it is dropped.
///
/// Tables are replaced each time they grow. The general allocator keeps freed
/// blocks of that size for reuse, so every outgrown table would stay resident
/// (and a reused block must be cleared by hand). Large tables are therefore
/// mapped directly: fresh mappings are zero pages, and unmapping frees them.
pub(crate) struct Buckets<T> {
    pointer: std::ptr::NonNull<T>,
    len: usize,
}

/// Allocations from this size up are mapped directly (16 KiB). With
/// thousands of tables, even outgrown tables of a few pages add up.
#[cfg(unix)]
const MAPPED_BYTES: usize = 16 * 1024;

// SAFETY: `Buckets<T>` owns its allocation exclusively, like a `Vec<T>`.
unsafe impl<T: Send> Send for Buckets<T> {}
// SAFETY: as above; shared access only reads.
unsafe impl<T: Sync> Sync for Buckets<T> {}

impl<T> Buckets<T> {
    pub(crate) const fn new() -> Self {
        Self {
            pointer: std::ptr::NonNull::dangling(),
            len: 0,
        }
    }

    #[cfg(unix)]
    fn mapped(len: usize) -> bool {
        len >= MAPPED_BYTES.div_ceil(std::mem::size_of::<T>())
    }

    /// Allocate `len` zero-initialized buckets.
    ///
    /// Callers must ensure an all-zero bit pattern is valid for `T`.
    pub(crate) fn zeroed(len: usize) -> Result<Self, Error> {
        Self::zeroed_with(len, false)
    }

    /// Allocate `len` zero-initialized buckets for a hash table, whose every
    /// page is touched soon after it is mapped. On Linux, such an allocation
    /// of 2 MiB or more is placed on a huge-page boundary and the kernel is
    /// asked to back it with transparent huge pages: tables are probed at
    /// random, so with 4 KiB pages one larger than the second-level TLB reaches
    /// (6 MiB on Skylake-SP, 8 MiB on Zen 3) misses the TLB on nearly every
    /// probe.
    ///
    /// Callers must ensure an all-zero bit pattern is valid for `T`.
    pub(crate) fn zeroed_table(len: usize) -> Result<Self, Error> {
        Self::zeroed_with(len, true)
    }

    /// Let go of the buckets from `len` on, and of their memory if it was
    /// mapped and what is left is enough to be: else all of it is kept until
    /// the rest is let go of.
    pub(crate) fn truncate(&mut self, len: usize) {
        #[cfg(unix)]
        if len < self.len && Self::mapped(len) {
            // SAFETY: sysconf has no preconditions.
            let page = usize::try_from(unsafe { libc::sysconf(libc::_SC_PAGESIZE) })
                .ok()
                .filter(|page| page.is_power_of_two())
                .unwrap_or(16 << 10);
            let bytes = |len: usize| (len * std::mem::size_of::<T>()).next_multiple_of(page);
            let (kept, mapped) = (bytes(len), bytes(self.len));
            if kept < mapped {
                // SAFETY: whole pages of the mapping made in `zeroed`, after
                // those of the buckets that are kept, which nothing refers
                // to: `drop` unmaps the pages before them and no more.
                unsafe {
                    let rest = self.pointer.as_ptr().cast::<u8>().add(kept);
                    libc::munmap(rest.cast(), mapped - kept);
                }
            }
            self.len = len;
        }
        #[cfg(not(unix))]
        let _ = len;
    }

    fn zeroed_with(len: usize, huge: bool) -> Result<Self, Error> {
        if len == 0 {
            return Ok(Self::new());
        }
        let layout = std::alloc::Layout::array::<T>(len).map_err(|_| Error::ReserveFailed)?;
        #[cfg(unix)]
        if Self::mapped(len) {
            #[cfg(target_os = "linux")]
            if huge && layout.size() >= HUGE_PAGE {
                let pointer = map_huge(layout.size())?;
                return Ok(Self {
                    pointer: pointer.cast(),
                    len,
                });
            }
            let _ = huge;
            // SAFETY: an anonymous private mapping of nonzero size; the result
            // is checked. Mappings are page aligned, which satisfies `T`.
            let pointer = unsafe {
                libc::mmap(
                    std::ptr::null_mut(),
                    layout.size(),
                    libc::PROT_READ | libc::PROT_WRITE,
                    libc::MAP_PRIVATE | libc::MAP_ANON,
                    -1,
                    0,
                )
            };
            if pointer == libc::MAP_FAILED {
                return Err(Error::ReserveFailed);
            }
            let pointer = std::ptr::NonNull::new(pointer.cast()).ok_or(Error::ReserveFailed)?;
            return Ok(Self { pointer, len });
        }
        let _ = huge;
        // SAFETY: the layout has nonzero size, and callers ensure all-zero `T`
        // is valid (and empty).
        let pointer = unsafe { std::alloc::alloc_zeroed(layout) }.cast::<T>();
        let pointer = std::ptr::NonNull::new(pointer).ok_or(Error::ReserveFailed)?;
        Ok(Self { pointer, len })
    }
}

/// Size of an x86-64 transparent huge page (also the usual one on aarch64
/// Linux with 4 KiB base pages).
#[cfg(target_os = "linux")]
const HUGE_PAGE: usize = 2 << 20;

/// Map `size` zeroed bytes starting on a huge-page boundary and advise the
/// kernel to back them with huge pages.
///
/// Older kernels (before 6.7, which includes RHEL 8 and 9) do not align
/// anonymous mappings to huge pages, and a misaligned mapping loses up to
/// one huge page at each end. So `size + HUGE_PAGE` is mapped and the
/// unaligned head and the tail beyond `size` are unmapped again; the result
/// is an ordinary mapping of exactly `size` bytes (rounded up to pages), so
/// `munmap(pointer, size)` releases all of it. The advice is only a hint and
/// its failure (a kernel without transparent huge pages) is ignored.
///
/// Each whole huge page is then written once. A table's first access to a
/// bucket is a read, and a read fault maps the kernel's shared huge zero
/// page; the write that follows splits that mapping into 4 KiB pages (Linux
/// 5.8 and later), so without this the advice would have no effect. Every
/// page of a table is touched soon after it is mapped anyway, so faulting
/// them in here adds little memory.
#[cfg(target_os = "linux")]
fn map_huge(size: usize) -> Result<std::ptr::NonNull<u8>, Error> {
    // SAFETY: sysconf has no preconditions.
    let page = usize::try_from(unsafe { libc::sysconf(libc::_SC_PAGESIZE) })
        .ok()
        .filter(|page| page.is_power_of_two())
        .unwrap_or(4096);
    let size = size
        .checked_next_multiple_of(page)
        .ok_or(Error::ReserveFailed)?;
    let span = size.checked_add(HUGE_PAGE).ok_or(Error::ReserveFailed)?;
    // SAFETY: an anonymous private mapping of nonzero size; the result is checked.
    let start = unsafe {
        libc::mmap(
            std::ptr::null_mut(),
            span,
            libc::PROT_READ | libc::PROT_WRITE,
            libc::MAP_PRIVATE | libc::MAP_ANON,
            -1,
            0,
        )
    };
    if start == libc::MAP_FAILED {
        return Err(Error::ReserveFailed);
    }
    let head = (start as usize).next_multiple_of(HUGE_PAGE) - start as usize;
    let tail = span - head - size;
    // SAFETY: `start` is page aligned and so is `HUGE_PAGE`, so `head` and
    // `tail` are page multiples; both ranges lie inside the new mapping and
    // nothing else refers to them. The writes are inside the remaining
    // `size >= HUGE_PAGE` bytes and store the zero already there.
    let aligned = unsafe {
        if head > 0 {
            libc::munmap(start, head);
        }
        let aligned = start.cast::<u8>().add(head);
        if tail > 0 {
            libc::munmap(aligned.add(size).cast(), tail);
        }
        if libc::madvise(aligned.cast(), size, libc::MADV_HUGEPAGE) == 0 {
            for offset in (0..=size - HUGE_PAGE).step_by(HUGE_PAGE) {
                aligned.add(offset).write_volatile(0);
            }
        }
        aligned
    };
    std::ptr::NonNull::new(aligned).ok_or(Error::ReserveFailed)
}

impl<T> Drop for Buckets<T> {
    fn drop(&mut self) {
        if self.len == 0 {
            return;
        }
        let layout = std::alloc::Layout::array::<T>(self.len).expect("allocated layout");
        #[cfg(unix)]
        if Self::mapped(self.len) {
            // SAFETY: this is exactly the mapping made in `zeroed`.
            unsafe { libc::munmap(self.pointer.as_ptr().cast(), layout.size()) };
            return;
        }
        // SAFETY: allocated in `zeroed` with this layout.
        unsafe { std::alloc::dealloc(self.pointer.as_ptr().cast(), layout) };
    }
}

impl<T> std::ops::Deref for Buckets<T> {
    type Target = [T];

    #[inline(always)]
    fn deref(&self) -> &[T] {
        // SAFETY: `pointer` is valid for `len` initialized buckets (or
        // dangling and aligned when `len` is zero).
        unsafe { std::slice::from_raw_parts(self.pointer.as_ptr(), self.len) }
    }
}

impl<T> std::ops::DerefMut for Buckets<T> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as in `deref`, with exclusive access through `&mut self`.
        unsafe { std::slice::from_raw_parts_mut(self.pointer.as_ptr(), self.len) }
    }
}

/// Items in blocks, so that adding items never moves any.
///
/// Blocks double from 4 KiB to 256 KiB. From 16 KiB up they are [`Buckets`]
/// that are mapped directly, so each block that [`Blocks::into_items`] has
/// read goes back to the system at once: tables built from the items then
/// take the place of the blocks, instead of adding to them, as freed blocks
/// of the general allocator would. The small first blocks cost no system
/// calls when there are few items.
///
/// All-zero `T` must be valid.
pub(crate) struct Blocks<T> {
    blocks: Vec<Buckets<T>>,
    /// Items in the blocks before the last.
    before: usize,
    /// Items in the last block.
    last: usize,
}

impl<T> Default for Blocks<T> {
    fn default() -> Self {
        Self {
            blocks: Vec::new(),
            before: 0,
            last: 0,
        }
    }
}

impl<T: Copy> Blocks<T> {
    pub(crate) fn len(&self) -> usize {
        self.before + self.last
    }

    /// Add `items` after those already added.
    pub(crate) fn extend(&mut self, mut items: impl ExactSizeIterator<Item = T>) -> Result<(), Error> {
        while items.len() > 0 {
            if self.blocks.last().is_none_or(|block| self.last == block.len()) {
                let bytes = (4 << 10 << self.blocks.len().min(6)).max(std::mem::size_of::<T>());
                self.blocks.try_reserve(1)?;
                self.blocks.push(Buckets::zeroed(bytes / std::mem::size_of::<T>())?);
                self.before += self.last;
                self.last = 0;
            }
            let block = self.blocks.last_mut().expect("one was just added");
            let taken = (block.len() - self.last).min(items.len());
            let free = &mut block[self.last..self.last + taken];
            for (slot, item) in free.iter_mut().zip(items.by_ref()) {
                *slot = item;
            }
            self.last += taken;
        }
        Ok(())
    }

    /// The items in the order they were added, letting go of each block as
    /// soon as it has been read.
    pub(crate) fn into_items(self) -> impl Iterator<Item = T> {
        let (blocks, last) = (self.blocks.len(), self.last);
        self.blocks
            .into_iter()
            .enumerate()
            .flat_map(move |(index, block)| {
                let len = if index + 1 == blocks { last } else { block.len() };
                (0..len).map(move |at| block[at])
            })
    }
}

const SLOTS: usize = 8;
/// How full a table may get before it grows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Load {
    /// Three quarters, for tables updated one key at a time in arbitrary
    /// order: each extra bucket probed is likely another cache miss.
    Sparse,
    /// Seven eighths, for tables that receive their updates in bursts while
    /// they sit in cache, where longer probes cost little and memory matters.
    Dense,
}

impl Load {
    /// The limit in sixteenths of the slots.
    pub(crate) const fn sixteenths(self) -> usize {
        match self {
            Self::Sparse => 12,
            Self::Dense => 14,
        }
    }
}

/// Tables double until they reach this many buckets, then grow by half.
/// Home buckets are a fastrange, so any bucket count works, and a smaller step
/// leaves less of a large table empty: its fill stays within two thirds of
/// the limit instead of dropping to half of it.
const STEADY_BUCKETS: usize = 1024;

/// Bits per slot in the masks of `bucket_masks_8`: slot `i` owns bits
/// `i * MASK_BITS..(i + 1) * MASK_BITS`, all of them set or all clear. NEON
/// narrows each comparison to a byte; x86 extracts one bit per slot.
#[cfg(target_arch = "x86_64")]
pub(crate) const MASK_BITS: u32 = 1;
#[cfg(not(target_arch = "x86_64"))]
pub(crate) const MASK_BITS: u32 = 8;

/// Per-slot masks (see `MASK_BITS`) of slots equal to `key` after clearing
/// their count bits, and of empty slots.
///
/// On x86-64, AVX-512 compares a whole bucket at once, AVX2 half of it, and
/// SSE a quarter (with a 64-bit compare from SSE4.1, in the x86-64-v2 level
/// that `.cargo/config.toml` builds for by default). `simd` says whether there
/// is AVX2: loops over many keys are compiled with and without it (see
/// `crate::simd`), so that the comparison stays inlined in them. AVX-512 is
/// used by builds for processors that have it (`-C target-cpu=native` or
/// `x86-64-v4`). Unaligned loads have zero penalty on aligned addresses and
/// keep this safe for 8-byte-aligned wide buckets as well.
///
/// On Skylake-SP and Cascade Lake, any 512-bit instruction lowers the core's
/// clock for the following milliseconds, and this compare runs on every
/// update, so the scalar hashing around it may run slower too. Comparing
/// with 256-bit halves does not avoid that: LLVM merges two AVX-512VL
/// compares of adjacent halves back into one 512-bit compare. Whether the
/// AVX-512 build beats an `x86-64-v3` (AVX2) build on those processors has
/// to be measured.
#[inline(always)]
pub(crate) fn bucket_masks_8<S: Simd>(
    _simd: S,
    slots_arr: &[u64; 8],
    key: u64,
    key_mask: u64,
) -> (u64, u64) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: NEON is mandatory on aarch64, and the slice holds 8 u64s.
    unsafe {
        use core::arch::aarch64::*;
        let slots = vld1q_u64_x4(slots_arr.as_ptr());
        let key = vdupq_n_u64(key);
        let key_mask = vdupq_n_u64(key_mask);
        let matches = |slots| vceqq_u64(vandq_u64(slots, key_mask), key);
        let narrow = |a, b, c, d| {
            let low = vcombine_u32(vmovn_u64(a), vmovn_u64(b));
            let high = vcombine_u32(vmovn_u64(c), vmovn_u64(d));
            let bytes = vmovn_u16(vcombine_u16(vmovn_u32(low), vmovn_u32(high)));
            vget_lane_u64(vreinterpret_u64_u8(bytes), 0)
        };
        (
            narrow(
                matches(slots.0),
                matches(slots.1),
                matches(slots.2),
                matches(slots.3),
            ),
            narrow(
                vceqzq_u64(slots.0),
                vceqzq_u64(slots.1),
                vceqzq_u64(slots.2),
                vceqzq_u64(slots.3),
            ),
        )
    }
    #[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
    // SAFETY: AVX-512F is enabled; unaligned load needs no 64-byte alignment.
    unsafe {
        use core::arch::x86_64::*;
        let slots = _mm512_loadu_si512(slots_arr.as_ptr().cast());
        let matches = _mm512_cmpeq_epi64_mask(
            _mm512_and_si512(slots, _mm512_set1_epi64(key_mask as i64)),
            _mm512_set1_epi64(key as i64),
        );
        let empty = _mm512_testn_epi64_mask(slots, slots);
        (u64::from(matches), u64::from(empty))
    }
    #[cfg(all(target_arch = "x86_64", not(target_feature = "avx512f")))]
    if S::AVX2 {
        // SAFETY: there is AVX2; the loads need no 32-byte alignment.
        return unsafe { halves(slots_arr, key, key_mask) };
    }
    #[cfg(all(target_arch = "x86_64", not(target_feature = "avx512f")))]
    // SAFETY: SSE2 is part of the x86-64 baseline, and SSE4.1 is used only
    // where it is enabled; unaligned loads need no 16-byte alignment.
    unsafe {
        use core::arch::x86_64::*;
        let pointer = slots_arr.as_ptr().cast::<__m128i>();
        let key = _mm_set1_epi64x(key as i64);
        let key_mask = _mm_set1_epi64x(key_mask as i64);
        let zero = _mm_setzero_si128();
        // One bit per 64-bit lane. SSE2 compares 32-bit lanes: a slot is
        // equal when both of its halves are. SSE4.1 compares 64-bit ones.
        #[cfg(target_feature = "sse4.1")]
        let equal = |a, b| _mm_movemask_pd(_mm_castsi128_pd(_mm_cmpeq_epi64(a, b))) as u32 as u64;
        #[cfg(not(target_feature = "sse4.1"))]
        let equal = |a, b| {
            let halves = _mm_cmpeq_epi32(a, b);
            let both = _mm_and_si128(halves, _mm_shuffle_epi32::<0b1011_0001>(halves));
            _mm_movemask_pd(_mm_castsi128_pd(both)) as u32 as u64
        };
        let (mut matches, mut empty) = (0, 0);
        for quarter in 0..4 {
            let slots = _mm_loadu_si128(pointer.add(quarter));
            matches |= equal(_mm_and_si128(slots, key_mask), key) << (2 * quarter);
            empty |= equal(slots, zero) << (2 * quarter);
        }
        (matches, empty)
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        let (mut matches, mut empty) = (0, 0);
        for (index, &slot) in slots_arr.iter().enumerate() {
            matches |= u64::from(slot & key_mask == key) * (0xff << (8 * index));
            empty |= u64::from(slot == 0) * (0xff << (8 * index));
        }
        (matches, empty)
    }
}

/// [`bucket_masks_8`] with AVX2.
///
/// # Safety
/// The processor must have it.
#[cfg(all(target_arch = "x86_64", not(target_feature = "avx512f")))]
#[inline(always)]
unsafe fn halves(slots_arr: &[u64; 8], key: u64, key_mask: u64) -> (u64, u64) {
    // SAFETY: guaranteed by the caller.
    unsafe {
        use core::arch::x86_64::*;
        let pointer = slots_arr.as_ptr().cast::<__m256i>();
        let (low, high) = (
            _mm256_loadu_si256(pointer),
            _mm256_loadu_si256(pointer.add(1)),
        );
        let key = _mm256_set1_epi64x(key as i64);
        let key_mask = _mm256_set1_epi64x(key_mask as i64);
        let zero = _mm256_setzero_si256();
        // One bit per 64-bit lane.
        let bits = |equal| _mm256_movemask_pd(_mm256_castsi256_pd(equal)) as u32 as u64;
        let matches = |slots| bits(_mm256_cmpeq_epi64(_mm256_and_si256(slots, key_mask), key));
        let empty = |slots| bits(_mm256_cmpeq_epi64(slots, zero));
        (
            matches(low) | (matches(high) << 4),
            empty(low) | (empty(high) << 4),
        )
    }
}

/// Hint that the cache line at `pointer` will soon be read.
#[inline(always)]
pub(crate) fn prefetch_read<T>(pointer: *const T) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: a prefetch is a hint; it never faults or changes memory.
    unsafe {
        core::arch::asm!(
            "prfm pldl1keep, [{0}]",
            in(reg) pointer,
            options(nostack, readonly, preserves_flags)
        );
    }
    #[cfg(target_arch = "x86_64")]
    // SAFETY: as above; SSE is part of the x86_64 baseline.
    unsafe {
        core::arch::x86_64::_mm_prefetch(pointer.cast::<i8>(), core::arch::x86_64::_MM_HINT_T0);
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    let _ = pointer;
}

/// Hint that the cache line at `pointer` will soon be written.
#[inline(always)]
pub(crate) fn prefetch<S: Simd, T>(_simd: S, pointer: *const T) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: a prefetch is a hint; it never faults or changes memory.
    unsafe {
        core::arch::asm!(
            "prfm pstl1keep, [{0}]",
            in(reg) pointer,
            options(nostack, readonly, preserves_flags)
        );
    }
    // A prefetch with intent to write, as on aarch64: a group's tables move
    // between workers, so a bucket's line is often modified in another core's
    // cache, and a read prefetch would fetch it shared only for the update to
    // request ownership a second time.
    //
    // LLVM emits PREFETCHW only where the `prfchw` feature is enabled, which
    // `-C target-cpu=x86-64-v3` and `x86-64-v4` do not do: there it falls back
    // to PREFETCHT0. So where there is AVX2 it is emitted here. Every processor
    // with AVX2 runs it: Broadwell and later and all of AMD's have the feature,
    // and Haswell, which does not report it, runs the instruction as a no-op.
    #[cfg(target_arch = "x86_64")]
    if S::AVX2 || cfg!(target_feature = "prfchw") {
        // SAFETY: as above; the processor has the instruction.
        unsafe {
            core::arch::asm!(
                "prefetchw [{0}]",
                in(reg) pointer,
                options(nostack, readonly, preserves_flags)
            );
        }
    } else {
        // SAFETY: as above; SSE is part of the x86_64 baseline.
        unsafe {
            core::arch::x86_64::_mm_prefetch(pointer.cast::<i8>(), core::arch::x86_64::_MM_HINT_ET0);
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    let _ = pointer;
}

/// How a count update that would exceed `u64::MAX` is applied.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Overflow {
    /// Leave the count unchanged.
    Reject,
    /// Apply the representable part of a run of single increments, leaving
    /// `u64::MAX`, exactly as adding them one at a time would.
    Saturate,
}

/// One partition's compact table.
pub(crate) struct CompactTable {
    buckets: Buckets<Bucket>,
    len: usize,
    grow_at: usize,
    layout: Layout,
    // Fraction (in 65536ths) of a growth step by which this table's sizes are
    // offset. Partitions hold nearly equal numbers of keys, so with identical
    // sizes they would all grow at once and all be mostly empty together;
    // spread out, their total stays near the average at every moment.
    stagger: u16,
    // Exact counts for slots whose small count holds the marker.
    overflow: HashMap<u64, u64, foldhash::fast::RandomState>,
}

/// The slots of a table to be built, in no order.
#[derive(Default)]
pub(crate) struct TableSlots {
    slots: Blocks<u64>,
    /// Counts that do not fit in a slot, by remainder.
    overflow: Vec<(u64, u64)>,
}

impl TableSlots {
    /// Add keys that have not been added yet, whose remainders are the low
    /// bits of `keys`, with their counts.
    pub(crate) fn extend(&mut self, layout: Layout, keys: &[u64], counts: &[u64]) -> Result<(), Error> {
        let (marker, mask) = (layout.count_marker(), layout.remainder_mask());
        let pairs = || keys.iter().map(|&key| key & mask).zip(counts);
        let slot = |(remainder, &count)| (remainder << layout.count_bits) | marker.min(count);
        self.slots.extend(pairs().map(slot))?;
        let large = pairs().filter(|&(_, &count)| count >= marker);
        self.overflow.extend(large.map(|(remainder, &count)| (remainder, count)));
        Ok(())
    }

    /// The table for partition `index` of `partitions` that holds them.
    pub(crate) fn build(
        self,
        layout: Layout,
        index: usize,
        partitions: usize,
    ) -> Result<CompactTable, Error> {
        let len = self.slots.len();
        let mut table = CompactTable::staggered(layout, index, partitions);
        table.try_reserve(len)?;
        let filled = CompactTable::filled(table.buckets.len())?;
        table.place(self.slots.into_items(), filled);
        table.len = len;
        table.overflow.extend(self.overflow);
        Ok(table)
    }
}

impl CompactTable {
    /// An empty table for partition `index` of `partitions`.
    pub(crate) fn staggered(layout: Layout, index: usize, partitions: usize) -> Self {
        debug_assert!(index < partitions);
        Self {
            buckets: Buckets::new(),
            len: 0,
            grow_at: 0,
            layout,
            stagger: ((index as u128 * 65536) / partitions as u128) as u16,
            overflow: HashMap::default(),
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.len
    }

    #[inline(always)]
    fn home(&self, remainder: u64) -> usize {
        let aligned = remainder << self.layout.count_bits;
        ((u128::from(aligned) * self.buckets.len() as u128) >> 64) as usize
    }

    /// Prefetch the home bucket of `remainder`, if the table is allocated.
    #[inline(always)]
    pub(crate) fn prefetch(&self, simd: impl Simd, remainder: u64) {
        if !self.buckets.is_empty() {
            prefetch(simd, self.buckets.as_ptr().wrapping_add(self.home(remainder)));
        }
    }

    /// Hint that the home bucket of `remainder` will soon be read, by a
    /// lookup that leaves it as it is, on any number of threads.
    #[inline(always)]
    pub(crate) fn prefetch_read(&self, remainder: u64) {
        if !self.buckets.is_empty() {
            prefetch_read(self.buckets.as_ptr().wrapping_add(self.home(remainder)));
        }
    }

    /// How many slots there are, with a key or without.
    pub(crate) fn slots(&self) -> usize {
        self.buckets.len() * SLOTS
    }

    /// Which of the slots holds `remainder`, if any does.
    #[inline(always)]
    pub(crate) fn slot_of(&self, simd: impl Simd, remainder: u64) -> Option<usize> {
        if self.len == 0 {
            return None;
        }
        let (found, slot) = self.find(simd, remainder);
        found.then_some(slot)
    }

    /// The slots that hold a key, and the remainder of each.
    pub(crate) fn remainders(&self) -> impl Iterator<Item = (usize, u64)> + '_ {
        let slots = self.buckets.iter().flat_map(|bucket| bucket.0.iter());
        let held = slots.enumerate().filter(|&(_, &slot)| slot != 0);
        held.map(|(index, &slot)| (index, slot >> self.layout.count_bits))
    }

    /// Ensure room for `additional` more distinct keys without growing.
    pub(crate) fn try_reserve(&mut self, additional: usize) -> Result<(), Error> {
        let needed = self
            .len
            .checked_add(additional)
            .ok_or(Error::ReserveFailed)?;
        if needed <= self.grow_at {
            return Ok(());
        }
        let slots = needed
            .checked_mul(16)
            .ok_or(Error::ReserveFailed)?
            .div_ceil(Load::Sparse.sixteenths());
        self.resize(slots.div_ceil(SLOTS).max(2))
    }

    #[cold]
    #[inline(never)]
    fn grow(&mut self) -> Result<(), Error> {
        let current = self.buckets.len();
        let buckets = if current < STEADY_BUCKETS / 2 {
            (current * 2).max(2)
        } else if current < STEADY_BUCKETS {
            // Enter the steady phase part of the way through a growth step.
            STEADY_BUCKETS + (((STEADY_BUCKETS / 2) * usize::from(self.stagger)) >> 16)
        } else {
            current
                .checked_add(current / 2)
                .ok_or(Error::ReserveFailed)?
        };
        self.resize(buckets)
    }

    fn resize(&mut self, buckets: usize) -> Result<(), Error> {
        // Allocate everything before replacing the old buckets, so a failed
        // allocation leaves the table unchanged.
        let new = Buckets::zeroed_table(buckets)?;
        let filled = Self::filled(buckets)?;
        let old = std::mem::replace(&mut self.buckets, new);
        self.grow_at = buckets * SLOTS / 16 * Load::Sparse.sixteenths();
        // Old buckets are visited in order, so their new homes are nearly
        // sequential; buckets fill left to right, so stop at the first empty.
        let slots = old
            .iter()
            .flat_map(|bucket| bucket.0.iter().copied().take_while(|&slot| slot != 0));
        self.place(slots, filled);
        Ok(())
    }

    fn filled(buckets: usize) -> Result<Vec<u8>, Error> {
        let mut filled = Vec::new();
        filled.try_reserve_exact(buckets)?;
        filled.resize(buckets, 0);
        Ok(filled)
    }

    /// Put `slots` into empty buckets with room for them. Their keys are
    /// distinct, so each needs only the next free slot at or after its home,
    /// tracked per bucket (in `filled`) instead of searched for.
    fn place(&mut self, slots: impl Iterator<Item = u64>, mut filled: Vec<u8>) {
        for slot in slots {
            let mut index = self.home(slot >> self.layout.count_bits);
            while filled[index] == SLOTS as u8 {
                index += 1;
                if index == filled.len() {
                    index = 0;
                }
            }
            self.buckets[index].0[usize::from(filled[index])] = slot;
            filled[index] += 1;
        }
    }

    /// Locate `remainder`: `(true, slot)` if present, otherwise
    /// `(false, first empty slot)` on its probe path.
    #[inline(always)]
    fn find(&self, simd: impl Simd, remainder: u64) -> (bool, usize) {
        let key = remainder << self.layout.count_bits;
        let key_mask = !self.layout.count_marker();
        let mut bucket = self.home(remainder);
        loop {
            // SAFETY: `home` is below the bucket count, and the wrap below
            // keeps `bucket` in bounds; the load factor guarantees an empty slot.
            let slots = &unsafe { self.buckets.get_unchecked(bucket) }.0;
            let (matches, empty) = bucket_masks_8(simd, slots, key, key_mask);
            // Slots fill left to right and are never removed, so a stored key
            // precedes every empty slot; clear empties that compare equal to 0.
            let matches = matches & !empty;
            if matches != 0 {
                return (
                    true,
                    bucket * SLOTS + (matches.trailing_zeros() / MASK_BITS) as usize,
                );
            }
            if empty != 0 {
                return (
                    false,
                    bucket * SLOTS + (empty.trailing_zeros() / MASK_BITS) as usize,
                );
            }
            bucket += 1;
            if bucket == self.buckets.len() {
                bucket = 0;
            }
        }
    }

    /// # Safety
    /// `index` must be below `buckets.len() * SLOTS`.
    #[inline(always)]
    unsafe fn slot_mut(&mut self, index: usize) -> &mut u64 {
        // SAFETY: guaranteed by the caller.
        unsafe {
            self.buckets
                .get_unchecked_mut(index / SLOTS)
                .0
                .get_unchecked_mut(index % SLOTS)
        }
    }

    /// Add `delta` (at least 1) to the count of `remainder`.
    #[inline(always)]
    pub(crate) fn add(
        &mut self,
        simd: impl Simd,
        remainder: u64,
        delta: u64,
        overflow: Overflow,
    ) -> Result<(), Error> {
        debug_assert!(delta > 0 && remainder <= self.layout.remainder_mask());
        if self.len >= self.grow_at {
            self.grow()?;
        }
        let (marker, count_bits) = (self.layout.count_marker(), self.layout.count_bits);
        let (found, index) = self.find(simd, remainder);
        // SAFETY: `find` returns an in-bounds slot.
        let slot_ref = unsafe { self.slot_mut(index) };
        let slot = *slot_ref;
        let small = slot & marker;
        if found && small != marker && delta < marker - small {
            *slot_ref = slot + delta;
            return Ok(());
        }
        if !found && delta < marker {
            *slot_ref = (remainder << count_bits) | delta;
            self.len += 1;
            return Ok(());
        }
        self.add_large(remainder, index, found, delta, overflow)
    }

    // Counts at or above the small-count marker live in the overflow map.
    #[cold]
    #[inline(never)]
    fn add_large(
        &mut self,
        remainder: u64,
        index: usize,
        found: bool,
        delta: u64,
        mode: Overflow,
    ) -> Result<(), Error> {
        let marker = self.layout.count_marker();
        // SAFETY: `index` came from `find`.
        let slot = unsafe { *self.slot_mut(index) };
        if found && slot & marker == marker {
            let count = self.overflow.get_mut(&remainder).expect("marked count");
            return match count.checked_add(delta) {
                Some(sum) => {
                    *count = sum;
                    Ok(())
                }
                None => {
                    if mode == Overflow::Saturate {
                        *count = u64::MAX;
                    }
                    Err(Error::CountOverflow)
                }
            };
        }
        let current = if found { slot & marker } else { 0 };
        let (count, result) = match current.checked_add(delta) {
            Some(sum) => (sum, Ok(())),
            None if mode == Overflow::Saturate => (u64::MAX, Err(Error::CountOverflow)),
            None => return Err(Error::CountOverflow),
        };
        self.overflow.try_reserve(1)?;
        self.overflow.insert(remainder, count);
        // SAFETY: as above.
        unsafe { *self.slot_mut(index) = (remainder << self.layout.count_bits) | marker };
        if !found {
            self.len += 1;
        }
        result
    }

    /// Insert a key known to the caller only by remainder, failing with
    /// `Ok(false)` instead of adding if it is already present.
    #[inline(always)]
    pub(crate) fn insert_new(
        &mut self,
        simd: impl Simd,
        remainder: u64,
        count: u64,
    ) -> Result<bool, Error> {
        if self.len >= self.grow_at {
            self.grow()?;
        }
        if self.find(simd, remainder).0 {
            return Ok(false);
        }
        self.add(simd, remainder, count, Overflow::Reject)?;
        Ok(true)
    }

    /// The remainder and count held by an occupied slot.
    #[inline(always)]
    fn entry(&self, slot: u64) -> (u64, u64) {
        let remainder = slot >> self.layout.count_bits;
        let small = slot & self.layout.count_marker();
        let count = if small == self.layout.count_marker() {
            self.overflow[&remainder]
        } else {
            small
        };
        (remainder, count)
    }

    /// Fill `slots` with the occupied slots in ascending order of their
    /// remainders.
    ///
    /// The table is nearly in that order already: a key's home bucket rises
    /// with its remainder, and a key sits in its home bucket or a little
    /// after it. Each bucket is sorted by itself, without branches; what is
    /// left out of place are the keys that spilled into a later bucket, a
    /// few places from their own. Only keys that were turned away at the
    /// end of the table are far from their place, at its start, and those
    /// are set aside first.
    pub(crate) fn sorted_slots(&self, slots: &mut Vec<u64>) {
        slots.clear();
        // Whole buckets are stored, of which only the occupied part counts.
        slots.reserve(self.len + SLOTS);
        let mut wrapped = Vec::new();
        // A key that wrapped around passed only full buckets, so such keys
        // are found before, or in, the first bucket with an empty slot.
        let mut rest = self.buckets.iter().enumerate();
        for (index, bucket) in rest.by_ref() {
            for &slot in bucket.0.iter().take_while(|&&slot| slot != 0) {
                if self.home(slot >> self.layout.count_bits) > index {
                    wrapped.push(slot);
                } else {
                    slots.push(slot);
                }
            }
            if bucket.0[SLOTS - 1] == 0 {
                break;
            }
        }
        let mut length = slots.len();
        for (_, bucket) in rest {
            // SAFETY: fewer than `self.len` slots have been stored, each an
            // occupied one, and there is room for a bucket more than that.
            // Empty slots are stored last and overwritten by the next
            // bucket, or left beyond the final length.
            unsafe {
                let sorted = sort_bucket(&bucket.0);
                slots
                    .as_mut_ptr()
                    .add(length)
                    .cast::<[u64; SLOTS]>()
                    .write_unaligned(sorted);
                length += bucket.0.iter().filter(|&&slot| slot != 0).count();
                slots.set_len(length);
            }
        }
        slots.extend_from_slice(&wrapped);
        sort_nearly_sorted(slots);
    }

    /// Return the count of `remainder`, or `0` if not present.
    #[inline(always)]
    pub(crate) fn get(&self, simd: impl Simd, remainder: u64) -> u64 {
        if self.len == 0 {
            return 0;
        }
        let (found, index) = self.find(simd, remainder);
        if !found {
            return 0;
        }
        // SAFETY: `find` returns an in-bounds slot index when `self.len > 0`.
        let slot = unsafe {
            *self
                .buckets
                .get_unchecked(index / SLOTS)
                .0
                .get_unchecked(index % SLOTS)
        };
        self.entry(slot).1
    }

    /// Visit the count of every occupied slot without unmixing keys.
    pub(crate) fn for_each_count(&self, mut visit: impl FnMut(u64)) {
        let marker = self.layout.count_marker();
        for bucket in self.buckets.iter() {
            for &slot in bucket.0.iter().take_while(|&&slot| slot != 0) {
                let small = slot & marker;
                let count = if small == marker {
                    self.overflow[&(slot >> self.layout.count_bits)]
                } else {
                    small
                };
                visit(count);
            }
        }
    }

    /// Iterate over `(remainder, count)` pairs in bucket order.
    pub(crate) fn iter(&self) -> Entries<'_> {
        Entries {
            buckets: self.buckets.iter(),
            slots: &[],
            table: self,
        }
    }

    /// Replace every count with `count`; used to construct overflow tests.
    #[cfg(test)]
    pub(crate) fn set_counts(&mut self, count: u64) {
        assert!(count > 0, "stored counts are positive");
        let entries: Vec<_> = self.iter().map(|(remainder, _)| remainder).collect();
        self.buckets
            .iter_mut()
            .for_each(|bucket| *bucket = Bucket([0; SLOTS]));
        self.overflow.clear();
        self.len = 0;
        for remainder in entries {
            self.add(Built, remainder, count, Overflow::Reject).unwrap();
        }
    }
}

/// A bucket's slots in ascending order, the empty (zero) ones last.
///
/// This is the smallest sorting network for eight values: nineteen
/// exchanges, each a minimum and a maximum, with no branch on the data.
#[inline(always)]
fn sort_bucket(bucket: &[u64; SLOTS]) -> [u64; SLOTS] {
    const EXCHANGES: [(usize, usize); 19] = [
        (0, 1),
        (2, 3),
        (4, 5),
        (6, 7),
        (0, 2),
        (1, 3),
        (4, 6),
        (5, 7),
        (1, 2),
        (5, 6),
        (0, 4),
        (3, 7),
        (1, 5),
        (2, 6),
        (1, 4),
        (3, 6),
        (2, 4),
        (3, 5),
        (3, 4),
    ];
    // One less makes zero the largest value and keeps the order of the rest.
    let mut values = bucket.map(|slot| slot.wrapping_sub(1));
    for (low, high) in EXCHANGES {
        let (a, b) = (values[low], values[high]);
        values[low] = a.min(b);
        values[high] = a.max(b);
    }
    values.map(|value| value.wrapping_add(1))
}

/// Sort values of which each is at most a few places from its own.
///
/// An insertion sort does that in time proportional to the distances moved.
/// Should they add up to far more than expected, an ordinary sort finishes.
fn sort_nearly_sorted(values: &mut [u64]) {
    let mut allowance = 32 * values.len() + 1024;
    for index in 1..values.len() {
        let value = values[index];
        let mut at = index;
        while at > 0 && values[at - 1] > value {
            values[at] = values[at - 1];
            at -= 1;
        }
        values[at] = value;
        let moved = index - at;
        if moved > allowance {
            return values.sort_unstable();
        }
        allowance -= moved;
    }
}

/// Iterator over a table's `(remainder, count)` pairs in bucket order.
pub(crate) struct Entries<'a> {
    buckets: std::slice::Iter<'a, Bucket>,
    // Remaining slots of the current bucket.
    slots: &'a [u64],
    table: &'a CompactTable,
}

impl Iterator for Entries<'_> {
    type Item = (u64, u64);

    #[inline]
    fn next(&mut self) -> Option<(u64, u64)> {
        loop {
            // Buckets fill left to right, so the first empty slot ends a bucket.
            if let Some((&slot, rest)) = self.slots.split_first()
                && slot != 0
            {
                self.slots = rest;
                return Some(self.table.entry(slot));
            }
            self.slots = &self.buckets.next()?.0;
        }
    }
}

/// Space for the records of a partition.
#[derive(Default)]
pub(crate) struct PartitionScratch {
    slots: Vec<u64>,
    keys: Vec<u64>,
    counts: Vec<u64>,
}

/// A complete partitioned counter for packed keys.
pub(crate) struct PackedCounts {
    mixer: Mixer,
    layout: Layout,
    tables: Vec<CompactTable>,
    // Reusable buffer for `OrderedAdder`.
    scratch: Vec<(u64, u64)>,
}

impl PackedCounts {
    /// How keys are mixed and split between a table and its slots, and the
    /// number of tables.
    pub(crate) fn shape(k: usize, desired_partition_bits: u32) -> (Mixer, Layout, usize) {
        let bits = key_bits(k);
        let partition_bits = partition_bits(bits, desired_partition_bits);
        let remainder_bits = bits - partition_bits;
        let layout = Layout {
            remainder_bits,
            count_bits: 64 - remainder_bits,
        };
        (Mixer::new(bits, SEED), layout, 1 << partition_bits)
    }

    /// Create `2^partition_bits(..)` empty tables with room for `capacity`
    /// distinct keys in total.
    pub(crate) fn with_capacity(
        k: usize,
        desired_partition_bits: u32,
        capacity: usize,
    ) -> Result<Self, Error> {
        let (mixer, layout, partitions) = Self::shape(k, desired_partition_bits);
        let mut tables = Vec::new();
        tables.try_reserve_exact(partitions)?;
        for index in 0..partitions {
            let mut table = CompactTable::staggered(layout, index, partitions);
            let share = capacity / partitions + usize::from(index < capacity % partitions);
            table.try_reserve(share)?;
            tables.push(table);
        }
        Ok(Self {
            mixer,
            layout,
            tables,
            scratch: Vec::new(),
        })
    }

    pub(crate) fn from_tables(mixer: Mixer, layout: Layout, tables: Vec<CompactTable>) -> Self {
        Self {
            mixer,
            layout,
            tables,
            scratch: Vec::new(),
        }
    }

    pub(crate) fn mixer(&self) -> Mixer {
        self.mixer
    }

    pub(crate) fn layout(&self) -> Layout {
        self.layout
    }

    pub(crate) fn into_tables(self) -> Vec<CompactTable> {
        self.tables
    }

    pub(crate) fn tables(&self) -> &[CompactTable] {
        &self.tables
    }

    pub(crate) fn len(&self) -> usize {
        self.tables.iter().map(CompactTable::len).sum()
    }

    /// Partition index and stored remainder of `key`.
    #[inline(always)]
    pub(crate) fn route(&self, key: u64) -> (usize, u64) {
        route(self.mixer, self.layout, key)
    }

    /// Recover the key stored as `remainder` in partition `partition`.
    #[inline(always)]
    pub(crate) fn key(&self, partition: usize, remainder: u64) -> u64 {
        self.mixer
            .unmix(((partition as u64) << self.layout.remainder_bits) | remainder)
    }

    /// Return the count of `key`, or `0` if not present.
    #[inline(always)]
    pub(crate) fn get(&self, key: u64) -> u64 {
        let (partition, remainder) = self.route(key);
        self.tables[partition].get(Built, remainder)
    }

    /// Add `delta` to `key`, leaving its count unchanged on overflow.
    pub(crate) fn add_key(&mut self, key: u64, delta: u64) -> Result<(), Error> {
        let (partition, remainder) = self.route(key);
        self.tables[partition].add(Built, remainder, delta, Overflow::Reject)
    }

    /// Insert keys that a table does not have, given as their remainders
    /// there: whether it had none of them.
    ///
    /// A table that holds no more than it is given is first made large
    /// enough for all of them. Keys in ascending order, as a database in the
    /// order of its values has them, are slow to insert into a table that
    /// grows meanwhile: while it is small they all belong at its start, and
    /// each is put after all the others.
    ///
    /// A table that holds more grows as it does otherwise, rather than for
    /// every few keys. Those are all over it, as in a database in the order
    /// of minimizers, so where each goes is fetched ahead.
    pub(crate) fn insert_table(
        &mut self,
        partition: usize,
        entries: &[(u64, u64)],
    ) -> Result<bool, Error> {
        let table = &mut self.tables[partition];
        let scattered = entries.len() < table.len();
        if !scattered {
            table.try_reserve(entries.len())?;
        }
        vectorized!(simd => {
            for batch in entries.chunks(32) {
                if scattered {
                    batch.iter().for_each(|&(remainder, _)| table.prefetch(simd, remainder));
                }
                for &(remainder, count) in batch {
                    if !table.insert_new(simd, remainder, count)? {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        })
    }

    /// One partition's `(mixed key, count)` pairs in ascending order of the
    /// mixed key, which is also the order of partitions. `slots` is scratch
    /// space.
    pub(crate) fn sorted_partition<'a>(
        &'a self,
        partition: usize,
        slots: &'a mut Vec<u64>,
    ) -> impl Iterator<Item = (u64, u64)> + 'a {
        let table = &self.tables[partition];
        table.sorted_slots(slots);
        let base = (partition as u64) << self.layout.remainder_bits;
        slots.iter().map(move |&slot| {
            let (remainder, count) = table.entry(slot);
            (base | remainder, count)
        })
    }

    /// One partition's mixed keys and counts, as [`Self::sorted_partition`]
    /// has them, of the entries whose counts match `filter`. The counts of all
    /// are added to `tally`.
    pub(crate) fn filtered_partition<'a>(
        &self,
        partition: usize,
        filter: CountFilter,
        tally: &mut Tally,
        scratch: &'a mut PartitionScratch,
    ) -> (&'a [u64], &'a [u64]) {
        let PartitionScratch {
            slots,
            keys,
            counts,
        } = scratch;
        keys.clear();
        counts.clear();
        for (mixed, count) in self.sorted_partition(partition, slots) {
            keys.push(mixed);
            counts.push(count);
        }
        tally.add_all(counts);
        if !filter.is_all() {
            let mut kept = 0;
            for index in 0..keys.len() {
                (keys[kept], counts[kept]) = (keys[index], counts[index]);
                kept += usize::from(filter.matches(counts[kept]));
            }
            keys.truncate(kept);
            counts.truncate(kept);
        }
        (keys, counts)
    }

    /// Iterate over every `(key, count)` pair.
    pub(crate) fn entries(&self) -> impl Iterator<Item = (u64, u64)> + '_ {
        self.filtered_entries(|_| true)
    }

    /// Iterate over `(key, count)` pairs whose count satisfies `predicate`,
    /// checking counts before unmixing keys.
    pub(crate) fn filtered_entries(
        &self,
        predicate: impl Fn(u64) -> bool + Copy + 'static,
    ) -> impl Iterator<Item = (u64, u64)> + '_ {
        (0..self.tables.len()).flat_map(move |partition| {
            self.tables[partition]
                .iter()
                .filter(move |&(_, count)| predicate(count))
                .map(move |(remainder, count)| (self.key(partition, remainder), count))
        })
    }

    #[cfg(test)]
    pub(crate) fn tables_mut(&mut self) -> &mut [CompactTable] {
        &mut self.tables
    }

    /// Start counting a sequence of keys in order; see [`OrderedAdder`].
    pub(crate) fn adder(&mut self) -> OrderedAdder<'_> {
        let mut pending = std::mem::take(&mut self.scratch);
        pending.clear();
        OrderedAdder {
            mixer: self.mixer,
            counts: self,
            pending,
        }
    }
}

/// Prefetch distance for buffered updates: enough outstanding prefetches to
/// hide DRAM latency, few enough that prefetched lines are still cached.
const AHEAD: usize = 16;
/// Keys buffered by an `OrderedAdder` before they are applied.
const ORDERED_CHUNK: usize = 64 * 1024;

/// Counts keys in submission order. Keys are first mixed into a buffer, with
/// consecutive equal keys combined, then applied in order while prefetching
/// each key's bucket `AHEAD` updates in advance. Keeping extraction and table
/// updates in separate tight loops lets each one optimize well.
///
/// On overflow, keys before the overflowing one remain counted, that key
/// saturates exactly as single increments would, and later keys (including
/// any still buffered when the adder is dropped) are not counted. Call
/// `finish` to apply buffered keys.
pub(crate) struct OrderedAdder<'a> {
    mixer: Mixer,
    counts: &'a mut PackedCounts,
    // (mixed key, consecutive increments), in submission order.
    pending: Vec<(u64, u64)>,
}

impl OrderedAdder<'_> {
    #[inline(always)]
    pub(crate) fn push(&mut self, key: u64) -> Result<(), Error> {
        let mixed = self.mixer.mix(key);
        match self.pending.last_mut() {
            Some(last) if last.0 == mixed => last.1 += 1,
            _ => {
                if self.pending.len() == ORDERED_CHUNK {
                    self.apply()?;
                }
                self.pending.push((mixed, 1));
            }
        }
        Ok(())
    }

    #[inline(never)]
    fn apply(&mut self) -> Result<(), Error> {
        let layout = self.counts.layout;
        let tables = &mut self.counts.tables;
        let split = |mixed: u64| {
            (
                (mixed >> layout.remainder_bits) as usize,
                mixed & layout.remainder_mask(),
            )
        };
        let result = vectorized!(simd => {
            for index in 0..self.pending.len() {
                if let Some(&(ahead, _)) = self.pending.get(index + AHEAD) {
                    let (partition, remainder) = split(ahead);
                    tables[partition].prefetch(simd, remainder);
                }
                let (mixed, delta) = self.pending[index];
                let (partition, remainder) = split(mixed);
                tables[partition].add(simd, remainder, delta, Overflow::Saturate)?;
            }
            Ok(())
        });
        self.pending.clear();
        result
    }

    pub(crate) fn finish(mut self) -> Result<(), Error> {
        self.apply()
    }
}

impl Drop for OrderedAdder<'_> {
    fn drop(&mut self) {
        // Return the buffer for reuse; unapplied keys are discarded.
        self.counts.scratch = std::mem::take(&mut self.pending);
    }
}

#[inline(always)]
pub(crate) fn route(mixer: Mixer, layout: Layout, key: u64) -> (usize, u64) {
    let mixed = mixer.mix(key);
    (
        (mixed >> layout.remainder_bits) as usize,
        mixed & layout.remainder_mask(),
    )
}

/// The seed of every counter's mixer. It is the same in every run, so that
/// the order of mixed keys, in which tables are written out, is the same in
/// every output of the same k-mers (see `crate::database`).
pub(crate) const SEED: u64 = 0x6b62_6f6c_7420_7632;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::random;

    #[test]
    fn mixing_is_invertible_for_every_width() {
        let mut state = 7_u64;
        for bits in (2..=64).step_by(2) {
            let mixer = Mixer::new(bits, state);
            let mask = u64::MAX >> (64 - bits);
            for _ in 0..2000 {
                random(&mut state);
                let key = state & mask;
                let mixed = mixer.mix(key);
                assert!(mixed <= mask);
                assert_eq!(mixer.unmix(mixed), key, "bits={bits}");
            }
        }
        // Small widths are permutations.
        for bits in [2, 4, 6, 8] {
            let mixer = Mixer::new(bits, 3);
            let mut seen = vec![false; 1 << bits];
            for key in 0..1_u64 << bits {
                seen[mixer.mix(key) as usize] = true;
            }
            assert!(seen.into_iter().all(|seen| seen));
        }
    }

    #[test]
    fn bucket_masks_match_a_scalar_search() {
        let mut state = 11_u64;
        let mut random = move || {
            random(&mut state)
        };
        // All bits of one slot's part of a mask.
        let slot_mask = u64::MAX >> (64 - MASK_BITS);
        for count_bits in [10_u32, 12, 15, 32, 59] {
            let key_mask = u64::MAX << count_bits;
            for _ in 0..4000 {
                let key = random() & key_mask;
                let mut bucket = Bucket([0; SLOTS]);
                for slot in &mut bucket.0 {
                    *slot = match random() % 4 {
                        0 => 0,
                        // The key with an arbitrary count.
                        1 => key | (random() & !key_mask),
                        // Another key.
                        2 => (random() & key_mask) | 1,
                        // The key with a single bit changed, in either half
                        // of the word.
                        _ => {
                            (key ^ (1 << (count_bits + (random() % 64) as u32 % (64 - count_bits))))
                                | 1
                        }
                    };
                }
                let built = bucket_masks_8(Built, &bucket.0, key, key_mask);
                let (matches, empty) =
                    vectorized!(simd => bucket_masks_8(simd, &bucket.0, key, key_mask));
                assert_eq!(built, (matches, empty));
                for (index, &slot) in bucket.0.iter().enumerate() {
                    let shift = index as u32 * MASK_BITS;
                    let expected = |set: bool| if set { slot_mask } else { 0 };
                    assert_eq!(
                        (matches >> shift) & slot_mask,
                        expected(slot & key_mask == key),
                        "match in slot {index}, count_bits={count_bits}"
                    );
                    assert_eq!(
                        (empty >> shift) & slot_mask,
                        expected(slot == 0),
                        "empty in slot {index}, count_bits={count_bits}"
                    );
                }
                // Nothing beyond the eight slots.
                let beyond = SLOTS as u32 * MASK_BITS;
                assert_eq!(matches.checked_shr(beyond).unwrap_or(0), 0);
                assert_eq!(empty.checked_shr(beyond).unwrap_or(0), 0);
            }
        }
    }

    #[test]
    fn tables_count_exactly_through_growth_and_large_counts() {
        for (k, partition_bits) in [(1, 10), (5, 3), (16, 10), (31, 10), (32, 10), (32, 0)] {
            let mut counts =
                PackedCounts::with_capacity(k, partition_bits, 0).unwrap();
            let marker = counts.layout().count_marker();
            let mut expected = HashMap::new();
            let mask = u64::MAX >> (64 - key_bits(k));
            let mut state = 99_u64;
            for step in 0..60_000_u64 {
                random(&mut state);
                let key = state & mask & if step % 3 == 0 { 0xff } else { u64::MAX };
                // Occasionally exceed the small-count field (bounded so that
                // 60 such updates cannot overflow u64 for k = 1).
                let delta = if step % 1000 == 0 {
                    (marker + 1).min(1 << 40) + step
                } else {
                    1
                };
                counts.add_key(key, delta).unwrap();
                *expected.entry(key).or_insert(0) += delta;
            }
            assert_eq!(counts.len(), expected.len());
            let actual: HashMap<_, _> = counts.entries().collect();
            assert_eq!(actual, expected, "k={k}");
        }
    }

    #[test]
    fn truncated_buckets_keep_what_is_before_the_cut() {
        // Mapped, with whole pages after the cut and without; and too few
        // buckets to be mapped, before or after, which stay as they are.
        for (len, cuts) in [(1 << 20, &[900_000, 899_999, 70_000, 4096, 5000][..]), (100, &[50, 0])] {
            let mut buckets = Buckets::<u64>::zeroed(len).unwrap();
            for (index, bucket) in buckets.iter_mut().enumerate() {
                *bucket = index as u64;
            }
            for &cut in cuts {
                let before = buckets.len();
                buckets.truncate(cut);
                assert!(buckets.len() == cut.min(before) || buckets.len() == before);
                assert!(buckets.iter().enumerate().all(|(index, &bucket)| bucket == index as u64));
                // What is left can be written, up to its end.
                let last = buckets.len() - 1;
                buckets[last] = last as u64;
            }
            assert!(buckets.len() < len || len == 100);
        }
    }

    #[test]
    fn blocks_give_back_items_in_order_across_block_sizes() {
        // Twelve bytes: no block size is a multiple of it.
        let item = |at: u32| [at, at.wrapping_mul(7), !at];
        for chunks in [&[1_usize][..], &[0, 341, 1, 342, 5000], &[7; 400], &[70_000, 3]] {
            let mut blocks = Blocks::default();
            let mut next = 0;
            for &chunk in chunks {
                blocks.extend((next..next + chunk as u32).map(item)).unwrap();
                next += chunk as u32;
                assert_eq!(blocks.len(), next as usize);
            }
            assert!(blocks.into_items().eq((0..next).map(item)), "{chunks:?}");
        }
        assert_eq!(Blocks::<u64>::default().into_items().count(), 0);
    }

    #[test]
    fn tables_built_at_once_hold_what_was_added() {
        for (k, partition_bits, keys) in [(31, 3, 50_000), (32, 2, 9_000), (6, 2, 700), (31, 1, 1)] {
            let (mixer, layout, partitions) = PackedCounts::shape(k, partition_bits);
            let mut slots: Vec<TableSlots> = (0..partitions).map(|_| TableSlots::default()).collect();
            let mut expected = HashMap::new();
            let mut state = 3_u64;
            for step in 0..keys {
                random(&mut state);
                let key = state & (u64::MAX >> (64 - key_bits(k)));
                // Below, at and beyond what a slot holds.
                let count = match step % 100 {
                    0 => u64::MAX,
                    1 => layout.count_marker(),
                    _ => 1 + step % 50,
                };
                if expected.contains_key(&key) {
                    continue;
                }
                expected.insert(key, count);
                let mixed = mixer.mix(key);
                slots[(mixed >> layout.remainder_bits) as usize]
                    .extend(layout, &[mixed], &[count])
                    .unwrap();
            }
            let tables = slots
                .into_iter()
                .enumerate()
                .map(|(index, slots)| slots.build(layout, index, partitions).unwrap())
                .collect();
            let mut counts = PackedCounts::from_tables(mixer, layout, tables);
            assert_eq!(counts.len(), expected.len());
            assert_eq!(counts.entries().collect::<HashMap<_, _>>(), expected, "k={k}");
            for (&key, &count) in &expected {
                assert_eq!(counts.get(key), count);
            }
            // They grow like any other.
            for key in (0..1000).filter(|key| k > 6 && !expected.contains_key(key)) {
                counts.add_key(key, 2).unwrap();
                assert_eq!(counts.get(key), 2);
            }
        }
    }

    #[test]
    fn sorted_partitions_ascend_through_growth_wrapping_and_large_counts() {
        let mut state = 5_u64;
        let mut random = move || {
            random(&mut state)
        };
        let mut slots = Vec::new();
        for (k, partition_bits, keys) in [
            (31, 10, 300_000_u64),
            (31, 2, 70_000),
            (9, 3, 100_000),
            (3, 1, 500),
        ] {
            let mut counts = PackedCounts::with_capacity(k, partition_bits, 0).unwrap();
            let mask = u64::MAX >> (64 - key_bits(k));
            let mut wrapped = 0;
            for step in 0..keys {
                // Counts beyond the slot's field now and then.
                let delta = if step % 1000 == 0 { 1 << 20 } else { 1 };
                counts.add_key(random() & mask, delta).unwrap();
                // Small tables are checked at every size they pass through,
                // large ones at each doubling.
                let check = step < 20_000 && step % 997 == 0 || step.is_power_of_two();
                if !check && step + 1 != keys {
                    continue;
                }
                let mut expected: Vec<(u64, u64)> = counts
                    .entries()
                    .map(|(key, count)| (counts.mixer.mix(key), count))
                    .collect();
                expected.sort_unstable();
                let mut actual = Vec::new();
                for partition in 0..counts.tables.len() {
                    let table = &counts.tables[partition];
                    // Keys turned away at the table's end sit at its start.
                    wrapped += table
                        .iter()
                        .take(8)
                        .filter(|&(remainder, _)| table.home(remainder) + 1 == table.buckets.len())
                        .count();
                    actual.extend(counts.sorted_partition(partition, &mut slots));
                }
                assert!(actual == expected, "k={k} step={step}");
            }
            assert!(k == 3 || wrapped > 0, "k={k}: no table wrapped around");
        }
        // A bucket sorts whatever it holds, empty slots last.
        for _ in 0..2000 {
            let filled = (random() % 9) as usize;
            let mut bucket = [0; SLOTS];
            for slot in &mut bucket[..filled] {
                *slot = random() | 1;
            }
            let mut expected = bucket[..filled].to_vec();
            expected.sort_unstable();
            expected.resize(SLOTS, 0);
            assert_eq!(sort_bucket(&bucket).as_slice(), expected);
        }
        // Values far from their places still end up sorted.
        let mut reversed: Vec<u64> = (0..5000).rev().collect();
        sort_nearly_sorted(&mut reversed);
        assert!(reversed.is_sorted());
    }

    #[test]
    fn overflow_rejects_or_saturates() {
        let mut counts = PackedCounts::with_capacity(31, 10, 0).unwrap();
        counts.add_key(5, u64::MAX - 1).unwrap();
        assert_eq!(counts.add_key(5, 2), Err(Error::CountOverflow));
        assert_eq!(counts.entries().collect::<Vec<_>>(), [(5, u64::MAX - 1)]);
        let mut adder = counts.adder();
        let result = [9, 5, 5, 5, 9]
            .into_iter()
            .try_for_each(|key| adder.push(key))
            .and_then(|()| adder.finish());
        assert_eq!(result, Err(Error::CountOverflow));
        let mut entries = counts.entries().collect::<Vec<_>>();
        entries.sort_unstable();
        assert_eq!(entries, [(5, u64::MAX), (9, 1)]);
        let ((held, five), (new, six)) = (counts.route(5), counts.route(6));
        assert!(!counts.insert_table(held, &[(five, 1)]).unwrap());
        assert!(counts.insert_table(new, &[(six, 1)]).unwrap());
    }
}
