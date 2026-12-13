//! The instructions of x86-64 processors that a build does not count on, used
//! where the processor has them.
//!
//! A build for x86-64 runs on every such processor, the oldest of which have
//! vectors of 16 bytes and few instructions for them. Those since about 2013
//! (2015 for AMD's) have AVX2, with vectors of 32 bytes, BMI2, whose shifts
//! take any register, and POPCNT. [`vectorized`] compiles a loop twice, for
//! both, and decides when it is reached which to run.
//!
//! What is in such a loop has to be inlined into it to be compiled with it:
//! whatever takes a [`Simd`], to choose between two versions of itself, is
//! `#[inline(always)]`. So it is whole loops that are chosen, and not the few
//! instructions in them that differ, which a call would cost more than.
//!
//! AVX-512 is used only by builds for processors that have it (`-C
//! target-cpu=native`): some lower their clock for it.
//!
//! Other processors have one version of everything: NEON is part of every
//! aarch64 processor.

/// The instructions that there are.
pub(crate) trait Simd: Copy {
    /// Whether AVX2, BMI1, BMI2, LZCNT, MOVBE and POPCNT are among them.
    #[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
    const AVX2: bool;
}

/// Those that the build counts on.
#[derive(Clone, Copy)]
pub(crate) struct Built;

impl Simd for Built {
    const AVX2: bool = cfg!(target_feature = "avx2");
}

/// Those of x86-64-v3. There is one of these only if the processor has them.
#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy)]
pub(crate) struct Avx2(());

#[cfg(target_arch = "x86_64")]
impl Simd for Avx2 {
    const AVX2: bool = true;
}

#[cfg(target_arch = "x86_64")]
impl Avx2 {
    /// `None` too if `MERKAT_NO_AVX2` is set in the environment, to test and
    /// to time the code for other processors, unless the build counts on them.
    #[inline(always)]
    pub(crate) fn detect() -> Option<Self> {
        const BUILT: bool = cfg!(all(
            target_feature = "avx2",
            target_feature = "bmi1",
            target_feature = "bmi2",
            target_feature = "lzcnt",
            target_feature = "movbe",
            target_feature = "popcnt",
        ));
        if BUILT {
            return Some(Self(()));
        }
        use std::sync::atomic::{AtomicU8, Ordering};
        /// 0 until it is known, then 1 if there are, and 2 if not.
        static FOUND: AtomicU8 = AtomicU8::new(0);
        #[cold]
        fn find() -> u8 {
            use std::arch::is_x86_feature_detected as has;
            let found = has!("avx2")
                && has!("bmi1")
                && has!("bmi2")
                && has!("lzcnt")
                && has!("movbe")
                && has!("popcnt")
                && std::env::var_os("MERKAT_NO_AVX2").is_none_or(|value| value.is_empty());
            let found = if found { 1 } else { 2 };
            FOUND.store(found, Ordering::Relaxed);
            found
        }
        let found = match FOUND.load(Ordering::Relaxed) {
            0 => find(),
            found => found,
        };
        (found == 1).then_some(Self(()))
    }
}

/// Evaluate an expression as the build has it.
#[inline(always)]
pub(crate) fn plain<T>(work: impl FnOnce() -> T) -> T {
    work()
}

/// Evaluate an expression with the best instructions that the processor has,
/// which are the [`Simd`] that it is given. A `return` or `?` in it leaves
/// the expression, not the function that it is in.
macro_rules! vectorized {
    ($simd:ident => $work:expr) => {{
        #[cfg(target_arch = "x86_64")]
        {
            /// # Safety
            /// The processor must have the instructions.
            // `work` is called nowhere else, so it is inlined.
            #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,movbe,popcnt")]
            unsafe fn enabled<T>(work: impl FnOnce() -> T) -> T {
                work()
            }
            match $crate::simd::Avx2::detect() {
                Some($simd) => {
                    let work = || $work;
                    // SAFETY: the processor has them, as there is a `$simd`.
                    unsafe { enabled(work) }
                }
                None => {
                    let $simd = $crate::simd::Built;
                    $crate::simd::plain(|| $work)
                }
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let $simd = $crate::simd::Built;
            $crate::simd::plain(|| $work)
        }
    }};
}
pub(crate) use vectorized;
