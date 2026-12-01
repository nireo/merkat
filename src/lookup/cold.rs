//! Batches of lookups in a database that is not in memory.
//!
//! Touching the pages of a mapping reads one at a time on every thread, which
//! leaves a fast disk idle, and where they have to make room for each other
//! takes many times as long as the disk does. So a batch is sorted by where
//! its blocks are, blocks that are near each other are read together, and many
//! such reads are under way at the same time. Large batches end up reading
//! the file from its start to its end.

use std::fs::File;
use std::io;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{Database, Wanted, count_in, damaged};
use crate::block::LOOKUP_SLACK;
use crate::memory::total_memory;

/// The fewest lookups that it is done for.
pub(super) const LEAST: usize = 256;
/// Of which one of so many is looked at, up to [`SAMPLES`], to find whether
/// what they need is in memory.
const SAMPLED: usize = 256;
const SAMPLES: usize = 64;
/// Lookups that are sorted at a time: sixteen bytes each.
const BATCH: usize = 1 << 24;
/// Reads under way at the same time.
const READERS: usize = 64;
/// Bytes between two blocks for which they are read together: fewer than a
/// disk reads in the time that it takes for one more read.
const GAP: u64 = 32 << 10;
/// Bytes read together, unless a block is larger.
const READ: u64 = 256 << 10;
/// What offsets and lengths of reads are multiples of.
const ALIGN: u64 = 16 << 10;
/// Lookups that a thread finds the blocks of at a time.
const PIECE: usize = 32;

/// A block that is needed.
#[derive(Clone, Copy)]
struct Needed {
    at: u64,
    bytes: u32,
    /// Which lookup of the batch needs it.
    index: u32,
}

impl Needed {
    fn end(&self) -> u64 {
        self.at + u64::from(self.bytes)
    }
}

/// The file of a database, to read parts of.
pub(super) struct Source {
    file: File,
}

impl Source {
    pub(super) fn new(file: File) -> Self {
        // What is larger than memory would only push out what others need.
        let large = file
            .metadata()
            .is_ok_and(|data| data.len() > total_memory() / 2);
        if large {
            crate::disk::bypass_cache(&file);
        }
        Self { file }
    }

    pub(super) fn file(&self) -> &File {
        &self.file
    }

    /// Read at `offset`, up to the end of the file.
    fn read(&self, mut target: &mut [u8], mut offset: u64) -> io::Result<()> {
        while !target.is_empty() {
            match crate::pargz::read_at(&self.file, target, offset) {
                Ok(0) => break,
                Ok(length) => {
                    target = &mut target[length..];
                    offset += length as u64;
                }
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
        Ok(())
    }
}

/// Whether the page that `address` is in, of a mapping, is in memory. Where
/// that cannot be told it is taken to be.
fn is_resident(address: *const u8) -> bool {
    #[cfg(unix)]
    {
        // SAFETY: sysconf has no preconditions.
        let page = unsafe { libc::sysconf(libc::_SC_PAGESIZE) } as usize;
        let start = address.wrapping_sub(address as usize % page);
        let mut state = 1_u8;
        // SAFETY: the range is one page, for which one byte is written.
        let result = unsafe { libc::mincore(start.cast_mut().cast(), 1, (&raw mut state).cast()) };
        result != 0 || state & 1 != 0
    }
    #[cfg(not(unix))]
    {
        let _ = address;
        true
    }
}

#[repr(C, align(16384))]
#[derive(Clone, Copy)]
struct Page([u8; ALIGN as usize]);

/// Memory to read into, aligned as it is best for reads past the cache.
struct Buffer(Vec<Page>);

impl Buffer {
    /// At least `bytes` of it, and what may be read past a block besides.
    fn get(&mut self, bytes: usize) -> &mut [u8] {
        let pages = (bytes + LOOKUP_SLACK).div_ceil(ALIGN as usize);
        if self.0.len() < pages {
            self.0.resize(pages, Page([0; ALIGN as usize]));
        }
        let pages = &mut self.0[..pages];
        // SAFETY: pages are arrays of bytes, without padding.
        unsafe { std::slice::from_raw_parts_mut(pages.as_mut_ptr().cast(), size_of_val(pages)) }
    }
}

impl Database {
    /// Whether the blocks of a batch of lookups are mostly not in memory.
    pub(super) fn is_cold(&self, keys: &impl Wanted, lookups: usize) -> bool {
        let samples = (lookups / SAMPLED).clamp(1, SAMPLES);
        let missing = (0..samples).filter(|sample| {
            let entry = self.entry(keys.sought(sample * (lookups / samples)));
            // The directory would be read for it.
            !is_resident(entry.at)
                || matches!(self.block(&entry), (Some(block), _)
                    if !is_resident(self.map.as_ptr().wrapping_add(block.at as usize)))
        });
        missing.count() * 16 > samples
    }

    /// Look up what is not in memory, as [`Database::look_up`] does.
    pub(super) fn look_up_cold(&self, keys: &impl Wanted, counts: &mut [u64]) -> io::Result<()> {
        for (batch, counts) in counts.chunks_mut(BATCH).enumerate() {
            let first = batch * BATCH;
            let mut needed = self.find_blocks(keys, first, counts.len())?;
            needed.sort_unstable_by_key(|needed| needed.at);
            for (index, count) in self.read_blocks(keys, first, &needed)? {
                counts[index as usize] = count;
            }
        }
        Ok(())
    }

    /// The blocks that lookups need. (The directory may have to be read for
    /// it, so this takes as many threads as reading the blocks.)
    fn find_blocks(
        &self,
        keys: &impl Wanted,
        first: usize,
        lookups: usize,
    ) -> io::Result<Vec<Needed>> {
        let next = AtomicUsize::new(0);
        let pieces = on_threads(lookups.div_ceil(PIECE), || {
            let mut found = Vec::new();
            loop {
                let start = next.fetch_add(PIECE, Ordering::Relaxed);
                if start >= lookups {
                    return Ok(found);
                }
                for index in start..lookups.min(start + PIECE) {
                    match self.block(&self.entry(keys.sought(first + index))) {
                        (Some(block), _) => found.push(Needed {
                            at: block.at,
                            bytes: block.bytes,
                            index: index as u32,
                        }),
                        (None, false) => {}
                        (None, true) => return Err(damaged()),
                    }
                }
            }
        })?;
        Ok(pieces.concat())
    }

    /// Read blocks, sorted by where they are, and find the counts of the
    /// lookups that need them.
    fn read_blocks(
        &self,
        keys: &impl Wanted,
        first: usize,
        needed: &[Needed],
    ) -> io::Result<Vec<(u32, u64)>> {
        let next = Mutex::new(0);
        let counts = on_threads(needed.len().div_ceil(4), || {
            let mut buffer = Buffer(Vec::new());
            let mut counts = Vec::new();
            loop {
                let (start, end, needed) = {
                    let mut next = next.lock().map_err(|_| damaged())?;
                    let rest = &needed[*next..];
                    let Some(one) = rest.first() else {
                        return Ok(counts);
                    };
                    let (start, mut end, mut taken) = (one.at / ALIGN * ALIGN, one.end(), 1);
                    for needed in &rest[1..] {
                        if needed.at > end + GAP || needed.end() > start + READ {
                            break;
                        }
                        end = end.max(needed.end());
                        taken += 1;
                    }
                    *next += taken;
                    (start, end, &rest[..taken])
                };
                let length = (end - start).next_multiple_of(ALIGN) as usize;
                let bytes = buffer.get(length);
                self.source.read(&mut bytes[..length], start)?;
                for needed in needed {
                    let index = first + needed.index as usize;
                    let entry = self.entry(keys.sought(index));
                    let block = match self.block(&entry) {
                        (Some(block), _) if block.at == needed.at => block,
                        _ => return Err(damaged()),
                    };
                    let from = (block.at - start) as usize;
                    let place = block.place(&bytes[from..], self.extra);
                    let place = place.ok_or_else(damaged)?;
                    let count = count_in::<true>(&place, entry.offset, keys.extra(index))?;
                    counts.push((needed.index, count));
                }
            }
        })?;
        Ok(counts.concat())
    }
}

/// What `work` returns on each of as many threads as there may be reads, or
/// fewer if there is work for `most`.
fn on_threads<T: Send>(most: usize, work: impl Fn() -> io::Result<T> + Sync) -> io::Result<Vec<T>> {
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..most.min(READERS)).map(|_| scope.spawn(&work)).collect();
        workers.into_iter().map(super::joined).collect()
    })
}
