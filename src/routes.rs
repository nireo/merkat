//! Keys on their way to the packed tables they are of: threads that have keys
//! of every table add them some at a time, as the slots they are going to be,
//! and then each table is built at once, at its final size, while it sits in
//! cache.

use std::io;
use std::sync::Mutex;
use std::thread::ScopedJoinHandle;

use crate::histogram::Pool;
use crate::table::{CompactTable, Layout, Load, TableSlots};
use crate::table_wide::{HighKey, LayoutWide, PackedCountsWide, WideSlots, mix_lo};
use crate::{Error, PACKED_PARTITION_BITS};

/// Keys of a table that a thread holds before it adds them to the others, and
/// long ones.
const HELD: usize = 256;
const HELD_WIDE: usize = 64;

/// What `make` makes of each of `items`, given its index too, in their order,
/// on up to `threads` threads.
pub(crate) fn on_threads<I: Send, T: Send>(
    threads: usize,
    items: Vec<I>,
    make: impl Fn(usize, I) -> T + Sync,
) -> Vec<T> {
    let each = items.len().div_ceil(threads.max(1)).max(1);
    let mut items = items.into_iter().enumerate();
    let mut shares = Vec::new();
    loop {
        let share: Vec<(usize, I)> = items.by_ref().take(each).collect();
        if share.is_empty() {
            break;
        }
        shares.push(share);
    }
    let make = &make;
    let work = move |share: Vec<(usize, I)>| -> Vec<T> {
        share.into_iter().map(|(index, item)| make(index, item)).collect()
    };
    if shares.len() <= 1 {
        return shares.into_iter().flat_map(work).collect();
    }
    std::thread::scope(|scope| {
        let workers: Vec<_> = shares
            .into_iter()
            .map(|share| scope.spawn(move || work(share)))
            .collect();
        let made = workers.into_iter().flat_map(|worker| match worker.join() {
            Ok(made) => made,
            Err(panic) => std::panic::resume_unwind(panic),
        });
        made.collect()
    })
}

/// What `work` returns on each of `workers` threads, at least one.
pub(crate) fn on_workers<T: Send>(
    workers: usize,
    work: impl Fn() -> io::Result<T> + Sync,
) -> io::Result<Vec<T>> {
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..workers.max(1)).map(|_| scope.spawn(&work)).collect();
        workers.into_iter().map(joined).collect()
    })
}

/// What `work` makes of each of `items`, each on a thread of its own but the
/// first, which this thread does.
pub(crate) fn on_each<I: Send, T: Send>(
    items: impl IntoIterator<Item = I>,
    work: impl Fn(I) -> T + Sync,
) -> io::Result<Vec<T>> {
    let mut items = items.into_iter().peekable();
    let Some(first) = items.next() else {
        return Ok(Vec::new());
    };
    if items.peek().is_none() {
        return Ok(vec![work(first)]);
    }
    let work = &work;
    std::thread::scope(|scope| {
        let workers: Vec<_> = items.map(|item| scope.spawn(move || Ok(work(item)))).collect();
        let first = Ok(work(first));
        std::iter::once(first).chain(workers.into_iter().map(joined)).collect()
    })
}

/// What a thread returned.
pub(crate) fn joined<T>(worker: ScopedJoinHandle<'_, io::Result<T>>) -> io::Result<T> {
    worker.join().map_err(|_| io::Error::other(Error::WorkerFailed))?
}

/// The slots of the tables of a [`crate::PackedCounts`], to which threads add
/// keys some at a time.
pub(crate) struct Routes {
    layout: Layout,
    slots: Vec<Mutex<TableSlots>>,
}

/// The keys of one thread that have not been added to those of a [`Routes`].
pub(crate) struct Routed<'a> {
    routes: &'a Routes,
    keys: Vec<Vec<u64>>,
    counts: Vec<Vec<u64>>,
}

impl Routes {
    pub(crate) fn new(layout: Layout, partitions: usize) -> Self {
        Self {
            layout,
            slots: (0..partitions).map(|_| Mutex::default()).collect(),
        }
    }

    pub(crate) fn routed(&self) -> Routed<'_> {
        Routed {
            routes: self,
            keys: self.slots.iter().map(|_| Vec::new()).collect(),
            counts: self.slots.iter().map(|_| Vec::new()).collect(),
        }
    }

    /// Add keys of table `index`, of which at least the remainders are given.
    pub(crate) fn extend(&self, index: usize, keys: &[u64], counts: &[u64]) -> Result<(), Error> {
        let mut slots = self.slots[index].lock().map_err(|_| Error::WorkerFailed)?;
        slots.extend(self.layout, keys, counts)
    }

    /// Add keys as the tables have them, mixed, in ascending order.
    pub(crate) fn extend_sorted(&self, keys: &[u64], counts: &[u64]) -> Result<(), Error> {
        let table_of = |key: u64| (key >> self.layout.remainder_bits) as usize;
        let mut start = 0;
        while let Some(&first) = keys.get(start) {
            let table = table_of(first);
            let end = start + keys[start..].partition_point(|&key| table_of(key) == table);
            self.extend(table, &keys[start..end], &counts[start..end])?;
            start = end;
        }
        Ok(())
    }

    /// The tables of the keys, made on `threads` threads.
    pub(crate) fn build(self, threads: usize) -> Result<Vec<CompactTable>, Error> {
        let (layout, partitions) = (self.layout, self.slots.len());
        let tables = on_threads(threads, self.slots, |index, slots| {
            let slots = slots.into_inner().map_err(|_| Error::WorkerFailed)?;
            slots.build(layout, index, partitions)
        });
        tables.into_iter().collect()
    }
}

impl Routed<'_> {
    /// Add a key as the tables have it, mixed.
    #[inline(always)]
    pub(crate) fn push(&mut self, mixed: u64, count: u64) -> Result<(), Error> {
        let index = (mixed >> self.routes.layout.remainder_bits) as usize;
        self.keys[index].push(mixed);
        self.counts[index].push(count);
        if self.keys[index].len() >= HELD {
            self.flush(index)?;
        }
        Ok(())
    }

    fn flush(&mut self, index: usize) -> Result<(), Error> {
        self.routes.extend(index, &self.keys[index], &self.counts[index])?;
        self.keys[index].clear();
        self.counts[index].clear();
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<(), Error> {
        (0..self.keys.len()).try_for_each(|index| self.flush(index))
    }
}

/// Keys of each table that a thread holds: their `l_rem`, high parts and
/// counts.
type Held<H> = Vec<Vec<(u64, H, u64)>>;

/// As [`Routes`], for the tables of a [`PackedCountsWide`].
pub(crate) struct WideRoutes<H: HighKey> {
    layout: LayoutWide,
    slots: Vec<Mutex<WideSlots<H>>>,
    /// The keys that threads which are done still hold.
    held: Pool<Held<H>>,
}

/// The keys of one thread that have not been added to those of a
/// [`WideRoutes`].
pub(crate) struct RoutedWide<'a, H: HighKey> {
    routes: &'a WideRoutes<H>,
    held: Held<H>,
}

impl<H: HighKey> WideRoutes<H> {
    pub(crate) fn new() -> Self {
        Self {
            layout: LayoutWide::new(PACKED_PARTITION_BITS),
            slots: (0..1 << PACKED_PARTITION_BITS).map(|_| Mutex::default()).collect(),
            held: Pool::default(),
        }
    }

    pub(crate) fn routed(&self) -> RoutedWide<'_, H> {
        let mut held = self.held.take();
        held.resize_with(self.slots.len(), Vec::new);
        RoutedWide { routes: self, held }
    }

    /// The tables of the keys, made on `threads` threads.
    pub(crate) fn build(self, threads: usize) -> Result<PackedCountsWide<H>, Error> {
        let (layout, partitions, held) = (self.layout, self.slots.len(), self.held.gather());
        let tables = on_threads(threads, self.slots, |index, slots| {
            let mut slots = slots.into_inner().map_err(|_| Error::WorkerFailed)?;
            held.iter().try_for_each(|held| slots.extend(layout, &held[index]))?;
            slots.build(layout, Load::Dense, index, partitions)
        });
        let tables = tables.into_iter().collect::<Result<_, _>>()?;
        Ok(PackedCountsWide::from_tables(layout, tables))
    }
}

impl<H: HighKey> RoutedWide<'_, H> {
    /// Add a key of these words, the lowest first.
    #[inline(always)]
    pub(crate) fn push(&mut self, words: &[u64], count: u64) -> Result<(), Error> {
        let layout = self.routes.layout;
        let (hi, lo) = H::of_words(words);
        let mixed = mix_lo(hi, lo);
        let table = (mixed >> layout.l_rem_bits) as usize;
        let held = &mut self.held[table];
        held.push((mixed & layout.l_rem_mask(), hi, count));
        if held.len() >= HELD_WIDE {
            let slots = self.routes.slots[table].lock();
            slots.map_err(|_| Error::WorkerFailed)?.extend(layout, held)?;
            held.clear();
        }
        Ok(())
    }

    /// Leave the keys still held for the next thread, or the tables.
    pub(crate) fn finish(self) {
        self.routes.held.put(self.held);
    }
}
