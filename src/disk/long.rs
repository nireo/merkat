//! What [`DiskCounts`] writes of k-mers of 33 to [`MAX_K`] bases. Bins are cut
//! and counted as for shorter ones, but [`LongUpdates`] count their k-mers, as
//! sort keys of several words, and each output takes them from those.

use std::io::{self, Write};
use std::sync::Mutex;

use super::DiskCounts;
use crate::convert::{KffFile, KmcWriter, Sections};
use crate::database::{Binning, DatabaseHeader, DatabaseWriter, Group, SectionWriter, Summary};
use crate::histogram::{Histogram, Tallies};
use crate::sink::{Output, push_word_rows, push_words_row};
use crate::sortcount::{LongUpdates, Shape};
use crate::sorted::{self, LongBatch, LongSorter};
use crate::superkmer::{BINS, MAX_K};
use crate::table::Load;
use crate::table_wide::{HighKey, LayoutWide, PackedCountsWide, WideSlots, mix_lo};
use crate::{CountFilter, Error, PACKED_PARTITION_BITS, WideCounts};

/// Call `$call::<N, W, R>(...)` for k-mers of `$k` bases: `N` words of a
/// k-mer, `W` of its update and `R` of a record (see [`LongUpdates`]).
macro_rules! by_words {
    ($k:expr, $call:ident($($arg:expr),*)) => {
        match $k.div_ceil(32) {
            2 => $call::<2, 2, 4>($($arg),*),
            3 => $call::<3, 3, 5>($($arg),*),
            4 => $call::<4, 4, 6>($($arg),*),
            5 => $call::<5, 6, 7>($($arg),*),
            6 => $call::<6, 7, 8>($($arg),*),
            7 => $call::<7, 8, 9>($($arg),*),
            8 => $call::<8, 9, 10>($($arg),*),
            _ => unreachable!("k from 33 to {MAX_K}"),
        }
    };
}

pub(super) fn histogram(counts: DiskCounts) -> io::Result<Histogram> {
    by_words!(counts.k, histogram_of(counts))
}

pub(super) fn write_tsv(counts: DiskCounts, writer: &mut dyn Write) -> io::Result<Summary> {
    match counts.sorted {
        true => by_words!(counts.k, sorted_tsv(counts, writer)),
        false => by_words!(counts.k, tsv(counts, writer)),
    }
}

pub(super) fn write_binary(counts: DiskCounts, writer: &mut dyn Write) -> io::Result<Summary> {
    by_words!(counts.k, binary(counts, writer))
}

pub(super) fn write_kmc(
    counts: DiskCounts,
    prefixes: &mut dyn Write,
    suffixes: &mut dyn Write,
) -> io::Result<Summary> {
    by_words!(counts.k, kmc(counts, prefixes, suffixes))
}

pub(super) fn write_kff(counts: DiskCounts, writer: &mut dyn Write) -> io::Result<Summary> {
    by_words!(counts.k, kff(counts, writer))
}

/// Count every bin, and visit its k-mers whose counts match the filter, a
/// pass at a time, with the state that `start` makes for it: as arrays of
/// sort keys (see [`Shape`]) and of their counts, in ascending order of the
/// keys. Then `end` is given the state. The counts of all are tallied.
fn count<const N: usize, const W: usize, const R: usize, S>(
    counts: &DiskCounts,
    writer: &mut dyn Write,
    reserved: u64,
    start: impl Fn() -> S + Sync,
    visit: impl Fn(&mut S, Shape<N, W>, &[[u64; W]], &[u64], &mut Output<'_>) -> io::Result<()> + Sync,
    end: impl Fn(S, &mut Output<'_>) -> io::Result<()> + Sync,
) -> io::Result<Histogram> {
    let (filter, tallies) = (counts.filter, Tallies::default());
    counts.count::<LongUpdates<N, W, R>>(writer, reserved, |_, updates, output| {
        let shape = updates.shape();
        let mut tally = tallies.take();
        let mut state = start();
        let drained = updates.drain(filter, Some(&mut tally), |keys, counts| {
            visit(&mut state, shape, keys, counts, output)
        });
        tallies.put(tally);
        drained?;
        end(state, output)
    })?;
    Ok(tallies.finish())
}

fn histogram_of<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
) -> io::Result<Histogram> {
    let tallies = Tallies::default();
    counts.count::<LongUpdates<N, W, R>>(&mut io::sink(), 0, |_, updates, _| {
        let mut tally = tallies.take();
        updates.tally(&mut tally)?;
        tallies.put(tally);
        Ok(())
    })?;
    Ok(tallies.finish())
}

fn tsv<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
    writer: &mut dyn Write,
) -> io::Result<Summary> {
    let k = counts.k;
    let visit = |_: &mut (),
                 shape: Shape<N, W>,
                 keys: &[[u64; W]],
                 counts: &[u64],
                 output: &mut Output<'_>| {
        for (key, &count) in keys.iter().zip(counts) {
            push_words_row(shape.kmer(key), k, count, output.buffer());
            output.added()?;
        }
        Ok(())
    };
    let histogram = count::<N, W, R, ()>(&counts, writer, 0, || (), visit, |(), _| Ok(()))?;
    Ok(Summary::of(histogram, counts.filter))
}

fn binary<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
    writer: &mut dyn Write,
) -> io::Result<Summary> {
    let filter = counts.filter;
    let header = DatabaseHeader {
        k: counts.k,
        strand: counts.strand,
        binning: Binning::Minimizer,
        bins: BINS as u32,
    };
    let mut writer = DatabaseWriter::new(writer, header)?;
    let tallies = Tallies::default();
    counts.count::<LongUpdates<N, W, R>>(&mut writer, 0, |bin, updates, output| {
        let (pass, passes) = updates.pass();
        let parts = u16::try_from(pass).ok().zip(u16::try_from(passes).ok());
        let (pass, passes) =
            parts.ok_or_else(|| io::Error::other("too little memory for a database"))?;
        let group = Group {
            pass,
            passes,
            added_bits: updates.group_bits(),
            ..Group::of_bin(&header, bin as u32)
        };
        let shape = updates.shape();
        let (mut values, mut extra) = (Vec::new(), Vec::new());
        let mut add = |sections: &mut SectionWriter, keys: &[[u64; W]], counts: &[u64]| {
            values.clear();
            extra.clear();
            for key in keys {
                values.push(key[0]);
                shape.push_extra(key, &mut extra);
            }
            sections.add(&values, counts, &extra, output)
        };
        let mut tally = tallies.take();
        if filter.is_all() {
            // Encoding the counts comes by what there is to tally.
            let mut sections = SectionWriter::new(group, Some(tally));
            updates.drain(filter, None, |keys, counts| {
                add(&mut sections, keys, counts)
            })?;
            let tally = sections.finish(output)?;
            tally.into_iter().for_each(|tally| tallies.put(tally));
        } else {
            let mut sections = SectionWriter::new(group, None);
            let drained = updates.drain(filter, Some(&mut tally), |keys, counts| {
                add(&mut sections, keys, counts)
            });
            tallies.put(tally);
            drained?;
            sections.finish(output)?;
        }
        Ok(())
    })?;
    let summary = Summary::of(tallies.finish(), filter);
    writer.finish(&summary)?;
    Ok(summary)
}

fn kff<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
    writer: &mut dyn Write,
) -> io::Result<Summary> {
    /// Records of a section, at most.
    const SECTION: usize = 1 << 16;
    let (k, filter, width) = (counts.k, counts.filter, N + 1);
    let sections = Sections::new(k, u64::from(u32::MAX), filter);
    let mut file = KffFile::new(writer, counts.strand, true, sections)?;
    // A section, of records of a k-mer and its count, sorted and written.
    let section = |records: &mut Vec<u64>, output: &mut Output<'_>| {
        sorted::sort_records(records, width);
        sections.push(records, output.buffer());
        records.clear();
        output.added()
    };
    let start = || Vec::with_capacity(width * SECTION);
    let visit = |records: &mut Vec<u64>,
                 shape: Shape<N, W>,
                 keys: &[[u64; W]],
                 counts: &[u64],
                 output: &mut Output<'_>| {
        for (key, &count) in keys.iter().zip(counts) {
            records.extend_from_slice(&shape.kmer(key));
            records.push(count);
            if records.len() == width * SECTION {
                section(records, output)?;
            }
        }
        Ok(())
    };
    let end = |mut records: Vec<u64>, output: &mut Output<'_>| match records.is_empty() {
        true => Ok(()),
        false => section(&mut records, output),
    };
    let histogram = count::<N, W, R, _>(&counts, &mut file, 0, start, visit, end)?;
    file.finish()?;
    Ok(Summary::of(histogram, filter))
}

fn sorted_tsv<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
    writer: &mut dyn Write,
) -> io::Result<Summary> {
    let k = counts.k;
    count_sorted::<N, W, R>(&counts, writer, |records, output| push_word_rows(records, k, output))
}

fn kmc<const N: usize, const W: usize, const R: usize>(
    counts: DiskCounts,
    prefixes: &mut dyn Write,
    suffixes: &mut dyn Write,
) -> io::Result<Summary> {
    // Every k-mer of the input may be a distinct one, and of any count.
    let (k, kmers) = (counts.k, counts.kmers());
    let kmc = KmcWriter::new(k, counts.strand, kmers, u64::MAX, counts.filter, suffixes)?;
    let summary = count_sorted::<N, W, R>(&counts, suffixes, |records, output| {
        let kmers = records.chunks_exact(N + 1);
        kmc.encode(kmers.map(|record| (&record[..N], record[N])), output)
    })?;
    kmc.finish(prefixes, suffixes)?;
    Ok(summary)
}

/// Count every bin into a sorter of k-mers, and then write its buckets, each
/// as `encode` makes of its records: the words of a k-mer and its count.
///
/// As for shorter k, the sorter's records wait in memory if there is plenty,
/// and otherwise in a second temporary file.
fn count_sorted<const N: usize, const W: usize, const R: usize>(
    counts: &DiskCounts,
    writer: &mut dyn Write,
    encode: impl Fn(&[u64], &mut Output<'_>) -> io::Result<()> + Sync,
) -> io::Result<Summary> {
    let width = N + 1;
    let first_bits = (2 * counts.k - 64 * (N - 1)) as u32;
    // Every k-mer of the input may be a distinct one. If they fit in half the
    // memory, with room for the sorter's buffers to grow, no file is needed.
    let kmers = counts.kmers();
    let in_memory = kmers.saturating_mul(16 * width as u64) <= counts.memory / 2;
    let (sorter, reserved) = if in_memory {
        (
            LongSorter::in_memory(width, first_bits, kmers),
            counts.memory / 2,
        )
    } else {
        let directory = &counts.spill.directory;
        let (memory, threads) = (counts.memory, counts.threads);
        let sorter = LongSorter::on_disk(width, first_bits, kmers, memory, threads, directory)?;
        (sorter, counts.memory / 8)
    };
    let sorter = &sorter;
    let visit = |batch: &mut LongBatch,
                 shape: Shape<N, W>,
                 keys: &[[u64; W]],
                 counts: &[u64],
                 _: &mut Output<'_>| {
        let mut record = [0; 16];
        for (key, &count) in keys.iter().zip(counts) {
            record[..N].copy_from_slice(&shape.kmer(key));
            record[N] = count;
            sorter.push(batch, &record[..width])?;
        }
        Ok(())
    };
    let end = |mut batch: LongBatch, _: &mut Output<'_>| sorter.flush(&mut batch);
    let histogram = count::<N, W, R, _>(counts, writer, reserved, LongBatch::default, visit, end)?;
    sorter.write(counts.threads, writer, |_, records, output| {
        encode(records, output)
    })?;
    Ok(Summary::of(histogram, counts.filter))
}

/// Count every bin into wide tables in memory, from which counts can be
/// looked up, as [`DiskCounts::into_packed`] does for shorter k-mers.
pub(crate) fn into_wide(counts: DiskCounts) -> Result<WideCounts, Error> {
    Ok(match counts.k {
        33..=40 => WideCounts::W80(wide::<2, 2, 4, u16>(counts)?),
        41..=48 => WideCounts::W96(wide::<2, 2, 4, u32>(counts)?),
        49..=64 => WideCounts::W128(wide::<2, 2, 4, u64>(counts)?),
        65..=96 => WideCounts::W192(wide::<3, 3, 5, [u64; 2]>(counts)?),
        97..=128 => WideCounts::W256(wide::<4, 4, 6, [u64; 3]>(counts)?),
        129..=160 => WideCounts::W320(wide::<5, 6, 7, [u64; 4]>(counts)?),
        161..=192 => WideCounts::W384(wide::<6, 7, 8, [u64; 5]>(counts)?),
        193..=224 => WideCounts::W448(wide::<7, 8, 9, [u64; 6]>(counts)?),
        225..=MAX_K => WideCounts::W512(wide::<8, 9, 10, [u64; 7]>(counts)?),
        k => unreachable!("wide tables hold k from 33 to {MAX_K}, not {k}"),
    })
}

/// Keys that a thread holds for each table before it adds them to its slots.
const STAGED: usize = 64;

/// Keys of one table that a thread holds: their `l_rem`, high parts and
/// counts.
type Staged<H> = Vec<(u64, H, u64)>;

/// The wide tables of what `counts` counts, of high parts `H`.
///
/// A bin holds a few k-mers of every table. Each thread keeps those of a
/// table until it has [`STAGED`] of them, and then adds them to the table's
/// slots; every table is then built at once, at its final size, while it
/// sits in cache.
fn wide<const N: usize, const W: usize, const R: usize, H: HighKey>(
    counts: DiskCounts,
) -> Result<PackedCountsWide<H>, Error> {
    let layout = LayoutWide::new(PACKED_PARTITION_BITS);
    let partitions = 1_usize << PACKED_PARTITION_BITS;
    let threads = counts.threads.min(partitions);
    let slots: Vec<Mutex<WideSlots<H>>> = (0..partitions).map(|_| Mutex::default()).collect();
    let failed = || io::Error::other(Error::WorkerFailed);
    let add = |table: usize, staged: &mut Staged<H>| -> io::Result<()> {
        let mut slots = slots[table].lock().map_err(|_| failed())?;
        slots.extend(layout, staged).map_err(io::Error::other)?;
        staged.clear();
        Ok(())
    };
    let stages: Mutex<Vec<Vec<Staged<H>>>> = Mutex::default();
    let counted = counts.count::<LongUpdates<N, W, R>>(&mut io::sink(), 0, |_, updates, _| {
        let shape = updates.shape();
        let taken = stages.lock().map_err(|_| failed())?.pop();
        let mut stage = taken.unwrap_or_else(|| vec![Vec::new(); partitions]);
        let drained = updates.drain(CountFilter::default(), None, |keys, counts| {
            for (key, &count) in keys.iter().zip(counts) {
                // Words of the k-mer, the lowest first.
                let mut words = [0; 8];
                for (word, &kmer) in words.iter_mut().zip(shape.kmer(key).iter().rev()) {
                    *word = kmer;
                }
                let (hi, lo) = H::of_words(&words);
                let l = mix_lo(hi, lo);
                let table = (l >> layout.l_rem_bits) as usize;
                let staged = &mut stage[table];
                staged.push((l & layout.l_rem_mask(), hi, count));
                if staged.len() == STAGED {
                    add(table, staged)?;
                }
            }
            Ok(())
        });
        stages.lock().map_err(|_| failed())?.push(stage);
        drained
    });
    counted.map_err(|error| {
        let inner = error.get_ref().and_then(|error| error.downcast_ref());
        inner.copied().unwrap_or(Error::TemporaryFile)
    })?;
    let stages = stages.into_inner().map_err(|_| Error::WorkerFailed)?;
    // Every thread builds each `threads`-th table, with the keys of it that
    // the threads still hold.
    let mut built = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|first| {
                let (slots, stages) = (&slots, &stages);
                scope.spawn(move || {
                    (first..partitions)
                        .step_by(threads)
                        .map(|table| {
                            let held = slots[table].lock().map_err(|_| Error::WorkerFailed);
                            let mut slots = std::mem::take(&mut *held?);
                            for stage in stages {
                                slots.extend(layout, &stage[table])?;
                            }
                            slots.build(layout, Load::Dense, table, partitions)
                        })
                        .collect::<Result<Vec<_>, Error>>()
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|worker| Ok(worker.join().map_err(|_| Error::WorkerFailed)??.into_iter()))
            .collect::<Result<Vec<_>, Error>>()
    })?;
    let tables = (0..partitions)
        .map(|table| built[table % threads].next().ok_or(Error::WorkerFailed))
        .collect::<Result<_, _>>()?;
    Ok(PackedCountsWide::from_tables(layout, tables))
}
