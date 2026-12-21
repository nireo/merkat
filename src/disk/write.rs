//! What [`DiskCounts`] writes of its k-mers, and makes of them in memory.
//!
//! Each output is written once for all lengths of k-mers: it is given them as
//! the keys that their updates are sorted by (see [`Keys`]), and takes what it
//! writes from those.

use std::io::{self, Seek, Write};

use super::{BINS, DiskCounts, pass_group};
use crate::convert::{FastkWriter, KffFile, KmcWriter, Recorded, Sections, first_bits};
use crate::database::{Binning, DatabaseHeader, DatabaseWriter, SectionWriter, Summary};
use crate::histogram::{Histogram, Tallies};
use crate::routes::{Routes, WideRoutes};
use crate::sink::{Output, push_word_rows};
use crate::sortcount::{Keys, Mixed, Shape, Updates};
use crate::sorted::{self, Batch, LongBatch, LongSorter, Sorted, Sorter};
use crate::superkmer::MAX_K;
use crate::table::key_bits;
use crate::table_wide::{HighKey, PackedCountsWide};
use crate::{
    CountFilter, Error, PACKED_PARTITION_BITS, PackedCounts, WideCounts, refused, wide_of,
};

/// Call `$counts.$call::<K, R>(...)`, with how its k-mers are made keys and
/// the words of their records (see [`Updates`]).
macro_rules! by_words {
    ($counts:ident.$call:ident($($arg:expr),*)) => {
        match $counts.k.div_ceil(32) {
            1 => $counts.$call::<Mixed, 3>($($arg),*),
            2 => $counts.$call::<Shape<2, 2>, 4>($($arg),*),
            3 => $counts.$call::<Shape<3, 3>, 5>($($arg),*),
            4 => $counts.$call::<Shape<4, 4>, 6>($($arg),*),
            5 => $counts.$call::<Shape<5, 6>, 7>($($arg),*),
            6 => $counts.$call::<Shape<6, 7>, 8>($($arg),*),
            7 => $counts.$call::<Shape<7, 8>, 9>($($arg),*),
            8 => $counts.$call::<Shape<8, 9>, 10>($($arg),*),
            _ => unreachable!("k up to {MAX_K}"),
        }
    };
}

/// Keys and their counts.
type Entries<'a, K> = std::iter::Zip<std::slice::Iter<'a, <K as Keys>::Update>, std::slice::Iter<'a, u64>>;

impl DiskCounts {
    /// Count every bin and return how many k-mers have which counts, without
    /// writing any.
    pub fn histogram(self) -> io::Result<Histogram> {
        by_words!(self.histogram_of())
    }

    /// Count every bin and write headerless `KMER<TAB>COUNT` rows, in
    /// unspecified order. Does not flush; failures may leave partial output.
    pub fn write_tsv(self, mut writer: impl Write) -> io::Result<Summary> {
        if !self.sorted {
            return by_words!(self.tsv(&mut writer));
        }
        let short = sorted::tsv_rows(self.k);
        let short = |_: &(), entries: Sorted<'_>, output: &mut Output<'_>| short(entries, output);
        let long = |_: &(), records: &[u64], output: &mut Output<'_>| push_word_rows(records, self.k, output);
        Ok(self.count_sorted(&mut writer, |_, _| Ok(()), short, long)?.0)
    }

    /// Count every bin and write a database (see [`crate::database`]). Does not
    /// flush; failures may leave partial output. Databases are in an order of
    /// their own, so this fails after [`DiskCounts::sorted`].
    pub fn write_binary(self, mut writer: impl Write) -> io::Result<Summary> {
        if self.sorted {
            return Err(refused("databases are not sorted; dump them sorted instead"));
        }
        by_words!(self.binary(&mut writer))
    }

    /// Count every bin and write a KMC database, of the first version, to its
    /// two files: that of prefixes (`.kmc_pre`) and that of suffixes
    /// (`.kmc_suf`). K-mers are sorted as [`DiskCounts::sorted`] sorts them.
    /// Counts above 4294967295, which KMC does not hold, are written as that.
    /// Does not flush; failures may leave partial output.
    pub fn write_kmc(self, mut prefixes: impl Write, mut suffixes: impl Write) -> io::Result<Summary> {
        // Every k-mer of the input may be a distinct one, and of any count.
        let (k, kmers, width) = (self.k, self.updates(), self.k.div_ceil(32) + 1);
        let start = |_: &Summary, suffixes: &mut dyn Write| {
            KmcWriter::new(k, self.strand, kmers, u64::MAX, self.filter, suffixes)
        };
        let short = |kmc: &KmcWriter, entries: Sorted<'_>, output: &mut Output<'_>| {
            kmc.encode(entries.map(|(key, count)| ([key], count)), output)
        };
        let long = |kmc: &KmcWriter, records: &[u64], output: &mut Output<'_>| {
            kmc.encode(Recorded::new(records, width), output)
        };
        let (summary, kmc) = self.count_sorted(&mut suffixes, start, short, long)?;
        kmc.finish(&mut prefixes, &mut suffixes)?;
        Ok(summary)
    }

    /// Count every bin and write a FastK table of one part, to its stub
    /// (`.ktab`; see [`crate::fastk_paths`]) and its part, whose header is
    /// written last, by seeking back to it. K-mers are sorted as
    /// [`DiskCounts::sorted`] sorts them. FastK tables hold canonical k-mers
    /// of 5 bases or more, and counts of up to 32767; larger ones are written
    /// as that. Does not flush; failures may leave partial output.
    pub fn write_fastk(self, mut stub: impl Write, mut part: impl Write + Seek) -> io::Result<Summary> {
        crate::Format::Fastk.check(self.k, self.strand)?;
        let width = self.k.div_ceil(32) + 1;
        // Made once the k-mers are counted, for an index of their number.
        let start = |summary: &Summary, part: &mut dyn Write| {
            FastkWriter::new(self.k, self.strand, summary.entries, self.filter, part)
        };
        let short = |fastk: &FastkWriter, entries: Sorted<'_>, output: &mut Output<'_>| {
            fastk.encode(entries.map(|(key, count)| ([key], count)), output)
        };
        let long = |fastk: &FastkWriter, records: &[u64], output: &mut Output<'_>| {
            fastk.encode(Recorded::new(records, width), output)
        };
        let (summary, fastk) = self.count_sorted(&mut part, start, short, long)?;
        fastk.finish(&mut stub, &mut part)?;
        Ok(summary)
    }

    /// Count every bin and write a KFF file, of sections of up to 65,536
    /// k-mers as they are counted, each sorted, which is what KMC needs of
    /// them. Counts above 4294967295 are written as that, as KMC does. Does
    /// not flush; failures may leave partial output.
    pub fn write_kff(self, mut writer: impl Write) -> io::Result<Summary> {
        by_words!(self.kff(&mut writer))
    }

    fn histogram_of<K: Keys, const R: usize>(&self) -> io::Result<Histogram> {
        let tallies = Tallies::default();
        self.count(&mut io::sink(), 0, |_, updates: &mut Updates<K, R>, _| {
            tallies.with(|tally| updates.tally(tally))
        })?;
        Ok(tallies.finish())
    }

    fn tsv<K: Keys, const R: usize>(&self, writer: &mut dyn Write) -> io::Result<Summary> {
        let (tallies, filter) = (Tallies::default(), self.filter);
        self.count(writer, 0, |_, updates: &mut Updates<K, R>, output| {
            let shape = updates.keys();
            tallies.with(|tally| {
                updates.drain(filter, Some(tally), |keys, counts| shape.push_rows(keys, counts, output))
            })
        })?;
        Ok(Summary::of(tallies.finish(), filter))
    }

    fn binary<K: Keys, const R: usize>(&self, writer: &mut dyn Write) -> io::Result<Summary> {
        let filter = self.filter;
        let header = DatabaseHeader {
            k: self.k,
            strand: self.strand,
            binning: Binning::Minimizer,
            bins: BINS as u32,
        };
        let mut writer = DatabaseWriter::new(writer, header)?;
        let tallies = Tallies::default();
        self.count(&mut writer, 0, |bin, updates: &mut Updates<K, R>, output| {
            let group = pass_group(&header, bin, updates.pass(), updates.low_bits())?;
            let (shape, mut tally) = (updates.keys(), Some(tallies.take()));
            // Encoding the counts comes by what there is to tally, if all are.
            let of_kept = if filter.is_all() { tally.take() } else { None };
            let mut sections = SectionWriter::new(group, of_kept);
            let (mut values, mut extra) = (Vec::new(), Vec::new());
            updates.drain(filter, tally.as_mut(), |keys, counts| {
                extra.clear();
                let values = shape.columns(keys, &mut values, &mut extra);
                sections.add(values, counts, &extra, output)
            })?;
            let of_kept = sections.finish(output)?;
            of_kept.or(tally).into_iter().for_each(|tally| tallies.put(tally));
            Ok(())
        })?;
        let summary = Summary::of(tallies.finish(), filter);
        writer.finish(&summary)?;
        Ok(summary)
    }

    /// Count every bin, and visit the keys whose counts match the filter and
    /// their counts, some at a time, with the state that `start` makes for a
    /// pass. Then `end` is given the state. The counts of all are tallied.
    fn visit<K: Keys, const R: usize, S>(
        &self,
        writer: &mut dyn Write,
        reserved: u64,
        start: impl Fn() -> S + Sync,
        visit: impl Fn(&mut S, K, Entries<'_, K>, &mut Output<'_>) -> io::Result<()> + Sync,
        end: impl Fn(S, &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<Summary> {
        let tallies = Tallies::default();
        self.count(writer, reserved, |_, updates: &mut Updates<K, R>, output| {
            let (shape, mut state) = (updates.keys(), start());
            tallies.with(|tally| {
                updates.drain(self.filter, Some(tally), |keys, counts| {
                    visit(&mut state, shape, keys.iter().zip(counts), output)
                })
            })?;
            end(state, output)
        })?;
        Ok(Summary::of(tallies.finish(), self.filter))
    }

    fn kff<K: Keys, const R: usize>(&self, writer: &mut dyn Write) -> io::Result<Summary> {
        /// Records of a section, at most.
        const SECTION: usize = 1 << 16;
        let width = self.k.div_ceil(32) + 1;
        let sections = Sections::new(self.k, u64::from(u32::MAX), self.filter);
        let mut file = KffFile::new(writer, self.strand, true, sections)?;
        // A section, of records of a k-mer and its count, sorted and written.
        let section = |records: &mut Vec<u64>, output: &mut Output<'_>| {
            sorted::sort_records(records, width);
            sections.push(records, output.buffer());
            records.clear();
            output.added()
        };
        let start = || Vec::with_capacity(width * SECTION);
        let visit = |records: &mut Vec<u64>, shape: K, mut entries: Entries<K>, output: &mut Output<'_>| {
            entries.try_for_each(|(key, &count)| {
                records.extend_from_slice(shape.kmer(key).as_ref());
                records.push(count);
                match records.len() == width * SECTION {
                    true => section(records, output),
                    false => Ok(()),
                }
            })
        };
        let end = |mut records: Vec<u64>, output: &mut Output<'_>| match records.is_empty() {
            true => Ok(()),
            false => section(&mut records, output),
        };
        let summary = self.visit::<K, R, _>(&mut file, 0, start, visit, end)?;
        file.finish()?;
        Ok(summary)
    }

    /// Count every bin into a sorter, then give `start` the summary of the
    /// k-mers, for the encoder it makes, and write its buckets, each as `short`
    /// makes of its entries with the encoder, or `long` for k above 32 of its
    /// records: the words of a k-mer and its count. Returns the summary and
    /// the encoder.
    ///
    /// The sorter's records wait in memory if there is plenty, and otherwise
    /// in a second temporary file, 8 bytes or more per distinct k-mer; sorting
    /// them takes about half the memory limit. Every k-mer of the input may be
    /// a distinct one, which may be many times as many as there are: where the
    /// input was held in memory, so are up to a quarter of the memory limit of
    /// records, and only what does not fit goes to the file.
    fn count_sorted<E: Sync>(
        &self,
        writer: &mut dyn Write,
        start: impl FnOnce(&Summary, &mut dyn Write) -> io::Result<E>,
        short: impl Fn(&E, Sorted<'_>, &mut Output<'_>) -> io::Result<()> + Sync,
        long: impl Fn(&E, &[u64], &mut Output<'_>) -> io::Result<()> + Sync,
    ) -> io::Result<(Summary, E)> {
        let (memory, threads, directory) = (self.memory, self.threads, &self.spill.directory);
        let kmers = self.updates();
        let hold = if self.temporary_bytes() == 0 { memory / 4 } else { 0 };
        let reserved = |in_memory| if in_memory { memory / 2 } else { memory / 8 + hold };
        if self.k <= 32 {
            let sorter = Sorter::within(key_bits(self.k), kmers, memory, threads, directory)?.holding(hold);
            let summary = self.visit::<Mixed, 3, _>(
                writer,
                reserved(sorter.is_in_memory()),
                Batch::default,
                |batch, shape, entries, _| {
                    sorter.push(batch, entries.map(|(key, &count)| (shape.kmer(key)[0], count)))
                },
                |mut batch, _| sorter.flush(&mut batch),
            )?;
            let encoder = start(&summary, writer)?;
            sorter.write(threads, writer, |entries, output| short(&encoder, entries, output))?;
            return Ok((summary, encoder));
        }
        let words = self.k.div_ceil(32);
        let width = words + 1;
        let sorter =
            LongSorter::within(width, first_bits(self.k), kmers, memory, threads, directory)?.holding(hold);
        let reserved = reserved(sorter.is_in_memory());
        let summary = by_words!(self.count_into(&sorter, writer, reserved))?;
        let encoder = start(&summary, writer)?;
        sorter.write(threads, writer, |_, records, output| long(&encoder, records, output))?;
        Ok((summary, encoder))
    }

    fn count_into<K: Keys, const R: usize>(
        &self,
        sorter: &LongSorter,
        writer: &mut dyn Write,
        reserved: u64,
    ) -> io::Result<Summary> {
        let visit = |batch: &mut LongBatch, shape: K, mut entries: Entries<K>, _: &mut Output<'_>| {
            entries.try_for_each(|(key, &count)| {
                sorter.push_with(batch, |words| {
                    words.extend_from_slice(shape.kmer(key).as_ref());
                    words.push(count);
                })
            })
        };
        let end = |mut batch: LongBatch, _: &mut Output<'_>| sorter.flush(&mut batch);
        self.visit::<K, R, _>(writer, reserved, LongBatch::default, visit, end)
    }

    /// Count every bin, and drain its updates with `route`.
    fn route<K: Keys, const R: usize>(
        &self,
        route: impl Fn(&mut Updates<K, R>) -> io::Result<()> + Sync,
    ) -> Result<(), Error> {
        let counted = self.count(&mut io::sink(), 0, |_, updates, _| route(updates));
        counted.map_err(|error| {
            let inner = error.get_ref().and_then(|error| error.downcast_ref());
            inner.copied().unwrap_or(Error::TemporaryFile)
        })
    }

    /// Count every bin into tables in memory, from which counts can be looked
    /// up.
    ///
    /// A bin holds a few k-mers of every table, and adding them one bin at a
    /// time would miss the cache with each. They are collected by table first,
    /// as the slots they are going to be, and then each table is built at once.
    pub(crate) fn into_packed(self) -> Result<PackedCounts, Error> {
        debug_assert!(self.k <= 32, "only k <= 32 is counted into packed tables");
        let (mixer, layout, partitions) = PackedCounts::shape(self.k, PACKED_PARTITION_BITS);
        let routes = Routes::new(layout, partitions);
        self.route(|updates: &mut Updates| {
            updates.drain(CountFilter::default(), None, |keys, counts| {
                Ok(routes.extend_sorted(keys, counts)?)
            })
        })?;
        let tables = routes.build(self.threads)?;
        Ok(PackedCounts::from_tables(mixer, layout, tables))
    }

    /// Count every bin into wide tables in memory (33 <= k <= 256), as
    /// [`Self::into_packed`] does for shorter k-mers.
    pub(crate) fn into_wide(self) -> Result<WideCounts, Error> {
        Ok(wide_of!(self.k, K, R => self.wide::<K, R, _>()?))
    }

    fn wide<K: Keys, const R: usize, H: HighKey>(&self) -> Result<PackedCountsWide<H>, Error> {
        let routes = WideRoutes::new();
        self.route(|updates: &mut Updates<K, R>| {
            let (shape, mut routed) = (updates.keys(), routes.routed());
            updates.drain(CountFilter::default(), None, |keys, counts| {
                for (key, &count) in keys.iter().zip(counts) {
                    // Words of the k-mer, the lowest first.
                    let mut words = [0; 8];
                    for (word, &kmer) in words.iter_mut().zip(shape.kmer(key).as_ref().iter().rev()) {
                        *word = kmer;
                    }
                    routed.push(&words, count)?;
                }
                Ok(())
            })?;
            routed.finish();
            Ok(())
        })?;
        routes.build(self.threads)
    }
}
