//! Exporting a database on several threads.
//!
//! Sections do not depend on each other, so threads take turns reading some,
//! which is quick, and decode them and encode the rows at the same time. What
//! they make is written by the calling thread, in the order of the database.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::PathBuf;
use std::sync::Mutex;

use crossbeam_channel as channel;

use crate::block::{MAX_RECORDS, SLACK};
use crate::database::{
    DatabaseHeader, Decoded, HEADER_BYTES, Keys, Kind, PART_HEADER, PartHeader, Positioned, Section,
    Sections, Summary, Tail, unpack_bases,
};
use crate::simd::vectorized;
use crate::sink::{Output, push_mixed_rows, push_row, push_wide_row, push_word_rows};
use crate::convert::{LongKeys, first_bits};
use crate::sorted::{self, Batch, LongBatch, LongSorter, Sorter};
use crate::table::{Mixer, key_bits};
use crate::table_wide::{HighKey, unmix_lo};
use crate::{CountFilter, Error, OUTPUT_CHUNK, refused, invalid};

/// Bytes of sections that a thread reads at a time.
const READ: usize = if cfg!(test) { 4 * 1024 } else { 256 * 1024 };
/// Records a database is taken to have if that is not known: as many as fit
/// the largest file that is likely.
const UNKNOWN: u64 = 1 << 36;

/// Exports databases as text, all of it or the k-mers of some counts, in the
/// order of the database or sorted, on several threads.
#[derive(Debug, Clone)]
pub struct Dump {
    threads: usize,
    filter: CountFilter,
    prefix: Vec<u8>,
    sorted: bool,
    entries: Option<u64>,
    memory: u64,
    directory: PathBuf,
}

/// Sections that a thread decodes at once, one after the other.
#[derive(Default)]
struct Run {
    bytes: Vec<u8>,
    /// Where each starts in the bytes, and its header.
    sections: Vec<(usize, PartHeader)>,
    /// Where the bytes are, if they have not been read: the offset in the
    /// file, and their number.
    unread: Option<(u64, usize)>,
}

/// Where threads take turns to get sections from.
trait Source: Send {
    /// Find the sections that come next, and read them if that can only be
    /// done in order. There are no more if none were found.
    fn find(&mut self, run: &mut Run) -> io::Result<()>;

    /// Read the sections that were found, if they have not been. Threads need
    /// not take turns for this.
    fn read(file: Option<&File>, run: &mut Run) -> io::Result<()>;

    /// What the footer says, once there are no more sections.
    fn summary(&self) -> Option<Summary>;
}

impl<R: Read + Send> Source for Sections<R> {
    fn find(&mut self, run: &mut Run) -> io::Result<()> {
        run.bytes.clear();
        while run.bytes.len() < READ {
            let start = run.bytes.len();
            let Some(section) = self.next(&mut run.bytes)? else {
                break;
            };
            run.sections.push((start, section));
        }
        Ok(())
    }

    fn read(_: Option<&File>, _: &mut Run) -> io::Result<()> {
        Ok(())
    }

    fn summary(&self) -> Option<Summary> {
        Sections::summary(self).cloned()
    }
}

/// The sections of a file, of which only the headers are read in turn.
struct FileSections<'a> {
    file: &'a File,
    summary: Summary,
    /// Where the next section is, and the end of the last.
    at: u64,
    end: u64,
    records: u64,
}

impl Source for FileSections<'_> {
    fn find(&mut self, run: &mut Run) -> io::Result<()> {
        // Directories are passed over, between sections or before them, however
        // long they are: without any section, this is the end.
        let mut start = self.at;
        while self.at < self.end && (run.sections.is_empty() || ((self.at - start) as usize) < READ) {
            let mut header = [0; PART_HEADER];
            Positioned::read_exact_at(self.file, &mut header, self.at)?;
            let header = PartHeader::read(&header)?;
            let next = self.at + (PART_HEADER + header.bytes as usize) as u64;
            if next > self.end || !matches!(header.kind, Kind::Section | Kind::Directory) {
                return Err(invalid("database section beyond the end of the database"));
            }
            if header.kind == Kind::Section {
                if run.sections.is_empty() {
                    start = self.at;
                }
                let contents = (self.at - start) as usize + PART_HEADER;
                run.sections.push((contents, header));
                self.records += u64::from(header.records);
                run.unread = Some((start, (next - start) as usize));
            }
            self.at = next;
        }
        if run.sections.is_empty() && self.records != self.summary.entries {
            return Err(invalid("database has another number of records than it says"));
        }
        Ok(())
    }

    fn read(file: Option<&File>, run: &mut Run) -> io::Result<()> {
        let (Some((offset, length)), Some(file)) = (run.unread.take(), file) else {
            return Ok(());
        };
        // What is in it is written over.
        if run.bytes.len() < length + SLACK {
            run.bytes.resize(length + SLACK, 0);
        }
        Positioned::read_exact_at(file, &mut run.bytes[..length], offset)
    }

    fn summary(&self) -> Option<Summary> {
        Some(self.summary.clone())
    }
}

/// What threads take turns at.
struct Turns<S> {
    source: S,
    /// How many runs of sections have been found, and whether that was all.
    found: usize,
    ended: bool,
}

impl<S: Source> Turns<S> {
    /// Find some sections. Returns how many times that was done before, or
    /// `None` if there are no more.
    fn find(&mut self, run: &mut Run) -> io::Result<Option<usize>> {
        run.sections.clear();
        if self.ended {
            return Ok(None);
        }
        // After an error, no other thread is to go on with what follows.
        self.ended = true;
        self.source.find(run)?;
        if run.sections.is_empty() {
            return Ok(None);
        }
        self.ended = false;
        self.found += 1;
        Ok(Some(self.found - 1))
    }
}

impl Dump {
    /// Export on `threads` threads, at least one.
    pub fn new(threads: usize) -> Self {
        Self {
            threads: threads.max(1),
            filter: CountFilter::default(),
            prefix: Vec::new(),
            sorted: false,
            entries: None,
            memory: crate::total_memory() / 4 * 3,
            directory: std::env::temp_dir(),
        }
    }

    /// Write only k-mers whose counts match `filter`.
    pub fn filter(mut self, filter: CountFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Write only k-mers that start with these bases, as they are written: of
    /// canonical k-mers, the smaller of a k-mer and its reverse complement. It
    /// must be of A, C, G and T, in either case, and no longer than k.
    pub fn prefix(mut self, prefix: &[u8]) -> Self {
        self.prefix = prefix.to_ascii_uppercase();
        self
    }

    /// Refuse a prefix that no k-mer of a database can have.
    pub(crate) fn check_prefix(&self, header: DatabaseHeader) -> io::Result<()> {
        Prefix::new(&self.prefix, header).map(drop)
    }

    /// Write k-mers in ascending order (A < C < G < T). They are sorted for
    /// that in about the memory that [`Self::memory`] allows, with the rest in
    /// a temporary file: of 8 bytes per k-mer for k <= 32, and 8 more for every
    /// 32 bases of longer k.
    pub fn sorted(mut self, sorted: bool) -> Self {
        self.sorted = sorted;
        self
    }

    /// How many k-mers the database has, which helps to sort them well.
    pub fn entries(mut self, entries: u64) -> Self {
        self.entries = Some(entries);
        self
    }

    /// The bytes of memory to sort in: three quarters of the machine's, unless
    /// said otherwise.
    pub fn memory(mut self, memory: u64) -> Self {
        self.memory = memory;
        self
    }

    /// Where temporary files go, rather than where the system has them.
    pub fn directory(mut self, directory: impl Into<PathBuf>) -> Self {
        self.directory = directory.into();
        self
    }

    /// Write headerless `KMER<TAB>COUNT` rows of the database that `reader`
    /// holds, and return what its footer says. Does not flush. Invalid input
    /// or write failures can leave partial output.
    pub fn write_tsv(
        &self,
        reader: impl Read + Send,
        mut writer: impl Write,
    ) -> io::Result<Summary> {
        let sections = Sections::new(reader)?;
        let header = sections.header;
        match (self.sorted, header.k) {
            (false, _) => self.write_rows(header, sections, None, &mut writer),
            (true, ..=32) => self.sort(header, sections, None, &mut writer),
            (true, _) => self.sort_long(header, sections, None, &mut writer),
        }
    }

    /// Do the same for a file, which threads can read at the same time. Its
    /// position does not matter, and does not change on Unix.
    pub fn write_file_tsv(&self, file: &File, mut writer: impl Write) -> io::Result<Summary> {
        let tail = Tail::read(&mut Positioned::new(file), false)?;
        let (header, summary) = (tail.info.header, tail.info.summary);
        let dump = self.clone().entries(summary.entries);
        let source = FileSections {
            file,
            summary,
            at: HEADER_BYTES as u64,
            end: tail.index_at,
            records: 0,
        };
        match (self.sorted, header.k) {
            (false, _) => dump.write_rows(header, source, Some(file), &mut writer),
            (true, ..=32) => dump.sort(header, source, Some(file), &mut writer),
            (true, _) => dump.sort_long(header, source, Some(file), &mut writer),
        }
    }

    /// Have threads read and decode the database in `file`, of which `tail`
    /// has been read. `consume` is given the state of its thread, and the
    /// records of a block that match the filter, of every block in no order;
    /// `finish` the state of every thread at the end.
    pub(crate) fn read_file<T>(
        &self,
        file: &File,
        tail: &Tail,
        state: impl Fn() -> T + Sync,
        consume: impl Fn(&mut T, Records<'_>) -> io::Result<()> + Sync,
        finish: impl Fn(T) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        let source = FileSections {
            file,
            summary: tail.info.summary.clone(),
            at: HEADER_BYTES as u64,
            end: tail.index_at,
            records: 0,
        };
        let consume = |own: &mut T, records: Records<'_>, _: &mut Output<'_>| consume(own, records);
        let header = tail.info.header;
        self.decode(header, source, Some(file), &mut io::sink(), state, consume, finish)?;
        Ok(())
    }

    /// Have threads read and decode the sections. `consume` is given the
    /// state of its thread, and the records of a block that match the filter:
    /// values or the bytes of whole keys, and counts. Whatever it adds to the
    /// output is written in the order of the database.
    #[allow(clippy::too_many_arguments)]
    fn decode<S: Source, T>(
        &self,
        header: DatabaseHeader,
        source: S,
        file: Option<&File>,
        writer: &mut dyn Write,
        state: impl Fn() -> T + Sync,
        consume: impl Fn(&mut T, Records<'_>, &mut Output<'_>) -> io::Result<()> + Sync,
        finish: impl Fn(T) -> io::Result<()> + Sync,
    ) -> io::Result<Summary> {
        let failed = || io::Error::other(Error::WorkerFailed);
        let prefix = (!self.prefix.is_empty())
            .then(|| Prefix::new(&self.prefix, header))
            .transpose()?;
        let prefix = &prefix;
        let turns = Mutex::new(Turns {
            source,
            found: 0,
            ended: false,
        });
        let (state, consume, finish, turns_ref) = (&state, &consume, &finish, &turns);
        std::thread::scope(|scope| -> io::Result<()> {
            let (sender, receiver) =
                channel::bounded::<io::Result<(usize, Vec<u8>)>>(2 * self.threads);
            let (recycle, recycled) = channel::unbounded::<Vec<u8>>();
            // What threads may be ahead of what has been written. A thread
            // takes a ticket before its turn, so that the sections to be
            // written next always have one.
            let (issue, tickets) = channel::bounded::<()>(4 * self.threads);
            for _ in 0..4 * self.threads {
                let _ = issue.send(());
            }
            for index in 0..self.threads {
                let (sender, recycled, tickets) =
                    (sender.clone(), recycled.clone(), tickets.clone());
                std::thread::Builder::new()
                    .name(format!("dump-{index}"))
                    .spawn_scoped(scope, move || {
                        let thread = || -> io::Result<()> {
                            let mut own = state();
                            let mut run = Run::default();
                            let mut decoded = <Box<Decoded>>::default();
                            let mut chosen = Chosen::default();
                            // (Disconnected tickets: the writer has stopped.)
                            while tickets.recv().is_ok() {
                                let found = turns_ref.lock().map_err(|_| failed())?.find(&mut run);
                                let Some(turn) = found? else { break };
                                S::read(file, &mut run)?;
                                let mut text = recycled.try_recv().unwrap_or_default();
                                // All of it goes to the writer at once.
                                let mut keep = |_: &mut Vec<u8>| Ok(());
                                let mut output = Output::new(std::mem::take(&mut text), &mut keep);
                                let decoded = &mut decoded;
                                decode_run(&run, header, self.filter, decoded, |records| {
                                    let records = match prefix {
                                        Some(prefix) => prefix.select(records, &mut chosen),
                                        None => records,
                                    };
                                    consume(&mut own, records, &mut output)
                                })?;
                                text = std::mem::take(output.buffer());
                                if sender.send(Ok((turn, text))).is_err() {
                                    break;
                                }
                            }
                            finish(own)
                        };
                        if let Err(error) = thread() {
                            let _ = sender.send(Err(error));
                        }
                    })?;
            }
            drop((sender, recycled, tickets));
            let mut waiting = BTreeMap::new();
            let mut turn = 0;
            // Returning early drops the receiver and the tickets, which stops
            // the threads.
            for made in &receiver {
                let (made, text) = made?;
                waiting.insert(made, text);
                while let Some(mut text) = waiting.remove(&turn) {
                    writer.write_all(&text)?;
                    text.clear();
                    let _ = recycle.send(text);
                    let _ = issue.try_send(());
                    turn += 1;
                }
            }
            Ok(())
        })?;
        let turns = turns.into_inner().map_err(|_| failed())?;
        turns.source.summary().ok_or_else(failed)
    }

    fn write_rows<S: Source>(
        &self,
        header: DatabaseHeader,
        source: S,
        file: Option<&File>,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let (k, mixer) = (header.k, header.mixer());
        self.decode(
            header,
            source,
            file,
            writer,
            || (),
            |(), records, output| match header.keys() {
                Keys::Packed => push_mixed_rows(records.values, records.counts, k, mixer, output),
                Keys::Wide => match k {
                    ..=40 => push_wide_rows::<u16>(&records, k, output),
                    41..=48 => push_wide_rows::<u32>(&records, k, output),
                    49..=64 => push_wide_rows::<u64>(&records, k, output),
                    65..=96 => push_wide_rows::<[u64; 2]>(&records, k, output),
                    _ => push_wide_rows::<[u64; 3]>(&records, k, output),
                },
                Keys::Whole => {
                    let mut bases = vec![0; k];
                    let keys = records.extra.chunks_exact(k.div_ceil(4));
                    keys.zip(records.counts).try_for_each(|(key, &count)| {
                        unpack_bases(key, &mut bases);
                        push_row(&bases, count, output)
                    })
                }
            },
            |()| Ok(()),
        )
    }

    fn sort<S: Source>(
        &self,
        header: DatabaseHeader,
        source: S,
        file: Option<&File>,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let (bits, mixer) = (key_bits(header.k), header.mixer());
        let entries = self.entries.unwrap_or(UNKNOWN);
        let sorter = Sorter::within(bits, entries, self.memory, self.threads, &self.directory)?;
        let summary = self.decode(
            header,
            source,
            file,
            writer,
            Batch::default,
            |batch, records, _| {
                let records = records.values.iter().zip(records.counts);
                sorter.push(batch, records.map(|(&value, &count)| (mixer.unmix(value), count)))
            },
            |mut batch| sorter.flush(&mut batch),
        )?;
        sorter.write(self.threads, writer, sorted::tsv_rows(header.k))?;
        Ok(summary)
    }

    /// [`Self::sort`] for k > 32: k-mers are sorted as records of their words
    /// and counts.
    fn sort_long<S: Source>(
        &self,
        header: DatabaseHeader,
        source: S,
        file: Option<&File>,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        let (k, size) = (header.k, header.extra());
        let n = k.div_ceil(32);
        let entries = self.entries.unwrap_or(UNKNOWN);
        let (memory, threads, directory) = (self.memory, self.threads, &self.directory);
        let sorter = LongSorter::within(n + 1, first_bits(k), entries, memory, threads, directory)?;
        let keys = LongKeys::new(k, header.keys(), size);
        let summary = self.decode(
            header,
            source,
            file,
            writer,
            || (LongBatch::default(), Vec::with_capacity(n + 1)),
            |(batch, record), records, _| {
                let extra = records.extra.chunks_exact(size);
                for ((&value, &count), extra) in records.values.iter().zip(records.counts).zip(extra) {
                    record.clear();
                    keys.push_words(value, extra, record);
                    record.push(count);
                    sorter.push(batch, record)?;
                }
                Ok(())
            },
            |(mut batch, _)| sorter.flush(&mut batch),
        )?;
        sorter.write(self.threads, writer, |_, records, output| {
            push_word_rows(records, k, output)
        })?;
        Ok(summary)
    }
}

/// K-mers that start with some bases: those whose keys, as words (see
/// `crate::convert::words`), have these bits under these masks.
struct Prefix {
    /// Of every word that the prefix is in: which it is, its mask, and the
    /// bits wanted there.
    words: Vec<(usize, u64, u64)>,
    keys: Keys,
    mixer: Mixer,
    long: Option<LongKeys>,
    size: usize,
}

impl Prefix {
    fn new(prefix: &[u8], header: DatabaseHeader) -> io::Result<Self> {
        let k = header.k;
        if prefix.len() > k {
            let message = format!("the prefix has {} bases, more than k = {k}", prefix.len());
            return Err(refused(message));
        }
        let n = k.div_ceil(32);
        let mut words: Vec<(usize, u64, u64)> = Vec::new();
        for (at, &base) in prefix.iter().enumerate() {
            let Some(code) = b"ACGT".iter().position(|&known| known == base) else {
                let message = "the prefix must be of A, C, G and T";
                return Err(refused(message));
            };
            // The first base is the highest of the highest word.
            let bit = 2 * (k - 1 - at);
            let word = n - 1 - bit / 64;
            let index = match words.iter().position(|&(known, ..)| known == word) {
                Some(index) => index,
                None => {
                    words.push((word, 0, 0));
                    words.len() - 1
                }
            };
            words[index].1 |= 3 << (bit % 64);
            words[index].2 |= (code as u64) << (bit % 64);
        }
        let keys = header.keys();
        let size = header.extra();
        Ok(Self {
            words,
            keys,
            mixer: header.mixer(),
            long: (keys != Keys::Packed).then(|| LongKeys::new(k, keys, size)),
            size,
        })
    }

    #[inline(always)]
    fn matches(&self, words: &[u64]) -> bool {
        self.words
            .iter()
            .all(|&(word, mask, wanted)| words[word] & mask == wanted)
    }

    /// The records with the prefix, in `chosen`.
    fn select<'r>(&self, records: Records<'_>, chosen: &'r mut Chosen) -> Records<'r> {
        chosen.values.clear();
        chosen.counts.clear();
        chosen.extra.clear();
        let pairs = records.values.iter().zip(records.counts);
        match &self.long {
            None => {
                for (&value, &count) in pairs {
                    if self.matches(&[self.mixer.unmix(value)]) {
                        chosen.values.push(value);
                        chosen.counts.push(count);
                    }
                }
            }
            Some(long) => {
                for ((&value, &count), extra) in pairs.zip(records.extra.chunks_exact(self.size)) {
                    chosen.words.clear();
                    long.push_words(value, extra, &mut chosen.words);
                    if self.matches(&chosen.words) {
                        chosen.values.push(value);
                        chosen.counts.push(count);
                        chosen.extra.extend_from_slice(extra);
                    }
                }
            }
        }
        let size = if self.keys == Keys::Packed { 0 } else { self.size };
        debug_assert_eq!(chosen.extra.len(), chosen.values.len() * size);
        Records {
            values: &chosen.values,
            counts: &chosen.counts,
            extra: &chosen.extra,
        }
    }
}

/// The records that a [`Prefix`] chose, and the words of a key.
#[derive(Default)]
struct Chosen {
    values: Vec<u64>,
    counts: Vec<u64>,
    extra: Vec<u8>,
    words: Vec<u64>,
}

/// Records of a block that match a filter.
pub(crate) struct Records<'a> {
    pub(crate) values: &'a [u64],
    pub(crate) counts: &'a [u64],
    pub(crate) extra: &'a [u8],
}

/// Verify and decode sections, and call `visit` with the records of every
/// block that match `filter`.
fn decode_run(
    run: &Run,
    database: DatabaseHeader,
    filter: CountFilter,
    decoded: &mut Decoded,
    mut visit: impl FnMut(Records<'_>) -> io::Result<()>,
) -> io::Result<()> {
    let size = database.extra();
    let mut kept_extra = Vec::new();
    for &(start, header) in &run.sections {
        let bytes = &run.bytes[start..];
        header.check(&bytes[..header.bytes as usize])?;
        let mut section = Section::new(&database, header, bytes)?;
        while let Some((block, base)) = section.next()? {
            // Where only counts of one are, and those are left out, there is
            // nothing to decode.
            if filter.min_count > 1 && block.only_ones() {
                continue;
            }
            let n = decoded.decode(&block, base)?;
            let mut extra = block.extra();
            let mut kept = n;
            if !filter.is_all() {
                kept_extra.clear();
                kept = vectorized!(_simd => {
                    keep(decoded, n, filter, extra, size, &mut kept_extra)
                });
                extra = &kept_extra;
            }
            visit(Records {
                values: &decoded.values[..kept],
                counts: &decoded.counts[..kept],
                extra,
            })?;
        }
    }
    Ok(())
}

/// Keep only those of the first `n` records whose counts match `filter`, and
/// return how many there are.
#[inline(always)]
fn keep(
    decoded: &mut Decoded,
    n: usize,
    filter: CountFilter,
    extra: &[u8],
    size: usize,
    kept_extra: &mut Vec<u8>,
) -> usize {
    let (least, most) = (filter.min_count, filter.max_count.unwrap_or(u64::MAX));
    if size > 0 {
        for (extra, &count) in extra.chunks_exact(size).zip(&decoded.counts[..n]) {
            if count >= least && count <= most {
                kept_extra.extend_from_slice(extra);
            }
        }
    }
    // Which records match is as good as random, so nothing branches on it.
    let mut kept = 0;
    for index in 0..n.min(MAX_RECORDS) {
        let count = decoded.counts[index];
        let matches = count >= least && count <= most;
        decoded.values[kept] = decoded.values[index];
        decoded.counts[kept] = count;
        kept += usize::from(matches);
    }
    kept
}

/// Append the rows of keys of 33 to 128 bases.
// Inlined into its caller, which has one for each width, it is slower.
#[inline(never)]
fn push_wide_rows<H: HighKey>(
    records: &Records<'_>,
    k: usize,
    output: &mut Output<'_>,
) -> io::Result<()> {
    let extra = records.extra.chunks_exact((2 * k - 64).div_ceil(8));
    let records = records.values.iter().zip(records.counts).zip(extra);
    records
        .into_iter()
        .try_for_each(|((&value, &count), extra)| {
            let hi = H::from_extra(extra);
            push_wide_row(hi, unmix_lo(hi, value), k, count, output)
        })
}

const _: () = assert!(READ < OUTPUT_CHUNK);
