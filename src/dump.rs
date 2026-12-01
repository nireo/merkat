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

use crate::block::{BLOCK, Keys, SLACK};
use crate::database::{
    DatabaseHeader, DatabaseInfo, HEADER_BYTES, KeyOrder, SECTION_HEADER, Section,
    SectionHeader, Sections, Summary, invalid, invalid_counts,
};
use crate::sink::{Output, push_mixed_rows, push_row, push_rows, push_wide_row};
use crate::sorted::{self, Batch, Sorter};
use crate::table::key_bits;
use crate::table_wide::HighKey;
use crate::{CountFilter, Counter, Error, OUTPUT_CHUNK};

/// Bytes of sections that a thread reads at a time.
const READ: usize = 256 * 1024;
/// Records a database is taken to have if that is not known: as many as fit
/// the largest file that is likely.
const UNKNOWN: u64 = 1 << 36;

/// Exports databases as text, all of it or the k-mers of some counts, in the
/// order of the database or sorted, on several threads.
#[derive(Debug, Clone)]
pub struct Dump {
    threads: usize,
    filter: CountFilter,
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
    sections: Vec<(usize, SectionHeader)>,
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
#[cfg(any(unix, windows))]
struct FileSections<'a> {
    file: &'a File,
    summary: Summary,
    /// Where the next section is, and the end of the last.
    at: u64,
    end: u64,
    records: u64,
}

#[cfg(any(unix, windows))]
fn read_exact_at(file: &File, bytes: &mut [u8], offset: u64) -> io::Result<()> {
    let mut done = 0;
    while done < bytes.len() {
        match crate::pargz::read_at(file, &mut bytes[done..], offset + done as u64) {
            Ok(0) => return Err(io::ErrorKind::UnexpectedEof.into()),
            Ok(read) => done += read,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

#[cfg(any(unix, windows))]
impl Source for FileSections<'_> {
    fn find(&mut self, run: &mut Run) -> io::Result<()> {
        let start = self.at;
        while self.at < self.end && ((self.at - start) as usize) < READ {
            let mut header = [0; SECTION_HEADER];
            read_exact_at(self.file, &mut header, self.at)?;
            let header = SectionHeader::new(&header);
            let next = self.at + (SECTION_HEADER + header.bytes as usize) as u64;
            if header.records == 0 || next > self.end {
                return Err(invalid("database section beyond the end of the database"));
            }
            let bytes = (self.at - start) as usize + SECTION_HEADER;
            run.sections.push((bytes, header));
            self.records += u64::from(header.records);
            self.at = next;
        }
        if run.sections.is_empty() && self.records != self.summary.entries {
            return Err(invalid("database has another number of records than it says"));
        }
        run.unread = Some((start, (self.at - start) as usize));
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
        read_exact_at(file, &mut run.bytes[..length], offset)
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

/// The first and last value of some sections, if they have values.
type Ends = Option<(u64, u64)>;

impl Dump {
    /// Export on `threads` threads, at least one.
    pub fn new(threads: usize) -> Self {
        Self {
            threads: threads.max(1),
            filter: CountFilter::default(),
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

    /// Write k-mers in ascending order (A < C < G < T), as the database
    /// already is if it was written so. Otherwise they are sorted, for
    /// k <= 32 in about the memory that [`Self::memory`] allows, with the
    /// rest in a temporary file of 8 bytes per k-mer, and for longer k all in
    /// memory.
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
        if !self.has_to_sort(header) || header.k <= 32 {
            return self.write(header, sections, None, &mut writer);
        }
        let (counter, summary) = Counter::read_sections(sections, self.threads)?;
        counter.write_tsv_sorted(self.filter, writer)?;
        Ok(summary)
    }

    /// Do the same for a file, which threads can read at the same time. The
    /// file's position changes.
    pub fn write_file_tsv(&self, mut file: File, mut writer: impl Write) -> io::Result<Summary> {
        let (info, footer) = DatabaseInfo::read_with_footer(&mut file)?;
        let dump = self.clone().entries(info.summary.entries);
        io::Seek::rewind(&mut file)?;
        if cfg!(not(any(unix, windows))) || (self.has_to_sort(info.header) && info.header.k > 32) {
            return dump.write_tsv(file, writer);
        }
        #[cfg(any(unix, windows))]
        {
            let source = FileSections {
                file: &file,
                summary: info.summary,
                at: HEADER_BYTES as u64,
                end: footer,
                records: 0,
            };
            dump.write(info.header, source, Some(&file), &mut writer)
        }
        #[cfg(not(any(unix, windows)))]
        unreachable!()
    }

    fn has_to_sort(&self, header: DatabaseHeader) -> bool {
        self.sorted && !(header.order == KeyOrder::Kmer && header.ascending)
    }

    fn write<S: Source>(
        &self,
        header: DatabaseHeader,
        source: S,
        file: Option<&File>,
        writer: &mut dyn Write,
    ) -> io::Result<Summary> {
        if self.has_to_sort(header) {
            self.sort(header, source, file, writer)
        } else {
            self.write_rows(header, source, file, writer)
        }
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
        let turns = Mutex::new(Turns {
            source,
            found: 0,
            ended: false,
        });
        let (state, consume, finish, turns_ref) = (&state, &consume, &finish, &turns);
        std::thread::scope(|scope| {
            let (sender, receiver) =
                channel::bounded::<io::Result<(usize, Vec<u8>, Ends)>>(2 * self.threads);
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
                            // (Disconnected tickets: the writer has stopped.)
                            while tickets.recv().is_ok() {
                                let found = turns_ref.lock().map_err(|_| failed())?.find(&mut run);
                                let Some(turn) = found? else { break };
                                S::read(file, &mut run)?;
                                let mut text = recycled.try_recv().unwrap_or_default();
                                // All of it goes to the writer at once.
                                let mut keep = |_: &mut Vec<u8>| Ok(());
                                let mut output = Output::new(std::mem::take(&mut text), &mut keep);
                                let ends = decode_run(&run, header, self.filter, |records| {
                                    consume(&mut own, records, &mut output)
                                })?;
                                text = std::mem::take(output.buffer());
                                if sender.send(Ok((turn, text, ends))).is_err() {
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
            let mut previous = None;
            // Returning early drops the receiver and the tickets, which stops
            // the threads.
            for made in &receiver {
                let (made, text, ends) = made?;
                waiting.insert(made, (text, ends));
                while let Some((mut text, ends)) = waiting.remove(&turn) {
                    if let Some((first, last)) = ends.filter(|_| header.ascending) {
                        if previous.is_some_and(|previous| previous >= first) {
                            return Err(invalid("database keys out of order"));
                        }
                        previous = Some(last);
                    }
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
        let hashed = header.order == KeyOrder::Hash;
        self.decode(
            header,
            source,
            file,
            writer,
            || (),
            |(), records, output| match records.keys {
                RecordKeys::Values(values) if hashed => {
                    push_mixed_rows(values, records.counts, k, mixer, output)
                }
                RecordKeys::Values(values) => push_rows(values, records.counts, k, output),
                RecordKeys::Raw(keys) => {
                    let keys = keys.chunks_exact(k.div_ceil(4));
                    keys.zip(records.counts).try_for_each(|(key, &count)| {
                        if self.filter.matches(count) {
                            push_raw_row(key, k, count, output)
                        } else {
                            Ok(())
                        }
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
        let sorter = if entries.saturating_mul(16) <= self.memory / 2 {
            Sorter::in_memory(bits, entries)
        } else {
            Sorter::on_disk(bits, entries, self.memory, self.threads, &self.directory)?
        };
        let hashed = header.order == KeyOrder::Hash;
        let summary = self.decode(
            header,
            source,
            file,
            writer,
            Batch::default,
            |batch, records, _| {
                let RecordKeys::Values(values) = records.keys else {
                    return Err(invalid("expected a database of k <= 32"));
                };
                values.iter().zip(records.counts).try_for_each(|(&value, &count)| {
                    let key = if hashed { mixer.unmix(value) } else { value };
                    sorter.push(batch, key, count)
                })
            },
            |mut batch| sorter.flush(&mut batch),
        )?;
        sorter.write(self.threads, writer, sorted::tsv_rows(header.k))?;
        Ok(summary)
    }
}

/// The keys of records: values, or the bytes of whole keys.
enum RecordKeys<'a> {
    Values(&'a [u64]),
    Raw(&'a [u8]),
}

/// Records of a block. Those with values are the ones that match a filter;
/// of those with whole keys, the rest are still to be left out.
struct Records<'a> {
    keys: RecordKeys<'a>,
    counts: &'a [u64],
}

/// Verify and decode sections, and call `visit` with the records of every
/// block that match `filter`. Returns the ends of the sections.
fn decode_run(
    run: &Run,
    database: DatabaseHeader,
    filter: CountFilter,
    mut visit: impl FnMut(Records<'_>) -> io::Result<()>,
) -> io::Result<Ends> {
    let (keys, k) = (database.keys(), database.k);
    let mut ends: Ends = None;
    let (mut values, mut counts) = ([0; BLOCK], [0; BLOCK]);
    for (start, header) in &run.sections {
        let length = header.bytes as usize;
        let bytes = &run.bytes[*start..];
        header.check(&bytes[..length])?;
        let section = Section::new(bytes, length, header.records as usize, keys)?;
        // Within a section keys ascend; over several, if the database does,
        // which is for the writer to find.
        let mut previous = None;
        for index in 0..section.blocks() {
            let block = section.block(index)?;
            if keys != Keys::Values {
                let n = block.counts(&mut counts).ok_or_else(invalid_counts)?;
                visit(Records {
                    keys: RecordKeys::Raw(block.raw()),
                    counts: &counts[..n],
                })?;
                continue;
            }
            // Where only counts of one are, and those are left out, there is
            // nothing to decode.
            if filter.min_count > 1 && block.only_ones() {
                continue;
            }
            let mut n =
                section.values(index, &block, key_bits(k), &mut previous, &mut values)?;
            if ends.is_none() {
                ends = Some((values[0], values[0]));
            }
            if block.counts(&mut counts) != Some(n) {
                return Err(invalid_counts());
            }
            if !filter.is_all() {
                n = keep(&mut values, &mut counts, n, filter);
            }
            visit(Records {
                keys: RecordKeys::Values(&values[..n]),
                counts: &counts[..n],
            })?;
        }
        if let (Some((_, last)), Some(previous)) = (&mut ends, previous) {
            *last = previous;
        }
    }
    Ok(ends)
}

/// Keep only those of the first `n` records whose counts match `filter`, and
/// return how many there are.
#[inline(always)]
fn keep(
    values: &mut [u64; BLOCK],
    counts: &mut [u64; BLOCK],
    n: usize,
    filter: CountFilter,
) -> usize {
    let (least, most) = (filter.min_count, filter.max_count.unwrap_or(u64::MAX));
    let mut kept = 0;
    for index in 0..n {
        let count = counts[index];
        values[kept] = values[index];
        counts[kept] = count;
        kept += usize::from(count >= least && count <= most);
    }
    kept
}

/// Append the row of a whole key of `k` bases.
fn push_raw_row(key: &[u8], k: usize, count: u64, output: &mut Output<'_>) -> io::Result<()> {
    match k {
        ..=40 => push_wide(u16::read_le(key), k, count, output),
        41..=48 => push_wide(u32::read_le(key), k, count, output),
        49..=64 => push_wide(u64::read_le(key), k, count, output),
        65..=96 => push_wide(<[u64; 2]>::read_le(key), k, count, output),
        97..=128 => push_wide(<[u64; 3]>::read_le(key), k, count, output),
        _ => {
            let mut bases = vec![0; k];
            unpack_bases(key, &mut bases);
            push_row(&bases, count, output)
        }
    }
}

#[inline(always)]
fn push_wide<H: HighKey>(
    (hi, lo): (H, u64),
    k: usize,
    count: u64,
    output: &mut Output<'_>,
) -> io::Result<()> {
    push_wide_row(hi, lo, k, count, output)
}

/// Write the bases of a whole key.
fn unpack_bases(key: &[u8], bases: &mut [u8]) {
    // Four bases of a byte at a time, from the last.
    let mut at = bases.len();
    for &byte in key {
        for index in 0..at.min(4) {
            bases[at - 1 - index] = b"ACGT"[usize::from(byte >> (2 * index) & 3)];
        }
        at = at.saturating_sub(4);
    }
}

const _: () = assert!(READ < OUTPUT_CHUNK);
