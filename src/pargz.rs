//! Decoding one gzip stream on several threads.
//!
//! The compressed file is divided into chunks of a fixed size, and threads
//! decode chunks ahead of each other. A thread that takes a chunk does not
//! know two things (this is the design of pugz, Kerbiriou and Chikhi 2019, and
//! rapidgzip, Knespel and Brunst 2023):
//!
//! * Where a block starts. Blocks start at any bit, unmarked; but a block's
//!   header describes two complete prefix codes, which other bits hardly ever
//!   do, so the first place from the chunk's start on where a header can be
//!   read is where a block starts ([`find_block`]). Decoding goes on past the
//!   end of the chunk to the first block that starts in the next.
//! * The 32 KiB of output before it, the window, which matches copy from. The
//!   chunk is decoded to 16-bit words, where a value from `MARKER` on stands
//!   for a byte of the window. Once the chunk before has been decoded, its
//!   end is the window, and the markers are replaced by its bytes.
//!
//! What was found is checked against what comes before it, in order: a chunk
//! is used only if it starts at the bit where the one before it stopped, and
//! is decoded again from there if not. So the output is exact whatever the
//! search finds, and a stream in which it finds nothing (stored blocks) or the
//! wrong thing is merely decoded one chunk after the other. Checksums are
//! computed chunk by chunk, combined in order, and verified for each member.
//!
//! The next chunk in order is the head. A thread without work first sees
//! whether the head has been decoded. If so it determines the window after
//! it, which takes little time and lets another thread go on with the chunk
//! after that, and then replaces the markers of the whole chunk. If nobody is
//! decoding the head, it does, to plain bytes, since the window is known.
//! Otherwise it decodes a chunk further on, unless enough are waiting to be
//! read. Markers make decoding take half as long again, so one chunk in as
//! many as there are threads is left to be decoded when it is the head.

use std::collections::{HashMap, HashSet, VecDeque};
use std::fs::File;
use std::io::{self, Read};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;

use crate::invalid;
use crate::lock;
use crate::gzip::{self, GzDecoder, Member, SLACK, Step, Unit, WINDOW};

/// Compressed bytes per chunk.
const CHUNK: u64 = if cfg!(test) { 16 * 1024 } else { 1024 * 1024 };
/// The smallest file worth decoding in parallel.
pub(crate) const MIN_FILE: u64 = 4 * CHUNK;
/// Bytes the system is asked to read before they are needed.
const READ_AHEAD: u64 = 32 * CHUNK;
/// Bytes read at a time when looking for a block, and those read along with
/// them, which hold the header of one that starts at the end.
const SEARCH: usize = 64 * 1024;
const HEADER: usize = 1024;
/// Units a chunk is expected to be decoded to, or fewer.
const UNITS: usize = 4 * CHUNK as usize;
/// Units a chunk may be decoded to before it is cut short at the next block,
/// and the rest is decoded separately. Bounds memory for streams that are
/// compressed extremely well.
const MAX_UNITS: usize = 4 * UNITS;
/// Units from this on stand for bytes of the window.
const MARKER: u16 = 1 << 15;
const _: () = assert!(MARKER as usize + WINDOW == 1 << 16);
/// Chunks in a row that could not be used, after which no more are decoded
/// ahead.
const MAX_MISSES: usize = 8;

/// The output before some point of the stream that a match may copy from.
struct Window {
    bytes: Box<[u8; WINDOW]>,
    /// How many of the bytes, at the end, belong to the current member.
    history: usize,
}

/// A chunk decoded ahead.
struct Decoded {
    /// The bit of the stream it was decoded from, or nothing if no block was
    /// found.
    start: Option<u64>,
    units: io::Result<Units>,
}

/// What a chunk was decoded to.
struct Units {
    /// The output follows `WINDOW` markers.
    units: Vec<u16>,
    length: usize,
    /// The bit at which the next block starts, or nothing at the end of the
    /// stream.
    end: Option<u64>,
    /// The start of the last member in `units`, or zero if it started before.
    floor: usize,
    /// Members that ended in the chunk.
    members: Vec<Member>,
}

/// Consecutive bytes of the stream's output: `length` of `bytes` from
/// `start` on.
struct Part {
    bytes: Vec<u8>,
    start: usize,
    length: usize,
    checks: Vec<Check>,
    /// Chunks that have been read once this part has.
    chunks: usize,
}

/// The part of a member that is in a part, and its trailer if it ends there.
struct Check {
    checksum: crc32fast::Hasher,
    length: usize,
    trailer: Option<(u32, u32)>,
}

struct State {
    /// The next chunk to decode ahead, and those being decoded.
    next: usize,
    active: HashSet<usize>,
    /// Chunks decoded, waiting for those before them.
    decoded: HashMap<usize, Decoded>,
    /// The head, the bit of the stream to decode it from (nothing at the end
    /// of the stream), and the output before that. While a thread determines
    /// what comes next there is no window.
    head: usize,
    position: Option<u64>,
    window: Option<Window>,
    /// Chunks in a row that could not be used.
    misses: usize,
    /// The output in order, those parts without a value still being made.
    parts: VecDeque<Option<io::Result<Part>>>,
    /// Parts taken from the front, and the chunks read with them.
    taken: usize,
    read: usize,
    /// Bytes of the file that the system has been asked to read ahead.
    advised: u64,
    /// No more output is wanted, or a thread has panicked.
    closed: bool,
    spare_units: Vec<Vec<u16>>,
    spare_bytes: Vec<Vec<u8>>,
}

/// Event notification shared with counting workers that cooperatively steal
/// `pargz` decoding jobs whenever their counting queue is empty.
pub(crate) struct Wakeup {
    generation: AtomicU64,
    waiters: AtomicUsize,
    mutex: Mutex<()>,
    changed: Condvar,
}

impl Wakeup {
    pub(crate) fn new() -> Self {
        Self {
            generation: AtomicU64::new(0),
            waiters: AtomicUsize::new(0),
            mutex: Mutex::new(()),
            changed: Condvar::new(),
        }
    }

    pub(crate) fn snapshot(&self) -> u64 {
        self.generation.load(Ordering::SeqCst)
    }

    pub(crate) fn notify_one(&self) {
        self.generation.fetch_add(1, Ordering::SeqCst);
        if self.waiters.load(Ordering::SeqCst) > 0 {
            let _guard = lock(&self.mutex);
            self.changed.notify_one();
        }
    }

    pub(crate) fn notify_all(&self) {
        self.generation.fetch_add(1, Ordering::SeqCst);
        if self.waiters.load(Ordering::SeqCst) > 0 {
            let _guard = lock(&self.mutex);
            self.changed.notify_all();
        }
    }

    pub(crate) fn wait(&self, seen: u64) {
        self.waiters.fetch_add(1, Ordering::SeqCst);
        if self.generation.load(Ordering::SeqCst) == seen {
            let guard = lock(&self.mutex);
            if self.generation.load(Ordering::SeqCst) == seen {
                drop(
                    self.changed
                        .wait(guard)
                        .unwrap_or_else(PoisonError::into_inner),
                );
            }
        }
        self.waiters.fetch_sub(1, Ordering::SeqCst);
    }
}

struct Shared {
    file: File,
    size: u64,
    chunks: usize,
    /// Chunks that may be decoded and not yet read.
    ahead: usize,
    /// One in this many is only decoded as the head.
    threads: usize,
    state: Mutex<State>,
    changed: Condvar,
    wakeup: Option<Arc<Wakeup>>,
}

/// Read from `file` at `offset`, wherever others are reading from.
pub(crate) fn read_at(file: &File, buffer: &mut [u8], offset: u64) -> io::Result<usize> {
    #[cfg(unix)]
    return std::os::unix::fs::FileExt::read_at(file, buffer, offset);
    #[cfg(windows)]
    return std::os::windows::fs::FileExt::seek_read(file, buffer, offset);
}

/// Read from `file` at `offset` until the buffer is full or the file ends, and
/// return how much that was.
pub(crate) fn read_full_at(file: &File, buffer: &mut [u8], offset: u64) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buffer.len() {
        match read_at(file, &mut buffer[filled..], offset + filled as u64) {
            Ok(0) => break,
            Ok(read) => filled += read,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(filled)
}

/// The file from some byte on.
struct Source {
    shared: Arc<Shared>,
    offset: u64,
}

impl Read for Source {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let read = read_at(&self.shared.file, buffer, self.offset)?;
        self.offset += read as u64;
        Ok(read)
    }
}

/// What a thread does next.
enum Job {
    /// Find a block in a chunk and decode it from there.
    Ahead(usize),
    /// Decode the head, from where it starts, given the window before it.
    Head(usize, u64, Window),
    /// Make output of the decoded head.
    Finish(Units, Window),
}

/// Reusable per-worker decoding buffers for cooperative [`Helper::step`] calls.
pub(crate) struct DecodeScratch {
    decoder: Option<GzDecoder<Source, u16>>,
    plain_decoder: Option<GzDecoder<Source, u8>>,
    search: Vec<u8>,
    bytes: Box<[u8; 1 << 16]>,
}

impl DecodeScratch {
    pub(crate) fn new() -> Self {
        let mut bytes: Box<[u8; 1 << 16]> = Box::new([0; 1 << 16]);
        for (value, byte) in bytes[..256].iter_mut().enumerate() {
            *byte = value as u8;
        }
        Self {
            decoder: None,
            plain_decoder: None,
            search: Vec::new(),
            bytes,
        }
    }
}

/// Cooperative handle allowing counting workers to steal gzip decode/resolve
/// jobs directly from an active [`ParallelDecoder`] when idle.
#[derive(Clone)]
pub(crate) struct Helper {
    id: u64,
    shared: Arc<Shared>,
}

impl Helper {
    pub(crate) fn id(&self) -> u64 {
        self.id
    }

    /// Have the reader of the output fail instead of waiting for it.
    pub(crate) fn close(&self) {
        self.shared.close();
    }

    /// Execute at most one available decode/resolve job. Returns `true` if a
    /// job was performed, `false` if none is currently ready.
    pub(crate) fn step(&self, scratch: &mut DecodeScratch) -> bool {
        let Some(job) = self.shared.try_next_job() else {
            return false;
        };
        self.shared.run_job(job, scratch);
        true
    }
}

impl Shared {
    fn lock(&self) -> MutexGuard<'_, State> {
        lock(&self.state)
    }

    fn wait<'a>(&self, state: MutexGuard<'a, State>) -> MutexGuard<'a, State> {
        self.changed
            .wait(state)
            .unwrap_or_else(PoisonError::into_inner)
    }

    fn notify(&self) {
        self.changed.notify_all();
        if let Some(wakeup) = &self.wakeup {
            wakeup.notify_all();
        }
    }

    fn close(&self) {
        let mut state = self.lock();
        state.closed = true;
        state.spare_units.clear();
        state.spare_bytes.clear();
        drop(state);
        self.notify();
    }

    /// The bit of the stream at which a chunk ends.
    fn end(&self, chunk: usize) -> u64 {
        if chunk + 1 < self.chunks {
            (chunk as u64 + 1) * CHUNK * 8
        } else {
            u64::MAX
        }
    }

    fn run_job(self: &Arc<Self>, job: Job, scratch: &mut DecodeScratch) {
        let source = || Source {
            shared: Arc::clone(self),
            offset: 0,
        };
        self.read_ahead();
        match job {
            Job::Ahead(chunk) => {
                // An error will occur again when the chunk is the head.
                let start = self.find(chunk, &mut scratch.search).unwrap_or(None);
                let decoder = scratch
                    .decoder
                    .get_or_insert_with(|| GzDecoder::<_, u16>::new(source()));
                let units = match start {
                    Some(start) => self.decode_ahead(decoder, chunk, start),
                    // Never looked at, for lack of a start.
                    None => Err(io::ErrorKind::NotFound.into()),
                };
                self.decoded(chunk, Decoded { start, units });
            }
            Job::Head(chunk, start, window) => {
                let plain_decoder = scratch
                    .plain_decoder
                    .get_or_insert_with(|| GzDecoder::<_, u8>::new(source()));
                self.decode_head(plain_decoder, chunk, start, window);
            }
            Job::Finish(units, window) => self.finish(units, window, &mut scratch.bytes),
        }
    }

    /// One decoding thread.
    fn work(self: &Arc<Self>) {
        let mut scratch = DecodeScratch::new();
        while let Some(job) = self.next_job() {
            self.run_job(job, &mut scratch);
        }
    }

    /// Poll for the next ready job without blocking.
    fn poll_job(&self, state: &mut State) -> Option<Job> {
        loop {
            if state.closed {
                return None;
            }
            // Without a window, another thread is busy with the head.
            if state.window.is_some() {
                let position = state.position?;
                if position >= self.end(state.head) {
                    // A block that goes on past the end of this chunk, or
                    // the end of the one before it.
                    let head = state.head;
                    if let Some(skipped) = state.decoded.remove(&head)
                        && let Ok(units) = skipped.units
                    {
                        self.spare(state, units.units);
                    }
                    state.head += 1;
                    state.next = state.next.max(state.head);
                    continue;
                }
                let head = state.head;
                if let Some(decoded) = state.decoded.remove(&head) {
                    if decoded.start == Some(position) {
                        state.misses = 0;
                        match decoded.units {
                            Ok(units) => {
                                let window = state.window.take().expect("checked above");
                                return Some(Job::Finish(units, window));
                            }
                            Err(error) => {
                                self.fail(state, error);
                                return None;
                            }
                        }
                    }
                    state.misses += 1;
                    if let Ok(units) = decoded.units {
                        self.spare(state, units.units);
                    }
                }
                // Not decoded, or not from where it starts. Output that has
                // not been read may hold this up: a chunk can have many parts.
                if !state.active.contains(&head) && state.parts.len() < self.ahead + 2 {
                    state.next = state.next.max(head + 1);
                    let window = state.window.take().expect("checked above");
                    return Some(Job::Head(head, position, window));
                }
            }
            if state.next.is_multiple_of(self.threads) {
                state.next += 1;
            }
            let limit = self.chunks.min(state.read + self.ahead);
            if state.misses < MAX_MISSES && state.next < limit {
                let chunk = state.next;
                state.next += 1;
                state.active.insert(chunk);
                return Some(Job::Ahead(chunk));
            }
            return None;
        }
    }

    fn try_next_job(&self) -> Option<Job> {
        let mut state = self.lock();
        self.poll_job(&mut state)
    }

    /// Choose what to do next, waiting until there is something. Returns
    /// nothing when there is no more to do.
    fn next_job(&self) -> Option<Job> {
        let mut state = self.lock();
        loop {
            if let Some(job) = self.poll_job(&mut state) {
                return Some(job);
            }
            if state.closed || (state.window.is_some() && state.position.is_none()) {
                return None;
            }
            state = self.wait(state);
        }
    }

    /// Have the system read what will be needed next: threads that read here
    /// and there do not look like a sequential reader to it.
    fn read_ahead(&self) {
        let advised = {
            let mut state = self.lock();
            let wanted = (state.next as u64 * CHUNK + READ_AHEAD).min(self.size);
            // Not in smaller pieces than a chunk.
            if wanted < state.advised + CHUNK {
                return;
            }
            std::mem::replace(&mut state.advised, wanted)..wanted
        };
        for start in advised.clone().step_by(CHUNK as usize) {
            let length = CHUNK.min(advised.end - start);
            crate::disk::advise(&self.file, start, length as u32);
        }
    }

    /// Keep an allocation for reuse.
    fn spare(&self, state: &mut State, units: Vec<u16>) {
        if state.spare_units.len() < 2 && units.capacity() <= 2 * UNITS {
            state.spare_units.push(units);
        }
    }

    fn decoded(&self, chunk: usize, decoded: Decoded) {
        let mut state = self.lock();
        state.active.remove(&chunk);
        if chunk >= state.head {
            state.decoded.insert(chunk, decoded);
        } else if let Ok(units) = decoded.units {
            self.spare(&mut state, units.units);
        }
        drop(state);
        self.notify();
    }

    /// End the output with an error.
    fn fail(&self, state: &mut State, error: io::Error) {
        state.parts.push_back(Some(Err(error)));
        state.position = None;
        // Somebody must see that there is nothing left to do.
        state.window.get_or_insert_with(Window::empty);
        self.notify();
    }

    /// Let other threads go on after the head, now decoded up to `end`. Takes
    /// the place in the output of its part, which is to be put there, and the
    /// number of chunks that have been read once that has been.
    fn advance(&self, state: &mut State, window: Window, end: Option<u64>) -> (usize, usize) {
        state.window = Some(window);
        state.position = end;
        if end.is_none_or(|end| end >= self.end(state.head)) {
            state.head += 1;
            state.next = state.next.max(state.head);
        }
        state.parts.push_back(None);
        (state.taken + state.parts.len() - 1, state.head)
    }

    /// The first bit of a chunk at which a block seems to start.
    fn find(&self, chunk: usize, buffer: &mut Vec<u8>) -> io::Result<Option<u64>> {
        let (mut offset, end) = (chunk as u64 * CHUNK, (chunk as u64 + 1) * CHUNK);
        while offset < end {
            let searched = SEARCH.min((end - offset) as usize);
            buffer.clear();
            // Zeros follow the end of the file.
            buffer.resize(searched + HEADER, 0);
            read_full_at(&self.file, buffer, offset)?;
            if let Some(bit) = find_block(buffer, 8 * searched) {
                return Ok(Some(offset * 8 + bit as u64));
            }
            offset += searched as u64;
        }
        Ok(None)
    }

    /// Allocate or reuse a `u16` buffer initialized with `WINDOW` markers.
    fn take_units(&self) -> Vec<u16> {
        let mut units = self.lock().spare_units.pop().unwrap_or_default();
        if units.len() < WINDOW + UNITS + SLACK {
            units.resize(WINDOW + UNITS + SLACK, 0);
        }
        for (index, unit) in units[..WINDOW].iter_mut().enumerate() {
            *unit = MARKER | index as u16;
        }
        units
    }

    /// Decode from bit `start` on to the end of a chunk: to the first block
    /// that starts after it.
    fn decode_ahead(
        self: &Arc<Self>,
        decoder: &mut GzDecoder<Source, u16>,
        chunk: usize,
        start: u64,
    ) -> io::Result<Units> {
        let mut units = self.take_units();
        let (length, end) = self.decode(decoder, chunk, start, 0, &mut units)?;
        Ok(Units {
            units,
            length,
            end,
            floor: decoder.floor(),
            members: decoder.members().to_vec(),
        })
    }

    /// Decode the head from bit `start` on, given the window before it, and
    /// add it to the output.
    fn decode_head(
        self: &Arc<Self>,
        decoder: &mut GzDecoder<Source, u8>,
        chunk: usize,
        start: u64,
        window: Window,
    ) {
        let mut bytes = self.lock().spare_bytes.pop().unwrap_or_default();
        if bytes.len() < WINDOW + UNITS + SLACK {
            bytes.resize(WINDOW + UNITS + SLACK, 0);
        }
        bytes[..WINDOW].copy_from_slice(&window.bytes[..]);
        let floor = WINDOW - window.history;
        let (length, end) = match self.decode(decoder, chunk, start, floor, &mut bytes) {
            Ok(decoded) => decoded,
            Err(error) => return self.fail(&mut self.lock(), error),
        };
        let mut next = window;
        next.bytes.copy_from_slice(&bytes[length..length + WINDOW]);
        next.history = (WINDOW + length - decoder.floor()).min(WINDOW);
        let (ticket, chunks) = {
            let mut state = self.lock();
            self.advance(&mut state, next, end)
        };
        self.notify();
        let part = Part::new(bytes, WINDOW, length, decoder.members(), chunks);
        self.put(ticket, part, None);
    }

    /// Decode from bit `start` on to the end of a chunk, after the window at
    /// the start of `output`, which may be copied from `floor` on. Returns
    /// how much there is and the bit at which the next block starts.
    fn decode<T: Unit>(
        self: &Arc<Self>,
        decoder: &mut GzDecoder<Source, T>,
        chunk: usize,
        start: u64,
        floor: usize,
        output: &mut Vec<T>,
    ) -> io::Result<(usize, Option<u64>)> {
        let source = Source {
            shared: Arc::clone(self),
            offset: start / 8,
        };
        decoder.restart(source, start)?;
        decoder.set_floor(floor);
        decoder.stop_at(self.end(chunk));
        let mut out = WINDOW;
        loop {
            let limit = output.len() - SLACK;
            match decoder.advance(output, &mut out, limit)? {
                Step::Stop => return Ok((out - WINDOW, Some(decoder.bit_position()))),
                Step::End => return Ok((out - WINDOW, None)),
                Step::NeedInput if decoder.ended() => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "unexpected end of gzip stream",
                    ));
                }
                Step::NeedInput => decoder.fill()?,
                Step::Full => {
                    if out - WINDOW >= MAX_UNITS {
                        decoder.stop_at(0);
                    }
                    output.resize(output.len() + output.len() / 2, T::default());
                }
            }
        }
    }

    /// Make output of the head, decoded, given the window before it and a
    /// table of the byte each unit stands for, the window's part still to be
    /// filled in.
    fn finish(&self, decoded: Units, window: Window, bytes: &mut [u8; 1 << 16]) {
        bytes[usize::from(MARKER)..].copy_from_slice(&window.bytes[..]);
        let units = &decoded.units[WINDOW..WINDOW + decoded.length];
        let missing = WINDOW - window.history;
        let too_far =
            |&unit: &u16| unit >= MARKER && usize::from(unit - MARKER) < missing;
        if missing > 0 && units.iter().any(too_far) {
            return self.fail(&mut self.lock(), invalid(gzip::BAD_DISTANCE));
        }
        // The window after it, so that another thread can go on.
        let mut next = Window::empty();
        next.history = if decoded.floor > 0 {
            WINDOW + decoded.length - decoded.floor
        } else {
            window.history + decoded.length
        }
        .min(WINDOW);
        let added = decoded.length.min(WINDOW);
        next.bytes[..WINDOW - added].copy_from_slice(&window.bytes[added..]);
        resolve(
            &units[units.len() - added..],
            bytes,
            &mut next.bytes[WINDOW - added..],
        );
        let (mut output, (ticket, chunks)) = {
            let mut state = self.lock();
            let output = state.spare_bytes.pop().unwrap_or_default();
            (output, self.advance(&mut state, next, decoded.end))
        };
        self.notify();
        if output.len() < decoded.length {
            output.resize(decoded.length, 0);
        }
        resolve(units, bytes, &mut output[..decoded.length]);
        let part = Part::new(output, 0, decoded.length, &decoded.members, chunks);
        self.put(ticket, part, Some(decoded.units));
    }

    /// Put a part in its place in the output.
    fn put(&self, ticket: usize, part: Part, units: Option<Vec<u16>>) {
        let mut state = self.lock();
        let index = ticket - state.taken;
        state.parts[index] = Some(Ok(part));
        if let Some(units) = units {
            self.spare(&mut state, units);
        }
        drop(state);
        self.notify();
    }
}

impl Window {
    fn empty() -> Self {
        Self {
            bytes: Box::new([0; WINDOW]),
            history: 0,
        }
    }
}

impl Part {
    /// Given where members ended, after a window.
    fn new(
        bytes: Vec<u8>,
        start: usize,
        length: usize,
        members: &[Member],
        chunks: usize,
    ) -> Self {
        let mut checks = Vec::new();
        let mut from = 0;
        let ends = members.iter().map(|member| {
            let trailer = (member.checksum, member.length);
            (member.end - WINDOW, Some(trailer))
        });
        for (to, trailer) in ends.chain(std::iter::once((length, None))) {
            let mut checksum = crc32fast::Hasher::new();
            checksum.update(&bytes[start + from..start + to]);
            checks.push(Check {
                checksum,
                length: to - from,
                trailer,
            });
            from = to;
        }
        Self {
            bytes,
            start,
            length,
            checks,
            chunks,
        }
    }
}

/// Look up the byte each unit stands for. In reads, close to half of them
/// are markers, however far into a chunk: the headers are copied from each
/// other all the way back to the window. Telling them apart does not pay.
fn resolve(units: &[u16], bytes: &[u8; 1 << 16], output: &mut [u8]) {
    assert_eq!(units.len(), output.len());
    let mut units = units.chunks_exact(16);
    let mut output = output.chunks_exact_mut(16);
    for (u, o) in units.by_ref().zip(output.by_ref()) {
        // Balanced tree avoids an 8-deep serial shift-OR dependency chain.
        let pack = |s: &[u16]| -> u64 {
            let b0 = u64::from(bytes[usize::from(s[0])]);
            let b1 = u64::from(bytes[usize::from(s[1])]);
            let b2 = u64::from(bytes[usize::from(s[2])]);
            let b3 = u64::from(bytes[usize::from(s[3])]);
            let b4 = u64::from(bytes[usize::from(s[4])]);
            let b5 = u64::from(bytes[usize::from(s[5])]);
            let b6 = u64::from(bytes[usize::from(s[6])]);
            let b7 = u64::from(bytes[usize::from(s[7])]);
            let lo = (b0 | (b1 << 8)) | ((b2 | (b3 << 8)) << 16);
            let hi = (b4 | (b5 << 8)) | ((b6 | (b7 << 8)) << 16);
            lo | (hi << 32)
        };
        o[..8].copy_from_slice(&pack(&u[..8]).to_le_bytes());
        o[8..].copy_from_slice(&pack(&u[8..]).to_le_bytes());
    }
    for (byte, &unit) in output.into_remainder().iter_mut().zip(units.remainder()) {
        *byte = bytes[usize::from(unit)];
    }
}

/// For every four 3-bit code lengths of a block header, the part of the code
/// space they use, in 128ths.
static SPACE: [u16; 1 << 12] = {
    let mut space = [0; 1 << 12];
    let mut lens = 0;
    while lens < 1 << 12 {
        let mut index = 0;
        while index < 4 {
            let len = lens >> (3 * index) & 7;
            if len > 0 {
                space[lens] += 1 << (7 - len);
            }
            index += 1;
        }
        lens += 1;
    }
    space
};

/// The first bit before `end` at which a block with a code of its own seems
/// to start. At least 32 bytes must follow those that hold these bits.
fn find_block(bytes: &[u8], end: usize) -> Option<usize> {
    let load = |byte: usize| u64::from_le_bytes(bytes[byte..byte + 8].try_into().unwrap());
    /// Bits looked at in a word, which leaves the 13 that decide.
    const STEP: usize = 48;
    let mut at = 0;
    while at < end {
        let word = load(at / 8);
        // The block's type is two, and neither code has too many symbols:
        // the four high bits of their numbers are not all set.
        let full = |from: u32| {
            (word >> from) & (word >> (from + 1)) & (word >> (from + 2)) & (word >> (from + 3))
        };
        let mut candidates = !(word >> 1) & (word >> 2) & !full(4) & !full(9) & ((1 << STEP) - 1);
        while candidates != 0 {
            let bit = at + candidates.trailing_zeros() as usize;
            candidates &= candidates - 1;
            // The code that encodes the code lengths must be complete.
            let count = load((bit + 13) / 8) >> ((bit + 13) % 8) & 15;
            let lens = load((bit + 17) / 8) >> ((bit + 17) % 8);
            let lens = lens & (u64::MAX >> (64 - 3 * (count + 4)));
            let space = |index: u32| SPACE[(lens >> (12 * index)) as usize & 0xfff];
            if space(0) + space(1) + space(2) + space(3) + space(4) == 128
                && bit < end
                && gzip::is_block_header(bytes, bit)
            {
                return Some(bit);
            }
        }
        at += STEP;
    }
    None
}

/// Handle that returns decoded chunk buffers to a [`ParallelDecoder`] from
/// another thread (such as a counting worker parsing the chunk directly).
#[derive(Clone)]
pub(crate) struct Recycler {
    shared: Arc<Shared>,
}

impl Recycler {
    pub(crate) fn recycle(&self, bytes: Vec<u8>) {
        let mut state = self.shared.lock();
        if !bytes.is_empty()
            && state.spare_bytes.len() < 2
            && bytes.capacity() <= 2 * UNITS
        {
            state.spare_bytes.push(bytes);
        }
    }
}

/// The decompressed output of a gzip file, decoded on several threads.
pub(crate) struct ParallelDecoder {
    shared: Arc<Shared>,
    threads: Vec<JoinHandle<()>>,
    /// Of the current member, as far as it has been read.
    checksum: crc32fast::Hasher,
    length: u32,
}

impl ParallelDecoder {
    fn new_shared(
        file: File,
        size: u64,
        threads: usize,
        ahead: usize,
        wakeup: Option<Arc<Wakeup>>,
    ) -> io::Result<Arc<Shared>> {
        let chunks = usize::try_from(size.div_ceil(CHUNK).max(1))
            .map_err(|_| io::Error::other("file too large"))?;
        Ok(Arc::new(Shared {
            file,
            size,
            chunks,
            ahead: ahead.max(4),
            threads: threads.max(1),
            state: Mutex::new(State {
                next: 0,
                active: HashSet::new(),
                decoded: HashMap::new(),
                head: 0,
                position: Some(0),
                window: Some(Window::empty()),
                misses: 0,
                parts: VecDeque::new(),
                taken: 0,
                read: 0,
                advised: 0,
                closed: false,
                spare_units: Vec::new(),
                spare_bytes: Vec::new(),
            }),
            changed: Condvar::new(),
            wakeup,
        }))
    }

    /// Decode `file`, a regular file of `size` bytes, on `threads` threads.
    pub(crate) fn new(file: File, size: u64, threads: usize) -> io::Result<Self> {
        let shared = Self::new_shared(file, size, threads, 2 * threads + 2, None)?;
        let mut decoder = Self {
            shared,
            threads: Vec::new(),
            checksum: crc32fast::Hasher::new(),
            length: 0,
        };
        for index in 0..threads.max(1) {
            let shared = Arc::clone(&decoder.shared);
            let thread = std::thread::Builder::new()
                .name(format!("decoder-{index}"))
                .spawn(move || {
                    let work = std::panic::AssertUnwindSafe(|| shared.work());
                    if std::panic::catch_unwind(work).is_err() {
                        shared.close();
                    }
                })?;
            decoder.threads.push(thread);
        }
        Ok(decoder)
    }

    /// Decode `file` cooperatively using external worker threads via the
    /// returned [`Helper`], optionally spawning `extra_threads` dedicated
    /// decoder threads on spare cores (0 when workers already fill the machine).
    pub(crate) fn new_cooperative(
        file: File,
        size: u64,
        skip: usize,
        ahead: usize,
        extra_threads: usize,
        wakeup: Arc<Wakeup>,
    ) -> io::Result<(Self, Helper)> {
        static NEXT_ID: AtomicU64 = AtomicU64::new(1);
        let shared = Self::new_shared(file, size, skip, ahead, Some(wakeup))?;
        let helper = Helper {
            id: NEXT_ID.fetch_add(1, Ordering::Relaxed),
            shared: Arc::clone(&shared),
        };
        let mut decoder = Self {
            shared,
            threads: Vec::new(),
            checksum: crc32fast::Hasher::new(),
            length: 0,
        };
        for index in 0..extra_threads {
            let shared = Arc::clone(&decoder.shared);
            let thread = std::thread::Builder::new()
                .name(format!("decoder-{index}"))
                .spawn(move || {
                    let work = std::panic::AssertUnwindSafe(|| shared.work());
                    if std::panic::catch_unwind(work).is_err() {
                        shared.close();
                    }
                })?;
            decoder.threads.push(thread);
        }
        Ok((decoder, helper))
    }

    /// The next bytes of the output: some range of a buffer, which is empty at
    /// its end. Errors arrive in order, after all output before them.
    pub(crate) fn next_part(&mut self) -> io::Result<(Vec<u8>, Range<usize>)> {
        loop {
            let mut state = self.shared.lock();
            let part = loop {
                if state.parts.front().is_some_and(Option::is_some) {
                    break state.parts.pop_front().flatten().expect("checked above");
                }
                if state.parts.is_empty() && state.position.is_none() {
                    return Ok((Vec::new(), 0..0));
                }
                if state.closed {
                    return Err(io::Error::other("gzip decoder failed"));
                }
                state = self.shared.wait(state);
            };
            state.taken += 1;
            let part = part?;
            state.read = part.chunks;
            drop(state);
            self.shared.notify();
            for check in &part.checks {
                self.checksum.combine(&check.checksum);
                self.length = self.length.wrapping_add(check.length as u32);
                if let Some(trailer) = check.trailer {
                    let checksum = std::mem::take(&mut self.checksum).finalize();
                    if (checksum, std::mem::take(&mut self.length)) != trailer {
                        return Err(invalid(gzip::BAD_CHECKSUM));
                    }
                }
            }
            if part.length > 0 {
                return Ok((part.bytes, part.start..part.start + part.length));
            }
            self.recycle(part.bytes);
        }
    }

    /// A handle for returning decoded buffers from worker threads.
    pub(crate) fn recycler(&self) -> Recycler {
        Recycler {
            shared: Arc::clone(&self.shared),
        }
    }

    /// Return the allocation of a part that has been read.
    pub(crate) fn recycle(&mut self, bytes: Vec<u8>) {
        let mut state = self.shared.lock();
        if !bytes.is_empty()
            && state.spare_bytes.len() < 2
            && bytes.capacity() <= 2 * UNITS
        {
            state.spare_bytes.push(bytes);
        }
    }
}

/// Return freed multi-megabyte chunk buffers from macOS per-thread libmalloc
/// magazines back to the OS so Phase 1 buffers do not inflate Phase 2 peak RSS.
pub(crate) fn release_memory() {
    #[cfg(target_os = "macos")]
    {
        unsafe extern "C" {
            fn malloc_zone_pressure_relief(zone: *mut core::ffi::c_void, goal: usize) -> usize;
        }
        // SAFETY: null zone relieves all malloc zones; goal 0 relieves all
        // purgeable/free pages without affecting live allocations.
        unsafe {
            malloc_zone_pressure_relief(core::ptr::null_mut(), 0);
        }
    }
}

impl Drop for ParallelDecoder {
    fn drop(&mut self) {
        self.shared.close();
        for thread in self.threads.drain(..) {
            let _ = thread.join();
        }
        release_memory();
    }
}

// The files of the tests are removed while they are open.
#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use crate::testing::{file_of, gzip, random};
    use flate2::Compression;
    use flate2::write::DeflateEncoder;
    use std::io::Write;

    /// Something like reads: headers that repeat, bases, and qualities.
    fn fastq(bytes: usize, mut state: u64) -> Vec<u8> {
        let mut text = Vec::new();
        let mut read = 0;
        while text.len() < bytes {
            read += 1;
            writeln!(text, "@RUN.{read} INSTRUMENT_7:1:1101:{}/1", random(&mut state) % 20000).unwrap();
            text.extend((0..100).map(|_| b"ACGT"[(random(&mut state) >> 20 & 3) as usize]));
            text.extend_from_slice(b"\n+\n");
            text.extend((0..100).map(|_| b"FFFFF:,#"[(random(&mut state) >> 20 & 7) as usize]));
            text.push(b'\n');
        }
        text
    }

    fn decode(compressed: &[u8], threads: usize) -> io::Result<Vec<u8>> {
        let mut decoder =
            ParallelDecoder::new(file_of(compressed).unwrap(), compressed.len() as u64, threads)?;
        let mut output = Vec::new();
        loop {
            let (bytes, range) = decoder.next_part()?;
            if range.is_empty() {
                return Ok(output);
            }
            output.extend_from_slice(&bytes[range]);
            decoder.recycle(bytes);
        }
    }

    fn check(data: &[u8], compressed: &[u8], what: &str) {
        for threads in [1, 2, 5] {
            let output = decode(compressed, threads).unwrap();
            assert!(output == data, "{what} on {threads} threads");
        }
    }

    #[test]
    fn output_is_exact_at_every_level() {
        let data = fastq(1_500_000, 1);
        for level in [1, 4, 6, 9] {
            check(&data, &gzip(&data, level), &format!("level {level}"));
        }
    }

    #[test]
    fn small_and_empty_streams_are_decoded() {
        for bytes in [0, 1, 1000, 100_000] {
            let data = &fastq(bytes, 2)[..bytes];
            check(data, &gzip(data, 6), &format!("{bytes} bytes"));
        }
    }

    #[test]
    fn concatenated_members_are_decoded_wherever_they_end() {
        let data = fastq(1_200_000, 3);
        let mut compressed = Vec::new();
        // Like bgzip, which makes members of one block each, and larger ones.
        for (index, piece) in data.chunks(40_000).enumerate() {
            compressed.extend(gzip(piece, 1 + index as u32 % 9));
        }
        check(&data, &compressed, "small members");
        let mut compressed = gzip(&[], 6);
        for piece in data.chunks(500_000) {
            compressed.extend(gzip(piece, 6));
            compressed.extend(gzip(&[], 6));
        }
        check(&data, &compressed, "large members");
    }

    #[test]
    fn streams_without_blocks_to_find_are_decoded_in_order() {
        // Incompressible bytes are stored.
        let mut state = 4;
        let stored: Vec<u8> = (0..600_000).map(|_| random(&mut state) as u8).collect();
        check(&stored, &gzip(&stored, 0), "stored");
        check(&stored, &gzip(&stored, 6), "incompressible");
        // Blocks of fixed codes, one after the other.
        let data = fastq(400_000, 5);
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::new(6));
        for piece in data.chunks(40) {
            encoder.write_all(piece).unwrap();
            encoder.flush().unwrap();
        }
        let mut compressed = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255];
        compressed.extend(encoder.finish().unwrap());
        compressed.extend(crc32fast::hash(&data).to_le_bytes());
        compressed.extend((data.len() as u32).to_le_bytes());
        check(&data, &compressed, "fixed");
    }

    #[test]
    fn output_far_larger_than_the_input_is_cut_into_parts() {
        let mut data = vec![b'A'; 30_000_000];
        data.extend(fastq(200_000, 6));
        data.extend(vec![b'C'; 5_000_000]);
        check(&data, &gzip(&data, 6), "long runs");
    }

    #[test]
    fn a_gzip_file_inside_the_data_does_not_mislead() {
        // Stored, the compressed bytes are full of headers that are real
        // enough, but not where blocks of this stream start.
        let inner = gzip(&fastq(600_000, 7), 6);
        let data = [&fastq(100_000, 8)[..], &inner, &fastq(300_000, 9)].concat();
        check(&data, &gzip(&data, 0), "nested and stored");
        check(&data, &gzip(&data, 6), "nested");
    }

    #[test]
    fn damage_and_truncation_are_reported() {
        let data = fastq(1_000_000, 10);
        let compressed = gzip(&data, 6);
        for threads in [1, 3] {
            for keep in [compressed.len() - 1, compressed.len() - 9, compressed.len() / 2, 20] {
                assert!(decode(&compressed[..keep], threads).is_err(), "{keep} bytes");
            }
            for at in (0..compressed.len()).step_by(compressed.len() / 40) {
                let mut damaged = compressed.clone();
                damaged[at] ^= 0x20;
                // Bits of the header that mean nothing here may change.
                if let Ok(output) = decode(&damaged, threads) {
                    assert!(at < 10 && output == data, "byte {at}");
                }
            }
            let mut trailing = compressed.clone();
            trailing.extend_from_slice(b"garbage");
            assert!(decode(&trailing, threads).is_err());
        }
    }

    #[test]
    fn matches_may_not_reach_before_their_member() {
        // A second member whose first block copies from the end of the first.
        let first = fastq(400_000, 11);
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::new(6));
        let mut both = first.clone();
        both.extend_from_slice(&first[first.len() - 20_000..]);
        encoder.write_all(&first).unwrap();
        encoder.flush().unwrap();
        let split = encoder.get_ref().len();
        encoder.write_all(&both[first.len()..]).unwrap();
        let raw = encoder.finish().unwrap();
        let mut compressed = gzip(&first, 6);
        compressed.extend([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255]);
        compressed.extend_from_slice(&raw[split..]);
        compressed.extend(crc32fast::hash(&both[first.len()..]).to_le_bytes());
        compressed.extend((both.len() as u32 - first.len() as u32).to_le_bytes());
        for threads in [1, 3] {
            let error = decode(&compressed, threads).unwrap_err();
            assert_eq!(error.to_string(), gzip::BAD_DISTANCE);
        }
    }

    #[test]
    fn decoding_stops_when_the_reader_does() {
        let compressed = gzip(&fastq(3_000_000, 12), 6);
        let mut decoder =
            ParallelDecoder::new(file_of(&compressed).unwrap(), compressed.len() as u64, 3).unwrap();
        assert!(!decoder.next_part().unwrap().1.is_empty());
        drop(decoder);
    }

    #[test]
    fn blocks_are_found_where_they_start() {
        let data = fastq(400_000, 13);
        let mut compressed = gzip(&data, 6);
        // The first block follows the ten bytes of the member's header.
        compressed.resize(compressed.len() + HEADER, 0);
        let end = 8 * (compressed.len() - HEADER);
        assert_eq!(find_block(&compressed, end), Some(80));
        let second = find_block(&compressed[11..], end - 88).unwrap() + 88;
        let mut decoder = GzDecoder::<_, u16>::new(&compressed[..]);
        decoder.stop_at(81);
        let mut units = vec![0; WINDOW + data.len() + SLACK];
        let mut out = WINDOW;
        loop {
            let limit = units.len() - SLACK;
            match decoder.advance(&mut units, &mut out, limit).unwrap() {
                Step::NeedInput => decoder.fill().unwrap(),
                Step::Stop => break,
                _ => panic!("the stream has more than one block"),
            }
        }
        assert_eq!(decoder.bit_position(), second as u64);
    }
}
