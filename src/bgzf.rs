//! Decoding BGZF on several threads: the gzip of BAM files and of `bgzip`.
//!
//! A BGZF file is a gzip file of many small members, of at most 64 KiB each
//! way, whose headers say how long they are. So where members start is known
//! without decoding any, and none needs what is before it: unlike the chunks
//! of other gzip files (see [`crate::pargz`]), they are decoded straight to
//! bytes, wherever they are.
//!
//! The threads take turns at reading the input, two runs of whole members at a
//! time, and decode what they have read while the next one reads: both at once,
//! which takes a thread little longer than one (see [`advance_two`]). Whoever
//! reads also queues where its output will arrive, so that the output is in
//! order, and waits there if enough of it has not been taken yet. The input is
//! read in order and can be a pipe.
//!
//! What is not a whole member of BGZF, such as an ordinary gzip member after
//! some of BGZF, or the end of a file that was cut short, is handed back with
//! all that follows, for the general decoder to decode or to say what is wrong
//! with it.

use std::io::{self, Read};
use std::sync::{Arc, Mutex};

use crossbeam_channel::{Receiver, Sender, bounded};

use crate::gzip::{GzDecoder, SLACK, Step, advance_two};
use crate::{invalid, lock};

/// Compressed bytes read at a time, and the most that a run decodes to, but for
/// its last member.
const RUN: usize = if cfg!(test) { 96 * 1024 } else { 256 * 1024 };
const MOST_DECODED: usize = 4 * 1024 * 1024;
/// The largest member, and what it decodes to at most.
const MEMBER: usize = 64 * 1024;
/// Bytes of a member's header.
pub(crate) const HEADER: usize = 18;

/// Bytes of the empty member that a file ends with.
pub(crate) const EMPTY: usize = 28;

/// Whether `bytes` are such a member: an empty block, of a checksum and length
/// of zero.
pub(crate) fn is_empty_member(bytes: &[u8; EMPTY]) -> bool {
    member_length(bytes) == Some(EMPTY) && bytes[HEADER..] == [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]
}

/// The length of the BGZF member that starts with `bytes`, of which there are at
/// least [`HEADER`]: the extra field of its gzip header has it. `None` for any
/// other bytes, also of gzip.
pub(crate) fn member_length(bytes: &[u8]) -> Option<usize> {
    let header: &[u8; HEADER] = bytes.first_chunk()?;
    let is_member = header[..4] == [0x1f, 0x8b, 8, 4] && header[10..16] == *b"\x06\0BC\x02\0";
    let length = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
    // An empty block and the trailer, at least.
    (is_member && length >= HEADER + 2 + 8).then_some(length)
}

/// What comes next in the output.
enum Next {
    /// What a run was decoded to, when it has been.
    Run(Receiver<io::Result<(Vec<u8>, usize)>>),
    /// What is not BGZF, and all that follows.
    Rest(Box<dyn Read + Send>),
    Failed(io::Error),
    End,
}

/// What a decoder gives for its output so far.
pub(crate) enum Part {
    /// That many bytes of a buffer, which are never none.
    Bytes(Vec<u8>, usize),
    /// What is not BGZF, and all that follows, still compressed.
    Rest(Box<dyn Read + Send>),
    End,
}

/// The input, read by one thread at a time.
struct Input<R> {
    reader: R,
    /// What was read of the member after the last run.
    carry: Vec<u8>,
    ended: bool,
}

/// Compressed bytes: those before `end`, from `at` on.
#[derive(Default)]
struct Compressed {
    bytes: Vec<u8>,
    at: usize,
    end: usize,
}

impl Read for Compressed {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let length = buffer.len().min(self.end - self.at);
        buffer[..length].copy_from_slice(&self.bytes[self.at..][..length]);
        self.at += length;
        Ok(length)
    }
}

/// What was read for a thread.
enum Run {
    /// Whole members, which say that they decode to so many bytes, and whether
    /// there may be more without waiting for them.
    Members {
        decoded: usize,
        more: bool,
    },
    /// Something else, of so many bytes so far.
    Other {
        length: usize,
    },
    End,
}

impl<R: Read> Input<R> {
    /// Read whole members into `run`.
    fn next_run(&mut self, run: &mut Compressed) -> io::Result<Run> {
        run.bytes.resize(RUN + MEMBER, 0);
        let mut filled = self.carry.len();
        run.bytes[..filled].copy_from_slice(&self.carry);
        self.carry.clear();
        (run.at, run.end) = (0, 0);
        let mut decoded = 0;
        let mut more = true;
        loop {
            // Whole members among what has been read.
            let other = loop {
                let bytes = &run.bytes[run.end..filled];
                if bytes.len() < HEADER || decoded >= MOST_DECODED {
                    break false;
                }
                let Some(length) = member_length(bytes) else {
                    break true;
                };
                let Some(trailer) = bytes.get(length - 4..length) else {
                    break false;
                };
                let output = u32::from_le_bytes(trailer.try_into().expect("four bytes")) as usize;
                if output > MEMBER {
                    break true;
                }
                decoded += output;
                run.end += length;
            };
            let full = filled >= RUN || decoded >= MOST_DECODED;
            if run.end > 0 && (other || full || self.ended) {
                break;
            }
            if other || self.ended {
                return Ok(match filled {
                    0 => Run::End,
                    length => Run::Other { length },
                });
            }
            let wanted = &mut run.bytes[filled..RUN.max(filled + 1)];
            let read = match self.reader.read(wanted) {
                Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
                result => result?,
            };
            // A pipe gives what it has: members are not kept waiting for more.
            more = read == wanted.len();
            filled += read;
            self.ended = read == 0;
            if !more && run.end > 0 {
                break;
            }
        }
        self.carry.extend_from_slice(&run.bytes[run.end..filled]);
        Ok(Run::Members { decoded, more })
    }
}

/// A run of members being decoded.
#[derive(Default)]
struct Decoding {
    output: Vec<u8>,
    /// Bytes decoded so far, and those that the members say they decode to.
    out: usize,
    length: usize,
}

impl Decoding {
    fn new(mut output: Vec<u8>, length: usize) -> Self {
        // With room for one more, the decoder goes on to the end of every
        // member.
        if output.len() < length + 1 + SLACK {
            output.resize(length + 1 + SLACK, 0);
        }
        Self {
            output,
            out: 0,
            length,
        }
    }

    fn limit(&self) -> usize {
        self.length + 1
    }

    /// After a step of the decoder, whether that was the last.
    fn is_done(&self, decoder: &mut GzDecoder<Compressed>, step: Step) -> io::Result<bool> {
        match step {
            Step::End if self.out == self.length => Ok(true),
            Step::NeedInput if !decoder.ended() => decoder.fill().map(|()| false),
            _ => Err(invalid("corrupt BGZF block")),
        }
    }

    /// Decode to the end.
    fn finish(&mut self, decoder: &mut GzDecoder<Compressed>) -> io::Result<()> {
        loop {
            let limit = self.limit();
            let step = decoder.advance(&mut self.output, &mut self.out, limit)?;
            if self.is_done(decoder, step)? {
                return Ok(());
            }
        }
    }
}

/// Decode two runs at once, unless something is wrong with one of them.
fn decode_two(
    [first, second]: &mut [GzDecoder<Compressed>; 2],
    [one, two]: &mut [Decoding; 2],
) -> io::Result<()> {
    loop {
        let limits = [one.limit(), two.limit()];
        let (stopped, step) = advance_two(
            [&mut *first, &mut *second],
            [&mut one.output, &mut two.output],
            [&mut one.out, &mut two.out],
            limits,
        )?;
        if stopped == 0 {
            if one.is_done(first, step)? {
                return two.finish(second);
            }
        } else if two.is_done(second, step)? {
            return one.finish(first);
        }
    }
}

/// A BGZF file being decoded.
pub(crate) struct BgzfDecoder {
    order: Receiver<Next>,
    recycle: Sender<Vec<u8>>,
    ended: bool,
}

impl BgzfDecoder {
    /// Decode `reader` on that many threads. They end when its output has been
    /// read, or soon after this is dropped, which does not wait for them: one
    /// may be reading a slow pipe.
    pub(crate) fn new(reader: impl Read + Send + 'static, threads: usize) -> io::Result<Self> {
        let threads = threads.max(1);
        let ahead = 2 * threads + 2;
        let (sender, order) = bounded(ahead);
        let (recycle, recycled) = bounded::<Vec<u8>>(ahead);
        let input = Arc::new(Mutex::new(Some(Input {
            reader,
            carry: Vec::new(),
            ended: false,
        })));
        for index in 0..threads {
            let (input, sender, recycled) = (Arc::clone(&input), sender.clone(), recycled.clone());
            std::thread::Builder::new()
                .name(format!("decoder-{index}"))
                .spawn(move || work(&input, &sender, &recycled))?;
        }
        Ok(Self {
            order,
            recycle,
            ended: false,
        })
    }

    /// The next bytes of the output, or what else is next. Errors arrive in
    /// order, after all output before them.
    pub(crate) fn next_part(&mut self) -> io::Result<Part> {
        let failed = || io::Error::other("gzip decoder failed");
        while !self.ended {
            match self.order.recv().map_err(|_| failed())? {
                Next::Run(output) => match output.recv().map_err(|_| failed())?? {
                    // The last member of a file is an empty one.
                    (bytes, 0) => self.recycle(bytes),
                    (bytes, length) => return Ok(Part::Bytes(bytes, length)),
                },
                Next::Rest(rest) => {
                    self.ended = true;
                    return Ok(Part::Rest(rest));
                }
                Next::Failed(error) => return Err(error),
                Next::End => self.ended = true,
            }
        }
        Ok(Part::End)
    }

    /// Return the allocation of a part that has been read.
    pub(crate) fn recycle(&self, bytes: Vec<u8>) {
        if !bytes.is_empty() {
            let _ = self.recycle.try_send(bytes);
        }
    }
}

/// Where the output of a run is to go, and how many bytes it is said to be.
type Wanted = (Sender<io::Result<(Vec<u8>, usize)>>, usize);

/// Read one or two runs, and queue where their output will arrive. Returns
/// nothing when there is nothing more to do after those.
fn take_turn<R: Read + Send + 'static>(
    input: &Mutex<Option<Input<R>>>,
    order: &Sender<Next>,
    runs: &mut [Compressed; 2],
    wanted: &mut Vec<Wanted>,
) -> Option<()> {
    let mut turn = lock(input);
    // If reading panics there is no input left, and no end of it in the queue.
    let mut input = turn.take()?;
    for run in runs {
        let last = match input.next_run(run) {
            Ok(Run::Members { decoded, more }) => {
                let (output, arrives) = bounded(1);
                // This waits while enough output is queued, as do those that
                // wait for their turn.
                order.send(Next::Run(arrives)).ok()?;
                wanted.push((output, decoded));
                if more {
                    continue;
                }
                break;
            }
            Ok(Run::Other { length }) => {
                let mut start = std::mem::take(&mut run.bytes);
                start.truncate(length);
                Next::Rest(Box::new(io::Cursor::new(start).chain(input.reader)))
            }
            Ok(Run::End) => Next::End,
            Err(error) => Next::Failed(error),
        };
        let _ = order.send(last);
        return None;
    }
    *turn = Some(input);
    Some(())
}

/// One decoding thread, until there is no more input or no one takes the output.
fn work<R: Read + Send + 'static>(
    input: &Mutex<Option<Input<R>>>,
    order: &Sender<Next>,
    recycled: &Receiver<Vec<u8>>,
) {
    let mut decoders = [(); 2].map(|()| GzDecoder::<_, u8>::new(Compressed::default()));
    let mut runs = <[Compressed; 2]>::default();
    let mut wanted = Vec::new();
    let mut more = Some(());
    while more.is_some() {
        more = take_turn(input, order, &mut runs, &mut wanted);
        let mut decoding = <[Decoding; 2]>::default();
        for (index, &(_, length)) in wanted.iter().enumerate() {
            decoders[index].reset(std::mem::take(&mut runs[index]));
            decoding[index] = Decoding::new(recycled.try_recv().unwrap_or_default(), length);
        }
        let both = wanted.len() == 2 && decode_two(&mut decoders, &mut decoding).is_ok();
        for (index, (arrives, length)) in wanted.drain(..).enumerate() {
            let (decoder, decoding) = (&mut decoders[index], std::mem::take(&mut decoding[index]));
            let result = match both {
                true => Ok((decoding.output, length)),
                // Alone, or again, to find out which of them fails.
                false => {
                    let run = Compressed {
                        at: 0,
                        ..decoder.take_reader()
                    };
                    decoder.reset(run);
                    let mut decoding = Decoding::new(decoding.output, length);
                    decoding.finish(decoder).map(|()| (decoding.output, length))
                }
            };
            runs[index] = decoder.take_reader();
            if arrives.send(result).is_err() {
                return;
            }
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::testing::{Fails, Random, gzip, random_of};

    /// A BGZF member of these bytes.
    pub(crate) fn member(bytes: &[u8], level: u32) -> Vec<u8> {
        let plain = gzip(bytes, level);
        let mut member = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\0\0".to_vec();
        member.extend_from_slice(&plain[10..]);
        let length = u16::try_from(member.len() - 1).unwrap();
        member[16..18].copy_from_slice(&length.to_le_bytes());
        member
    }

    /// A BGZF file of these bytes, in members of `size` of them.
    pub(crate) fn bgzip(bytes: &[u8], size: usize, level: u32) -> Vec<u8> {
        let mut file: Vec<u8> = bytes
            .chunks(size)
            .flat_map(|part| member(part, level))
            .collect();
        file.extend(member(b"", 6));
        file
    }

    /// The output, and what is left of the input.
    fn decoded(
        reader: impl Read + Send + 'static,
        threads: usize,
    ) -> io::Result<(Vec<u8>, Vec<u8>)> {
        let mut decoder = BgzfDecoder::new(reader, threads)?;
        let (mut output, mut left) = (Vec::new(), Vec::new());
        loop {
            match decoder.next_part()? {
                Part::Bytes(bytes, length) => {
                    assert!(length > 0);
                    output.extend_from_slice(&bytes[..length]);
                    decoder.recycle(bytes);
                }
                Part::Rest(mut rest) => {
                    rest.read_to_end(&mut left)?;
                }
                Part::End => return Ok((output, left)),
            }
        }
    }

    /// Reads of any length up to some, as a pipe has them.
    struct Pipe(io::Cursor<Vec<u8>>, Random, usize);

    impl Read for Pipe {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            let length = buffer.len().min(1 + self.1.below(self.2));
            self.0.read(&mut buffer[..length])
        }
    }

    #[test]
    fn members_of_any_size_are_decoded_in_order() {
        let mut state = 5;
        let data = random_of(b"ACGTACGTFFFFFFF:,#\n", 3_000_000, &mut state);
        for (size, level) in [
            (65_280, 6),
            (65_280, 1),
            (1_000, 6),
            (65_000, 0),
            (40_000, 9),
        ] {
            let file = bgzip(&data, size, level);
            for threads in [1, 2, 7] {
                let (output, left) = decoded(io::Cursor::new(file.clone()), threads).unwrap();
                assert!(
                    output == data && left.is_empty(),
                    "{size} bytes, {threads} threads"
                );
            }
            for most in [1_000, 70_000] {
                let pipe = Pipe(io::Cursor::new(file.clone()), Random(9), most);
                assert!(
                    decoded(pipe, 3).unwrap() == (data.clone(), Vec::new()),
                    "pipe"
                );
            }
        }
        assert_eq!(decoded(io::empty(), 2).unwrap(), (Vec::new(), Vec::new()));
        // Much more than a run may decode to.
        let long = vec![b'A'; 40_000_000];
        let file = bgzip(&long, 65_536, 6);
        assert!(decoded(io::Cursor::new(file), 3).unwrap().0 == long);
    }

    #[test]
    fn what_is_not_bgzf_is_handed_back_with_all_after_it() {
        let data = random_of(b"ACGT\n", 700_000, &mut 6);
        let file = bgzip(&data, 65_280, 6);
        let mut large = member(&data[..60_000], 6);
        let length = large.len();
        large[length - 4..].copy_from_slice(&70_000_u32.to_le_bytes());
        for rest in [
            gzip(&data, 6),
            b"garbage".to_vec(),
            file[..5_000].to_vec(),
            large,
        ] {
            let both = [&file[..], &rest, &file[..]].concat();
            let cut = [&file[..], &rest].concat();
            for threads in [1, 4] {
                let (output, left) = decoded(io::Cursor::new(cut.clone()), threads).unwrap();
                assert!(output == data && left == rest);
                if rest.len() != 5_000 {
                    let (output, left) = decoded(io::Cursor::new(both.clone()), threads).unwrap();
                    assert!(output == data && left == both[file.len()..]);
                }
            }
        }
    }

    #[test]
    fn damage_is_reported_after_the_output_before_it() {
        let data = random_of(b"ACGTN\n", 1_500_000, &mut 7);
        let file = bgzip(&data, 65_280, 6);
        let first = member_length(&file).unwrap();
        for at in (HEADER..file.len() - 28).step_by(file.len() / 60) {
            let mut damaged = file.clone();
            damaged[at] ^= 0x10;
            let (output, left) = match decoded(io::Cursor::new(damaged), 3) {
                Err(_) => continue,
                Ok(decoded) => decoded,
            };
            // Damage to a header ends what is BGZF, unless it is to something
            // that means nothing here.
            let is_harmless = output == data && left.is_empty();
            let is_handed_back = !left.is_empty() && data.starts_with(&output);
            assert!(is_harmless || is_handed_back, "byte {at}");
        }
        let mut damaged = file.clone();
        damaged[first - 8] ^= 1;
        let error = decoded(io::Cursor::new(damaged), 2).unwrap_err();
        assert_eq!(error.to_string(), crate::gzip::BAD_CHECKSUM);
        // An error of the reader comes after what was read before it.
        let mut decoder = BgzfDecoder::new(io::Cursor::new(file).chain(Fails), 2).unwrap();
        let mut length = 0;
        let error = loop {
            match decoder.next_part() {
                Ok(Part::Bytes(bytes, part)) => {
                    assert!(data[length..].starts_with(&bytes[..part]));
                    length += part;
                }
                Ok(_) => panic!("the reader fails"),
                Err(error) => break error,
            }
        };
        assert_eq!(error.to_string(), "injected read failure");
        assert!(length > data.len() / 2);
    }
}
