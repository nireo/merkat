//! Writing the output file.

use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::thread::JoinHandle;

/// Written to the file at a time.
const BUFFER: usize = 4 * 1024 * 1024;
/// Writes of whole pages at multiples of this can go past the system's cache.
const PAGE: usize = 16 * 1024;
/// Buffers of which one is filled while the others are written.
const BUFFERS: usize = 4;

/// A file that is written from start to end.
///
/// A regular file is written in large pieces that start at a page both in
/// memory and in the file. A file much larger than memory does not fit in the
/// system's cache. Passing it through there only slows the writer down to the
/// pace at which the system cleans the cache, and evicts whatever else is in
/// it. Once the file has grown past an eighth of the memory, the rest goes
/// past the cache, where the system has a way to do that. A thread of its own
/// writes one piece while the next is put together.
///
/// What is not a regular file, such as a pipe, is written what it is given.
pub(crate) struct OutputFile {
    file: File,
    buffer: Buffer,
    /// Whether it is a regular file, and has grown past one buffer.
    regular: bool,
    background: Option<Background>,
    cached: u64,
}

/// `BUFFER` bytes, from the first page boundary in it on, of which some hold
/// something.
struct Buffer {
    bytes: Vec<u8>,
    start: usize,
    length: usize,
}

impl Buffer {
    fn new() -> Self {
        let bytes = vec![0; BUFFER + PAGE];
        let start = bytes.as_ptr().align_offset(PAGE).min(PAGE);
        Self {
            bytes,
            start,
            length: 0,
        }
    }

    /// Append what there is room for, and return how much that was.
    fn push(&mut self, bytes: &[u8]) -> usize {
        let taken = bytes.len().min(BUFFER - self.length);
        let at = self.start + self.length;
        self.bytes[at..at + taken].copy_from_slice(&bytes[..taken]);
        self.length += taken;
        taken
    }

    fn filled(&self) -> &[u8] {
        &self.bytes[self.start..self.start + self.length]
    }
}

/// The thread that writes to the file. It is sent buffers, which it returns
/// once they have been written, and stops after an error.
struct Background {
    full: SyncSender<Buffer>,
    empty: Receiver<Buffer>,
    /// Buffers sent and not returned yet.
    pending: usize,
    thread: JoinHandle<io::Result<()>>,
}

impl Background {
    /// Write what is sent to `file`, which is at its start.
    fn start(file: File, cached: u64) -> io::Result<Self> {
        let (full, incoming) = sync_channel::<Buffer>(BUFFERS);
        let (outgoing, empty) = sync_channel(BUFFERS);
        let thread = std::thread::Builder::new()
            .name("output".into())
            .spawn(move || {
                let (mut position, mut uncached) = (0, false);
                for mut buffer in incoming {
                    if position > cached && !uncached {
                        uncached = true;
                        merkat::bypass_cache(&file);
                    }
                    (&file).write_all(buffer.filled())?;
                    position += buffer.length as u64;
                    buffer.length = 0;
                    if outgoing.send(buffer).is_err() {
                        break;
                    }
                }
                Ok(())
            })?;
        Ok(Self {
            full,
            empty,
            pending: 0,
            thread,
        })
    }
}

impl OutputFile {
    pub(crate) fn new(file: File) -> Self {
        let regular = file.metadata().is_ok_and(|metadata| metadata.is_file());
        Self {
            file,
            buffer: Buffer::new(),
            regular,
            background: None,
            cached: merkat::total_memory() / 8,
        }
    }

    /// The error that stopped the thread.
    fn failure(&mut self) -> io::Error {
        let lost = || io::Error::other("the output thread failed");
        let Some(background) = self.background.take() else {
            return lost();
        };
        drop((background.full, background.empty));
        match background.thread.join() {
            Ok(Err(error)) => error,
            _ => lost(),
        }
    }

    /// Hand the buffer to the thread, and go on with one that is empty.
    fn send(&mut self) -> io::Result<()> {
        if self.background.is_none() {
            let file = self.file.try_clone()?;
            self.background = Some(Background::start(file, self.cached)?);
        }
        let Some(background) = &mut self.background else {
            unreachable!()
        };
        let next = if background.pending + 1 < BUFFERS {
            Some(Buffer::new())
        } else {
            background.empty.recv().ok()
        };
        let Some(next) = next else {
            return Err(self.failure());
        };
        // (One was returned, or has yet to be made.)
        background.pending = (background.pending + 1).min(BUFFERS - 1);
        let full = std::mem::replace(&mut self.buffer, next);
        if background.full.send(full).is_err() {
            return Err(self.failure());
        }
        Ok(())
    }

    /// Wait until everything that was sent has been written.
    fn wait(&mut self) -> io::Result<()> {
        while let Some(background) = &mut self.background
            && background.pending > 0
        {
            if background.empty.recv().is_err() {
                return Err(self.failure());
            }
            background.pending -= 1;
        }
        Ok(())
    }
}

impl Write for OutputFile {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if !self.regular && bytes.len() >= PAGE {
            // Not worth a copy.
            self.file.write_all(self.buffer.filled())?;
            self.buffer.length = 0;
            return self.file.write(bytes);
        }
        let taken = self.buffer.push(bytes);
        if self.buffer.length == BUFFER {
            if self.regular {
                self.send()?;
            } else {
                self.file.write_all(self.buffer.filled())?;
                self.buffer.length = 0;
            }
        }
        Ok(taken)
    }

    /// Write everything, after which nothing is written anymore.
    fn flush(&mut self) -> io::Result<()> {
        self.wait()?;
        self.file.write_all(self.buffer.filled())?;
        self.buffer.length = 0;
        self.file.flush()
    }
}

impl Seek for OutputFile {
    /// Write everything that was given, and then go where `position` says.
    fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
        self.flush()?;
        self.file.seek(position)
    }
}

impl Drop for OutputFile {
    fn drop(&mut self) {
        if let Some(background) = self.background.take() {
            drop((background.full, background.empty));
            let _ = background.thread.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    fn temporary(name: &str) -> File {
        let path = std::env::temp_dir().join(format!("merkat-{name}-{}", std::process::id()));
        let file = File::options()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        std::fs::remove_file(&path).unwrap();
        file
    }

    fn write(output: &mut OutputFile, lengths: &[usize]) -> Vec<u8> {
        let mut expected = Vec::new();
        for (index, &length) in lengths.iter().enumerate() {
            let piece: Vec<u8> = (0..length).map(|at| (at * 7 + index) as u8).collect();
            output.write_all(&piece).unwrap();
            expected.extend_from_slice(&piece);
        }
        output.flush().unwrap();
        expected
    }

    #[test]
    fn writes_what_it_is_given() {
        for lengths in [
            &[][..],
            &[5, 0, 100_000, 1],
            &[BUFFER],
            &[BUFFER - 1, 1, 1],
            &[5, 0, 100_000, BUFFER, 2 * BUFFER + 7, 1, 70_001],
            &[5 * BUFFER + 3],
        ] {
            for cached in [1, u64::MAX] {
                let file = temporary("output");
                let mut copy = file.try_clone().unwrap();
                let mut output = OutputFile::new(file);
                output.cached = cached;
                let expected = write(&mut output, lengths);
                let mut written = Vec::new();
                copy.seek(SeekFrom::Start(0)).unwrap();
                copy.read_to_end(&mut written).unwrap();
                assert!(written == expected, "{lengths:?}");
            }
        }
    }

    #[test]
    #[cfg(unix)]
    fn writes_to_pipes_in_order() {
        let (mut reader, writer) = io::pipe().unwrap();
        let file = File::from(std::os::fd::OwnedFd::from(writer));
        let written = std::thread::spawn(move || {
            let mut written = Vec::new();
            reader.read_to_end(&mut written).unwrap();
            written
        });
        let mut output = OutputFile::new(file);
        let lengths = [3, 100_000, 10, PAGE - 1, PAGE, 7, BUFFER + 1, 2];
        let expected = write(&mut output, &lengths);
        drop(output);
        assert!(written.join().unwrap() == expected);
    }

    #[test]
    fn errors_of_the_thread_are_reported() {
        // A file that cannot be written to.
        let path = std::env::temp_dir().join(format!("merkat-readonly-{}", std::process::id()));
        std::fs::write(&path, b"keep").unwrap();
        let mut output = OutputFile::new(File::open(&path).unwrap());
        let piece = vec![1; BUFFER];
        let result = (0..10).try_for_each(|_| output.write_all(&piece));
        let result = result.and_then(|()| output.flush());
        assert_ne!(result.unwrap_err().to_string(), "the output thread failed");
        drop(output);
        assert_eq!(std::fs::read(&path).unwrap(), b"keep");
        std::fs::remove_file(&path).unwrap();
    }
}
