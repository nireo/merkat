//! Writing the output file.

use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};

/// Written to the file at a time.
const BUFFER: usize = 4 * 1024 * 1024;
/// Writes of whole pages at multiples of this can go past the system's cache.
const PAGE: usize = 16 * 1024;

/// A file that is written from start to end (or nearly: what was written may
/// be written over), in large pieces that start at a page both in memory and
/// in the file.
///
/// A file much larger than memory does not fit in the system's cache. Passing
/// it through there only slows the writer down to the pace at which the system
/// cleans the cache, and evicts whatever else is in it. Once the file has
/// grown past `cached` bytes, the rest goes past the cache, where the system
/// has a way to do that.
pub(crate) struct OutputFile {
    file: File,
    /// `BUFFER` bytes from the first page boundary in it on.
    buffer: Vec<u8>,
    start: usize,
    /// Bytes in the buffer, and where in the file they belong.
    length: usize,
    position: u64,
    cached: u64,
    uncached: bool,
}

impl OutputFile {
    pub(crate) fn new(file: File) -> Self {
        let buffer = vec![0; BUFFER + PAGE];
        let start = buffer.as_ptr().align_offset(PAGE).min(PAGE);
        Self {
            file,
            buffer,
            start,
            length: 0,
            position: 0,
            cached: kbolt::total_memory() / 8,
            uncached: false,
        }
    }

    fn write_buffer(&mut self) -> io::Result<()> {
        if self.position > self.cached && !self.uncached {
            self.uncached = true;
            kbolt::bypass_cache(&self.file);
        }
        let bytes = &self.buffer[self.start..self.start + self.length];
        self.file.write_all(bytes)?;
        self.position += self.length as u64;
        self.length = 0;
        Ok(())
    }
}

impl Write for OutputFile {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let taken = bytes.len().min(BUFFER - self.length);
        let at = self.start + self.length;
        self.buffer[at..at + taken].copy_from_slice(&bytes[..taken]);
        self.length += taken;
        if self.length == BUFFER {
            self.write_buffer()?;
        }
        Ok(taken)
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.length > 0 {
            self.write_buffer()?;
        }
        self.file.flush()
    }
}

impl Seek for OutputFile {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        // Where the file is may be asked without writing anything.
        if to == SeekFrom::Current(0) {
            return Ok(self.position + self.length as u64);
        }
        self.flush()?;
        self.position = self.file.seek(to)?;
        Ok(self.position)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    #[test]
    fn writes_what_it_is_given_where_it_is_told_to() {
        let path = std::env::temp_dir().join(format!("kbolt-output-{}", std::process::id()));
        let file = File::options()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        std::fs::remove_file(&path).unwrap();
        let mut copy = file.try_clone().unwrap();
        let mut output = OutputFile::new(file);
        // Past the cache from the second buffer on.
        output.cached = 1;
        let mut expected = Vec::new();
        for (index, length) in [5, 0, 100_000, BUFFER, 2 * BUFFER + 7, 1, 70_001]
            .into_iter()
            .enumerate()
        {
            let piece: Vec<u8> = (0..length).map(|at| (at * 7 + index) as u8).collect();
            output.write_all(&piece).unwrap();
            expected.extend_from_slice(&piece);
            assert_eq!(output.stream_position().unwrap(), expected.len() as u64);
        }
        output.seek(SeekFrom::Start(3)).unwrap();
        output.write_all(b"header").unwrap();
        expected[3..9].copy_from_slice(b"header");
        output.seek(SeekFrom::End(0)).unwrap();
        output.write_all(b"end").unwrap();
        expected.extend_from_slice(b"end");
        output.flush().unwrap();
        let mut written = Vec::new();
        copy.seek(SeekFrom::Start(0)).unwrap();
        copy.read_to_end(&mut written).unwrap();
        assert!(written == expected);
    }
}
