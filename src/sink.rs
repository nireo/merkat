//! Output that is encoded on several threads and written by one.

use std::io::{self, Write};

use crate::table::Mixer;
use crate::table_wide::HighKey;
use crate::{OUTPUT_CHUNK, decode_packed32};

/// Where encoders put their output: straight into the buffer that is going to
/// be written, so that it is not copied on the way there.
pub(crate) struct Output<'a> {
    buffer: Vec<u8>,
    /// Takes a buffer that is full enough, and leaves an empty one.
    hand_on: &'a mut dyn FnMut(&mut Vec<u8>) -> io::Result<()>,
}

impl<'a> Output<'a> {
    pub(crate) fn new(
        buffer: Vec<u8>,
        hand_on: &'a mut dyn FnMut(&mut Vec<u8>) -> io::Result<()>,
    ) -> Self {
        Self { buffer, hand_on }
    }

    /// What is to be added to. Call [`Self::added`] after that.
    #[inline(always)]
    pub(crate) fn buffer(&mut self) -> &mut Vec<u8> {
        &mut self.buffer
    }

    /// Hand the buffer on if it holds enough.
    #[inline(always)]
    pub(crate) fn added(&mut self) -> io::Result<()> {
        if self.buffer.len() >= OUTPUT_CHUNK {
            (self.hand_on)(&mut self.buffer)?;
        }
        Ok(())
    }

    /// Hand on what is left, and return the buffer.
    pub(crate) fn finish(mut self) -> io::Result<Vec<u8>> {
        if !self.buffer.is_empty() {
            (self.hand_on)(&mut self.buffer)?;
        }
        Ok(self.buffer)
    }

    #[cfg(test)]
    pub(crate) fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.buffer.extend_from_slice(bytes);
        self.added()
    }
}

/// Longest `\tCOUNT\n`: a count has 20 digits at most.
const MAX_SUFFIX: usize = 22;
/// Counts whose suffix is looked up.
const SUFFIXES: usize = 4096;

/// For every small count its suffix, and above it, in the last byte, how long
/// that is.
static SUFFIX: [u64; SUFFIXES] = {
    let mut suffixes = [0; SUFFIXES];
    let mut count = 0;
    while count < SUFFIXES {
        let mut digits = 1;
        let mut power = 10;
        while power <= count {
            digits += 1;
            power *= 10;
        }
        let mut bytes = [0; 8];
        bytes[0] = b'\t';
        let mut rest = count;
        let mut at = digits;
        while at > 0 {
            bytes[at] = b'0' + (rest % 10) as u8;
            rest /= 10;
            at -= 1;
        }
        bytes[digits + 1] = b'\n';
        bytes[7] = digits as u8 + 2;
        suffixes[count] = u64::from_le_bytes(bytes);
        count += 1;
    }
    suffixes
};

/// Append `\tCOUNT\n` at `at`, and return its length.
///
/// # Safety
/// [`MAX_SUFFIX`] bytes must be writable.
#[inline(always)]
unsafe fn push_suffix(at: *mut u8, count: u64) -> usize {
    // SAFETY: guaranteed by the caller; the index is checked.
    unsafe {
        if count < SUFFIXES as u64 {
            let suffix = *SUFFIX.get_unchecked(count as usize);
            at.cast::<u64>().write_unaligned(suffix.to_le());
            return (suffix >> 56) as usize;
        }
        push_long_suffix(at, count)
    }
}

/// `\tCOUNT\n` at the end of `buffer`.
fn format_count(mut count: u64, buffer: &mut [u8; MAX_SUFFIX]) -> &[u8] {
    buffer[21] = b'\n';
    let mut start = 21;
    loop {
        start -= 1;
        buffer[start] = b'0' + (count % 10) as u8;
        count /= 10;
        if count == 0 {
            break;
        }
    }
    start -= 1;
    buffer[start] = b'\t';
    &buffer[start..]
}

#[cold]
#[inline(never)]
unsafe fn push_long_suffix(at: *mut u8, count: u64) -> usize {
    let mut suffix = [0; MAX_SUFFIX];
    let suffix = format_count(count, &mut suffix);
    // SAFETY: guaranteed by the caller.
    unsafe { std::ptr::copy_nonoverlapping(suffix.as_ptr(), at, suffix.len()) };
    suffix.len()
}

/// Room for a cell of a count matrix, `\tCOUNT`, and what is written past it.
pub(crate) const MAX_CELL: usize = MAX_SUFFIX;

/// Write the cell `\tCOUNT` at `at`, and return its length; bytes after it,
/// up to [`MAX_CELL`] from `at`, may be written over.
///
/// # Safety
/// [`MAX_CELL`] bytes must be writable.
#[inline(always)]
pub(crate) unsafe fn push_cell(at: *mut u8, count: u64) -> usize {
    // SAFETY: guaranteed by the caller. The suffix ends with a line break.
    unsafe { push_suffix(at, count) - 1 }
}

/// Rows encoded at a time.
const ROWS: usize = 256;

/// Append a `KMER<TAB>COUNT` row for every key of k <= 32 bases, as `unmix`
/// makes it of the one given, and its count.
#[inline(always)]
fn push_rows_with(
    keys: &[u64],
    counts: &[u64],
    k: usize,
    output: &mut Output<'_>,
    unmix: impl Fn(u64) -> u64,
) -> io::Result<()> {
    assert_eq!(keys.len(), counts.len());
    for (keys, counts) in keys.chunks(ROWS).zip(counts.chunks(ROWS)) {
        let buffer = output.buffer();
        buffer.reserve(ROWS * (32 + MAX_SUFFIX));
        let start = buffer.len();
        // SAFETY: there is room for `ROWS` rows of 32 bases and the longest
        // suffix, and all bytes up to the new length have been written.
        unsafe {
            let first = buffer.as_mut_ptr().add(start);
            let mut at = first;
            for (&key, &count) in keys.iter().zip(counts) {
                // The suffix goes over the bases beyond k.
                let bases = decode_packed32(unmix(key), k);
                at.cast::<[u8; 32]>().write_unaligned(bases);
                at = at.add(k);
                at = at.add(push_suffix(at, count));
            }
            buffer.set_len(start + at.offset_from(first) as usize);
        }
        output.added()?;
    }
    Ok(())
}

/// Append the rows of packed keys.
pub(crate) fn push_rows(
    keys: &[u64],
    counts: &[u64],
    k: usize,
    output: &mut Output<'_>,
) -> io::Result<()> {
    push_rows_with(keys, counts, k, output, |key| key)
}

/// Append the rows of mixed keys.
pub(crate) fn push_mixed_rows(
    keys: &[u64],
    counts: &[u64],
    k: usize,
    mixer: Mixer,
    output: &mut Output<'_>,
) -> io::Result<()> {
    push_rows_with(keys, counts, k, output, |key| mixer.unmix(key))
}

/// Append the row of a key of any length.
///
/// # Safety
/// `decode` is given where to write the key's `k` bases, and must write all of
/// them and nothing else.
#[inline(always)]
unsafe fn push_row_with(k: usize, count: u64, buffer: &mut Vec<u8>, decode: impl FnOnce(*mut u8)) {
    let start = buffer.len();
    buffer.reserve(k + MAX_SUFFIX);
    // SAFETY: there is room for the bases and the longest suffix, and all
    // bytes up to the new length have been written.
    unsafe {
        let at = buffer.as_mut_ptr().add(start);
        decode(at);
        let length = push_suffix(at.add(k), count);
        buffer.set_len(start + k + length);
    }
}

/// Append the row of a k-mer of `k` bases, 33 to 256, given as its `WORDS`
/// words (see `crate::convert::words`).
#[inline(always)]
pub(crate) fn push_words_row<const WORDS: usize>(
    words: [u64; WORDS],
    k: usize,
    count: u64,
    buffer: &mut Vec<u8>,
) {
    assert!(k.div_ceil(32) == WORDS);
    // SAFETY: `write_words` writes the bases of a k-mer of so many words.
    unsafe { push_row_with(k, count, buffer, |at| crate::table_wide::write_words(at, k, words)) }
}

/// Append the rows of records of k-mers of `k` bases, more than 32, each the
/// words of a k-mer (see `crate::convert::words`) and its count.
pub(crate) fn push_word_rows(records: &[u64], k: usize, output: &mut Output<'_>) -> io::Result<()> {
    fn rows<const WORDS: usize>(records: &[u64], k: usize, output: &mut Output<'_>) -> io::Result<()> {
        for record in records.chunks_exact(WORDS + 1) {
            let words = record[..WORDS].try_into().expect("a record has the words of a k-mer");
            push_words_row::<WORDS>(words, k, record[WORDS], output.buffer());
            output.added()?;
        }
        Ok(())
    }
    let n = k.div_ceil(32);
    match n {
        2 => rows::<2>(records, k, output),
        3 => rows::<3>(records, k, output),
        4 => rows::<4>(records, k, output),
        5 => rows::<5>(records, k, output),
        6 => rows::<6>(records, k, output),
        7 => rows::<7>(records, k, output),
        8 => rows::<8>(records, k, output),
        _ => {
            let mut bases = vec![0; k];
            for record in records.chunks_exact(n + 1) {
                for (at, base) in bases.iter_mut().enumerate() {
                    let bit = 2 * (k - 1 - at);
                    *base = b"ACGT"[(record[n - 1 - bit / 64] >> (bit % 64) & 3) as usize];
                }
                push_row(&bases, record[n], output)?;
            }
            Ok(())
        }
    }
}

/// Append the row of a key in ASCII.
#[inline(always)]
pub(crate) fn push_row(key: &[u8], count: u64, output: &mut Output<'_>) -> io::Result<()> {
    push_row_bytes(key, count, output.buffer());
    output.added()
}

/// Append the row of a key in ASCII to some bytes.
#[inline(always)]
pub(crate) fn push_row_bytes(key: &[u8], count: u64, buffer: &mut Vec<u8>) {
    // SAFETY: exactly the key is written.
    unsafe {
        push_row_with(key.len(), count, buffer, |at| {
            std::ptr::copy_nonoverlapping(key.as_ptr(), at, key.len());
        });
    }
}

/// Append the row of a packed key of `k` bases, from 33 to 128.
#[inline(always)]
pub(crate) fn push_wide_row<H: HighKey>(
    hi: H,
    lo: u64,
    k: usize,
    count: u64,
    output: &mut Output<'_>,
) -> io::Result<()> {
    assert!(H::holds(k));
    // SAFETY: `write_dna` writes the bases of a key that has that many.
    unsafe { push_row_with(k, count, output.buffer(), |at| hi.write_dna(lo, k, at)) };
    output.added()
}

/// Messages from an encoder: a chunk, the end of a piece (`None`), or the
/// encoder's own error.
type EncodedChunk = io::Result<Option<Vec<u8>>>;

/// Encode `items` pieces with `encode`, writing their bytes in order.
///
/// With more than one piece and thread, pieces are encoded concurrently on
/// up to `threads` scoped threads. Each encoder streams bounded chunks
/// through its own small queue, and the calling thread writes them in order,
/// so buffered output stays proportional to the thread count (a few MiB per
/// encoder) rather than the size of a piece.
pub(crate) fn write_ordered(
    threads: usize,
    items: usize,
    writer: &mut dyn Write,
    encode: impl Fn(usize, &mut Output<'_>) -> io::Result<()> + Sync,
) -> io::Result<()> {
    write_ordered_sized(threads, items, 0, writer, encode)
}

/// [`write_ordered`] of items of up to about `bytes` each. An encoder may run
/// ahead of the writer by some chunks, enough to keep it fed without buffering
/// too much, and by most of an item if items are large, so that the encoder of
/// each need not wait for the item before to be written.
pub(crate) fn write_ordered_sized(
    threads: usize,
    items: usize,
    bytes: u64,
    writer: &mut dyn Write,
    encode: impl Fn(usize, &mut Output<'_>) -> io::Result<()> + Sync,
) -> io::Result<()> {
    const AHEAD: u64 = 4;
    const MOST_AHEAD: u64 = 32;
    let ahead = (AHEAD + bytes / OUTPUT_CHUNK as u64).min(MOST_AHEAD) as usize;
    let threads = threads.min(items);
    if threads <= 1 {
        let mut write = |buffer: &mut Vec<u8>| {
            writer.write_all(buffer)?;
            buffer.clear();
            Ok(())
        };
        let mut output = Output::new(Vec::new(), &mut write);
        (0..items).try_for_each(|item| encode(item, &mut output))?;
        return output.finish().map(drop);
    }
    std::thread::scope(|scope| {
        let (recycle, recycled) = crossbeam_channel::unbounded::<Vec<u8>>();
        let mut streams = Vec::with_capacity(threads);
        for first in 0..threads {
            let (sender, receiver) = crossbeam_channel::bounded::<EncodedChunk>(ahead);
            streams.push(receiver);
            let (encode, recycled) = (&encode, recycled.clone());
            std::thread::Builder::new()
                .name(format!("output-{first}"))
                .spawn_scoped(scope, move || {
                    // A disconnected receiver means the writer stopped after an
                    // error; it reports that error itself.
                    let stopped = |_| io::Error::from(io::ErrorKind::BrokenPipe);
                    let mut hand_on = |buffer: &mut Vec<u8>| {
                        let replacement = recycled.try_recv().unwrap_or_default();
                        let chunk = std::mem::replace(buffer, replacement);
                        sender.send(Ok(Some(chunk))).map_err(stopped)
                    };
                    let mut buffer = Vec::new();
                    // Encoder `first` owns pieces first, first + threads, ...
                    for item in (first..items).step_by(threads) {
                        let mut output = Output::new(std::mem::take(&mut buffer), &mut hand_on);
                        let result = encode(item, &mut output)
                            .and_then(|()| output.finish())
                            .and_then(|left| {
                                buffer = left;
                                sender.send(Ok(None)).map_err(stopped)
                            });
                        if let Err(error) = result {
                            // Forward the encoder's own error; this fails
                            // harmlessly if the writer already stopped.
                            let _ = sender.send(Err(error));
                            return;
                        }
                    }
                })?;
        }
        drop(recycled);
        for index in 0..items {
            // Returning early drops every receiver, releasing blocked encoders.
            while let Some(mut chunk) = streams[index % threads]
                .recv()
                .map_err(|_| io::Error::other("output encoder failed"))??
            {
                writer.write_all(&chunk)?;
                chunk.clear();
                let _ = recycle.send(chunk);
            }
        }
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn suffixes_are_the_decimal_numbers() {
        let mut counts: Vec<u64> = (0..5000).collect();
        counts.extend([9_999, 10_000, 99_999, u64::from(u32::MAX), u64::MAX]);
        for count in counts {
            let mut bytes = [0xff; MAX_SUFFIX];
            // SAFETY: the array has room for the longest suffix.
            let length = unsafe { push_suffix(bytes.as_mut_ptr(), count) };
            assert_eq!(bytes[..length], *format!("\t{count}\n").as_bytes());
        }
    }

    #[test]
    fn rows_are_appended_for_any_length() {
        let keys: Vec<u64> = (0..1000_u64)
            .map(|index| index.wrapping_mul(0x9e37_79b9_7f4a_7c15))
            .collect();
        let counts: Vec<u64> = (0..1000).map(|index| index * index * 7).collect();
        for k in 1..=32 {
            let keys: Vec<u64> = keys.iter().map(|key| key >> (64 - 2 * k)).collect();
            let mut written = Vec::new();
            let mut write = |buffer: &mut Vec<u8>| {
                written.append(buffer);
                Ok(())
            };
            let mut output = Output::new(Vec::new(), &mut write);
            push_rows(&keys, &counts, k, &mut output).unwrap();
            for (&key, &count) in keys.iter().zip(&counts) {
                push_row(&decode_packed32(key, k)[..k], count, &mut output).unwrap();
            }
            output.finish().unwrap();
            let expected: String = keys
                .iter()
                .zip(&counts)
                .map(|(&key, count)| {
                    let bases = String::from_utf8(crate::decode_packed(key, k)).unwrap();
                    format!("{bases}\t{count}\n")
                })
                .collect();
            assert!(written == expected.repeat(2).as_bytes(), "k={k}");
        }
    }

    #[test]
    fn pieces_are_written_in_order_and_errors_reported() {
        let encode = |item: usize, output: &mut Output<'_>| {
            for part in 0..item % 5 {
                output.write_all(format!("{item}.{part} ").as_bytes())?;
            }
            output.write_all(&vec![item as u8; if item == 7 { 3 << 20 } else { 1 }])
        };
        let mut expected = Vec::new();
        write_ordered(1, 40, &mut expected, encode).unwrap();
        for threads in [2, 5, 64] {
            let mut written = Vec::new();
            write_ordered(threads, 40, &mut written, encode).unwrap();
            assert!(written == expected, "{threads}");
        }
        for threads in [1, 3] {
            let error = write_ordered(threads, 9, &mut io::sink(), |item, output| {
                output.write_all(b"x")?;
                if item == 4 { Err(io::Error::other("no")) } else { Ok(()) }
            });
            assert_eq!(error.unwrap_err().to_string(), "no");
        }
    }
}
