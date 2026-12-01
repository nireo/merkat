//! Looking up the k-mers that a text lists.

use std::io::{self, Read, Write};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use super::{Batch, Database, joined};
use crate::sink::push_row_bytes;

/// Bytes of memory for every byte of the text that is taken at a time: the
/// text itself, what comes next, the keys and counts, what is needed to look
/// them up, and the rows.
const MEMORY_PER_BYTE: u64 = 6;
const LEAST_TEXT: u64 = 1 << 20;
const MOST_TEXT: u64 = 1 << 30;
/// Bytes that a thread is worth starting for.
const PIECE: usize = 64 << 10;

impl Database {
    /// Look up the k-mers that `text` has at the start of its lines, up to the
    /// first space or tab, and write each with its count as a row of TSV, in
    /// the same order. Returns how many there were. Empty lines are left out,
    /// and a k-mer that is not of length k is an error.
    ///
    /// They are looked up in batches that take about `memory` bytes. If the
    /// database is not in memory, larger batches are faster.
    pub fn write_counts(
        &self,
        text: impl Read + Send,
        mut writer: impl Write,
        memory: u64,
    ) -> io::Result<u64> {
        let size = (memory / MEMORY_PER_BYTE).clamp(LEAST_TEXT, MOST_TEXT) as usize;
        let (mut kmers, mut lines) = (0, 0);
        std::thread::scope(|scope| {
            let (full, blocks) = sync_channel(0);
            let (used, empty) = sync_channel(2);
            let reader = scope.spawn(move || read_blocks(text, size, &full, &empty));
            for block in blocks {
                kmers += self.write_block(&block, lines, &mut writer)?;
                lines += lines_of(&block);
                // (After the last there is no one to read into it.)
                let _ = used.send(block);
            }
            joined(reader)?;
            Ok(kmers)
        })
    }

    /// Look up the k-mers of a text, which `before` lines came before.
    fn write_block(&self, text: &[u8], before: u64, writer: &mut impl Write) -> io::Result<u64> {
        let pieces = split(text, text.len().div_ceil(self.threads).max(PIECE));
        let parsed = on_each(pieces.iter(), |piece| self.parse(piece))?;
        let mut batch = Batch::new(self);
        let mut starts = Vec::with_capacity(pieces.len());
        let mut at = 0;
        for (piece, parsed) in pieces.iter().zip(parsed) {
            let (own_starts, own_batch) = parsed.map_err(|wrong| {
                let line = before + lines_of(&text[..at + wrong]) + 1;
                let expected = format!("expected a k-mer of length {}", self.k());
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("line {line}: {expected}"),
                )
            })?;
            starts.push(own_starts);
            batch.append(own_batch);
            at += piece.len();
        }
        let counts = batch.counts()?;
        drop(batch);
        let mut rest = &counts[..];
        let rows = pieces.iter().zip(&starts).map(|(piece, starts)| {
            let (own, after) = rest.split_at(starts.len());
            rest = after;
            (*piece, starts, own)
        });
        for rows in on_each(rows, |(text, starts, counts)| {
            self.rows(text, starts, counts)
        })? {
            writer.write_all(&rows)?;
        }
        Ok(counts.len() as u64)
    }

    /// The k-mers of a text, and where each is in it. The error is where one
    /// is that has another length.
    fn parse(&self, text: &[u8]) -> Result<(Vec<u32>, Batch<'_>), usize> {
        let k = self.k();
        let lines = text.len() / (k + 1) + 1;
        let (mut starts, mut batch) = (Vec::with_capacity(lines), Batch::new(self));
        batch.reserve(lines);
        let mut start = 0;
        while start < text.len() {
            // Nearly always this is where the line ends.
            let rest = &text[start..];
            let length = match rest.get(k) {
                Some(b'\n') => k,
                _ => memchr::memchr(b'\n', rest).unwrap_or(rest.len()),
            };
            let line = &rest[..length];
            let blank = |byte: &u8| matches!(byte, b' ' | b'\t' | b'\r' | b'\n');
            if line.get(k).is_none_or(blank) && line.len() >= k && !line[..k].iter().any(blank) {
                starts.push(start as u32);
                batch.push(&line[..k]);
            } else if !line.iter().all(blank) {
                return Err(start);
            }
            start += length + 1;
        }
        Ok((starts, batch))
    }

    fn rows(&self, text: &[u8], starts: &[u32], counts: &[u64]) -> Vec<u8> {
        let k = self.k();
        let mut rows = Vec::with_capacity(starts.len() * (k + 4));
        for (&start, &count) in starts.iter().zip(counts) {
            push_row_bytes(&text[start as usize..][..k], count, &mut rows);
        }
        rows
    }
}

fn lines_of(text: &[u8]) -> u64 {
    memchr::memchr_iter(b'\n', text).count() as u64
}

/// The text in pieces of whole lines, of about the same size.
fn split(mut text: &[u8], size: usize) -> Vec<&[u8]> {
    let mut pieces = Vec::new();
    while !text.is_empty() {
        let least = size.min(text.len()) - 1;
        let end = memchr::memchr(b'\n', &text[least..]).map_or(text.len(), |at| least + at + 1);
        let (piece, rest) = text.split_at(end);
        pieces.push(piece);
        text = rest;
    }
    pieces
}

/// What `work` makes of every item, each on a thread of its own unless there
/// is just one.
fn on_each<T: Send, R: Send>(
    items: impl Iterator<Item = T>,
    work: impl Fn(T) -> R + Sync,
) -> io::Result<Vec<R>> {
    let mut items: Vec<T> = items.collect();
    if items.len() == 1 {
        return Ok(items.drain(..).map(work).collect());
    }
    std::thread::scope(|scope| {
        let workers: Vec<_> = items
            .into_iter()
            .map(|item| scope.spawn(|| Ok(work(item))))
            .collect();
        workers.into_iter().map(joined).collect()
    })
}

/// Read `size` bytes at a time, or a little less, so that all are whole lines.
fn read_blocks(
    mut text: impl Read,
    size: usize,
    full: &SyncSender<Vec<u8>>,
    empty: &Receiver<Vec<u8>>,
) -> io::Result<()> {
    let mut rest = Vec::new();
    loop {
        let mut block = empty.try_recv().unwrap_or_default();
        block.clear();
        block.append(&mut rest);
        loop {
            let room = (size.saturating_sub(block.len())).max(PIECE) as u64;
            block.reserve(room as usize);
            if text.by_ref().take(room).read_to_end(&mut block)? == 0 {
                if !block.is_empty() {
                    // (If this fails, so has looking them up.)
                    let _ = full.send(block);
                }
                return Ok(());
            }
            if block.len() < size {
                continue;
            }
            if let Some(end) = memchr::memrchr(b'\n', &block) {
                rest.extend_from_slice(&block[end + 1..]);
                block.truncate(end + 1);
                break;
            }
        }
        if full.send(block).is_err() {
            return Ok(());
        }
    }
}
