//! The reads of BAM files, aligned or not.
//!
//! Every read is taken once, as it was sequenced, which is what `samtools fastq`
//! does: secondary and supplementary alignments are left out, since they repeat
//! bases of a primary one, and reads that were aligned to the reverse strand are
//! turned back. Reads that failed quality checks or are duplicates are kept.
//!
//! Records are parsed where they were decompressed. A base is half a byte there,
//! and 32 at a time are looked up in a vector. Quality scores, most of a record,
//! are only looked at if they are wanted.

use std::io::{self, BufRead, Read};

use crate::input::NO_HEADER;
use crate::invalid;
use crate::simd::{Simd, vectorized};

/// How a file starts, once it is decompressed.
pub(crate) const MAGIC: [u8; 4] = *b"BAM\x01";

/// The part of a record that always has the same length.
const FIXED: usize = 32;
/// Alignments other than the one that has the read: secondary, supplementary.
const REPEATS: u16 = 0x100 | 0x800;
const REVERSE: u16 = 0x10;
const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;

/// The bases that half a byte stands for, and their complements. The first is
/// '=', for the base of a reference that is not there.
const BASES: [u8; 16] = *b"NACMGRSVTWYHKDBN";
const COMPLEMENTS: [u8; 16] = *b"NTGKCYSBAWRDMHVN";
/// Bases that are unpacked at a time, and so written past the last.
const STEP: usize = 32;

/// FASTQ text made at a time, at least, unless there is no more.
const TEXT: usize = 64 * 1024;
/// The quality score that `samtools fastq` gives bases without one.
const NO_QUALITY: u8 = b'B';

/// A read, as it is in a record.
pub(crate) struct Sequenced<'a> {
    flags: u16,
    name: &'a [u8],
    length: usize,
    /// Two bases a byte, the first in the high half.
    packed: &'a [u8],
    quality: &'a [u8],
}

impl<'a> Sequenced<'a> {
    /// The read of a record, or `None` if another record has it.
    #[inline(always)]
    fn of(record: &'a [u8]) -> Result<Option<Self>, &'static str> {
        const SHORT: &str = "the record is shorter than what it holds";
        let fixed: &[u8; FIXED] = record.first_chunk().ok_or(SHORT)?;
        let two = |at: usize| u16::from_le_bytes([fixed[at], fixed[at + 1]]);
        let flags = two(14);
        if flags & REPEATS != 0 {
            return Ok(None);
        }
        let length = u32::from_le_bytes([fixed[16], fixed[17], fixed[18], fixed[19]]);
        let length = i32::try_from(length).map_err(|_| "negative sequence length")? as usize;
        let name = usize::from(fixed[8]);
        let rest = &record[FIXED..];
        let (name, rest) = rest.split_at_checked(name).ok_or(SHORT)?;
        let rest = rest.get(4 * usize::from(two(12))..).ok_or(SHORT)?;
        let (packed, rest) = rest.split_at_checked(length.div_ceil(2)).ok_or(SHORT)?;
        let quality = rest.get(..length).ok_or(SHORT)?;
        Ok(Some(Self {
            flags,
            name,
            length,
            packed,
            quality,
        }))
    }

    /// Append the bases to `output`, as they were sequenced.
    #[inline(always)]
    fn push_bases(&self, output: &mut Vec<u8>) {
        let start = output.len();
        let reverse = self.flags & REVERSE != 0;
        output.reserve(self.length + STEP);
        let to = output.spare_capacity_mut().as_mut_ptr().cast();
        let bases = if reverse { &COMPLEMENTS } else { &BASES };
        // SAFETY: there is room for the bases and a step more, which is more
        // than what is written past them.
        vectorized!(simd => unsafe { unpack(simd, self.packed, bases, to) });
        // SAFETY: so many have just been written.
        unsafe { output.set_len(start + self.length) };
        if reverse {
            output[start..].reverse();
        }
    }

    /// Append the read as FASTQ.
    fn push_fastq(&self, output: &mut Vec<u8>) {
        output.push(b'@');
        let name = self.name.strip_suffix(b"\0").unwrap_or(self.name);
        output.extend_from_slice(if name.is_empty() { b"*" } else { name });
        match self.flags & (FIRST | SECOND) {
            FIRST => output.extend_from_slice(b"/1"),
            SECOND => output.extend_from_slice(b"/2"),
            _ => {}
        }
        output.push(b'\n');
        self.push_bases(output);
        output.extend_from_slice(b"\n+\n");
        let start = output.len();
        if self.quality.first() == Some(&0xff) {
            output.resize(start + self.length, NO_QUALITY);
        } else {
            // Scores are at most 93, the last that can be printed.
            output.extend(self.quality.iter().map(|&score| score.min(93) + b'!'));
            if self.flags & REVERSE != 0 {
                output[start..].reverse();
            }
        }
        output.push(b'\n');
    }
}

/// Write the base of every half byte of `packed`, the high halves first.
///
/// # Safety
/// `output` has room for `STEP` bases more than `packed` holds.
#[inline(always)]
unsafe fn unpack(simd: impl Simd, packed: &[u8], bases: &[u8; 16], mut output: *mut u8) {
    let mut steps = packed.chunks_exact(STEP / 2);
    for step in &mut steps {
        // SAFETY: guaranteed by the caller; so many bytes are written.
        unsafe {
            unpack_step(simd, step.try_into().expect("as many"), bases, output);
            output = output.add(STEP);
        }
    }
    let rest = steps.remainder();
    if !rest.is_empty() {
        let mut step = [0; STEP / 2];
        step[..rest.len()].copy_from_slice(rest);
        // SAFETY: less than a step is written past the bases.
        unsafe { unpack_step(simd, &step, bases, output) };
    }
}

/// [`unpack`] 32 bases.
#[cfg(target_arch = "aarch64")]
#[inline(always)]
unsafe fn unpack_step(_: impl Simd, packed: &[u8; STEP / 2], bases: &[u8; 16], output: *mut u8) {
    use core::arch::aarch64::*;
    // SAFETY: NEON is part of the baseline, and the caller has the room.
    unsafe {
        let bases = vld1q_u8(bases.as_ptr());
        let packed = vld1q_u8(packed.as_ptr());
        let high = vqtbl1q_u8(bases, vshrq_n_u8::<4>(packed));
        let low = vqtbl1q_u8(bases, vandq_u8(packed, vdupq_n_u8(15)));
        vst2q_u8(output, uint8x16x2_t(high, low));
    }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
unsafe fn unpack_step<S: Simd>(
    _: S,
    packed: &[u8; STEP / 2],
    bases: &[u8; 16],
    output: *mut u8,
) {
    use core::arch::x86_64::*;
    if !S::AVX2 && cfg!(not(target_feature = "ssse3")) {
        // SAFETY: guaranteed by the caller.
        return unsafe { unpack_pairs(packed, bases, output) };
    }
    // SAFETY: there is SSSE3, and the caller has the room.
    unsafe {
        let bases = _mm_loadu_si128(bases.as_ptr().cast());
        let packed = _mm_loadu_si128(packed.as_ptr().cast());
        let half = _mm_set1_epi8(15);
        let high = _mm_shuffle_epi8(bases, _mm_and_si128(_mm_srli_epi16::<4>(packed), half));
        let low = _mm_shuffle_epi8(bases, _mm_and_si128(packed, half));
        _mm_storeu_si128(output.cast(), _mm_unpacklo_epi8(high, low));
        _mm_storeu_si128(output.add(16).cast(), _mm_unpackhi_epi8(high, low));
    }
}

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
#[inline(always)]
unsafe fn unpack_step(_: impl Simd, packed: &[u8; STEP / 2], bases: &[u8; 16], output: *mut u8) {
    // SAFETY: guaranteed by the caller.
    unsafe { unpack_pairs(packed, bases, output) };
}

/// [`unpack_step`] where there is no byte shuffle.
#[cfg(not(target_arch = "aarch64"))]
#[inline(always)]
unsafe fn unpack_pairs(packed: &[u8; STEP / 2], bases: &[u8; 16], output: *mut u8) {
    for (index, &pair) in packed.iter().enumerate() {
        let pair = [bases[usize::from(pair >> 4)], bases[usize::from(pair & 15)]];
        // SAFETY: the caller has the room.
        unsafe {
            output
                .add(2 * index)
                .cast::<[u8; 2]>()
                .write_unaligned(pair)
        };
    }
}

/// The reads of a file that has been decompressed.
pub(crate) struct Reads<R> {
    reader: R,
    /// Records so far.
    number: u64,
    /// A record that does not end in the reader's buffer.
    split: Vec<u8>,
}

impl<R: BufRead> Reads<R> {
    /// Read the header of a file.
    pub(crate) fn new(reader: R) -> io::Result<Self> {
        let mut reads = Self {
            reader,
            number: 0,
            split: Vec::new(),
        };
        reads.header().map_err(|error| match error.kind() {
            io::ErrorKind::UnexpectedEof => invalid("unexpected end of the BAM header"),
            _ => error,
        })?;
        Ok(reads)
    }

    fn header(&mut self) -> io::Result<()> {
        let mut magic = [0; 4];
        self.reader.read_exact(&mut magic)?;
        if magic != MAGIC {
            return Err(invalid(NO_HEADER));
        }
        // Its text, and the name and length of every reference.
        let text = self.number()?;
        self.skip(text)?;
        for _ in 0..self.number()? {
            let name = self.number()?;
            self.skip(name + 4)?;
        }
        Ok(())
    }

    fn number(&mut self) -> io::Result<u64> {
        let mut bytes = [0; 4];
        self.reader.read_exact(&mut bytes)?;
        u64::try_from(i32::from_le_bytes(bytes)).map_err(|_| invalid("corrupt BAM header"))
    }

    fn skip(&mut self, bytes: u64) -> io::Result<()> {
        match io::copy(&mut (&mut self.reader).take(bytes), &mut io::sink())? {
            skipped if skipped == bytes => Ok(()),
            _ => Err(io::ErrorKind::UnexpectedEof.into()),
        }
    }

    /// Have `visit` take the reads of some records, those that the reader has
    /// in its buffer. Returns whether there were any records left.
    #[inline(always)]
    pub(crate) fn some(
        &mut self,
        mut visit: impl FnMut(Sequenced<'_>) -> io::Result<()>,
    ) -> io::Result<bool> {
        let number = &mut self.number;
        let mut record = |record: &[u8]| {
            *number += 1;
            let read = Sequenced::of(record).map_err(|error| on_record(*number, error))?;
            read.map_or(Ok(()), &mut visit)
        };
        let buffer = self.reader.fill_buf()?;
        if buffer.is_empty() {
            return Ok(false);
        }
        let mut at = 0;
        while let Some(size) = buffer[at..].first_chunk() {
            let start = at + size.len();
            let size = u32::from_le_bytes(*size) as usize;
            let Some(bytes) = buffer[start..].get(..size) else {
                break;
            };
            record(bytes)?;
            at = start + size;
        }
        if at > 0 {
            self.reader.consume(at);
            return Ok(true);
        }
        // One that goes on after the buffer. Its length may be wrong: it is
        // not allocated before it has been read.
        self.split.clear();
        let mut size = [0; 4];
        (&mut self.reader).take(4).read_to_end(&mut self.split)?;
        let whole = self.split.len() == 4 && {
            size.copy_from_slice(&self.split);
            self.split.clear();
            let size = u64::from(u32::from_le_bytes(size));
            (&mut self.reader).take(size).read_to_end(&mut self.split)? as u64 == size
        };
        if !whole {
            return Err(on_record(self.number + 1, "unexpected end of the file"));
        }
        record(&self.split)?;
        Ok(true)
    }

    /// Have `visit` take the bases of every read.
    pub(crate) fn bases(
        mut self,
        mut visit: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut bases = Vec::new();
        while self.some(|read| {
            bases.clear();
            read.push_bases(&mut bases);
            visit(&bases)
        })? {}
        Ok(())
    }
}

/// An error about a record, counted from one.
#[cold]
fn on_record(number: u64, message: &str) -> io::Error {
    invalid(format!("BAM record {number}: {message}"))
}

/// The reads of a BAM file as the text of a FASTQ file, as `samtools fastq`
/// writes them: the names of the two reads of a pair end in '/1' and '/2', and
/// 'B' is the quality score of bases without one.
pub(crate) struct Fastq<R> {
    reads: Reads<R>,
    text: Vec<u8>,
    read: usize,
}

impl<R: BufRead> Fastq<R> {
    pub(crate) fn new(reader: R) -> io::Result<Self> {
        Ok(Self {
            reads: Reads::new(reader)?,
            text: Vec::new(),
            read: 0,
        })
    }
}

impl<R: BufRead> Read for Fastq<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let length = self.fill_buf()?.read(buffer)?;
        self.consume(length);
        Ok(length)
    }
}

impl<R: BufRead> BufRead for Fastq<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.read == self.text.len() {
            self.text.clear();
            self.read = 0;
            let text = &mut self.text;
            while text.len() < TEXT
                && self.reads.some(|read| {
                    read.push_fastq(text);
                    Ok(())
                })?
            {}
        }
        Ok(&self.text[self.read..])
    }

    fn consume(&mut self, amount: usize) {
        self.read = (self.read + amount).min(self.text.len());
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor};

    use super::*;
    use crate::simd::Built;
    use crate::bgzf::tests::bgzip;
    use crate::reads::{Action, Filter, Limit};
    use crate::testing::{
        Random, TempDir, counted, database_of, gzip, opened, reverse_complement, table, table_of,
        written,
    };
    use crate::{Counter, DiskCounter, ParallelCounter, StrandMode};

    /// A read, as it was sequenced, and how it was aligned.
    struct Sample {
        name: String,
        flags: u16,
        bases: Vec<u8>,
        /// Scores from 0, or none.
        quality: Option<Vec<u8>>,
    }

    impl Sample {
        fn is_kept(&self) -> bool {
            self.flags & REPEATS == 0
        }

        /// The record of the read: turned around if it is of the reverse strand.
        fn record(&self, random: &mut Random) -> Vec<u8> {
            let reverse = self.flags & REVERSE != 0;
            let code = |base: &u8| BASES.iter().rposition(|other| other == base).unwrap() as u8;
            let mut codes: Vec<u8> = self.bases.iter().map(code).collect();
            let mut quality = self.quality.clone().unwrap_or(vec![0xff; codes.len()]);
            if reverse {
                // Complements have their bits the other way round.
                codes
                    .iter_mut()
                    .for_each(|code| *code = code.reverse_bits() >> 4);
                codes.reverse();
                quality.reverse();
            }
            let cigar = random.below(5);
            let mut record = vec![0; 8];
            record.extend([self.name.len() as u8 + 1, 60, 0, 0]);
            record.extend((cigar as u16).to_le_bytes());
            record.extend(self.flags.to_le_bytes());
            record.extend((codes.len() as i32).to_le_bytes());
            record.extend([0xff; 12]);
            record.extend(self.name.as_bytes());
            record.push(0);
            record.extend(vec![0x55; 4 * cigar]);
            record.extend(
                codes
                    .chunks(2)
                    .map(|pair| pair[0] << 4 | pair.get(1).unwrap_or(&0)),
            );
            record.extend(quality);
            record.extend(vec![b'T'; random.below(40)]);
            let mut bytes = (record.len() as u32).to_le_bytes().to_vec();
            bytes.extend(record);
            bytes
        }

        fn fastq(&self) -> Vec<u8> {
            let mate = match self.flags & (FIRST | SECOND) {
                FIRST => "/1",
                SECOND => "/2",
                _ => "",
            };
            let mut text = format!("@{}{mate}\n", self.name).into_bytes();
            text.extend(&self.bases);
            text.extend(b"\n+\n");
            match &self.quality {
                Some(quality) => text.extend(quality.iter().map(|score| score + b'!')),
                None => text.extend(vec![NO_QUALITY; self.bases.len()]),
            }
            text.push(b'\n');
            text
        }
    }

    fn header() -> Vec<u8> {
        let mut bytes = MAGIC.to_vec();
        let text = b"@HD\tVN:1.6\n".repeat(40);
        bytes.extend((text.len() as i32).to_le_bytes());
        bytes.extend(text);
        bytes.extend(3_i32.to_le_bytes());
        for name in ["chr1\0", "chr2\0", "a_longer_name\0"] {
            bytes.extend((name.len() as i32).to_le_bytes());
            bytes.extend(name.as_bytes());
            bytes.extend(1000_i32.to_le_bytes());
        }
        bytes
    }

    fn reads(number: usize, longest: usize, random: &mut Random) -> Vec<Sample> {
        const FLAGS: [u16; 12] = [
            0, 4, 16, 77, 141, 83, 163, 0x400, 0x200, 0x110, 0x800, 0x910,
        ];
        let mut reads = Vec::new();
        for index in 0..number {
            let length = match index {
                3 => longest,
                4 => 0,
                _ => random.below(230),
            };
            let letters: &[u8] = if index % 5 == 0 {
                b"ACMGRSVTWYHKDBN"
            } else {
                b"ACGT"
            };
            let quality =
                (index % 7 != 0).then(|| (0..length).map(|_| random.below(94) as u8).collect());
            reads.push(Sample {
                name: format!("read:{index}"),
                flags: FLAGS[random.below(FLAGS.len())],
                bases: (0..length)
                    .map(|_| letters[random.below(letters.len())])
                    .collect(),
                quality,
            });
        }
        reads
    }

    fn file(reads: &[Sample], random: &mut Random) -> Vec<u8> {
        let records = reads.iter().map(|read| read.record(random));
        std::iter::once(header()).chain(records).flatten().collect()
    }

    fn bases_of(bytes: &[u8], buffer: usize) -> io::Result<Vec<Vec<u8>>> {
        let mut all = Vec::new();
        let reader = BufReader::with_capacity(buffer, bytes);
        Reads::new(reader)?.bases(|bases| {
            all.push(bases.to_vec());
            Ok(())
        })?;
        Ok(all)
    }

    #[test]
    fn reads_are_as_they_were_sequenced_whatever_the_buffer() {
        let mut random = Random(11);
        let reads = reads(300, 5000, &mut random);
        let bytes = file(&reads, &mut random);
        let kept = || reads.iter().filter(|read| read.is_kept());
        let expected: Vec<_> = kept().map(|read| read.bases.clone()).collect();
        let text: Vec<u8> = kept().flat_map(Sample::fastq).collect();
        assert!(expected.len() > 100 && expected.len() < 300);
        for buffer in [1, 3, 64, 333, 4096, 1 << 20] {
            assert!(bases_of(&bytes, buffer).unwrap() == expected, "{buffer}");
            let mut fastq = Vec::new();
            let reader = BufReader::with_capacity(buffer, &bytes[..]);
            Fastq::new(reader).unwrap().read_to_end(&mut fastq).unwrap();
            assert!(fastq == text, "{buffer}");
        }
        assert!(bases_of(&header(), 64).unwrap().is_empty());
    }

    #[test]
    fn half_bytes_stand_for_bases_and_their_complements() {
        let packed: Vec<u8> = (0..=255).collect();
        for (bases, other) in [(&BASES, &COMPLEMENTS), (&COMPLEMENTS, &BASES)] {
            for length in 0..packed.len() {
                let packed = &packed[..length];
                let mut output = vec![b'!'; 2 * length + STEP + 1];
                let mut built = output.clone();
                // SAFETY: there is room for a step more.
                unsafe { unpack(Built, packed, bases, built.as_mut_ptr()) };
                // SAFETY: as above.
                vectorized!(simd => unsafe { unpack(simd, packed, bases, output.as_mut_ptr()) });
                assert!(output == built);
                let expected = packed.iter().flat_map(|pair| {
                    [bases[usize::from(pair >> 4)], bases[usize::from(pair & 15)]]
                });
                assert!(
                    output[..2 * length].iter().copied().eq(expected),
                    "{length}"
                );
                assert_eq!(output.last(), Some(&b'!'));
            }
            for (base, complement) in bases.iter().zip(other) {
                if b"ACGT".contains(base) {
                    assert_eq!(reverse_complement(&[*base]), [*complement]);
                }
            }
        }
        // A code's bits say which of T, G, C and A it may be, so that those of
        // its complement are the other way round.
        for code in 0..16_u8 {
            assert_eq!(
                COMPLEMENTS[usize::from(code)],
                BASES[usize::from(code.reverse_bits() >> 4)]
            );
        }
    }

    /// Files and streams, compressed in any way, are counted as their reads
    /// are, on one thread or many, and between files of other formats.
    #[test]
    fn files_are_counted_as_the_reads_they_have() {
        let directory = TempDir::new();
        let mut random = Random(12);
        let reads = reads(4000, 90_000, &mut random);
        let bytes = file(&reads, &mut random);
        let kept = || reads.iter().filter(|read| read.is_kept());
        let text: Vec<u8> = kept().flat_map(Sample::fastq).collect();
        let paths = [
            directory.file("a.bam", &bgzip(&bytes, 65_280, 6)),
            directory.file("b.bam", &bgzip(&bytes, 7_000, 1)),
            directory.file("c.bam", &bytes),
            directory.file("d.bam", &gzip(&bytes, 6)),
            directory.file("e.fq.gz", &bgzip(&text, 65_280, 6)),
            // BGZF and then a gzip file of one member.
            directory.file("f.bam", &{
                let mut both = bgzip(&bytes[..300_000], 60_000, 6);
                both.extend(gzip(&bytes[300_000..], 6));
                both
            }),
        ];
        let all = || kept().map(|read| &read.bases);
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let k = 15;
            let expected = table(&counted(all(), k, strand));
            for path in &paths {
                let mut serial = Counter::new(k, strand).unwrap();
                let stats = serial.add_file(path).unwrap();
                assert_eq!(stats.records, kept().count() as u64);
                assert_eq!(
                    stats.bases,
                    all().map(|bases| bases.len() as u64).sum::<u64>()
                );
                assert!(table(&serial) == expected, "{path:?}");
                let mut streamed = Counter::new(k, strand).unwrap();
                let stream = Cursor::new(std::fs::read(path).unwrap());
                assert_eq!(streamed.add_reader(stream).unwrap(), stats);
                assert!(table(&streamed) == expected, "{path:?}");
            }
            let six = table(&counted((0..6).flat_map(|_| all()), k, strand));
            let parallel = ParallelCounter::new(k, strand, 4).unwrap();
            parallel.add_files(&paths, 2).unwrap();
            assert!(table(&parallel.finish().unwrap()) == six);
            let disk = DiskCounter::new(k, strand, 4, 64 << 20, &directory.join("")).unwrap();
            disk.add_files(&paths, 3).unwrap();
            let tsv = written(|out| disk.finish().unwrap().write_tsv(out));
            assert!(table_of(&tsv) == six);
        }
        // Filtered, they are written as FASTQ.
        let database = opened(&database_of(["ACGTACGT"], 5, StrandMode::Canonical, None)).unwrap();
        let keep = Action::Keep {
            min: Limit::Kmers(0),
            max: Limit::Share(1.0),
        };
        let filter = Filter::new(&database).action(keep);
        for path in &paths {
            assert!(
                written(|out| filter.write(&[path], out)) == text,
                "{path:?}"
            );
        }
    }

    #[test]
    fn what_is_cut_short_or_damaged_is_an_error() {
        let mut random = Random(13);
        let reads = reads(40, 300, &mut random);
        let bytes = file(&reads, &mut random);
        // Where records end, a file may too.
        let mut ends = vec![header().len()];
        while let Some(size) = bytes[*ends.last().unwrap()..].first_chunk() {
            ends.push(ends.last().unwrap() + 4 + u32::from_le_bytes(*size) as usize);
        }
        for length in 1..bytes.len() {
            for buffer in [16, 1 << 16] {
                let result = bases_of(&bytes[..length], buffer);
                assert_eq!(result.is_ok(), ends.contains(&length), "{length} bytes");
            }
        }
        let first = header().len();
        let fail = |at: usize, value: &[u8]| {
            let mut bytes = bytes.clone();
            bytes[at..at + value.len()].copy_from_slice(value);
            bases_of(&bytes, 1 << 16).unwrap_err().to_string()
        };
        let short = "BAM record 1: the record is shorter than what it holds";
        // The first record is kept, or its sequence would not matter.
        let flags = first + 4 + 14;
        assert_eq!(fail(first, &8_u32.to_le_bytes()), short);
        assert!(fail(first, &u32::MAX.to_le_bytes()).contains("unexpected end of the file"));
        let mut long = [0; 6];
        long[2..].copy_from_slice(&100_000_i32.to_le_bytes());
        assert_eq!(fail(flags, &long), short);
        long[2..].copy_from_slice(&(-1_i32).to_le_bytes());
        assert_eq!(fail(flags, &long), "BAM record 1: negative sequence length");
        assert_eq!(fail(4, &(-5_i32).to_le_bytes()), "corrupt BAM header");
        assert_eq!(fail(3, b"\x02"), NO_HEADER);
    }
}
