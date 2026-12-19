use std::collections::HashMap;
use std::io::{BufReader, Cursor, Write};

use super::*;
use crate::testing::{counted, file_of, random_sequence, written};
use crate::histogram::Tally;
use crate::sink::Output;
use crate::superkmer::BINS;
use crate::Counter;

fn header(k: usize, canonical: bool, binning: Binning, bins: usize) -> DatabaseHeader {
    DatabaseHeader { k, strand: StrandMode::of(canonical), binning, bins: bins as u32 }
}

/// A database of one bin by value.
fn one_bin(k: usize, canonical: bool) -> DatabaseHeader {
    header(k, canonical, Binning::Value, 1)
}

/// A database of sections that `write` makes, and of records with those counts.
fn database(
    header: DatabaseHeader,
    counts: &[u64],
    write: impl FnOnce(&mut Output<'_>) -> io::Result<()>,
) -> Vec<u8> {
    let mut bytes = Vec::new();
    let mut writer = DatabaseWriter::new(&mut bytes, header).unwrap();
    let mut append = |buffer: &mut Vec<u8>| {
        writer.write_all(buffer)?;
        buffer.clear();
        Ok(())
    };
    let mut output = Output::new(Vec::new(), &mut append);
    write(&mut output).unwrap();
    output.finish().unwrap();
    let histogram = Histogram::from_rows(counts.iter().map(|&count| (count, 1)));
    writer.finish(&Summary::of(histogram, CountFilter::default())).unwrap();
    bytes
}

/// A database with these values, and bytes beside each, all seen once.
fn of_values(header: DatabaseHeader, values: &[u64], extra: &[u8]) -> Vec<u8> {
    let counts = vec![1; values.len()];
    database(header, &counts, |output| {
        let group = Group::of_bin(&header, 0);
        let mut sections = SectionWriter::new(group, None);
        sections.add(values, &counts, extra, output)?;
        sections.finish(output).map(drop)
    })
}

fn read(bytes: &[u8]) -> io::Result<Vec<(Vec<u8>, u64)>> {
    let mut reader = DatabaseReader::new(bytes)?;
    let mut entries = Vec::new();
    while let Some((key, count)) = reader.next_entry()? {
        entries.push((key.to_vec(), count));
    }
    // The end stays the end.
    assert!(reader.next_entry()?.is_none());
    assert_eq!(reader.summary().unwrap().entries, entries.len() as u64);
    Ok(entries)
}

/// The checksum of the documentation, written out.
fn documented_checksum(header: &[u8], contents: &[u8]) -> u64 {
    let factor = 0x9e37_79b9_7f4a_7c15_u64;
    let step = |hash: u64, word: u64| (hash ^ word).rotate_left(29).wrapping_mul(factor);
    let mut padded = contents.to_vec();
    padded.resize(contents.len().next_multiple_of(64), 0);
    let mut sums: Vec<u64> = (1..=8).collect();
    for (index, word) in padded.chunks(8).enumerate() {
        let word = u64::from_le_bytes(word.try_into().unwrap());
        sums[index % 8] = step(sums[index % 8], word);
    }
    let mut all = 0;
    for word in header.chunks(8) {
        all = step(all, u64::from_le_bytes(word.try_into().unwrap()));
    }
    for sum in sums {
        all = step(all, sum);
    }
    all ^ (all >> 32)
}

/// A part with these fields of its header: records, bin, pass, passes, number,
/// kind and shift.
fn part(fields: (u32, u32, u16, u16, u32, u8, u8), contents: &[u8]) -> Vec<u8> {
    let (records, bin, pass, passes, number, kind, shift) = fields;
    let mut bytes = (contents.len() as u32).to_le_bytes().to_vec();
    bytes.extend_from_slice(&records.to_le_bytes());
    bytes.extend_from_slice(&bin.to_le_bytes());
    bytes.extend_from_slice(&pass.to_le_bytes());
    bytes.extend_from_slice(&passes.to_le_bytes());
    bytes.extend_from_slice(&number.to_le_bytes());
    bytes.extend_from_slice(&[kind, shift, 0, 0]);
    bytes.extend_from_slice(&documented_checksum(&bytes, contents).to_le_bytes());
    bytes.extend_from_slice(contents);
    bytes
}

fn words(words: &[u64]) -> Vec<u8> {
    words.iter().flat_map(|word| word.to_le_bytes()).collect()
}

/// Have the checksum of the part whose header is at `at` be right again.
fn mend(bytes: &mut [u8], at: usize) {
    let length = u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    let contents = &bytes[at + PART_HEADER..][..length];
    let sum = documented_checksum(&bytes[at..at + 24], contents);
    bytes[at + 24..at + 32].copy_from_slice(&sum.to_le_bytes());
}

#[test]
fn matches_documented_wire_format() {
    let file_header = |k: u64, flags: u8, binning: u8, bins: u32| {
        let mut bytes = b"MERKATDB\x04\x00".to_vec();
        bytes.extend_from_slice(&[flags, binning, 0, 0, 0, 0]);
        bytes.extend_from_slice(&k.to_le_bytes());
        bytes.extend_from_slice(&bins.to_le_bytes());
        bytes.extend_from_slice(&[0; 4]);
        let check = documented_checksum(&[0; 24], &bytes) as u32;
        bytes[12..16].copy_from_slice(&check.to_le_bytes());
        bytes
    };
    // One group, whose section is the first part of the file.
    let after_section = |section: &[u8], directory: &[u8], shift: u8, index: &[u64], rows: &[u8]| {
        let mut bytes = part((0, 0, 0, 1, 0, 1, shift), directory);
        let at = HEADER_BYTES as u64;
        let directory_at = at + section.len() as u64 + 32;
        let section_entry = (((at + 32) / 8) << 17) | ((section.len() as u64 - 32) / 8);
        let index = [
            &[1, 1, 1 << 32, directory_at, u64::from(shift) << 56, section_entry],
            index,
        ]
        .concat();
        let index = part((0, 0, 0, 0, 0, 2, 0), &words(&index));
        let footer = part((0, 0, 0, 0, 0, 3, 0), rows);
        bytes.extend_from_slice(&index);
        bytes.extend_from_slice(&footer);
        bytes.extend_from_slice(&(index.len() as u64).to_le_bytes());
        bytes.extend_from_slice(&(footer.len() as u64).to_le_bytes());
        bytes.extend_from_slice(b"MRKT_END");
        bytes
    };
    let footer = |entries: u64, rows: &[u8], count: u64| {
        let mut contents = words(&[entries, 1, u64::MAX, count]);
        contents.extend_from_slice(rows);
        contents.resize(contents.len().next_multiple_of(8), 0);
        contents
    };
    // The hash of the documentation, written out for six bits.
    let hash = |key: u64| {
        let mut x = key ^ (table::SEED & 63);
        x ^= x >> 3;
        x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9) & 63;
        x ^= x >> 3;
        x = x.wrapping_mul(0x94d0_49bb_1331_11eb) & 63;
        x ^ (x >> 3)
    };
    // ACG = 0b000110 and CGT = 0b011011, seen once and 300 times.
    let mut counter = counted([b"ACG"], 3, StrandMode::Forward);
    for _ in 0..300 {
        counter.add_record(b"CGT").unwrap();
    }
    let mut actual = Vec::new();
    let summary = counter.write_binary(&mut actual).unwrap();
    assert_eq!(summary.histogram.rows(), [(1, 1), (300, 1)]);
    // A block of two records of six bits: one bit of the value says where in
    // the unary part its set bit is, five are low bits, put at the end of 16
    // bits. 298 takes nine bits, after the marks.
    let mut records = [(hash(0b000110), 1), (hash(0b011011), 300)];
    records.sort();
    let mut unary = 0_u64;
    let mut lows = 0_u64;
    for (index, (value, _)) in records.iter().enumerate() {
        unary |= 1 << ((value >> 5) as usize + index);
        lows |= (value & 31) << (5 * index);
    }
    let marks = if records[0].1 == 1 { 1 } else { 2 };
    let mut block = vec![2, 0, 0, 9, 0, 0, 3, 0];
    block.extend_from_slice(&unary.to_le_bytes());
    block.extend_from_slice(&[marks, 42, 1]);
    block.resize(24 - 2, 0);
    block.extend_from_slice(&(lows as u16).to_le_bytes());
    let section = part((2, 0, 0, 1, 0, 0, 6), &block);
    let mut expected = file_header(3, 0, 1, 1);
    expected.extend_from_slice(&section);
    let directory = words(&[3 | 2 << 16]);
    let rows = footer(2, &[1, 1, 0xab, 0x02, 1], 2);
    expected.extend(after_section(&section, &directory, 6, &[], &rows));
    assert_eq!(actual, expected);
}

#[test]
fn databases_are_the_same_for_any_partitioning() {
    let sequence = random_sequence(60_000, 7);
    for (k, strand) in [(5, StrandMode::Forward), (33, StrandMode::Canonical), (130, StrandMode::Forward)] {
        let serial = counted([&sequence], k, strand);
        // Counting on several threads partitions the keys more finely, which
        // must not show in the output.
        let mut parallel = crate::ParallelCounter::new(k, strand, 3).unwrap();
        for part in sequence.chunks(7_001) {
            parallel.add_sequence(part).unwrap();
        }
        let expected = written(|out| serial.write_binary(out));
        let actual = written(|out| parallel.finish().unwrap().write_binary(out));
        assert!(actual == expected, "k={k}");
        let mut again = Counter::read_binary(expected.as_slice()).unwrap();
        again.output_threads = 3;
        assert!(written(|out| again.write_binary(out)) == expected, "k={k}");
    }
}

#[test]
fn any_damage_is_found() {
    for k in [21, 130] {
        let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
        counter.add_record(&random_sequence(300 + k - 1, 3)).unwrap();
        counter.add_record(&random_sequence(100 + k - 1, 3)).unwrap();
        let bytes = written(|out| counter.write_binary(out));
        assert_eq!(read(&bytes).unwrap().len(), 300);
        let info = DatabaseInfo::read(&mut Cursor::new(&bytes)).unwrap();
        assert_eq!(info, DatabaseInfo::read_through(bytes.as_slice()).unwrap());
        assert_eq!(info.summary.entries, 300);
        // A bit of every byte, a different one each time.
        for at in 0..bytes.len() {
            let mut damaged = bytes.clone();
            damaged[at] ^= 1 << (at % 8);
            assert!(read(&damaged).is_err(), "byte {at}");
            assert!(DatabaseInfo::read_through(damaged.as_slice()).is_err());
        }
        for end in 0..bytes.len() {
            assert!(read(&bytes[..end]).is_err(), "end={end}");
            assert!(DatabaseInfo::read(&mut Cursor::new(&bytes[..end])).is_err());
        }
        let mut longer = bytes.clone();
        longer.push(0);
        assert!(read(&longer).is_err());
        assert!(DatabaseInfo::read(&mut Cursor::new(&longer)).is_err());
    }
}

#[test]
fn parts_that_do_not_fit_the_database_are_refused() {
    let valid = of_values(one_bin(3, false), &[6, 27], &[]);
    let with = |change: &dyn Fn(&mut [u8])| {
        let mut bytes = valid.clone();
        change(&mut bytes[HEADER_BYTES..]);
        mend(&mut bytes, HEADER_BYTES);
        read(&bytes)
    };
    assert_eq!(with(&|_| ()).unwrap().len(), 2);
    let mut huge = valid.clone();
    huge[HEADER_BYTES..HEADER_BYTES + 4].copy_from_slice(&(u32::MAX - 7).to_le_bytes());
    assert!(read(&huge).is_err(), "a length that reserves too much");
    assert!(with(&|part| part[4] = 3).is_err(), "records that the section does not have");
    assert!(with(&|part| part[8] = 1).is_err(), "another bin");
    assert!(with(&|part| part[21] = 7).is_err(), "more bits than values have");
    assert!(with(&|part| part[20] = 1).is_err(), "another kind");
    // A footer of more records than were written.
    let header = one_bin(3, false);
    let wrong = database(header, &[1, 1, 1], |output| {
        let mut sections = SectionWriter::new(Group::of_bin(&header, 0), None);
        sections.add(&[6, 27], &[1, 1], &[], output)?;
        sections.finish(output).map(drop)
    });
    assert!(read(&wrong).is_err());
}

#[test]
fn headers_and_keys_that_are_not_valid_are_refused() {
    let empty = of_values(one_bin(3, false), &[], &[]);
    assert!(read(&empty).unwrap().is_empty());
    for wrong in [
        one_bin(0, false),
        header(3, false, Binning::Value, 3),
        header(31, false, Binning::Minimizer, 1),
        header(crate::superkmer::MAX_K + 1, false, Binning::Minimizer, BINS),
    ] {
        let bytes = [&wrong.to_bytes()[..], &empty[HEADER_BYTES..]].concat();
        let error = read(&bytes).unwrap_err().to_string();
        assert!(error.contains("unsupported"), "{wrong:?}: {error}");
    }
    let mut older = empty.clone();
    older[8] = 3;
    assert!(read(&older).unwrap_err().to_string().contains("version"));
    // Keys that are not canonical, repeated, or with bits set beyond k.
    let mixer = one_bin(1, true).mixer();
    let noncanonical = of_values(one_bin(1, true), &[mixer.mix(3)], &[]);
    assert!(Counter::read_binary(noncanonical.as_slice()).is_err());
    let repeated = of_values(one_bin(40, false), &[7, 7], &[1, 0, 1, 0]);
    let error = Counter::read_binary(repeated.as_slice()).err().unwrap();
    assert!(error.to_string().contains("duplicate"));
    let mut key = [0; 33];
    key[32] = 4;
    let padded = of_values(one_bin(129, false), &[hash_whole(&key)], &key);
    assert!(read(&padded).is_err());
}

#[test]
fn round_trips_all_backends_and_strands_and_streams_tsv() {
    // At the edges of the kinds of tables.
    for k in [1, 4, 5, 32, 33, 40, 41, 48, 49, 64, 65, 128, 129, 200] {
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let mut counter = Counter::new(k, strand).unwrap();
            for sequence in [
                b"acgTTacGAGTCAGATTCGAC".repeat(20),
                vec![b'A'; 205],
                vec![b'T'; 205],
                b"ACGTNACGT.--ACGT".repeat(20),
                random_sequence(20_000, 42),
            ] {
                counter.add_record(&sequence).unwrap();
            }
            let expected = counter.counts().collect::<HashMap<_, _>>();
            let mut bytes = Vec::new();
            let written = counter.write_binary(&mut bytes).unwrap();
            assert_eq!(written.entries, expected.len() as u64);
            assert_eq!(written.histogram, counter.histogram());
            let mut reader =
                DatabaseReader::new(BufReader::with_capacity(1, bytes.as_slice())).unwrap();
            assert_eq!((reader.header().k, reader.header().strand), (k, strand));
            let mut streamed = HashMap::new();
            while let Some((key, count)) = reader.next_entry().unwrap() {
                assert!(streamed.insert(key.to_vec(), count).is_none());
            }
            assert!(reader.next_entry().unwrap().is_none());
            assert_eq!(streamed, expected);
            assert_eq!(reader.summary(), Some(&written));
            let info = DatabaseInfo::read(&mut Cursor::new(&bytes)).unwrap();
            assert_eq!((info.header, info.summary), (reader.header(), written));

            let loaded = Counter::read_binary(bytes.as_slice()).unwrap();
            assert_eq!(loaded.k, k);
            assert_eq!(loaded.strand, strand);
            assert_eq!(loaded.counts().collect::<HashMap<_, _>>(), expected);
            let (mut streamed, mut dumped) = (Vec::new(), Vec::new());
            let reader = DatabaseReader::new(bytes.as_slice()).unwrap();
            reader.write_tsv(&mut streamed).unwrap();
            let dump = crate::Dump::new(2);
            dump.write_tsv(bytes.as_slice(), &mut dumped).unwrap();
            assert_eq!(streamed, dumped);
        }
    }
}

#[test]
fn records_are_the_same_however_they_are_added() {
    // Evenly spread, as hashes are, and beginning anywhere.
    for (k, first) in [(16, 0), (16, 1 << 20), (32, 0)] {
        let header = one_bin(k, false);
        let step = (u64::MAX >> (64 - 2 * k as u32)) / 50_000;
        let values: Vec<u64> = (0..40_000)
            .map(|index| first + index * step)
            .take_while(|&value| k == 32 || value < 1 << 32)
            .collect();
        let counts: Vec<u64> = values.iter().map(|value| value % 7 % 4 + 1).collect();
        let write = |sizes: &[usize]| {
            database(header, &counts, |output| {
                let group = Group::of_bin(&header, 0);
                let mut sections = SectionWriter::new(group, Some(Tally::default()));
                let (mut at, mut sizes) = (0, sizes.iter().cycle());
                while at < values.len() {
                    let end = (at + sizes.next().unwrap()).min(values.len());
                    sections.add(&values[at..end], &counts[at..end], &[], output)?;
                    at = end;
                }
                let tally = sections.finish(output)?.unwrap();
                let expected = counts.iter().map(|&count| (count, 1));
                assert_eq!(tally.finish(), Histogram::from_rows(expected));
                Ok(())
            })
        };
        let expected = write(&[values.len()]);
        assert_eq!(read(&expected).unwrap().len(), values.len());
        for sizes in [&[1][..], &[255, 1, 2], &[256], &[257], &[1000, 1, 5000]] {
            assert!(write(sizes) == expected, "{sizes:?}");
        }
        // Added by what their upper bits are, so that blocks are complete.
        for added_bits in [2 * k as u32, 2 * k as u32 - 1, 2 * k as u32 - 3, 2 * k as u32 - 12] {
            let actual = database(header, &counts, |output| {
                let group = Group { added_bits, ..Group::of_bin(&header, 0) };
                let mut sections = SectionWriter::new(group, None);
                let same = |a: &u64, b: &u64| {
                    added_bits == 64 || a >> added_bits == b >> added_bits
                };
                let mut counts = &counts[..];
                for values in values.chunk_by(same) {
                    let (own, rest) = counts.split_at(values.len());
                    sections.add(values, own, &[], output)?;
                    counts = rest;
                }
                sections.finish(output).map(drop)
            });
            assert!(actual == expected, "{added_bits}");
        }
    }
}

#[test]
fn values_that_are_not_spread_evenly_are_refused_or_written_right() {
    let header = one_bin(32, false);
    for bits in [0, 20, 40, 55] {
        // All but the first are close to each other.
        let values: Vec<u64> = (0..20_000).map(|index| index << bits).collect();
        let counts = vec![1; values.len()];
        let mut bytes = Vec::new();
        let mut writer = DatabaseWriter::new(&mut bytes, header).unwrap();
        let mut append = |buffer: &mut Vec<u8>| {
            writer.write_all(buffer)?;
            buffer.clear();
            Ok(())
        };
        let mut output = Output::new(Vec::new(), &mut append);
        let mut sections = SectionWriter::new(Group::of_bin(&header, 0), None);
        let written = sections
            .add(&values, &counts, &[], &mut output)
            .and_then(|()| sections.finish(&mut output));
        if let Err(error) = written {
            assert!(error.to_string().contains("unevenly"), "{error}");
            continue;
        }
        output.finish().unwrap();
        let histogram = Histogram::from_rows([(1, 20_000)]);
        writer.finish(&Summary::of(histogram, CountFilter::default())).unwrap();
        assert_eq!(read(&bytes).unwrap().len(), 20_000);
    }
}

#[test]
fn sections_have_room_for_more_records_than_the_first_ones_say() {
    // The first of 32 parts of the values has a fifth fewer than the others.
    let part = 1_u64 << 59;
    let first = (0..440).map(|index| index * (part / 440));
    let values: Vec<u64> =
        first.chain((0..17_000).map(|index| part + index * ((u64::MAX - part) / 17_000))).collect();
    for k in [33, 64, 100, 120, 124, 128] {
        let header = one_bin(k, false);
        let extra = vec![0; values.len() * Group::of_bin(&header, 0).extra];
        let bytes = of_values(header, &values, &extra);
        assert_eq!(read(&bytes).unwrap().len(), values.len(), "k={k}");
    }
}

#[test]
fn directories_longer_than_what_is_read_at_once_are_passed_over() {
    let header = header(32, false, Binning::Value, 2);
    let values: Vec<u64> = (0..600_000).map(|index| index * (u64::MAX / 600_000)).collect();
    let halves = values.split_at(values.partition_point(|value| value >> 63 == 0));
    let counts = vec![1; values.len()];
    let bytes = database(header, &counts, |output| {
        for (bin, values) in [halves.0, halves.1].into_iter().enumerate() {
            let mut sections = SectionWriter::new(Group::of_bin(&header, bin as u32), None);
            sections.add(values, &counts[..values.len()], &[], output)?;
            sections.finish(output)?;
        }
        Ok(())
    });
    let file = file_of(&bytes).unwrap();
    let mut rows = Vec::new();
    crate::Dump::new(2).write_file_tsv(&file, &mut rows).unwrap();
    assert_eq!(rows.iter().filter(|&&byte| byte == b'\n').count(), values.len());
}

#[test]
fn keys_and_counts_of_any_size_come_back() {
    for k in [1, 32, 33, 64, 65, 128, 129, 256, 257] {
        let mut counter = counted([&vec![b'T'; k]], k, StrandMode::Forward);
        counter.counts.set_counts(u64::MAX);
        let mut bytes = Vec::new();
        let summary = counter.write_binary(&mut bytes).unwrap();
        assert_eq!(summary.histogram.rows(), [(u64::MAX, 1)]);
        assert_eq!(summary.histogram.total(), u128::from(u64::MAX));
        let loaded = Counter::read_binary(bytes.as_slice()).unwrap();
        assert_eq!(loaded.counts().collect::<Vec<_>>(), [(vec![b'T'; k], u64::MAX)]);
    }
    // Sections of more than the index can say the length of, in the end.
    for (k, kmers) in [(1_000, 5_000), (1_000_000, 3)] {
        let counter = counted([&random_sequence(k + kmers - 1, 17)], k, StrandMode::Forward);
        let bytes = written(|out| counter.write_binary(out));
        let entries: HashMap<_, _> = read(&bytes).unwrap().into_iter().collect();
        assert!(entries == counter.counts().collect(), "k={k}");
    }
    // Empty databases, of k that would need no end of memory for a key.
    for k in [1, 33, usize::MAX] {
        let counter = Counter::new(k, StrandMode::Canonical).unwrap();
        let bytes = written(|out| counter.write_binary(out));
        let index = PART_HEADER + 24;
        let footer = PART_HEADER + 32;
        assert_eq!(bytes.len(), HEADER_BYTES + index + footer + END_BYTES);
        assert!(Counter::read_binary(bytes.as_slice()).unwrap().is_empty());
    }
}

#[test]
fn reading_and_writing_survive_short_and_failing_io() {
    /// A byte at a time, failing at the end or after `limit` bytes.
    struct Trickle<R> {
        inner: R,
        limit: usize,
        bytes: Vec<u8>,
    }
    impl<R: Read> Read for Trickle<R> {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            match self.inner.read(&mut bytes[..1])? {
                0 => Err(io::Error::other("injected read failure")),
                read => Ok(read),
            }
        }
    }
    impl<R> Write for Trickle<R> {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.bytes.len() == self.limit {
                return Err(io::Error::other("injected write failure"));
            }
            self.bytes.push(bytes[0]);
            Ok(1)
        }
        fn flush(&mut self) -> io::Result<()> {
            panic!("the caller flushes")
        }
    }
    let counter = counted([&[b'T'; 33]], 33, StrandMode::Forward);
    let expected = written(|out| counter.write_binary(out));
    for limit in [0, 40, expected.len() - 1, expected.len()] {
        let mut writer = Trickle { inner: io::empty(), limit, bytes: Vec::new() };
        assert_eq!(counter.write_binary(&mut writer).is_ok(), limit == expected.len());
        assert_eq!(writer.bytes, expected[..limit]);
    }
    // An error after a whole database must not look like its end.
    let reader = Trickle { inner: expected.as_slice(), limit: 0, bytes: Vec::new() };
    let error = Counter::read_binary(reader).err().unwrap();
    assert!(error.to_string().contains("injected read failure"), "{error}");
}
