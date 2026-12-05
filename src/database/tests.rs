use std::collections::HashMap;
use std::io::{BufReader, Cursor, Write};

use super::*;
use crate::histogram::Tally;
use crate::sink::Output;
use crate::superkmer::BINS;
use crate::table_wide::mix_lo;
use crate::{Counter, Database};

fn header(k: usize, canonical: bool, binning: Binning, bins: usize) -> DatabaseHeader {
    let strand = if canonical {
        StrandMode::Canonical
    } else {
        StrandMode::Forward
    };
    DatabaseHeader { k, strand, binning, bins: bins as u32 }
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

/// The reverse complement of a k-mer of A, C, G and T.
pub(crate) fn reverse_complement(kmer: &[u8]) -> Vec<u8> {
    let other = |base: &u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    kmer.iter().rev().map(other).collect()
}

pub(crate) fn random_sequence(length: usize, mut state: u64) -> Vec<u8> {
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize]
        })
        .collect()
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
    let mut counter = Counter::new(3, StrandMode::Forward).unwrap();
    counter.add_record(b"ACG").unwrap();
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

    // Of longer keys what is above the lowest 64 bits is beside the value: T,
    // three As before the last 32 bases, CG the last.
    let sequence = [b"T".as_slice(), &[b'A'; 32], b"CG"].concat();
    let mut counter = Counter::new(35, StrandMode::Forward).unwrap();
    counter.add_record(&sequence).unwrap();
    let mut actual = Vec::new();
    counter.write_binary(&mut actual).unwrap();
    let hi = 0b11_0000_u16;
    let value = mix_lo(hi, 0b0110);
    // One record, of which all bits are low bits; they and the byte beside
    // them are at the end.
    let mut block = vec![1, 0, 0, 0, 0, 0, 1, 0];
    block.extend_from_slice(&1_u64.to_le_bytes());
    block.push(1);
    block.resize(32 - 9, 0);
    block.extend_from_slice(&value.to_le_bytes());
    block.push(hi as u8);
    let section = part((1, 0, 0, 1, 0, 0, 64), &block);
    let mut expected = file_header(35, 0, 1, 1);
    expected.extend_from_slice(&section);
    let directory = words(&[4 | 1 << 16]);
    expected.extend(after_section(&section, &directory, 64, &[], &footer(1, &[1, 1], 1)));
    assert_eq!(actual, expected);

    // Beyond 128 bases all of the key is.
    let sequence = [b"T".as_slice(), &[b'A'; 127], b"CG"].concat();
    let mut counter = Counter::new(130, StrandMode::Canonical).unwrap();
    counter.add_record(&sequence).unwrap();
    let mut actual = Vec::new();
    counter.write_binary(&mut actual).unwrap();
    let mut key = vec![0; 33];
    // The reverse complement, which is less.
    let reverse = [b"CG".as_slice(), &[b'T'; 127], b"A"].concat();
    for (index, &base) in reverse.iter().rev().enumerate() {
        let code = b"ACGT".iter().position(|&other| other == base).unwrap() as u8;
        key[index / 4] |= code << (2 * (index % 4));
    }
    let mut block = vec![1, 0, 0, 0, 0, 0, 1, 0];
    block.extend_from_slice(&1_u64.to_le_bytes());
    block.push(1);
    block.resize(64 - 41, 0);
    block.extend_from_slice(&hash_whole(&key).to_le_bytes());
    block.extend_from_slice(&key);
    let section = part((1, 0, 0, 1, 0, 0, 64), &block);
    let mut expected = file_header(130, 1, 1, 1);
    expected.extend_from_slice(&section);
    let directory = words(&[1 << 16]);
    expected.extend(after_section(&section, &directory, 64, &[], &footer(1, &[1, 1], 1)));
    assert_eq!(actual, expected);
}

#[test]
fn databases_are_the_same_for_any_partitioning() {
    let sequence = random_sequence(60_000, 7);
    for k in [1, 5, 16, 31, 32, 33, 40, 48, 64, 90, 128, 130] {
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let mut serial = Counter::new(k, strand).unwrap();
            serial.add_record(&sequence).unwrap();
            let mut expected = Vec::new();
            serial.write_binary(&mut expected).unwrap();
            // Counting on several threads partitions the keys more finely,
            // which must not show in the output.
            for threads in [2, 5] {
                let mut parallel = crate::ParallelCounter::new(k, strand, threads).unwrap();
                for part in sequence.chunks(7_001) {
                    parallel.add_sequence(part).unwrap();
                }
                let parallel = parallel.finish().unwrap();
                if parallel.len() != serial.len() {
                    continue; // The parts do not share the k-mers across them.
                }
                let mut actual = Vec::new();
                parallel.write_binary(&mut actual).unwrap();
                assert!(actual == expected, "k={k} threads={threads}");
            }
            let mut again = Counter::read_binary(expected.as_slice()).unwrap();
            again.output_threads = 3;
            let mut actual = Vec::new();
            again.write_binary(&mut actual).unwrap();
            assert!(actual == expected, "k={k}");
        }
    }
}

#[test]
fn any_damage_is_found() {
    for k in [11, 21, 40, 130] {
        let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
        counter.add_record(&random_sequence(300 + k - 1, 3)).unwrap();
        counter.add_record(&random_sequence(100 + k - 1, 3)).unwrap();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        assert_eq!(read(&bytes).unwrap().len(), 300);
        let info = DatabaseInfo::read(&mut Cursor::new(&bytes)).unwrap();
        assert_eq!(info, DatabaseInfo::read_through(bytes.as_slice()).unwrap());
        assert_eq!(info.summary.entries, 300);
        for at in 0..bytes.len() {
            for bit in 0..8 {
                let mut damaged = bytes.clone();
                damaged[at] ^= 1 << bit;
                assert!(read(&damaged).is_err(), "byte {at} bit {bit}");
                assert!(DatabaseInfo::read_through(damaged.as_slice()).is_err());
            }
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
fn lengths_that_are_not_true_reserve_nothing() {
    let valid = of_values(one_bin(3, false), &[6, 27], &[]);
    assert_eq!(read(&valid).unwrap().len(), 2);
    for length in [1 << 21, u32::MAX - 7] {
        let mut huge = valid.clone();
        huge[HEADER_BYTES..HEADER_BYTES + 4].copy_from_slice(&length.to_le_bytes());
        assert!(read(&huge).is_err());
    }
    // Records that a section does not have.
    for records in [0, 1, 3, 300, u32::MAX] {
        let mut wrong = valid.clone();
        wrong[HEADER_BYTES + 4..HEADER_BYTES + 8].copy_from_slice(&records.to_le_bytes());
        mend(&mut wrong, HEADER_BYTES);
        assert!(read(&wrong).is_err(), "{records}");
    }
    let mut footer = Summary::of(Histogram::default(), CountFilter::default()).to_bytes();
    footer[24..32].copy_from_slice(&u64::MAX.to_le_bytes());
    assert!(Summary::from_bytes(&footer).is_err());
}

#[test]
fn rejects_sections_that_do_not_fit_the_database() {
    let valid = of_values(one_bin(3, false), &[6, 27], &[]);
    let with = |change: &dyn Fn(&mut [u8])| {
        let mut bytes = valid.clone();
        change(&mut bytes[HEADER_BYTES..]);
        mend(&mut bytes, HEADER_BYTES);
        read(&bytes)
    };
    assert!(with(&|_| ()).is_ok());
    assert!(with(&|part| part[8] = 1).is_err(), "another bin");
    assert!(with(&|part| part[16] = 1).is_err(), "another section, of values too large");
    assert!(with(&|part| part[21] = 7).is_err(), "more bits than values have");
    assert!(with(&|part| part[PART_HEADER + 2] = 64).is_err(), "no block of the section");
    assert!(with(&|part| part[PART_HEADER] = 3).is_err(), "more records");
    assert!(with(&|part| part[20] = 1).is_err(), "another kind");
    assert!(with(&|part| part[22] = 1).is_err(), "nothing of its kind");
}

#[test]
fn rejects_headers_of_other_files_and_kinds() {
    let empty = of_values(one_bin(3, false), &[], &[]);
    assert!(read(&empty).unwrap().is_empty());
    for wrong in [
        one_bin(0, false),
        header(3, false, Binning::Value, 3),
        header(3, false, Binning::Value, 64),
        header(3, false, Binning::Value, 0),
        header(31, false, Binning::Value, 1 << 17),
        header(31, false, Binning::Minimizer, 1),
        header(33, false, Binning::Minimizer, 1),
        header(crate::superkmer::MAX_K + 1, false, Binning::Minimizer, BINS),
    ] {
        let mut bytes = wrong.to_bytes().to_vec();
        bytes.extend_from_slice(&empty[HEADER_BYTES..]);
        let error = read(&bytes).unwrap_err().to_string();
        assert!(error.contains("unsupported"), "{wrong:?}: {error}");
    }
    let error = read(b"not a database").unwrap_err().to_string();
    assert!(error.contains("expected a merkat"), "{error}");
    let mut older = empty.clone();
    older[8] = 3;
    let error = read(&older).unwrap_err().to_string();
    assert!(error.contains("version"), "{error}");
    // Flags that have no meaning, with the right checksum.
    for at in [10, 11, 28] {
        let mut flagged = empty.clone();
        flagged[at] |= 2;
        flagged[12..16].fill(0);
        let sum = documented_checksum(&[0; 24], &flagged[..HEADER_BYTES]) as u32;
        flagged[12..16].copy_from_slice(&sum.to_le_bytes());
        assert!(read(&flagged).is_err(), "{at}");
    }
}

#[test]
fn rejects_noncanonical_repeated_and_padded_keys() {
    let mixer = one_bin(1, true).mixer();
    let noncanonical = of_values(one_bin(1, true), &[mixer.mix(3)], &[]);
    assert!(Counter::read_binary(noncanonical.as_slice()).is_err());
    let value = mix_lo(3_u16, u64::MAX);
    let noncanonical = of_values(one_bin(33, true), &[value], &[3]);
    assert!(Counter::read_binary(noncanonical.as_slice()).is_err());
    let repeated = of_values(one_bin(40, false), &[7, 7], &[1, 0, 1, 0]);
    let error = Counter::read_binary(repeated.as_slice()).err().unwrap();
    assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    assert!(error.to_string().contains("duplicate"));
    let twice = of_values(one_bin(40, false), &[7, 7], &[1, 0, 2, 0]);
    assert_eq!(read(&twice).unwrap().len(), 2);
    // Keys of 129 bases have six bits that are not used.
    let mut key = [0; 33];
    let valid = of_values(one_bin(129, false), &[hash_whole(&key)], &key);
    assert_eq!(read(&valid).unwrap(), [(vec![b'A'; 129], 1)]);
    let other = of_values(one_bin(129, false), &[hash_whole(&key) ^ 1], &key);
    assert!(read(&other).is_err());
    key[32] = 4;
    let padded = of_values(one_bin(129, false), &[hash_whole(&key)], &key);
    assert!(read(&padded).is_err());
}

#[test]
fn rejects_another_number_of_records_than_the_footer_says() {
    let header = one_bin(3, false);
    for counts in [&[1][..], &[1, 1, 1]] {
        let wrong = database(header, counts, |output| {
            let mut sections = SectionWriter::new(Group::of_bin(&header, 0), None);
            sections.add(&[6, 27], &[1, 1], &[], output)?;
            sections.finish(output).map(drop)
        });
        assert!(read(&wrong).is_err());
    }
}

#[test]
fn round_trips_all_backends_and_strands_and_streams_tsv() {
    for k in [
        1, 2, 3, 4, 5, 31, 32, 33, 34, 35, 36, 40, 41, 48, 49, 63, 64, 65, 96, 97, 128, 129, 200,
    ] {
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let mut counter = Counter::new(k, strand).unwrap();
            for sequence in [
                b"acgTTacGAGTCAGATTCGAC".repeat(20),
                vec![b'A'; 205],
                vec![b'T'; 205],
                b"ACGTNACGT.--ACGT".repeat(20),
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
            assert_eq!(reader.header(), one_bin(k, strand == StrandMode::Canonical));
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
fn many_records_take_many_sections_in_several_bins() {
    let sequence = random_sequence(60_000, 42);
    for k in [12, 17, 31, 32, 33, 63, 64, 130] {
        for strand in [StrandMode::Forward, StrandMode::Canonical] {
            let mut counter = Counter::new(k, strand).unwrap();
            counter.add_record(&sequence).unwrap();
            let mut binary = Vec::new();
            counter.write_binary(&mut binary).unwrap();
            let header = DatabaseReader::new(binary.as_slice()).unwrap().header();
            assert_eq!(header.bins, 4);
            let expected = counter.counts().collect::<HashMap<_, _>>();
            let entries = read(&binary).unwrap();
            assert_eq!(entries.len(), expected.len());
            assert!(entries.iter().all(|(key, count)| expected[key] == *count));
            let loaded = Counter::read_binary(binary.as_slice()).unwrap();
            assert_eq!(loaded.counts().collect::<HashMap<_, _>>(), expected);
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
fn preserves_full_width_keys_and_maximum_counts() {
    for k in [1, 31, 32, 33, 40, 48, 63, 64, 65, 96, 97, 128, 129, 160, 192, 224, 256, 257] {
        let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
        counter.add_record(&vec![b'T'; k]).unwrap();
        counter.counts.set_counts(u64::MAX);
        let mut bytes = Vec::new();
        let summary = counter.write_binary(&mut bytes).unwrap();
        assert_eq!(summary.histogram.rows(), [(u64::MAX, 1)]);
        assert_eq!(summary.histogram.total(), u128::from(u64::MAX));
        let loaded = Counter::read_binary(bytes.as_slice()).unwrap();
        assert_eq!(loaded.counts().collect::<Vec<_>>(), [(vec![b'T'; k], u64::MAX)]);
    }
}

#[test]
fn keys_of_any_length_fit() {
    // Sections of more than the index can say the length of, in the end.
    for (k, kmers) in [(1_000, 5_000), (20_000, 300), (1_000_000, 3), (5_000_000, 2)] {
        let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
        counter.add_record(&random_sequence(k + kmers - 1, 17)).unwrap();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let entries: HashMap<_, _> = read(&bytes).unwrap().into_iter().collect();
        assert!(entries == counter.counts().collect(), "k={k}");
    }
}

#[test]
fn empty_databases_need_no_key_allocation() {
    for k in [1, 33, usize::MAX] {
        let counter = Counter::new(k, StrandMode::Canonical).unwrap();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let index = PART_HEADER + 24;
        let footer = PART_HEADER + 32;
        assert_eq!(bytes.len(), HEADER_BYTES + index + footer + END_BYTES);
        assert!(Counter::read_binary(bytes.as_slice()).unwrap().is_empty());
    }
}

#[test]
fn filters_are_recorded_and_the_histogram_is_of_all_kmers() {
    for k in [9, 40, 140] {
        let mut counter = Counter::new(k, StrandMode::Canonical).unwrap();
        for times in 1..=5 {
            for _ in 0..times {
                counter.add_record(&random_sequence(200, times)).unwrap();
            }
        }
        let filter = CountFilter::between(2, 4);
        let expected = counter.counts_filtered(filter).collect::<HashMap<_, _>>();
        let mut bytes = Vec::new();
        let written = counter.write_binary_filtered(filter, &mut bytes).unwrap();
        let summary = DatabaseInfo::read_through(bytes.as_slice()).unwrap().summary;
        assert_eq!(summary, written);
        assert_eq!(summary.filter, filter);
        assert_eq!(summary.histogram, counter.histogram());
        assert_eq!(summary.entries, expected.len() as u64);
        let entries: HashMap<_, _> = read(&bytes).unwrap().into_iter().collect();
        assert_eq!(entries, expected);
    }
}

#[test]
fn handles_short_reads_interruptions_and_io_failures() {
    struct ShortRead<R>(R);
    impl<R: Read> Read for ShortRead<R> {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            let len = bytes.len().min(1);
            self.0.read(&mut bytes[..len])
        }
    }
    struct InterruptedOnce<R> {
        inner: R,
        interrupted: bool,
    }
    impl<R: Read> Read for InterruptedOnce<R> {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            if !self.interrupted {
                self.interrupted = true;
                return Err(io::ErrorKind::Interrupted.into());
            }
            self.inner.read(bytes)
        }
    }
    struct FailingRead;
    impl Read for FailingRead {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::other("injected read failure"))
        }
    }
    let header = one_bin(3, false);
    let bytes = of_values(header, &[header.mixer().mix(6)], &[]);
    let loaded = Counter::read_binary(InterruptedOnce {
        inner: ShortRead(bytes.as_slice()),
        interrupted: false,
    })
    .unwrap();
    assert_eq!(loaded.counts().collect::<Vec<_>>(), [(b"ACG".to_vec(), 1)]);
    // Fail after a complete database: an I/O error must not look like EOF.
    let error = Counter::read_binary(Cursor::new(&bytes).chain(FailingRead))
        .err()
        .unwrap();
    assert_eq!(error.kind(), io::ErrorKind::Other);
}

#[test]
fn binary_writing_handles_short_writes_and_errors_without_flushing() {
    struct Writer {
        bytes: Vec<u8>,
        remaining: usize,
    }
    impl Write for Writer {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.remaining == 0 {
                return Err(io::Error::other("injected write failure"));
            }
            let len = bytes.len().min(2).min(self.remaining);
            self.bytes.extend_from_slice(&bytes[..len]);
            self.remaining -= len;
            Ok(len)
        }
        fn flush(&mut self) -> io::Result<()> {
            panic!("caller owns flushing")
        }
    }
    for k in [3, 33, 129] {
        let mut counter = Counter::new(k, StrandMode::Forward).unwrap();
        counter.add_record(&vec![b'T'; k]).unwrap();
        let mut expected = Vec::new();
        counter.write_binary(&mut expected).unwrap();
        for limit in [0, 2, 40, expected.len() - 1, expected.len()] {
            let mut writer = Writer { bytes: Vec::new(), remaining: limit };
            let result = counter.write_binary(&mut writer);
            assert_eq!(result.is_ok(), limit == expected.len());
            assert_eq!(writer.bytes, expected[..limit]);
        }
    }
}

#[test]
fn whole_keys_are_packed_and_unpacked() {
    for length in [1, 3, 4, 5, 129, 131] {
        let bases = random_sequence(length, length as u64);
        let mut packed = vec![7];
        pack_bases(&bases, &mut packed);
        assert_eq!(packed.len(), 1 + length.div_ceil(4));
        let mut unpacked = vec![0; length];
        unpack_bases(&packed[1..], &mut unpacked);
        assert_eq!(unpacked, bases);
    }
}

/// A database that may be looked things up in, of these bytes.
pub(crate) fn opened(bytes: &[u8]) -> io::Result<Database> {
    let file = crate::disk::TemporaryFile::create(&std::env::temp_dir())?;
    (&*file).write_all(bytes)?;
    Database::of_file(file.try_clone()?)
}
