//! The files in `tests/data/cram` were written by samtools 1.25, of 260
//! simulated alignments of every kind to `ref.fa`, and `reads.txt` by
//! `samtools fasta`, a line for each read. Blocks compressed in every way that
//! htscodecs knows, and what they hold, are in `codecs.bin`.

use std::path::PathBuf;

use super::*;
use crate::testing::{Random, TempDir, counted, table, table_of, written};
use crate::{Counter, DiskCounter, InputStats, PanelCounter, ParallelCounter, StrandMode, input};

const FILES: [&str; 6] = ["v30", "v31", "by_name", "arithmetic", "embedded", "no_reference"];

fn path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram").join(name)
}

fn file(name: &str) -> Vec<u8> {
    std::fs::read(path(&format!("{name}.cram"))).unwrap()
}

fn genome() -> Option<Arc<Reference>> {
    Some(Arc::new(Reference::open(path("ref.fa")).unwrap()))
}

/// Reads in order, with what is no base as 'N'.
fn ordered(mut reads: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
    let plain = |base: &mut u8| *base = if b"ACGT".contains(base) { *base } else { b'N' };
    reads.iter_mut().flatten().for_each(plain);
    reads.sort_unstable();
    reads
}

fn expected() -> Vec<Vec<u8>> {
    let text = std::fs::read(path("reads.txt")).unwrap();
    let reads = text.strip_suffix(b"\n").unwrap().split(|&byte| byte == b'\n');
    ordered(reads.map(<[u8]>::to_vec).collect())
}

fn reads_of(bytes: &[u8], reference: Option<Arc<Reference>>) -> io::Result<Vec<Vec<u8>>> {
    let mut containers = Containers::new(bytes, reference)?;
    let (mut decoder, mut reads) = (Decoder::default(), Vec::new());
    while let Some(container) = containers.next()? {
        container.decode(&mut decoder, |slice| {
            reads.extend(slice.reads().map(<[u8]>::to_vec));
            Ok(())
        })?;
    }
    Ok(ordered(reads))
}

fn error(bytes: &[u8], reference: Option<Arc<Reference>>) -> String {
    reads_of(bytes, reference).unwrap_err().to_string()
}

#[test]
fn files_have_the_reads_that_samtools_finds() {
    let expected = expected();
    assert!(expected.len() > 200 && expected.iter().any(Vec::is_empty));
    for name in FILES {
        assert!(reads_of(&file(name), genome()).unwrap() == expected, "{name}");
        assert_eq!(file(name)[file(name).len() - END.len()..], END);
    }
    // Two come with all that they need.
    for name in ["embedded", "no_reference"] {
        assert!(reads_of(&file(name), None).unwrap() == expected, "{name}");
    }
}

/// What is left of reads, and the reference by its weights, have the k-mers of
/// the reads, as often.
#[test]
fn reads_and_weights_have_the_kmers_of_all_reads() {
    let expected = expected();
    for name in FILES {
        let bytes = file(name);
        for k in [1, 2, 9, 31, 70, 256] {
            let mut left = Counter::new(k, StrandMode::Canonical).unwrap();
            let (mut decoder, mut counted, mut bases) = (Decoder::new(Some(k)), (0, 0), 0);
            let mut containers = Containers::new(&bytes[..], genome()).unwrap();
            while let Some(container) = containers.next().unwrap() {
                let decoded = container.decode(&mut decoder, |slice| {
                    counted = (counted.0 + slice.counted.0, counted.1 + slice.counted.1);
                    for read in slice.reads() {
                        bases += read.len() as u64;
                        left.add_record(read).unwrap();
                    }
                    for (stretch, weights) in slice.weighted() {
                        assert_eq!(stretch.len() + 1, weights.len() + k);
                        for (kmer, &weight) in stretch.windows(k).zip(weights) {
                            assert!(weight > 0);
                            (0..weight).for_each(|_| left.add_record(kmer).unwrap());
                        }
                    }
                    Ok(())
                });
                decoded.unwrap();
            }
            assert!(table(&left) == table(&counted_canonical(&expected, k)), "{name}, k = {k}");
            let all = expected.iter().map(|read| read.len() as u64).sum::<u64>();
            assert_eq!(counted, (expected.len() as u64, all), "{name}");
            // The files with several sequences in a slice have no weights, nor
            // has the one without a reference.
            if k == 9 && ["v30", "embedded"].contains(&name) {
                assert!(bases < all * 3 / 4, "{name}: {bases} of {all}");
            }
        }
    }
}

fn counted_canonical(reads: &[Vec<u8>], k: usize) -> Counter {
    counted(reads, k, StrandMode::Canonical)
}

#[test]
fn files_are_counted_as_their_reads_are() {
    // Forward strands would tell of reads that are not turned around, and only
    // both are counted by the reference.
    for (k, strand) in [(9, StrandMode::Forward), (9, StrandMode::Canonical), (40, StrandMode::Canonical)] {
        check_counts(k, strand);
    }
}

fn check_counts(k: usize, strand: StrandMode) {
    let expected = expected();
    let bases = expected.iter().map(|read| read.len() as u64).sum();
    let stats = InputStats { records: expected.len() as u64, bases };
    let once = table(&counted(&expected, k, strand));
    let paths: Vec<PathBuf> = FILES.iter().map(|name| path(&format!("{name}.cram"))).collect();
    let six = once.iter().map(|(kmer, count)| (kmer.clone(), 6 * count)).collect();
    for path in &paths {
        let mut counter = Counter::new(k, strand).unwrap();
        let mut stream = input::Stream::serial(&mut counter).with_reference(genome());
        stream.add_file(path).unwrap();
        assert_eq!(stream.finish().unwrap(), stats);
        assert!(table(&counter) == once, "{path:?}");
    }
    let all = InputStats { records: 6 * stats.records, bases: 6 * stats.bases };
    for readers in [1, 3] {
        let counter = ParallelCounter::new(k, strand, 3).unwrap();
        let input = || counter.input().with_reference(genome());
        assert_eq!(input::count_parallel_files(input, &paths, readers, None).unwrap(), all);
        assert!(table(&counter.finish().unwrap()) == six);
        let directory = TempDir::new();
        let counter = DiskCounter::new(k, strand, 3, 64 << 20, &directory.join("")).unwrap();
        let input = || counter.input().with_reference(genome());
        assert_eq!(input::count_parallel_files(input, &paths, readers, None).unwrap(), all);
        assert!(table_of(&written(|out| counter.finish().unwrap().write_tsv(out))) == six);
    }
    let directory = TempDir::new();
    let panel = PanelCounter::of_sequences_in(path("ref.fa"), k, strand, 2, &directory.join("")).unwrap();
    input::count_parallel_files(|| panel.input().with_reference(genome()), &paths, 2, None).unwrap();
    let found = table(&panel.finish().unwrap());
    assert!(!found.is_empty() && found.iter().all(|(kmer, count)| six[kmer] == *count));
}

/// What else there is of reads can be read too, each kind by itself or all of
/// them, and nothing is left of the streams that it is in.
#[test]
fn everything_can_be_read_of_a_record() {
    const OTHERS: usize = NUMBERS.len() - NEEDED_NUMBERS;
    const TAGS: usize = OTHERS + TEXTS.len() - NEEDED_TEXTS;
    for name in ["v30", "by_name", "embedded"] {
        let bytes = file(name);
        for (what, all) in (0..=TAGS + 2).map(|what| (what, what == TAGS + 2)) {
            let mut containers = Containers::new(&bytes[..], genome()).unwrap();
            let (mut decoder, mut weighted) = (Decoder::default(), Decoder::new(Some(9)));
            let mut reads = Vec::new();
            while let Some(container) = containers.next().unwrap() {
                let mut bytes = Bytes(&container.bytes);
                let block = Block::of_kind(&mut bytes, COMPRESSION_HEADER).unwrap();
                let mut scheme = Scheme::read(&block.contents(&mut Unzip::default()).unwrap()).unwrap();
                assert!(!scheme.read.others && scheme.needed.contains(&false));
                let needed = scheme.needed.clone();
                let read = &mut scheme.read;
                match what {
                    _ if all => {
                        read.numbers.fill(true);
                        read.texts.fill(true);
                        read.tags.fill(true);
                    }
                    ..OTHERS => read.numbers[NEEDED_NUMBERS + what] = true,
                    OTHERS..TAGS => read.texts[NEEDED_TEXTS + what - OTHERS] = true,
                    _ => read.tags.iter_mut().skip(what - TAGS).step_by(2).for_each(|tag| *tag = true),
                }
                scheme.choose();
                // (Some containers have fewer than two tags.)
                assert!(scheme.read.others || what > TAGS && scheme.read.tags.len() < 2, "{name}, {what}");
                assert!(scheme.needed.iter().zip(&needed).all(|(now, before)| now >= before));
                assert_eq!(all, !scheme.needed.contains(&false));
                while !bytes.0.is_empty() {
                    let mut again = Bytes(bytes.0);
                    decoder.slice(&mut bytes, &scheme, &container).unwrap();
                    reads.extend(decoder.reads().map(<[u8]>::to_vec));
                    weighted.slice(&mut again, &scheme, &container).unwrap();
                    assert_eq!((decoder.left, weighted.left), (0, 0), "{name}, {what}");
                }
            }
            assert!(ordered(reads) == expected(), "{name}, {what}");
        }
    }
}

#[test]
fn only_streams_that_are_shared_with_what_is_needed_are_read() {
    let external = |id: u8| [1, 1, id].to_vec();
    // Of two numbers, so that it takes bits.
    let bits = [3, 6, 2, 1, 2, 2, 1, 1].to_vec();
    // The numbers and texts that are read of a header, but for those of bases,
    // whether each tag is, and the streams needed.
    let read = |series: &[(&[u8; 2], Vec<u8>)], tags: &[Vec<u8>]| {
        let mut map = vec![series.len() as u8];
        series.iter().for_each(|(name, encoding)| map.extend([&name[..], encoding].concat()));
        let mut values = vec![tags.len() as u8];
        tags.iter().enumerate().for_each(|(tag, encoding)| values.extend([&[tag as u8], &encoding[..]].concat()));
        let header = [&[1, 0, map.len() as u8][..], &map, &[values.len() as u8], &values].concat();
        let Scheme { read, needed, .. } = Scheme::read(&header).unwrap();
        let numbers = NUMBERS.iter().zip(read.numbers).skip(NEEDED_NUMBERS);
        let others = numbers.chain(TEXTS.iter().zip(read.texts).skip(NEEDED_TEXTS));
        let others = others.filter(|(_, read)| *read).map(|(name, _)| str::from_utf8(*name).unwrap());
        let others = others.collect::<Vec<_>>().join(" ");
        assert_eq!((read.others, read.last), (!others.is_empty(), others.contains('Q')));
        (others, read.tags, needed)
    };
    let of = |others: &str, tags: &[bool], needed: &[bool]| (others.to_owned(), tags.to_vec(), needed.to_vec());
    let (one, two) = ((b"BF", external(1)), (b"QS", external(2)));
    assert_eq!(read(&[one.clone(), two.clone(), (b"MQ", bits.clone())], &[]), of("", &[], &[true, false]));
    let shared = read(&[one.clone(), (b"RL", external(2)), (b"MQ", external(2))], &[]);
    assert_eq!(shared, of("MQ", &[], &[true, true]));
    let shared = read(&[(b"BF", bits.clone()), (b"MF", bits.clone()), two.clone()], &[]);
    assert_eq!(shared, of("MF", &[], &[false]));
    // One number is always the same, and takes none.
    let same = vec![3, 4, 1, 5, 1, 0];
    assert_eq!(read(&[(b"BF", bits.clone()), (b"MQ", same.clone())], &[]), of("", &[], &[]));
    // Names have their lengths in bits, which makes their bytes needed, and
    // what is among those.
    let text = |length: &[u8], bytes: &[u8]| [&[4, (length.len() + bytes.len()) as u8], length, bytes].concat();
    let names = (b"RN", text(&bits, &external(3)));
    let shared = read(&[(b"BF", bits.clone()), (b"PD", external(3)), names, two.clone()], &[]);
    assert_eq!(shared, of("PD RN", &[], &[true, false]));
    // To find a tag takes knowing which there are.
    let tags = [text(&same, &external(4)), text(&bits, &external(5)), text(&same, &external(5))];
    let shared = read(&[(b"BF", bits), (b"TL", external(6)), (b"NF", external(6)), two], &tags);
    assert_eq!(shared, of("NF TL", &[false, true, true], &[true, false, false, true]));
    let apart = read(&[one, (b"TL", external(6))], &tags);
    assert_eq!(apart, of("", &[false; 3], &[true, false, false, false]));
}

#[test]
fn another_genome_is_an_error() {
    let directory = TempDir::new();
    let text = std::fs::read_to_string(path("ref.fa")).unwrap();
    let open = |text: &str| Some(Arc::new(Reference::open(directory.file("a.fa", text.as_bytes())).unwrap()));
    for name in ["v30", "v31", "by_name", "arithmetic"] {
        let bytes = file(name);
        let message = error(&bytes, None);
        assert!(message.contains("whose FASTA file is needed (--reference)"), "{message}");
        // One base is not the same.
        let at = text.find(">c0").unwrap() + 500;
        let base = if &text[at..=at] == "A" { "C" } else { "A" };
        let message = error(&bytes, open(&[&text[..at], base, &text[at + 1..]].concat()));
        assert!(message.contains("another reference genome: 'c0' differs"), "{message}");
        let message = error(&bytes, open(&text.replace(">c1", ">d1")));
        assert!(message.contains("has no sequence 'c1'"), "{message}");
    }
}

#[test]
fn what_cannot_be_read_is_an_error() {
    // Say that the bases of a block are compressed in another way.
    let bytes = file("v30");
    let mut container = Containers::new(&bytes[..], genome()).unwrap().next().unwrap().unwrap();
    let whole = container.bytes.clone();
    let mut rest = Bytes(&whole);
    let header = Block::read(&mut rest).unwrap().contents(&mut Unzip::default()).unwrap();
    let scheme = Scheme::read(&header).unwrap();
    let Some(TextEncoding::Stop(_, place)) = scheme.texts[Text::SoftClipped as usize] else { panic!("they do") };
    loop {
        let start = whole.len() - rest.0.len();
        let block = Block::read(&mut rest).unwrap();
        if block.kind == EXTERNAL && block.id == scheme.ids[place] {
            let end = start + block.all.len();
            container.bytes[start] = 2;
            let sum = crc32fast::hash(&container.bytes[start..end]);
            container.bytes[end..end + 4].copy_from_slice(&sum.to_le_bytes());
            break;
        }
    }
    let message = container.decode(&mut Decoder::default(), |_| Ok(())).unwrap_err().to_string();
    assert!(message.starts_with("CRAM container 1: bases are compressed with bzip2, which"), "{message}");
    let mut old = file("v30");
    old[4] = 2;
    assert!(error(&old, genome()).contains("CRAM version 2.0 is not supported"));
    assert_eq!(error(b"CRUMB, but none of any file that is known", None), input::NO_HEADER);
}

/// Damage is found, or was in something that does not matter.
#[test]
fn damaged_files_never_have_other_reads() {
    let (expected, mut random) = (expected(), Random(21));
    for name in ["v30", "arithmetic"] {
        let bytes = file(name);
        for length in (0..bytes.len() - END.len()).step_by(41) {
            // Between containers a file may end; that is only warned of.
            if let Ok(reads) = reads_of(&bytes[..length], genome()) {
                assert!(reads.len() < expected.len(), "{name}: {length} bytes");
            }
        }
        let mut found = 0;
        for at in (6..bytes.len()).step_by(11) {
            let mut bytes = bytes.clone();
            bytes[at] ^= 1 << random.below(8);
            match reads_of(&bytes, genome()) {
                Ok(reads) => assert!(reads == expected, "{name}: byte {at}"),
                Err(_) => found += 1,
            }
        }
        assert!(found > 100);
    }
}

/// Checksums find damage before anything is decoded, but not what is written
/// wrong. That does not fail otherwise than with an error.
#[test]
fn corrupt_blocks_are_decoded_or_an_error() {
    let mut random = Random(22);
    let (mut fine, mut wrong) = (0, 0);
    for name in FILES {
        let bytes = file(name);
        let mut containers = Containers::new(&bytes[..], genome()).unwrap();
        let (mut decoder, mut weighted) = (Decoder::default(), Decoder::new(Some(15)));
        while let Some(mut container) = containers.next().unwrap() {
            let whole = container.bytes.clone();
            // Where the data of each block starts, and its checksum.
            let (mut rest, mut blocks) = (Bytes(&whole), Vec::new());
            while !rest.0.is_empty() {
                let block = Block::read(&mut rest).unwrap();
                let end = whole.len() - rest.0.len() - 4;
                blocks.push((end - block.all.len(), end - block.data.len(), end));
            }
            for _ in 0..150 {
                let (start, data, end) = blocks[random.below(blocks.len())];
                if data == end {
                    continue;
                }
                let at = data + random.below((end - data).min(60));
                container.bytes[at] = random.next() as u8;
                let sum = crc32fast::hash(&container.bytes[start..end]);
                container.bytes[end..end + 4].copy_from_slice(&sum.to_le_bytes());
                let decoded = container.decode(&mut decoder, |_| Ok(()));
                // Both ways find the same errors.
                let other = container.decode(&mut weighted, |_| Ok(()));
                assert_eq!(decoded.is_ok(), other.is_ok(), "{decoded:?} {other:?}");
                match decoded {
                    Ok(()) => fine += 1,
                    Err(_) => wrong += 1,
                }
                container.bytes.copy_from_slice(&whole);
            }
        }
    }
    assert!(fine > 100 && wrong > 100, "{fine} {wrong}");
}

#[test]
fn blocks_are_decompressed_whatever_was_done_to_them() {
    let all = std::fs::read(path("codecs.bin")).unwrap();
    let (mut all, mut random, mut blocks) = (Bytes(&all), Random(23), 0);
    while !all.0.is_empty() {
        let length = all.number().unwrap() as usize;
        let expected = all.take(length).unwrap();
        for _ in 0..all.byte().unwrap() {
            let method = all.byte().unwrap();
            let size = all.number().unwrap() as usize;
            let data = all.take(size).unwrap();
            let decode = |data: &[u8], length| {
                let mut bytes = Bytes(data);
                match method {
                    4 => rans::decode_4x8(&mut bytes, length),
                    5 => rans::decode_nx16(&mut bytes, length),
                    _ => arithmetic::decode(&mut bytes, length),
                }
            };
            let about = format!("method {method}, flags {}, {length} bytes", data[0]);
            assert!(decode(data, length).unwrap() == expected, "{about}");
            assert!(decode(data, length + 1).is_err(), "{about}");
            for _ in 0..20 {
                let mut data = data.to_vec();
                let at = random.below(data.len().min(80));
                data[at] = random.next() as u8;
                data.truncate(random.below(4 * data.len()).max(1));
                if let Ok(output) = decode(&data, length) {
                    assert_eq!(output.len(), length);
                }
            }
            blocks += 1;
        }
    }
    assert!(blocks > 300, "{blocks}");
}

#[test]
fn numbers_are_read_however_they_are_written() {
    let int = |bytes: &[u8]| Bytes(bytes).int().unwrap();
    assert_eq!([int(&[0x7f]), int(&[0x80, 0x80]), int(&[0xbf, 0xff])], [127, 128, 0x3fff]);
    assert_eq!([int(&[0xc1, 2, 3]), int(&[0xe1, 2, 3, 4])], [0x01_0203, 0x0102_0304]);
    assert_eq!([int(&[0xff, 0xff, 0xff, 0xff, 0x0f]), int(&[0xf0, 0, 0, 1, 2])], [-1, 18]);
    assert!(Bytes(&[0xe1, 2, 3]).int().is_err());

    let read = |encoding: &[u8], bits: &str, number: usize| {
        let mut bytes = vec![0; bits.len().div_ceil(8)];
        for (at, _) in bits.bytes().enumerate().filter(|(_, bit)| *bit == b'1') {
            bytes[at / 8] |= 0x80 >> (at % 8);
        }
        let encoding = Encoding::read(&mut Bytes(encoding), &mut Vec::new()).unwrap();
        let mut streams = Streams { external: Vec::new(), bits: &bytes, read: 0 };
        let numbers = (0..number).map(|_| streams.int(&encoding).unwrap()).collect::<Vec<_>>();
        assert_eq!(streams.read, bits.len());
        numbers
    };
    // Codes 0, 10, 110 and 111 of the numbers 7, 5, 1 and 9.
    let huffman = [3, 10, 4, 1, 5, 7, 9, 4, 3, 2, 1, 3];
    assert_eq!(read(&huffman, "0101101110", 5), [7, 5, 1, 9, 7]);
    // An offset of 1, and 3 bits.
    assert_eq!(read(&[6, 2, 1, 3], "000111", 2), [-1, 6]);
    assert_eq!(read(&[9, 1, 1], "1010011", 3), [0, 1, 2]);
    // An offset of 0, and k = 2.
    assert_eq!(read(&[7, 2, 0, 2], "0011000110111", 3), [1, 4, 15]);
}
