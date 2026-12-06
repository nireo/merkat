use std::collections::HashMap;
use std::io::Write;

use super::*;
use crate::database::tests::{opened, random_sequence, reverse_complement};
use crate::{CountFilter, Counter, DiskCounter, Dump, ParallelCounter};

/// Sequence of which some is repeated, on either strand.
fn sequences() -> Vec<Vec<u8>> {
    let genome = random_sequence(6_000, 11);
    vec![
        genome.clone(),
        genome[500..2_500].to_vec(),
        genome[500..2_000].to_vec(),
        reverse_complement(&genome[1_000..1_800]),
        vec![b'A'; 700],
        random_sequence(3_000, 5),
    ]
}

fn count(k: usize, strand: StrandMode) -> Counter {
    let mut counter = Counter::new(k, strand).unwrap();
    for sequence in sequences() {
        counter.add_record(&sequence).unwrap();
    }
    counter
}

/// A database that a [`DiskCounter`] makes with that much memory.
fn counted_in_bins(k: usize, strand: StrandMode, memory: u64, filter: CountFilter) -> Vec<u8> {
    let counter = DiskCounter::new(k, strand, 2, memory, &std::env::temp_dir()).unwrap();
    let mut input = counter.input();
    for sequence in sequences() {
        input.add_record(&sequence).unwrap();
    }
    input.finish().unwrap();
    let mut bytes = Vec::new();
    let counts = counter.finish().unwrap().filter(filter);
    counts.write_binary(&mut bytes).unwrap();
    bytes
}

/// K-mers that are counted, and others, and the count of each.
fn queries(counter: &Counter) -> Vec<(Vec<u8>, u64)> {
    let k = counter.k();
    let mut queries: Vec<_> = counter.counts().collect();
    let absent = random_sequence(1_000 + k - 1, 77);
    for kmer in absent.windows(k) {
        queries.push((kmer.to_vec(), counter.get(kmer)));
    }
    for index in 0..queries.len() {
        let (kmer, _) = &queries[index];
        if index % 3 == 0 {
            let kmer = reverse_complement(kmer);
            let count = counter.get(&kmer);
            queries.push((kmer, count));
        } else if index % 11 == 0 {
            let mut kmer = kmer.clone();
            kmer[index % k] = b'N';
            queries.push((kmer, 0));
        } else if index % 7 == 0 {
            queries.push((kmer.to_ascii_lowercase(), queries[index].1));
        } else if index % 17 == 0 {
            queries.push((kmer[1..].to_vec(), 0));
        }
    }
    queries
}

/// Every way to look them up finds the counts that are expected.
fn check(database: &Database, queries: &[(Vec<u8>, u64)]) {
    for (kmer, count) in queries {
        let shown = String::from_utf8_lossy(kmer);
        assert_eq!(database.get(kmer).unwrap(), *count, "{shown}");
        assert_eq!(database.contains(kmer).unwrap(), *count > 0);
    }
    let expected: Vec<u64> = queries.iter().map(|(_, count)| *count).collect();
    let kmers = || queries.iter().map(|(kmer, _)| kmer.as_slice());
    assert!(database.get_many(kmers()).unwrap() == expected);
    let mut batch = Batch::new(database);
    kmers().for_each(|kmer| batch.push(kmer));
    let mut counts = vec![7; queries.len()];
    if database.header.keys() == Keys::Packed {
        for (index, (&key, &count)) in batch.keys.iter().zip(&expected).enumerate() {
            if !batch.invalid.contains(&index) {
                assert_eq!(database.get_packed(key).unwrap(), count);
            }
        }
        let keys = PackedKeys {
            database,
            keys: &batch.keys,
        };
        counts.fill(0);
        database.look_up_cold(&keys, &mut counts).unwrap();
        batch.invalid.iter().for_each(|&index| counts[index] = 0);
    } else {
        counts.fill(0);
        database.look_up_cold(&batch.long, &mut counts).unwrap();
    }
    assert!(counts == expected, "read");
}

#[test]
fn every_kmer_is_found_and_no_other() {
    for k in [
        1, 2, 3, 7, 12, 20, 21, 22, 23, 30, 31, 32, 33, 36, 37, 40, 41, 48, 49, 64, 65, 96, 97, 127,
        128, 129, 130, 131, 132, 300,
    ] {
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let counter = count(k, strand);
            let queries = queries(&counter);
            let mut bytes = Vec::new();
            counter.write_binary(&mut bytes).unwrap();
            let database = opened(&bytes).unwrap();
            assert_eq!((database.k(), database.len()), (k, counter.len() as u64));
            assert_eq!(database.header().strand, strand);
            check(&database, &queries);
            check(&database.with_threads(3), &queries);
            if k <= DiskCounter::MAX_K {
                let filter = CountFilter::default();
                let bytes = counted_in_bins(k, strand, 1 << 30, filter);
                check(&opened(&bytes).unwrap(), &queries);
            }
        }
    }
}

#[test]
fn bins_counted_in_several_passes_are_found() {
    for k in [15, 31, 32, 33, 64, 100, 129, 256] {
        let counter = count(k, StrandMode::Canonical);
        let queries = queries(&counter);
        for memory in [4096, 64 << 10] {
            let bytes = counted_in_bins(k, StrandMode::Canonical, memory, CountFilter::default());
            check(&opened(&bytes).unwrap(), &queries);
        }
    }
}

#[test]
fn many_kmers_are_found_on_several_threads() {
    let sequence = random_sequence(200_000, 23);
    for k in [14, 31, 40] {
        let counter = ParallelCounter::new(k, StrandMode::Canonical, 2).unwrap();
        let mut counter = counter;
        counter.add_sequence(&sequence).unwrap();
        counter.add_sequence(&sequence[50_000..120_000]).unwrap();
        let counter = counter.finish().unwrap();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let database = opened(&bytes).unwrap().with_threads(4);
        let along = database.counts_along(&sequence).unwrap();
        let many = database.get_many(sequence.windows(k)).unwrap();
        assert!(along == many);
        assert_eq!(along.len(), 200_000 - k + 1);
        let expected = sequence.windows(k).map(|kmer| counter.get(kmer));
        assert!(expected.eq(along));
    }
}

#[test]
fn counts_along_a_sequence_are_those_of_its_kmers() {
    let mut mixed = random_sequence(900, 9);
    mixed.extend_from_slice(&sequences()[0][300..1_500]);
    for at in [0, 5, 40, 41, 300, 301, 302, 640, 1_100, 2_099] {
        mixed[at] = b'N';
    }
    mixed[700..800].make_ascii_lowercase();
    for k in [1, 4, 21, 31, 32, 33, 64, 130] {
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let counter = count(k, strand);
            let mut bytes = Vec::new();
            counter.write_binary(&mut bytes).unwrap();
            let mut databases = vec![opened(&bytes).unwrap()];
            if k <= DiskCounter::MAX_K {
                let filter = CountFilter::default();
                let bytes = counted_in_bins(k, strand, 1 << 30, filter);
                databases.push(opened(&bytes).unwrap());
            }
            for database in databases {
                let sequences = [
                    &mixed[..],
                    &mixed[1..41],
                    &mixed[1..40],
                    &mixed[6..30],
                    &[],
                    b"NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
                ];
                for sequence in sequences {
                    let expected: Vec<_> =
                        sequence.windows(k).map(|kmer| counter.get(kmer)).collect();
                    assert_eq!(database.counts_along(sequence).unwrap(), expected, "k={k}");
                }
            }
        }
    }
}

#[test]
fn counts_along_many_sequences_are_those_along_each() {
    // Enough k-mers for several threads, which take sequences apart.
    let genome = random_sequence(150_000, 41);
    let mut sequences: Vec<Vec<u8>> = Vec::new();
    let mut at = 0;
    for (index, length) in [0, 1, 30, 31, 32, 33, 150, 7_000, 64, 90_000, 5, 40_000]
        .into_iter()
        .cycle()
        .take(60)
        .enumerate()
    {
        let mut sequence = genome[at % 100_000..][..length.min(50_000)].to_vec();
        if index % 4 == 1 && sequence.len() > 40 {
            sequence[index % 40] = b'N';
        }
        if index % 6 == 2 {
            sequence.make_ascii_lowercase();
        }
        sequences.push(sequence);
        at += 997;
    }
    for k in [1, 21, 31, 32, 33, 64, 130] {
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let mut counter = Counter::new(k, strand).unwrap();
            counter.add_record(&genome).unwrap();
            counter.add_record(&genome[20_000..60_000]).unwrap();
            let mut bytes = Vec::new();
            counter.write_binary(&mut bytes).unwrap();
            let mut databases = vec![opened(&bytes).unwrap()];
            if k <= DiskCounter::MAX_K {
                let disk = DiskCounter::new(k, strand, 2, 1 << 30, &std::env::temp_dir()).unwrap();
                let mut input = disk.input();
                input.add_record(&genome).unwrap();
                input.add_record(&genome[20_000..60_000]).unwrap();
                input.finish().unwrap();
                let mut bytes = Vec::new();
                disk.finish().unwrap().write_binary(&mut bytes).unwrap();
                databases.push(opened(&bytes).unwrap());
            }
            for mut database in databases {
                for threads in [1, 3, 8] {
                    database = database.with_threads(threads);
                    let database = &database;
                    let many = database
                        .counts_along_many(sequences.iter().map(Vec::as_slice))
                        .unwrap();
                    assert_eq!(many.len(), sequences.len());
                    for (index, sequence) in sequences.iter().enumerate() {
                        let expected: Vec<_> =
                            sequence.windows(k).map(|kmer| counter.get(kmer)).collect();
                        let found = many.get(index).unwrap();
                        assert!(found == expected, "k={k}, threads={threads}, {index}");
                    }
                    assert!(
                        many.iter().eq(sequences
                            .iter()
                            .map(|sequence| { database.counts_along(sequence).unwrap() }))
                    );
                    let ends = many.ends();
                    assert_eq!(ends.last().copied(), Some(many.counts().len()));
                    let none = database.counts_along_many([]).unwrap();
                    assert!(none.is_empty() && none.counts().is_empty());
                    // As if the database were not in memory.
                    let mut along = Along::default();
                    let sequences: Vec<&[u8]> = sequences.iter().map(Vec::as_slice).collect();
                    database
                        .look_up_along(&sequences, threads, &mut along)
                        .unwrap();
                    let mut counts = vec![0; along.counts.len()];
                    match (database.header.keys(), database.header.binning) {
                        (Keys::Packed, Binning::Minimizer) => {
                            let (keys, bins) = (&along.keys[..], &along.bins[..]);
                            let wanted = AlongKeys::<true> {
                                database,
                                keys,
                                bins,
                            };
                            database.look_up_cold(&wanted, &mut counts).unwrap();
                        }
                        (Keys::Packed, Binning::Value) => {
                            let (keys, bins) = (&along.keys[..], &along.bins[..]);
                            let wanted = AlongKeys::<false> {
                                database,
                                keys,
                                bins,
                            };
                            database.look_up_cold(&wanted, &mut counts).unwrap();
                        }
                        _ => {
                            let wanted = LongSlices {
                                database,
                                sought: &along.sought,
                                extra: &along.extra,
                            };
                            database.look_up_cold(&wanted, &mut counts).unwrap();
                        }
                    }
                    assert!(counts == along.counts && counts == many.counts(), "k={k}");
                }
            }
        }
    }
}

#[test]
fn kmers_that_were_left_out_are_not_found() {
    let filter = CountFilter::between(2, 3);
    for k in [21, 31, 40, 200] {
        let counter = count(k, StrandMode::Canonical);
        let expect = |(kmer, count): (Vec<u8>, u64)| {
            let kept = filter.matches(count);
            (kmer, if kept { count } else { 0 })
        };
        let queries: Vec<_> = queries(&counter).into_iter().map(expect).collect();
        let mut bytes = Vec::new();
        let summary = counter.write_binary_filtered(filter, &mut bytes).unwrap();
        let database = opened(&bytes).unwrap();
        assert_eq!(database.summary(), &summary);
        assert_eq!(summary.filter, filter);
        check(&database, &queries);
        if k <= DiskCounter::MAX_K {
            let bytes = counted_in_bins(k, StrandMode::Canonical, 1 << 30, filter);
            check(&opened(&bytes).unwrap(), &queries);
        }
    }
}

#[test]
fn counts_of_any_size_are_found() {
    for k in [17, 45, 140] {
        let mut counter = count(k, StrandMode::Canonical);
        for count in [u64::MAX, u64::MAX - 1, u64::from(u32::MAX) + 2, 70_000] {
            counter.counts.set_counts(count);
            let mut bytes = Vec::new();
            counter.write_binary(&mut bytes).unwrap();
            let queries = queries(&counter);
            assert!(queries.iter().any(|(_, found)| *found == count));
            check(&opened(&bytes).unwrap(), &queries);
        }
    }
}

#[test]
fn empty_databases_have_no_kmers() {
    for k in [3, 31, 40, 200, usize::MAX] {
        let mut bytes = Vec::new();
        let counter = Counter::new(k, StrandMode::Canonical).unwrap();
        counter.write_binary(&mut bytes).unwrap();
        let database = opened(&bytes).unwrap();
        assert!(database.is_empty());
        database.verify().unwrap();
        let sequence = random_sequence(300, 3);
        assert!(database.counts_along(&sequence).unwrap().iter().all(|&count| count == 0));
        assert_eq!(database.get_packed(0).unwrap(), 0);
        if k <= 200 {
            assert!(!database.contains(&sequence[..k]).unwrap());
        }
    }
    let bytes = counted_in_bins(31, StrandMode::Canonical, 1 << 30, CountFilter::at_least(1_000));
    assert!(opened(&bytes).unwrap().is_empty());
}

#[test]
fn keys_with_too_many_bits_are_not_found() {
    let mut counter = Counter::new(5, StrandMode::Forward).unwrap();
    counter.add_record(b"AAAAA").unwrap();
    let mut bytes = Vec::new();
    counter.write_binary(&mut bytes).unwrap();
    let database = opened(&bytes).unwrap();
    assert_eq!(database.get_packed(0).unwrap(), 1);
    assert_eq!(database.get_packed(1 << 10).unwrap(), 0);
    assert_eq!(database.get_packed_many(&[1 << 63, 0, 1 << 10]).unwrap(), [0, 1, 0]);
    let mut bytes = Vec::new();
    Counter::new(40, StrandMode::Forward).unwrap().write_binary(&mut bytes).unwrap();
    assert_eq!(opened(&bytes).unwrap().get_packed(0).unwrap(), 0);
}

#[test]
fn damage_is_an_error_or_a_wrong_count_and_found_by_verifying() {
    let mut random = 91_u64;
    let mut next = || {
        random ^= random << 13;
        random ^= random >> 7;
        random ^= random << 17;
        random as usize
    };
    for k in [9, 31, 40, 130] {
        let counter = count(k, StrandMode::Canonical);
        let queries: Vec<_> = queries(&counter).into_iter().step_by(23).collect();
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        opened(&bytes).unwrap().verify().unwrap();
        for round in 0..400 {
            let mut damaged = bytes.clone();
            for _ in 0..1 + round % 3 {
                let at = next() % bytes.len();
                // Mostly what says where things are: near the end.
                let at = if next() % 2 == 0 { at } else { bytes.len() - 1 - at / 16 };
                damaged[at] = next() as u8;
            }
            let Ok(database) = opened(&damaged) else {
                continue;
            };
            assert_eq!(database.verify().is_ok(), damaged == bytes);
            let mut batch = Batch::new(&database);
            for (kmer, _) in &queries {
                batch.push(kmer);
                let _ = database.get(kmer);
            }
            let _ = batch.counts();
            let mut counts = vec![0; queries.len()];
            let _ = match database.header.keys() {
                Keys::Packed => {
                    let keys = PackedKeys { database: &database, keys: &batch.keys };
                    database.look_up_cold(&keys, &mut counts)
                }
                _ => database.look_up_cold(&batch.long, &mut counts),
            };
        }
        for end in (0..bytes.len()).step_by(97) {
            assert!(opened(&bytes[..end]).is_err());
        }
        assert!(opened(&[&bytes[..], b"\n"].concat()).is_err());
    }
}

#[test]
fn texts_are_looked_up_in_their_order() {
    for k in [5, 31, 40] {
        let counter = count(k, StrandMode::Canonical);
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        for threads in [1, 3] {
            let database = opened(&bytes).unwrap().with_threads(threads);
            let mut queries = queries(&counter);
            queries.retain(|(kmer, _)| kmer.len() == k);
            let (mut text, mut expected) = (Vec::new(), Vec::new());
            // More than is read at a time.
            let repeats = (2 << 20) / (queries.len() * (k + 2)) + 1;
            for (index, (kmer, count)) in queries.iter().cycle().take(repeats * queries.len()).enumerate() {
                text.extend_from_slice(kmer);
                text.extend_from_slice(match index % 50 {
                    0 => b"\t17\n",
                    1 => b"\r\n",
                    2 => b" \n\n\r\n \t\n",
                    _ => b"\n",
                });
                expected.extend_from_slice(kmer);
                writeln!(expected, "\t{count}").unwrap();
            }
            let mut written = Vec::new();
            let rows = database.write_counts(text.as_slice(), &mut written, 0).unwrap();
            assert_eq!(rows as usize, repeats * queries.len());
            assert!(written == expected, "k={k} threads={threads}");
            // The last line need not end.
            let mut written = Vec::new();
            let text = [&queries[0].0[..], b"\n", &queries[1].0].concat();
            assert_eq!(database.write_counts(text.as_slice(), &mut written, 0).unwrap(), 2);
            assert_eq!(written.iter().filter(|&&byte| byte == b'\n').count(), 2);
            assert_eq!(database.write_counts(&b""[..], Vec::new(), 0).unwrap(), 0);
            assert_eq!(database.write_counts(&b"\n \n"[..], Vec::new(), 0).unwrap(), 0);
        }
    }
}

#[test]
fn lines_that_are_not_kmers_are_named() {
    let mut counter = Counter::new(5, StrandMode::Canonical).unwrap();
    counter.add_record(b"ACGTACGT").unwrap();
    let mut bytes = Vec::new();
    counter.write_binary(&mut bytes).unwrap();
    let database = opened(&bytes).unwrap().with_threads(2);
    let lines = "ACGTA\n\n".repeat(400_000);
    for (wrong, line) in [("ACGT", 2), ("ACGTAC", 1), (" ACGTA", 3), ("AC GTA", 1)] {
        for before in ["", "\n\n\n", &lines] {
            let text = format!("{before}{}{wrong}\nACGTA\n", "ACGTA\n".repeat(line - 1));
            let error = database.write_counts(text.as_bytes(), Vec::new(), 0).unwrap_err();
            let line = before.matches('\n').count() + line;
            assert_eq!(error.to_string(), format!("line {line}: expected a k-mer of length 5"));
        }
    }
    struct Fails;
    impl io::Read for Fails {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::other("injected read failure"))
        }
    }
    impl Write for Fails {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Err(io::Error::other("injected write failure"))
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let error = database.write_counts(Fails, Vec::new(), 0).unwrap_err();
    assert!(error.to_string().contains("read failure"));
    let error = database.write_counts(lines.as_bytes(), Fails, 0).unwrap_err();
    assert!(error.to_string().contains("write failure"));
}

#[test]
fn a_database_can_be_read_and_dumped_as_well() {
    for k in [12, 40, 130] {
        let counter = count(k, StrandMode::Canonical);
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let database = opened(&bytes).unwrap();
        let expected: HashMap<_, _> = counter.counts().collect();
        // Two readers do not get in each other's way.
        let (mut first, mut second) = (database.reader().unwrap(), database.reader().unwrap());
        let mut found = HashMap::new();
        while let Some((kmer, count)) = first.next_entry().unwrap() {
            assert_eq!(second.next_entry().unwrap(), Some((kmer, count)));
            assert!(found.insert(kmer.to_vec(), count).is_none());
        }
        assert!(second.next_entry().unwrap().is_none());
        assert!(found == expected);
        let mut dumped = Vec::new();
        let dump = Dump::new(2).sorted(true);
        dump.write_file_tsv(database.file(), &mut dumped).unwrap();
        let mut sorted = Vec::new();
        counter.write_tsv_sorted(CountFilter::default(), &mut sorted).unwrap();
        assert!(dumped == sorted);
        database.verify().unwrap();
    }
}

#[test]
fn sorted_dumps_of_any_k_stay_within_memory() {
    for k in [40, 64, 100, 130, 256, 300] {
        let counter = count(k, StrandMode::Canonical);
        let mut bytes = Vec::new();
        counter.write_binary(&mut bytes).unwrap();
        let database = opened(&bytes).unwrap();
        let mut sorted = Vec::new();
        counter.write_tsv_sorted(CountFilter::default(), &mut sorted).unwrap();
        let filter = CountFilter::at_least(2);
        let mut filtered = Vec::new();
        let again = count(k, StrandMode::Canonical);
        again.write_tsv_sorted(filter, &mut filtered).unwrap();
        // All in memory, and with a limit below what they take, in a file; of
        // a file and of a stream.
        for memory in [1 << 30, 4096] {
            let dump = Dump::new(3).sorted(true).memory(memory);
            let mut dumped = Vec::new();
            dump.write_file_tsv(database.file(), &mut dumped).unwrap();
            assert!(dumped == sorted, "k={k} memory={memory}");
            let mut streamed = Vec::new();
            dump.write_tsv(bytes.as_slice(), &mut streamed).unwrap();
            assert!(streamed == sorted, "k={k} memory={memory}");
            let mut kept = Vec::new();
            dump.filter(filter).write_file_tsv(database.file(), &mut kept).unwrap();
            assert!(kept == filtered, "k={k} memory={memory}");
        }
    }
}

#[test]
fn a_database_is_shared_by_threads() {
    let counter = count(31, StrandMode::Canonical);
    let mut bytes = Vec::new();
    counter.write_binary(&mut bytes).unwrap();
    let database = opened(&bytes).unwrap();
    let expected: HashMap<_, _> = counter.counts().collect();
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                for (kmer, &count) in &expected {
                    assert_eq!(database.get(kmer).unwrap(), count);
                }
            });
        }
    });
}
