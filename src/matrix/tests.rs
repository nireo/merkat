use std::collections::BTreeMap;
use std::io::Cursor;

use super::*;
use crate::testing::{
    Table, TempDir, contents, counted, database_of, gzip, opened, random, random_sequence, written,
};
use crate::StrandMode;

/// What a matrix holds: the cells of each k-mer.
type Rows = BTreeMap<Vec<u8>, Vec<u64>>;

/// Reads of a sample: much of a genome that all share, a part of its own,
/// errors of its own, and repeats.
fn sample(seed: u64, length: usize) -> Vec<Vec<u8>> {
    let genome = random_sequence(length, 7);
    let start = (seed as usize * length / 5) % (length / 2);
    let mut reads = vec![
        genome[start..start + length / 2].to_vec(),
        genome[..length / 4].to_vec(),
        genome[..length / 8].to_vec(),
        random_sequence(length / 10, seed + 100),
        vec![b'C'; 100 + seed as usize],
    ];
    let mut error = genome[length / 3..length / 3 + 300].to_vec();
    error[150] = b"ACGT"[(seed % 4) as usize];
    reads.push(error);
    reads
}

/// The rows of a matrix of these samples, one k-mer at a time.
fn expected(samples: &[Table], matrix: &Matrix<'_>) -> (Rows, u64) {
    let mut all: BTreeMap<Vec<u8>, Vec<u64>> = BTreeMap::new();
    for (index, sample) in samples.iter().enumerate() {
        for (kmer, &count) in sample {
            all.entry(kmer.clone()).or_insert_with(|| vec![0; samples.len()])[index] = count;
        }
    }
    let kmers = all.len() as u64;
    let mut rows = Rows::new();
    for (kmer, mut cells) in all {
        for cell in &mut cells {
            if *cell < matrix.choices.limits.min_count {
                *cell = 0;
            } else if matrix.choices.presence {
                *cell = 1;
            }
        }
        let have = cells.iter().filter(|&&cell| cell > 0).count();
        if matrix.choices.limits.keep(have) {
            rows.insert(kmer, cells);
        }
    }
    (rows, kmers)
}

fn read_tsv(bytes: &[u8], names: &[String]) -> Rows {
    let text = std::str::from_utf8(bytes).unwrap();
    let mut lines = text.lines();
    let header = format!("kmer\t{}", names.join("\t"));
    assert_eq!(lines.next(), Some(header.as_str()));
    let mut rows = Rows::new();
    for line in lines {
        let mut fields = line.split('\t');
        let kmer = fields.next().unwrap().as_bytes().to_vec();
        let cells: Vec<u64> = fields.map(|field| field.parse().unwrap()).collect();
        assert_eq!(cells.len(), names.len());
        assert!(rows.insert(kmer, cells).is_none(), "a k-mer has two rows");
    }
    rows
}

fn read_rows(bytes: &[u8], layout: MatrixLayout) -> Rows {
    assert_eq!(bytes.len() % layout.row_bytes(), 0);
    let mut rows = Rows::new();
    for row in bytes.chunks_exact(layout.row_bytes()) {
        let (kmer, cells) = row.split_at(layout.kmer_bytes);
        let kmer = match layout.packed {
            true => crate::decode_packed(u64::from_le_bytes(kmer.try_into().unwrap()), layout.k),
            false => kmer.to_vec(),
        };
        let cells: Vec<u64> = match layout.count_bytes {
            0 => (0..layout.samples)
                .map(|sample| u64::from(cells[sample / 8] >> (7 - sample % 8) & 1))
                .collect(),
            bytes => cells
                .chunks_exact(bytes)
                .map(|cell| {
                    let mut word = [0; 8];
                    word[..bytes].copy_from_slice(cell);
                    u64::from_le_bytes(word)
                })
                .collect(),
        };
        assert!(rows.insert(kmer, cells).is_none(), "a k-mer has two rows");
    }
    rows
}

/// The rows of a `.npy` file, whose header is checked.
fn read_npy(bytes: &[u8], layout: MatrixLayout, rows: u64) -> Rows {
    assert_eq!(&bytes[..8], b"\x93NUMPY\x01\x00");
    let length = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    assert_eq!((10 + length) % 64, 0);
    let header = std::str::from_utf8(&bytes[10..10 + length]).unwrap();
    assert!(header.ends_with('\n'));
    let descr = layout.numpy_descr();
    let want = format!("{{'descr': {descr}, 'fortran_order': False, 'shape': ({rows},)");
    assert!(header.starts_with(&want), "{header}");
    read_rows(&bytes[10 + length..], layout)
}

#[test]
fn matrices_agree_with_a_model() {
    // Bins by values and by minimizers together, and by minimizers alone.
    let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
    for (k, strand, all_by_minimizer) in [
        (5, canonical, false),
        (32, forward, false),
        (33, canonical, true),
        (65, forward, false),
        (129, canonical, false),
        (200, canonical, true),
    ] {
        let reads: Vec<_> = (0..4).map(|seed| sample(seed, 4000)).collect();
        let databases: Vec<Database> = (reads.iter().enumerate())
            .map(|(index, reads)| {
                let memory = (index % 2 == 1 || all_by_minimizer).then_some(64 << 20);
                opened(&database_of(reads, k, strand, memory)).unwrap()
            })
            .collect();
        let models: Vec<_> = databases.iter().map(contents).collect();
        let names: Vec<String> = (0..databases.len()).map(|index| format!("s{index}")).collect();
        let mut matrix = Matrix::new();
        for (name, database) in names.iter().zip(&databases) {
            matrix = matrix.sample(name, database).unwrap();
        }
        for (min_count, min_samples, max_samples, presence, packed) in [
            (1, 1, usize::MAX, false, false),
            (2, 1, usize::MAX, false, true),
            (1, 2, 3, false, false),
            (1, 4, 4, true, true),
            (3, 1, 1, true, false),
        ] {
            let matrix = matrix
                .clone()
                .min_count(min_count)
                .min_samples(min_samples)
                .max_samples(max_samples)
                .presence(presence)
                .packed(packed);
            let (want, kmers) = expected(&models, &matrix);
            let case = format!(
                "k={k} {strand:?} {all_by_minimizer} {min_count} {min_samples} {max_samples} {presence}"
            );
            let mut tsv = Vec::new();
            let summary = matrix.clone().threads(3).write_tsv(&mut tsv).unwrap();
            assert_eq!(summary.rows, want.len() as u64, "{case}");
            assert_eq!(summary.kmers, kmers, "{case}");
            assert!(read_tsv(&tsv, &names) == want, "{case}");
            // The same, in the same order, on any number of threads.
            let alone = written(|out| matrix.clone().threads(1).write_tsv(out));
            assert!(alone == tsv, "{case}");

            let layout = matrix.layout().unwrap();
            assert_eq!(layout.samples, 4);
            assert_eq!(layout.count_bytes == 0, presence);
            assert_eq!(layout.packed, packed && k <= 32);
            assert_eq!(layout.kmer_bytes, if layout.packed { 8 } else { k });
            let mut rows = Vec::new();
            assert_eq!(matrix.write_rows(&mut rows).unwrap(), summary);
            assert!(read_rows(&rows, layout) == want, "{case}");
            let mut npy = Cursor::new(b"before".to_vec());
            npy.set_position(6);
            assert_eq!(matrix.write_npy(&mut npy).unwrap(), summary);
            assert_eq!(npy.position(), npy.get_ref().len() as u64);
            let npy = npy.into_inner();
            assert_eq!(&npy[..6], b"before");
            assert!(read_npy(&npy[6..], layout, summary.rows) == want, "{case}");
        }
    }
}

#[test]
fn counts_take_as_few_bytes_as_hold_the_largest() {
    for (copies, bytes) in [(1_u64, 1), (255, 1), (256, 2), (70_000, 4)] {
        let mut counter = counted([b"ACGTACGTAC"], 5, StrandMode::Forward);
        for _ in 0..copies {
            counter.add_record(b"TTTTT").unwrap();
        }
        let database = opened(&written(|out| counter.write_binary(out))).unwrap();
        let matrix = Matrix::new().sample("a", &database).unwrap();
        let layout = matrix.layout().unwrap();
        assert_eq!(layout.count_bytes, bytes, "{copies}");
        let rows = written(|out| matrix.write_rows(out));
        let rows = read_rows(&rows, layout);
        assert_eq!(rows[b"TTTTT".as_slice()], [copies]);
        assert_eq!(rows[b"ACGTA".as_slice()], [2]);
    }
}

#[test]
fn keys_that_share_values_are_rows_of_their_own() {
    // Few values, so that records of different keys share them, and the
    // values lose bits to the indices.
    let mut state = 9_u64;
    let mut next = move || {
        random(&mut state)
    };
    let cases = [(Keys::Packed, 0), (Keys::Wide, 2), (Keys::Whole, 3)];
    // More samples than there are lanes for, too.
    for (samples, (keys, size)) in [5, LANES + 6].into_iter().flat_map(|n| cases.map(|case| (n, case))) {
        let mut inputs = Vec::new();
        let mut want: BTreeMap<(u64, Vec<u8>), Vec<u64>> = BTreeMap::new();
        for sample in 0..samples {
            let mut model = BTreeMap::new();
            for _ in 0..300 {
                // Values that differ in their lowest bits alone, which the
                // indices take.
                let value = ((next() % 40) << 58) | (next() % 3);
                let extra: Vec<u8> = (0..size).map(|_| (next() % 2) as u8).collect();
                model.insert((value, extra), 1 + next() % 4);
            }
            let mut ordered: Vec<_> = model.into_iter().collect();
            ordered.sort_by(|((x, a), _), ((y, b), _)| {
                let rest = match keys {
                    Keys::Wide => a.iter().rev().cmp(b.iter().rev()),
                    _ => a.cmp(b),
                };
                x.cmp(y).then(rest)
            });
            let mut records = Records::default();
            for ((value, extra), count) in ordered {
                records.append(&[value], &[count], &extra);
                want.entry((value, extra)).or_insert_with(|| vec![0; samples])[sample] = count;
            }
            inputs.push(records);
        }
        let ways = if samples <= LANES { &[Way::Lanes, Way::Buckets][..] } else { &[Way::Buckets] };
        for (&way, min_count, (least, most)) in iproduct(ways, [1, 3], [(1, usize::MAX), (2, 3)]) {
            let limits = Limits {
                min_count,
                least,
                most,
            };
            let mut merge = Merge::default();
            let mut made = BTreeMap::new();
            let kmers = merge
                .rows_by(way, &inputs, 0, 64, keys, size, limits, |value, extra, cells| {
                    assert!(made.insert((value, extra.to_vec()), cells.to_vec()).is_none());
                    Ok(())
                })
                .unwrap();
            let case = format!("{samples} samples, {keys:?}, {way:?}, {min_count}, {least}..={most}");
            assert_eq!(kmers, want.len() as u64, "{case}");
            let mut want = want.clone();
            want.values_mut().flatten().for_each(|cell| {
                if *cell < min_count {
                    *cell = 0;
                }
            });
            want.retain(|_, cells| (least..=most).contains(&cells.iter().filter(|&&cell| cell > 0).count()));
            assert_eq!(made, want, "{case}");
        }
    }
}

/// Every triple of one of each.
fn iproduct<A: Copy, B: Copy, C: Copy>(
    a: impl IntoIterator<Item = A>,
    b: impl IntoIterator<Item = B> + Clone,
    c: impl IntoIterator<Item = C> + Clone,
) -> Vec<(A, B, C)> {
    let mut all = Vec::new();
    for a in a {
        for b in b.clone() {
            for c in c.clone() {
                all.push((a, b, c));
            }
        }
    }
    all
}

#[test]
fn samples_must_be_alike_and_named_plainly() {
    let reads = sample(1, 2000);
    let a = opened(&database_of(&reads, 21, StrandMode::Canonical, None)).unwrap();
    let b = opened(&database_of(&reads, 23, StrandMode::Canonical, None)).unwrap();
    let c = opened(&database_of(&reads, 21, StrandMode::Forward, None)).unwrap();
    let error = Matrix::new().sample("a", &a).unwrap().sample("b", &b).unwrap();
    let error = error.write_tsv(io::sink()).unwrap_err();
    assert_eq!(error.to_string(), "'a' has k = 21, but 'b' k = 23");
    let error = Matrix::new().sample("a", &a).unwrap().sample("c", &c).unwrap();
    let error = error.write_tsv(io::sink()).unwrap_err();
    assert!(error.to_string().contains("canonical"), "{error}");
    assert!(Matrix::new().sample("a\tb", &a).is_err());
    let error = Matrix::new().sample("a", &a).unwrap().sample("a", &a).unwrap_err();
    assert_eq!(error.to_string(), "two samples are named 'a'");
    assert!(Matrix::new().write_tsv(io::sink()).is_err());
}

/// The samples' matrix, counted within `memory` bytes: their records are
/// submitted in turns, from several threads.
fn counted_matrix(samples: &[Vec<Vec<u8>>], k: usize, strand: StrandMode, memory: u64) -> MatrixCounts {
    let mut counter = MatrixCounter::new(k, strand, 3, memory, &std::env::temp_dir()).unwrap();
    for index in 0..samples.len() {
        assert_eq!(counter.sample(format!("s{index}")).unwrap(), index);
    }
    std::thread::scope(|scope| {
        for thread in 0..2 {
            let counter = &counter;
            scope.spawn(move || {
                // Half of the reads of each sample, a few at a time.
                for part in 0..3 {
                    for (index, reads) in samples.iter().enumerate() {
                        let mut input = counter.input(index).unwrap();
                        for read in reads.iter().skip(thread + 2 * part).step_by(6) {
                            input.add_record(read).unwrap();
                        }
                        input.finish().unwrap();
                    }
                }
            });
        }
    });
    counter.finish().unwrap()
}

#[test]
fn matrices_of_sequences_are_those_of_their_databases() {
    let (forward, canonical) = (StrandMode::Forward, StrandMode::Canonical);
    for (k, strand, samples) in [
        (1, canonical, 3),
        (5, forward, 4),
        (12, canonical, 4),
        (21, canonical, 70),
        (31, canonical, 5),
        (32, forward, 4),
        (32, canonical, 4),
        (33, canonical, 4),
        (47, forward, 4),
        (64, canonical, 4),
        (65, canonical, 4),
        (96, forward, 3),
        (128, canonical, 4),
        (129, canonical, 4),
        (170, forward, 3),
        (200, canonical, 4),
        (256, canonical, 3),
    ] {
        let reads: Vec<_> = (0..samples).map(|seed| sample(seed, 4000)).collect();
        let databases: Vec<Database> = (reads.iter())
            .map(|reads| opened(&database_of(reads, k, strand, Some(64 << 20))).unwrap())
            .collect();
        let mut of_databases = Matrix::new();
        for (index, database) in databases.iter().enumerate() {
            of_databases = of_databases.sample(format!("s{index}"), database).unwrap();
        }
        // The second limit makes each bin take several passes, and nearly
        // all records go to the file.
        for memory in [1 << 30, 100 << 10] {
            for (min_count, min_samples, max_samples) in [(1, 1, usize::MAX), (2, 1, 2), (1, 3, usize::MAX)] {
                let case = format!("k={k} {strand:?} {memory} {min_count} {min_samples} {max_samples}");
                let of_databases =
                    (of_databases.clone().min_count(min_count).min_samples(min_samples)).max_samples(max_samples);
                let counted = || {
                    (counted_matrix(&reads, k, strand, memory).min_count(min_count).min_samples(min_samples))
                        .max_samples(max_samples)
                };
                let mut want = Vec::new();
                let summary = of_databases.write_tsv(&mut want).unwrap();
                let mut tsv = Vec::new();
                let counts = counted();
                assert!(memory == 1 << 30 || counts.temporary_bytes() > 0, "{case}");
                assert_eq!(counts.ordered(true).write_tsv(&mut tsv).unwrap(), summary, "{case}");
                if memory == 1 << 30 {
                    // In the same order, too.
                    assert!(tsv == want, "{case}");
                }
                let names = of_databases.names();
                assert!(read_tsv(&tsv, names) == read_tsv(&want, names), "{case}");
                if samples > 10 {
                    continue;
                }
                // In binary, in any order.
                for (presence, packed) in [(false, true), (true, false)] {
                    let of_databases = of_databases.clone().presence(presence).packed(packed);
                    let want = written(|out| of_databases.write_rows(out));
                    let want = read_rows(&want, of_databases.layout().unwrap());
                    let counts = counted().presence(presence).packed(packed).threads(2);
                    let layout = counts.layout();
                    assert_eq!(layout.count_bytes, if presence { 0 } else { 4 });
                    let mut npy = Cursor::new(Vec::new());
                    assert_eq!(counts.write_npy(&mut npy).unwrap(), summary, "{case}");
                    assert!(read_npy(npy.get_ref(), layout, summary.rows) == want, "{case}");
                }
            }
        }
    }
}

#[test]
fn counts_of_sequences_are_capped_at_what_their_bytes_hold() {
    let samples = [vec![b"ACGTACGTAC".to_vec(); 300], vec![b"TTTTTTT".to_vec(); 100]];
    for (bytes, most) in [(1, 255), (2, 600), (4, 600), (8, 600)] {
        let counts = counted_matrix(&samples, 5, StrandMode::Forward, 1 << 30);
        let counts = counts.count_bytes(bytes).unwrap();
        let layout = counts.layout();
        assert_eq!(layout.count_bytes, bytes);
        let rows = read_rows(&written(|out| counts.write_rows(out)), layout);
        assert_eq!(rows[b"ACGTA".as_slice()], [most, 0], "{bytes}");
        assert_eq!(rows[b"TTTTT".as_slice()], [0, most.min(300)], "{bytes}");
    }
    let counts = counted_matrix(&samples, 5, StrandMode::Forward, 1 << 30);
    assert!(counts.count_bytes(3).is_err());
}

#[test]
fn samples_of_files_have_the_columns_they_were_given() {
    let temp = TempDir::new();
    let fasta = |reads: &[Vec<u8>]| reads.iter().fold(Vec::new(), |all, read| [&all[..], b">r\n", read, b"\n"].concat());
    let reads: Vec<_> = (0..4).map(|seed| sample(seed, 40_000)).collect();
    let mut files = Vec::new();
    for (index, reads) in reads.iter().enumerate() {
        // Two files of each, of which some are compressed.
        let (first, second) = (fasta(&reads[..1]), fasta(&reads[1..]));
        let first = if index % 2 == 0 { first } else { gzip(&first, 6) };
        files.push((index, temp.file(&format!("{index}a"), &first)));
        files.insert(0, (index, temp.file(&format!("{index}b"), &second)));
    }
    let want = written(|out| counted_matrix(&reads, 31, StrandMode::Canonical, 1 << 30).ordered(true).write_tsv(out));
    for readers in [1, 3] {
        let mut counter =
            MatrixCounter::new(31, StrandMode::Canonical, 3, 1 << 30, &std::env::temp_dir()).unwrap();
        for index in 0..reads.len() {
            counter.sample(format!("s{index}")).unwrap();
        }
        assert!(counter.sample("s1").is_err() && counter.input(4).is_err());
        assert!(counter.add_files(&[(4, &files[0].1)], 1).is_err());
        let stats = counter.add_files(&files, readers).unwrap();
        assert_eq!(stats.records, reads.iter().map(|reads| reads.len() as u64).sum::<u64>());
        assert!(written(|out| counter.finish().unwrap().ordered(true).write_tsv(out)) == want, "{readers}");
    }
    let empty = MatrixCounter::new(31, StrandMode::Canonical, 1, 1 << 30, &std::env::temp_dir()).unwrap();
    assert!(empty.finish().is_err());
}
