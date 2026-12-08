use std::collections::{BTreeMap, HashMap};

use super::*;
use crate::database::tests::{opened, random_sequence};
use crate::{Counter, DiskCounter, Histogram, StrandMode};

type Model = HashMap<Vec<u8>, u64>;

fn parsed(expression: &str) -> (Node, Vec<String>) {
    let operation = SetOperation::parse(expression).unwrap();
    (operation.root, operation.names)
}

use Node::{Apply, Input};

#[test]
fn expressions_are_read_with_precedence() {
    let (node, names) = parsed("a + b * c");
    assert_eq!(names, ["a", "b", "c"]);
    let product = Apply(Op::Intersect, Rule::Min, vec![Input(1), Input(2)]);
    assert_eq!(node, Apply(Op::Union, Rule::Sum, vec![Input(0), product]));

    let (node, names) = parsed(" ( reads1+reads_2 ) *ref - contamination ");
    assert_eq!(names, ["reads1", "reads_2", "ref", "contamination"]);
    let sum = Apply(Op::Union, Rule::Sum, vec![Input(0), Input(1)]);
    let product = Apply(Op::Intersect, Rule::Min, vec![sum, Input(2)]);
    assert_eq!(node, Apply(Op::Subtract, Rule::Left, vec![product, Input(3)]));

    // From left to right.
    let (node, _) = parsed("a - b ~ c + d");
    let first = Apply(Op::Subtract, Rule::Left, vec![Input(0), Input(1)]);
    let second = Apply(Op::SubtractCounts, Rule::Diff, vec![first, Input(2)]);
    assert_eq!(node, Apply(Op::Union, Rule::Sum, vec![second, Input(3)]));

    // A name may come back.
    let (node, names) = parsed("a * a");
    assert_eq!(names, ["a"]);
    assert_eq!(node, Apply(Op::Intersect, Rule::Min, vec![Input(0), Input(0)]));
}

#[test]
fn rules_are_read_and_alike_operators_flattened() {
    let (node, _) = parsed("a + b + (c + d)");
    let all = (0..4).map(Input).collect();
    assert_eq!(node, Apply(Op::Union, Rule::Sum, all));

    let (node, _) = parsed("a +[max] b + c");
    let first = Apply(Op::Union, Rule::Max, vec![Input(0), Input(1)]);
    assert_eq!(node, Apply(Op::Union, Rule::Sum, vec![first, Input(2)]));

    let (node, _) = parsed("a *[ left ] b *[left] c");
    let all = (0..3).map(Input).collect();
    assert_eq!(node, Apply(Op::Intersect, Rule::Left, all));

    // Not associative, so not flattened.
    let (node, _) = parsed("a *[diff] b *[diff] c");
    let first = Apply(Op::Intersect, Rule::Diff, vec![Input(0), Input(1)]);
    assert_eq!(node, Apply(Op::Intersect, Rule::Diff, vec![first, Input(2)]));
    let (node, _) = parsed("a - b - c");
    let first = Apply(Op::Subtract, Rule::Left, vec![Input(0), Input(1)]);
    assert_eq!(node, Apply(Op::Subtract, Rule::Left, vec![first, Input(2)]));

    for (text, rule) in [("sum", Rule::Sum), ("min", Rule::Min), ("right", Rule::Right)] {
        let (node, _) = parsed(&format!("a +[{text}] b"));
        assert_eq!(node, Apply(Op::Union, rule, vec![Input(0), Input(1)]));
    }
}

#[test]
fn bad_expressions_say_what_and_where() {
    for (expression, message) in [
        ("", "expected a name or '(' after the end at position 1"),
        ("a +", "expected a name or '(' after the end at position 4"),
        ("a + * b", "expected a name or '(' at position 5"),
        ("(a + b", "expected ')' at position 7"),
        ("a + b)", "unexpected ')' at position 6"),
        ("a b", "unexpected 'b' at position 3"),
        ("a +[diff] b", "'diff' is not a rule of '+', which takes sum, min, max, left, right"),
        ("a *[most] b", "'most' is not a rule of '*', which takes min, max, sum, left, right, diff"),
        ("a -[left] b", "'-' takes no rule at position 4"),
        ("a ~[diff] b", "'~' takes no rule at position 4"),
        ("a +[max b", "expected ']' at position 4"),
        ("1a", "expected a name or '(' at position 1"),
    ] {
        let error = SetOperation::parse(expression).err().unwrap();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        assert!(error.to_string().contains(message), "{expression}: {error}");
    }
}

/// Records with ascending values, some of them equal, from `seed`.
fn records(n: usize, size: usize, seed: u64) -> Records {
    let mut state = seed | 1;
    let mut next = move || {
        crate::random(&mut state)
    };
    let mut keys = BTreeMap::new();
    while keys.len() < n {
        // Few values, so that sides share many, and keys of one value.
        let value = next() % (3 * n as u64);
        let extra: Vec<u8> = (0..size).map(|_| (next() % 3) as u8).collect();
        let count = [1, 1, 1, 2, 5, 1 << 40][(next() % 6) as usize];
        keys.insert((value, extra), count);
    }
    let mut keys: Vec<_> = keys.into_iter().collect();
    // Keys of one value are in the order of their rest as a little-endian
    // number.
    keys.sort_by(|((x, a), _), ((y, b), _)| x.cmp(y).then(a.iter().rev().cmp(b.iter().rev())));
    let mut records = Records::default();
    for ((value, extra), count) in keys {
        records.append(&[value], &[count], &extra);
    }
    records
}

fn model_of(records: &Records, size: usize) -> BTreeMap<(u64, Vec<u8>), u64> {
    (0..records.len())
        .map(|i| {
            let extra = records.extra[i * size..][..size].to_vec();
            ((records.values[i], extra), records.counts[i])
        })
        .collect()
}

/// What an operator makes of two sides, one k-mer at a time.
fn expected<K: Ord + Clone>(
    op: Op,
    rule: Rule,
    a: &BTreeMap<K, u64>,
    b: &BTreeMap<K, u64>,
) -> BTreeMap<K, u64> {
    let mut out = BTreeMap::new();
    for (key, &x) in a {
        // (The rule of '~' is diff.)
        let count = match (op, b.get(key)) {
            (Op::Subtract, Some(_)) | (Op::Intersect, None) => None,
            (_, None) => Some(x),
            (_, Some(&y)) => rule.both(x, y),
        };
        if let Some(count) = count {
            out.insert(key.clone(), count);
        }
    }
    if op == Op::Union {
        for (key, &y) in b {
            out.entry(key.clone()).or_insert(y);
        }
    }
    out
}

fn every_step() -> Vec<(Op, Rule)> {
    let ops = [Op::Union, Op::Intersect, Op::Subtract, Op::SubtractCounts];
    let rules = |op: Op| op.rules().iter().map(move |&rule| (op, rule));
    ops.into_iter().flat_map(rules).collect()
}

#[test]
fn merges_agree_with_a_model() {
    for (na, nb) in [(0, 0), (0, 5), (5, 0), (1, 1), (100, 37), (1000, 1000), (3000, 10)] {
        for seed in [1, 2] {
            for (step, (op, rule)) in every_step().into_iter().enumerate() {
                let seeds = (seed + step as u64, seed * 1000 + step as u64);
                // Values alone, which are then all different.
                let (a, b) = (records(na, 0, seeds.0), records(nb, 0, seeds.1));
                let want = expected(op, rule, &model_of(&a, 0), &model_of(&b, 0));
                for keys in [Keys::Packed, Keys::Wide] {
                    let mut out = Records::default();
                    combine(op, rule, keys, 0, &a, &b, &mut out);
                    assert_eq!(model_of(&out, 0), want, "{op}[{}] {keys:?}", rule.name());
                    assert!(out.values.is_sorted());
                }
                // Keys with more to them, many of the same value.
                for (keys, size) in [(Keys::Wide, 1), (Keys::Wide, 3), (Keys::Whole, 2)] {
                    let (mut a, mut b) = (records(na, size, seeds.0), records(nb, size, seeds.1));
                    if keys == Keys::Whole {
                        for side in [&mut a, &mut b] {
                            let mut model: Vec<_> = model_of(side, size).into_iter().collect();
                            model.sort();
                            *side = Records::default();
                            for ((value, extra), count) in model {
                                side.append(&[value], &[count], &extra);
                            }
                        }
                    }
                    let want = expected(op, rule, &model_of(&a, size), &model_of(&b, size));
                    let mut out = Records::default();
                    combine(op, rule, keys, size, &a, &b, &mut out);
                    let made = model_of(&out, size);
                    assert_eq!(made, want, "{op}[{}] {keys:?} {size}", rule.name());
                    assert_eq!(out.len(), made.len());
                    for i in 1..out.len() {
                        assert!(compare(keys, size, &out, i - 1, &out, i).is_lt());
                    }
                }
            }
        }
    }
}

/// Reads of a sample: a part of a genome that all share, with errors of its
/// own, and repeats.
fn sample(seed: u64, length: usize) -> Vec<Vec<u8>> {
    let genome = random_sequence(length, 3);
    let start = (seed as usize * length / 7) % (length / 2);
    let mut reads = vec![
        genome[start..start + length / 2].to_vec(),
        genome[..length / 5].to_vec(),
        random_sequence(length / 10, seed),
        vec![b'A'; 200 + seed as usize],
    ];
    let mut error = genome[length / 3..length / 3 + 400].to_vec();
    error[200] = b"ACGT"[(seed % 4) as usize];
    reads.push(error);
    reads
}

/// The bytes of a database of the reads, by values or, with some memory, by
/// minimizers.
fn database_of(reads: &[Vec<u8>], k: usize, strand: StrandMode, memory: Option<u64>) -> Vec<u8> {
    let mut bytes = Vec::new();
    match memory {
        None => {
            let mut counter = Counter::new(k, strand).unwrap();
            reads.iter().for_each(|read| counter.add_record(read).unwrap());
            counter.write_binary(&mut bytes).unwrap();
        }
        Some(memory) => {
            let counter = DiskCounter::new(k, strand, 2, memory, &std::env::temp_dir()).unwrap();
            let mut input = counter.input();
            reads.iter().for_each(|read| input.add_record(read).unwrap());
            input.finish().unwrap();
            counter.finish().unwrap().write_binary(&mut bytes).unwrap();
        }
    }
    bytes
}

fn contents(database: &Database) -> Model {
    let mut reader = database.reader().unwrap();
    let mut model = Model::new();
    while let Some((kmer, count)) = reader.next_entry().unwrap() {
        assert!(model.insert(kmer.to_vec(), count).is_none());
    }
    model
}

/// What a node makes of the models of the inputs.
fn evaluate(node: &Node, inputs: &[impl std::borrow::Borrow<Model>]) -> Model {
    let (op, rule, operands) = match node {
        Node::Input(index) => return inputs[*index].borrow().clone(),
        Node::Apply(op, rule, operands) => (*op, *rule, operands),
    };
    let ordered = |model: Model| model.into_iter().collect::<BTreeMap<_, _>>();
    let mut made = ordered(evaluate(&operands[0], inputs));
    for operand in &operands[1..] {
        made = expected(op, rule, &made, &ordered(evaluate(operand, inputs)));
    }
    made.into_iter().collect()
}

const EXPRESSIONS: [&str; 15] = [
    "a + b",
    "a * b",
    "a - b",
    "a ~ b",
    "a +[max] b",
    "a +[min] b",
    "a +[right] b",
    "a *[diff] b",
    "a *[sum] b",
    "a *[right] b",
    "(a + b) * c - a",
    "a + b + c",
    "a * b * c",
    "b ~ a ~ c",
    "c - (a +[left] b) + a * a",
];

/// Databases with these bytes, 'a' and so on, and what each holds.
fn inputs(databases: &[Vec<u8>]) -> Vec<(Database, Model)> {
    let opened = databases.iter().map(|bytes| opened(bytes).unwrap());
    let modelled = opened.map(|database| {
        let model = contents(&database);
        (database, model)
    });
    modelled.collect()
}

/// An expression on those databases, with the bytes and the summary of the
/// database that it writes.
fn written<'a>(
    expression: &str,
    inputs: &'a [(Database, Model)],
    threads: usize,
) -> (SetOperation<'a>, Vec<u8>, Summary) {
    let mut operation = SetOperation::parse(expression).unwrap().threads(threads);
    for name in operation.names().to_vec() {
        let (database, _) = &inputs[(name.as_bytes()[0] - b'a') as usize];
        operation = operation.input(&name, database).unwrap();
    }
    let mut bytes = Vec::new();
    let summary = operation.write_binary(&mut bytes).unwrap();
    (operation, bytes, summary)
}

/// The result of an expression on those databases, which is checked: what it
/// holds, that it is valid, and that its k-mers are found.
fn check(expression: &str, inputs: &[(Database, Model)], threads: usize) -> Vec<u8> {
    let (operation, bytes, summary) = written(expression, inputs, threads);
    let models = operation.names().iter();
    let models: Vec<&Model> =
        models.map(|name| &inputs[(name.as_bytes()[0] - b'a') as usize].1).collect();
    let want = evaluate(&operation.root, &models);
    let result = opened(&bytes).unwrap();
    result.verify().unwrap();
    let made = contents(&result);
    let shown = format!("{expression}, k = {}", result.k());
    assert!(made == want, "{shown}: {} k-mers, not {}", made.len(), want.len());
    assert_eq!(summary.entries, want.len() as u64, "{shown}");
    assert_eq!(summary, operation.summary().unwrap());
    assert_eq!(result.summary(), &summary);
    let histogram = Histogram::from_rows({
        let mut rows = BTreeMap::new();
        want.values().for_each(|&count| *rows.entry(count).or_insert(0) += 1);
        rows
    });
    assert_eq!(summary.histogram, histogram, "{shown}");
    let kmers: Vec<&Vec<u8>> = want.keys().collect();
    let counts = result.get_many(kmers.iter().map(|kmer| kmer.as_slice())).unwrap();
    assert!(counts.iter().zip(&kmers).all(|(&count, kmer)| count == want[*kmer]));
    bytes
}

#[test]
fn results_agree_with_a_model_for_every_k() {
    for k in [1, 3, 12, 21, 31, 32, 33, 40, 63, 64, 65, 100, 128, 129, 150] {
        for strand in [StrandMode::Canonical, StrandMode::Forward] {
            let samples: Vec<Vec<Vec<u8>>> = (0..3).map(|seed| sample(seed, 6_000)).collect();
            let by_values: Vec<Vec<u8>> =
                samples.iter().map(|reads| database_of(reads, k, strand, None)).collect();
            let values = inputs(&by_values);
            for expression in EXPRESSIONS {
                let bytes = check(expression, &values, 3);
                assert_eq!(bytes, written(expression, &values, 1).1, "{expression}");
            }
            // By minimizers, of which some bins were counted in passes, and
            // the two kinds together.
            let by_minimizers: Vec<Vec<u8>> = samples
                .iter()
                .zip([1 << 30, 4096, 64 << 10])
                .map(|(reads, memory)| database_of(reads, k, strand, Some(memory)))
                .collect();
            if k >= 12 {
                let database = opened(&by_minimizers[1]).unwrap();
                let bins = 0..database.header().bins;
                assert!(bins.map(|bin| database.passes(bin)).max() > Some(1));
            }
            let mixed = inputs(&[
                by_minimizers[0].clone(),
                by_values[1].clone(),
                by_minimizers[2].clone(),
            ]);
            let minimizers = inputs(&by_minimizers);
            for expression in EXPRESSIONS {
                check(expression, &minimizers, 2);
                check(expression, &mixed, 2);
            }
        }
    }
}

#[test]
fn inputs_with_more_bins_and_fewer_are_merged() {
    for k in [25, 31, 45] {
        // Enough k-mers for some bins by values, and a few for one.
        let large = database_of(&sample(1, 120_000), k, StrandMode::Canonical, None);
        let small = database_of(&sample(2, 6_000), k, StrandMode::Canonical, None);
        assert!(opened(&large).unwrap().header().bins > 4);
        assert_eq!(opened(&small).unwrap().header().bins, 1);
        let third = database_of(&sample(3, 60_000), k, StrandMode::Canonical, Some(1 << 30));
        let databases = inputs(&[large, small, third]);
        for expression in ["a + b", "b * a", "a - b", "b ~ a", "(a + c) * b", "c + a"] {
            check(expression, &databases, 4);
        }
    }
}

#[test]
fn inputs_are_limited_and_counts_capped() {
    for k in [5, 21, 45, 150] {
        let samples: Vec<Vec<Vec<u8>>> = (0..3).map(|seed| sample(seed, 6_000)).collect();
        let memories = [None, Some(1 << 30), Some(4096)];
        let databases: Vec<Database> = samples
            .iter()
            .zip(memories)
            .map(|(reads, memory)| database_of(reads, k, StrandMode::Canonical, memory))
            .map(|bytes| opened(&bytes).unwrap())
            .collect();
        let limits = [
            [CountFilter::at_least(2), CountFilter::default(), CountFilter::between(1, 1)],
            [CountFilter::default(), CountFilter::between(2, 3), CountFilter::at_least(3)],
        ];
        for expression in ["a + b", "a * b", "a - b", "a ~ c", "(a + b) * c", "b + a +[max] c"] {
            for taken in &limits {
                for cap in [None, Some(1), Some(2), Some(1000)] {
                    let operation = SetOperation::parse(expression).unwrap();
                    let mut operation = operation.threads(3).cap(cap);
                    let names = operation.names().to_vec();
                    let index = |name: &String| (name.as_bytes()[0] - b'a') as usize;
                    for name in &names {
                        operation = operation.input(name, &databases[index(name)]).unwrap();
                        operation = operation.input_filter(name, taken[index(name)]).unwrap();
                    }
                    let filter = CountFilter::between(2, 1000);
                    let operation = operation.filter(filter);
                    let mut bytes = Vec::new();
                    let summary = operation.write_binary(&mut bytes).unwrap();
                    // The model: inputs limited, the result capped and filtered.
                    let models: Vec<Model> = names
                        .iter()
                        .map(|name| {
                            let mut model = contents(&databases[index(name)]);
                            model.retain(|_, &mut count| taken[index(name)].matches(count));
                            model
                        })
                        .collect();
                    let mut all = evaluate(&operation.root, &models);
                    let capped = |count: u64| cap.map_or(count, |most| count.min(most));
                    all.values_mut().for_each(|count| *count = capped(*count));
                    let mut want = all.clone();
                    want.retain(|_, &mut count| filter.matches(count));
                    let shown = format!("{expression}, k = {k}, {taken:?}, cap {cap:?}");
                    let result = opened(&bytes).unwrap();
                    result.verify().unwrap();
                    assert!(contents(&result) == want, "{shown}");
                    let mut rows = BTreeMap::new();
                    all.values().for_each(|&count| *rows.entry(count).or_insert(0) += 1);
                    assert_eq!(summary.histogram, Histogram::from_rows(rows), "{shown}");
                    assert_eq!(summary.entries, want.len() as u64, "{shown}");
                    assert_eq!(result.summary(), &summary);
                    assert_eq!(summary, operation.summary().unwrap());
                }
            }
        }
    }
    let database = opened(&database_of(&sample(0, 600), 5, StrandMode::Canonical, None)).unwrap();
    let operation = SetOperation::parse("a").unwrap().input("a", &database).unwrap();
    let error = operation.input_filter("b", CountFilter::at_least(2)).err().unwrap();
    assert!(error.to_string().contains("no 'b'"));
}

#[test]
fn only_counts_of_the_filter_are_written() {
    let k = 21;
    let databases: Vec<Vec<u8>> = (0..2)
        .map(|seed| database_of(&sample(seed, 6_000), k, StrandMode::Canonical, Some(1 << 30)))
        .collect();
    let (a, b) = (opened(&databases[0]).unwrap(), opened(&databases[1]).unwrap());
    let operation = SetOperation::parse("a + b").unwrap();
    let operation = operation.input("a", &a).unwrap().input("b", &b).unwrap();
    let all = operation.summary().unwrap();
    let filter = CountFilter::between(2, 3);
    let mut bytes = Vec::new();
    let summary = operation.filter(filter).write_binary(&mut bytes).unwrap();
    assert_eq!(summary.histogram, all.histogram);
    assert_eq!(summary.filter, filter);
    let result = opened(&bytes).unwrap();
    let made = contents(&result);
    assert!(!made.is_empty());
    assert!(made.values().all(|&count| (2..=3).contains(&count)));
    assert_eq!(made.len() as u64, all.histogram.filtered(filter).distinct());
    assert_eq!(result.summary(), &summary);
}

#[test]
fn inputs_must_be_named_and_alike() {
    let canonical = database_of(&sample(1, 3_000), 21, StrandMode::Canonical, None);
    let forward = database_of(&sample(1, 3_000), 21, StrandMode::Forward, None);
    let shorter = database_of(&sample(1, 3_000), 20, StrandMode::Canonical, None);
    let (a, b, c) = (
        opened(&canonical).unwrap(),
        opened(&forward).unwrap(),
        opened(&shorter).unwrap(),
    );
    let error = |result: io::Result<Summary>| result.err().unwrap().to_string();
    let operation = SetOperation::parse("a + b").unwrap().input("a", &a).unwrap();
    assert_eq!(error(operation.summary()), "no database for 'b'");
    let operation = operation.input("b", &b).unwrap();
    assert_eq!(
        error(operation.summary()),
        "'a' has canonical k-mers, but 'b' k-mers of one strand"
    );
    let operation = SetOperation::parse("a * c").unwrap().input("a", &a).unwrap();
    let operation = operation.input("c", &c).unwrap();
    assert_eq!(error(operation.summary()), "'a' has k = 21, but 'c' k = 20");
    let unknown = SetOperation::parse("a").unwrap().input("b", &a).err().unwrap();
    assert_eq!(unknown.to_string(), "the expression has no 'b'");
    // One input alone is copied.
    let copied = check("a", &inputs(&[canonical]), 2);
    assert_eq!(contents(&opened(&copied).unwrap()), contents(&a));
}

#[test]
fn damaged_inputs_are_found() {
    let bytes = database_of(&sample(1, 20_000), 21, StrandMode::Canonical, Some(1 << 30));
    let database = opened(&bytes).unwrap();
    let (at, length) = (1..database.header().bins)
        .filter_map(|bin| database.group(bin, 0))
        .map(|group| database.section(group.first_section))
        .find(|&(_, length)| length > 64)
        .unwrap();
    // A byte of a section: its checksum, or a block, is found wrong.
    for offset in [0, 8, length as u64 / 2, length as u64 - 1] {
        let mut damaged = bytes.clone();
        damaged[(at + offset) as usize] ^= 0x10;
        let database = opened(&damaged).unwrap();
        let operation = SetOperation::parse("a + a").unwrap().input("a", &database).unwrap();
        let error = operation.write_binary(io::sink()).err().unwrap();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData, "{offset}: {error}");
    }
}
