//! Set operations on databases: unions, intersections and differences of any
//! number of them, in one pass, without loading them. [`SetOperation`] says
//! what an expression of them is.
//!
//! A database has its k-mers in bins, and within a bin in the order of their
//! values (hashes; see `crate::database`). So the k-mers of a bin of the
//! result are those of the same bins of the inputs, merged. Bins are made on
//! several threads, each a range of values at a time, of some 64 thousand
//! k-mers, so that memory does not grow with the databases. Only the blocks
//! that a range needs are read, and decoded, and what is made goes to the
//! encoder at once.
//!
//! Inputs whose bins are by minimizer have bins alike, and the result has them
//! too. Bins by values are ranges of values, so the bins of one input that
//! cover a range follow one after the other, and those of an input with fewer
//! bins are read a part at a time. Where an input by minimizer meets one by
//! values, the result is by values, in bins large enough that every bin of the
//! first has a few blocks of each. What the bins of such an input have in a
//! range, and those of a bin counted in several passes, are sorted together:
//! they are of k <= 32, whose values are their keys.

use std::cmp::Ordering;
use std::fmt;
use std::hint::select_unpredictable;
use std::io::{self, Write};
use std::sync::Mutex;

use crate::block::{Block, SLACK, TARGET_RECORDS, mask};
use crate::database::{
    Binning, DatabaseHeader, DatabaseWriter, Decoded, Group, Keys, Kind, PART_HEADER, PartHeader,
    Positioned, SectionWriter, Summary, bin_bits, invalid,
};
use crate::histogram::Tallies;
use crate::sink::{Output, write_ordered_ahead};
use crate::sortcount::sort_updates;
use crate::superkmer::BINS;
use crate::{CountFilter, Database, PACKED_PARTITION_BITS, table};

/// Records of all inputs together that a range of values is made to have.
const SLICE_RECORDS: u64 = 1 << 16;
/// Records that each span of an input should have in a range at least, where
/// an input has many.
const SPAN_RECORDS: u64 = 64;
/// Blocks that each bin by minimizer should have in a bin of the result, at
/// least, where the result is by values.
const MINIMIZER_BLOCKS: u64 = 4;
/// Chunks of output that each thread may make ahead of the one that is
/// written, at most.
const MOST_AHEAD: u64 = 32;
/// Bytes after a section that the system is asked to read on, where more
/// sections are wanted: reads of single sections leave a disk idle.
const READ_AHEAD: u64 = 4 << 20;

fn damaged() -> io::Error {
    invalid("damaged database")
}

/// What an operator makes of the k-mers of its two sides.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    Union,
    Intersect,
    Subtract,
    SubtractCounts,
}

impl Op {
    /// The rules it takes, the first of which it has unless told otherwise.
    fn rules(self) -> &'static [Rule] {
        use Rule::*;
        match self {
            Self::Union => &[Sum, Min, Max, Left, Right],
            Self::Intersect => &[Min, Max, Sum, Left, Right, Diff],
            Self::Subtract => &[Left],
            Self::SubtractCounts => &[Diff],
        }
    }

    /// Whether `(a op b) op c` is `a op (b op c)` with this rule.
    fn associative(self, rule: Rule) -> bool {
        matches!(self, Self::Union | Self::Intersect) && rule != Rule::Diff
    }
}

impl fmt::Display for Op {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let symbol = match self {
            Self::Union => '+',
            Self::Intersect => '*',
            Self::Subtract => '-',
            Self::SubtractCounts => '~',
        };
        write!(f, "{symbol}")
    }
}

/// How the count of a k-mer of both sides is made.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rule {
    Sum,
    Min,
    Max,
    Left,
    Right,
    /// The left less the right, if that is more than nothing.
    Diff,
}

impl Rule {
    const ALL: [Self; 6] = [
        Self::Sum,
        Self::Min,
        Self::Max,
        Self::Left,
        Self::Right,
        Self::Diff,
    ];

    fn name(self) -> &'static str {
        match self {
            Self::Sum => "sum",
            Self::Min => "min",
            Self::Max => "max",
            Self::Left => "left",
            Self::Right => "right",
            Self::Diff => "diff",
        }
    }

    /// The count of a k-mer of both sides, if it is kept.
    #[inline(always)]
    fn both(self, left: u64, right: u64) -> Option<u64> {
        Some(match self {
            Self::Sum => left.saturating_add(right),
            Self::Min => left.min(right),
            Self::Max => left.max(right),
            Self::Left => left,
            Self::Right => right,
            Self::Diff => return (left > right).then(|| left - right),
        })
    }
}

/// An expression, or a part of one.
#[derive(Debug, PartialEq, Eq)]
enum Node {
    /// The database of the name with this number.
    Input(usize),
    /// An operator applied to two operands or more, from the left.
    Apply(Op, Rule, Vec<Node>),
}

/// Reads an expression.
struct Parser<'a> {
    text: &'a str,
    at: usize,
    names: Vec<String>,
}

impl Parser<'_> {
    fn error(&self, what: impl fmt::Display) -> io::Error {
        let message = format!("expression: {what} at position {}", self.at + 1);
        io::Error::new(io::ErrorKind::InvalidInput, message)
    }

    /// The next character that is not space.
    fn peek(&mut self) -> Option<u8> {
        let bytes = self.text.as_bytes();
        while bytes.get(self.at).is_some_and(u8::is_ascii_whitespace) {
            self.at += 1;
        }
        bytes.get(self.at).copied()
    }

    /// Operands joined by `+`, `-` and `~`.
    fn sum(&mut self) -> io::Result<Node> {
        let mut node = self.product()?;
        loop {
            let op = match self.peek() {
                Some(b'+') => Op::Union,
                Some(b'-') => Op::Subtract,
                Some(b'~') => Op::SubtractCounts,
                _ => return Ok(node),
            };
            self.at += 1;
            let rule = self.rule(op)?;
            node = Node::Apply(op, rule, vec![node, self.product()?]);
        }
    }

    /// Operands joined by `*`.
    fn product(&mut self) -> io::Result<Node> {
        let mut node = self.operand()?;
        while self.peek() == Some(b'*') {
            self.at += 1;
            let rule = self.rule(Op::Intersect)?;
            node = Node::Apply(Op::Intersect, rule, vec![node, self.operand()?]);
        }
        Ok(node)
    }

    fn operand(&mut self) -> io::Result<Node> {
        match self.peek() {
            Some(b'(') => {
                self.at += 1;
                let node = self.sum()?;
                if self.peek() != Some(b')') {
                    return Err(self.error("expected ')'"));
                }
                self.at += 1;
                Ok(node)
            }
            Some(first) if first.is_ascii_alphabetic() || first == b'_' => {
                let start = self.at;
                let bytes = self.text.as_bytes();
                while bytes
                    .get(self.at)
                    .is_some_and(|&c| c.is_ascii_alphanumeric() || c == b'_')
                {
                    self.at += 1;
                }
                let name = &self.text[start..self.at];
                let index = match self.names.iter().position(|known| known == name) {
                    Some(index) => index,
                    None => {
                        self.names.push(name.to_owned());
                        self.names.len() - 1
                    }
                };
                Ok(Node::Input(index))
            }
            Some(_) => Err(self.error("expected a name or '('")),
            None => Err(self.error("expected a name or '(' after the end")),
        }
    }

    /// The rule in brackets after an operator, if there is one.
    fn rule(&mut self, op: Op) -> io::Result<Rule> {
        let rules = op.rules();
        if self.peek() != Some(b'[') {
            return Ok(rules[0]);
        }
        let Some(length) = self.text[self.at..].find(']') else {
            return Err(self.error("expected ']'"));
        };
        let name = self.text[self.at + 1..self.at + length].trim();
        if rules.len() == 1 {
            return Err(self.error(format!("'{op}' takes no rule")));
        }
        let rule = Rule::ALL.into_iter().find(|rule| rule.name() == name);
        let Some(rule) = rule.filter(|rule| rules.contains(rule)) else {
            let names: Vec<_> = rules.iter().map(|rule| rule.name()).collect();
            let expected = names.join(", ");
            return Err(self.error(format!(
                "'{name}' is not a rule of '{op}', which takes {expected}"
            )));
        };
        self.at += length + 1;
        Ok(rule)
    }
}

/// Put the operands of an associative operator that are the same operator
/// with the same rule among its own, so that they can be merged evenly.
fn flatten(node: Node) -> Node {
    let Node::Apply(op, rule, operands) = node else {
        return node;
    };
    let mut flat = Vec::with_capacity(operands.len());
    for operand in operands.into_iter().map(flatten) {
        match operand {
            Node::Apply(inner, same, more) if inner == op && same == rule && op.associative(rule) => {
                flat.extend(more);
            }
            other => flat.push(other),
        }
    }
    Node::Apply(op, rule, flat)
}

/// Records of which the keys ascend.
#[derive(Default)]
struct Records {
    values: Vec<u64>,
    counts: Vec<u64>,
    /// What every key has beside its value, the same number of bytes each.
    extra: Vec<u8>,
}

impl Records {
    fn len(&self) -> usize {
        self.values.len()
    }

    fn clear(&mut self) {
        self.values.clear();
        self.counts.clear();
        self.extra.clear();
    }

    fn append(&mut self, values: &[u64], counts: &[u64], extra: &[u8]) {
        self.values.extend_from_slice(values);
        self.counts.extend_from_slice(counts);
        self.extra.extend_from_slice(extra);
    }

    /// Add the record of `from` at `index`, with that count.
    #[inline(always)]
    fn push(&mut self, from: &Self, index: usize, size: usize, count: u64) {
        self.values.push(from.values[index]);
        self.counts.push(count);
        self.extra
            .extend_from_slice(&from.extra[index * size..][..size]);
    }
}

/// In what order keys with equal values are: none are, for k <= 32; by the
/// rest of the key as a little-endian number, for k <= 128; by its bytes, for
/// longer k.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Order {
    Value,
    Wide,
    Whole,
}

impl Order {
    fn of(header: &DatabaseHeader) -> Self {
        match header.keys() {
            Keys::Packed => Self::Value,
            Keys::Wide => Self::Wide,
            Keys::Whole => Self::Whole,
        }
    }

    #[inline(always)]
    fn compare(self, size: usize, a: &Records, i: usize, b: &Records, j: usize) -> Ordering {
        a.values[i].cmp(&b.values[j]).then_with(|| {
            let (x, y) = (&a.extra[i * size..][..size], &b.extra[j * size..][..size]);
            match self {
                Self::Value => Ordering::Equal,
                Self::Wide => x.iter().rev().cmp(y.iter().rev()),
                Self::Whole => x.cmp(y),
            }
        })
    }
}

/// Make `out` what `op` with `rule` makes of `a` and `b`.
fn combine(
    op: Op,
    rule: Rule,
    order: Order,
    size: usize,
    a: &Records,
    b: &Records,
    out: &mut Records,
) {
    out.clear();
    if order != Order::Value {
        return combine_keys(op, rule, order, size, a, b, out);
    }
    match (op, rule) {
        (Op::Union, Rule::Sum) => union(a, b, out, u64::saturating_add),
        (Op::Union, Rule::Min) => union(a, b, out, u64::min),
        (Op::Union, Rule::Max) => union(a, b, out, u64::max),
        (Op::Union, Rule::Left) => union(a, b, out, |left, _| left),
        (Op::Union, Rule::Right) => union(a, b, out, |_, right| right),
        (Op::Intersect, Rule::Sum) => intersect(a, b, out, u64::saturating_add, |_, _| true),
        (Op::Intersect, Rule::Min) => intersect(a, b, out, u64::min, |_, _| true),
        (Op::Intersect, Rule::Max) => intersect(a, b, out, u64::max, |_, _| true),
        (Op::Intersect, Rule::Left) => intersect(a, b, out, |left, _| left, |_, _| true),
        (Op::Intersect, Rule::Right) => intersect(a, b, out, |_, right| right, |_, _| true),
        (Op::Intersect, Rule::Diff) => intersect(a, b, out, u64::wrapping_sub, |x, y| x > y),
        (Op::Subtract, _) => subtract::<false>(a, b, out),
        (Op::SubtractCounts, _) => subtract::<true>(a, b, out),
        (Op::Union, Rule::Diff) => unreachable!("'+' takes no diff"),
    }
}

/// The merges of values alone, of which no two are equal on a side. Each step
/// writes what may be kept, and moves on by comparisons rather than
/// branches, which would be mispredicted as often as not.
#[inline(always)]
fn union(a: &Records, b: &Records, out: &mut Records, both: impl Fn(u64, u64) -> u64) {
    let (na, nb) = (a.len(), b.len());
    out.values.reserve(na + nb);
    out.counts.reserve(na + nb);
    let (values, counts) = (out.values.as_mut_ptr(), out.counts.as_mut_ptr());
    let (mut i, mut j, mut o) = (0, 0, 0);
    // SAFETY: `i < na` and `j < nb` where they are read, and `o <= i + j`
    // where it is written, which there is room for.
    unsafe {
        while i < na && j < nb {
            let (x, y) = (*a.values.get_unchecked(i), *b.values.get_unchecked(j));
            let (cx, cy) = (*a.counts.get_unchecked(i), *b.counts.get_unchecked(j));
            let (le, ge) = (x <= y, x >= y);
            values.add(o).write(select_unpredictable(le, x, y));
            let one = select_unpredictable(le, cx, cy);
            counts.add(o).write(select_unpredictable(le & ge, both(cx, cy), one));
            o += 1;
            i += usize::from(le);
            j += usize::from(ge);
        }
        for (side, from) in [(a, i), (b, j)] {
            let rest = side.len() - from;
            values
                .add(o)
                .copy_from_nonoverlapping(side.values.as_ptr().add(from), rest);
            counts
                .add(o)
                .copy_from_nonoverlapping(side.counts.as_ptr().add(from), rest);
            o += rest;
        }
        out.values.set_len(o);
        out.counts.set_len(o);
    }
}

#[inline(always)]
fn intersect(
    a: &Records,
    b: &Records,
    out: &mut Records,
    both: impl Fn(u64, u64) -> u64,
    keep: impl Fn(u64, u64) -> bool,
) {
    let (na, nb) = (a.len(), b.len());
    out.values.reserve(na.min(nb));
    out.counts.reserve(na.min(nb));
    let (values, counts) = (out.values.as_mut_ptr(), out.counts.as_mut_ptr());
    let (mut i, mut j, mut o) = (0, 0, 0);
    // SAFETY: `o` is at most the number of steps on which both sides moved
    // on, so below `i` and `j` where it is written, which are below `na` and
    // `nb`.
    unsafe {
        while i < na && j < nb {
            let (x, y) = (*a.values.get_unchecked(i), *b.values.get_unchecked(j));
            let (cx, cy) = (*a.counts.get_unchecked(i), *b.counts.get_unchecked(j));
            values.add(o).write(x);
            counts.add(o).write(both(cx, cy));
            o += usize::from((x == y) & keep(cx, cy));
            i += usize::from(x <= y);
            j += usize::from(x >= y);
        }
        out.values.set_len(o);
        out.counts.set_len(o);
    }
}

/// The values of `a` that are not in `b`, or with `COUNTS`, all of `a` with
/// their counts less those in `b`, if more is left.
#[inline(always)]
fn subtract<const COUNTS: bool>(a: &Records, b: &Records, out: &mut Records) {
    let (na, nb) = (a.len(), b.len());
    out.values.reserve(na);
    out.counts.reserve(na);
    let (values, counts) = (out.values.as_mut_ptr(), out.counts.as_mut_ptr());
    let (mut i, mut j, mut o) = (0, 0, 0);
    // SAFETY: `o <= i < na` where it is written, and `j < nb` where read.
    unsafe {
        while i < na && j < nb {
            let (x, y) = (*a.values.get_unchecked(i), *b.values.get_unchecked(j));
            let (cx, cy) = (*a.counts.get_unchecked(i), *b.counts.get_unchecked(j));
            let equal = x == y;
            values.add(o).write(x);
            let kept = if COUNTS {
                counts.add(o).write(cx.wrapping_sub(select_unpredictable(equal, cy, 0)));
                (x < y) | (equal & (cx > cy))
            } else {
                counts.add(o).write(cx);
                x < y
            };
            o += usize::from(kept);
            i += usize::from(x <= y);
            j += usize::from(x >= y);
        }
        let rest = na - i;
        values
            .add(o)
            .copy_from_nonoverlapping(a.values.as_ptr().add(i), rest);
        counts
            .add(o)
            .copy_from_nonoverlapping(a.counts.as_ptr().add(i), rest);
        out.values.set_len(o + rest);
        out.counts.set_len(o + rest);
    }
}

/// The same for keys that have more to them than their values.
fn combine_keys(
    op: Op,
    rule: Rule,
    order: Order,
    size: usize,
    a: &Records,
    b: &Records,
    out: &mut Records,
) {
    let (na, nb) = (a.len(), b.len());
    let (mut i, mut j) = (0, 0);
    while i < na && j < nb {
        match order.compare(size, a, i, b, j) {
            Ordering::Less => {
                if op != Op::Intersect {
                    out.push(a, i, size, a.counts[i]);
                }
                i += 1;
            }
            Ordering::Greater => {
                if op == Op::Union {
                    out.push(b, j, size, b.counts[j]);
                }
                j += 1;
            }
            Ordering::Equal => {
                let (x, y) = (a.counts[i], b.counts[j]);
                let count = match op {
                    Op::Union | Op::Intersect => rule.both(x, y),
                    Op::SubtractCounts => Rule::Diff.both(x, y),
                    Op::Subtract => None,
                };
                if let Some(count) = count {
                    out.push(a, i, size, count);
                }
                i += 1;
                j += 1;
            }
        }
    }
    if op != Op::Intersect {
        (i..na).for_each(|i| out.push(a, i, size, a.counts[i]));
    }
    if op == Op::Union {
        (j..nb).for_each(|j| out.push(b, j, size, b.counts[j]));
    }
}

/// `value >> bits`, which is zero if `bits` is 64.
fn shr(value: u64, bits: u32) -> u64 {
    value.checked_shr(bits).unwrap_or(0)
}

/// The records of a group of a database within a range of values, which are
/// read as they are wanted.
struct Span<'a> {
    database: &'a Database,
    bin: u32,
    pass: u32,
    /// Bits of the values of a block, and the least value of the group.
    shift: u32,
    base: u64,
    first_section: usize,
    directory: usize,
    size: usize,
    /// The least and the greatest value wanted.
    lo: u64,
    hi: u64,
    /// The next block that may have some of them, the last, and how many
    /// blocks the group has.
    next: u64,
    last: u64,
    blocks: u64,
    /// Blocks that have been read, from `at` to `end`: of the section whose
    /// first block is `first`, up to block `until`.
    bytes: Vec<u8>,
    at: usize,
    end: usize,
    first: u64,
    until: u64,
    /// Whether a block has been found past `hi`.
    past: bool,
    /// Up to where the file has been asked to be read on.
    ahead: u64,
    /// Records that have been decoded and not taken.
    held: Records,
    taken: usize,
}

impl<'a> Span<'a> {
    /// The records of a group with values from `lo` to `hi`, which are in its
    /// bin; `None` if it has no records.
    fn new(database: &'a Database, bin: u32, pass: u32, lo: u64, hi: u64) -> Option<Self> {
        let header = database.header();
        let (shift, first_section, directory) = database.group(bin, pass)?;
        let base = header.base(bin);
        debug_assert!(base <= lo && lo <= hi && hi - base <= mask(header.bin_bits()));
        Some(Self {
            database,
            bin,
            pass,
            shift,
            base,
            first_section,
            directory,
            size: header.extra(),
            lo,
            hi,
            next: shr(lo - base, shift),
            last: shr(hi - base, shift),
            blocks: 1 << (header.bin_bits() - shift),
            bytes: Vec::new(),
            at: 0,
            end: 0,
            first: 0,
            until: 0,
            past: false,
            ahead: 0,
            held: Records::default(),
            taken: 0,
        })
    }

    /// Ask the system to read the first sections that are wanted, if they
    /// are more than one; one is read soon enough.
    fn read_ahead(&self) {
        let bits = self.database.header().section_bits();
        if self.next >> bits == self.last >> bits {
            return;
        }
        let (at, bytes) = self.database.section(self.first_section + (self.next >> bits) as usize);
        if bytes > 0 {
            let start = at.saturating_sub(PART_HEADER as u64);
            let end = (start + READ_AHEAD).min(self.directory as u64);
            if end > start {
                crate::disk::advise(self.database.file(), start, (end - start) as u32);
            }
        }
    }

    /// Read the blocks of the next section that has some of those that are
    /// wanted. Returns false if there are none.
    fn load(&mut self) -> io::Result<bool> {
        let bits = self.database.header().section_bits();
        while self.next <= self.last && !self.past {
            let number = self.next >> bits;
            let first = number << bits;
            let final_block = (first + ((1 << bits) - 1)).min(self.blocks - 1);
            let until = self.last.min(final_block);
            let (at, bytes) = self.database.section(self.first_section + number as usize);
            if bytes == 0 {
                self.next = until + 1;
                continue;
            }
            // Where the blocks are in the section, as the directory says, if
            // not all of it is wanted.
            let from = if self.next == first {
                0
            } else {
                8 * self.database.block_end(self.directory, self.next - 1)?
            };
            let to = if until == final_block {
                bytes
            } else {
                8 * self.database.block_end(self.directory, until)?
            };
            if from > to || to > bytes {
                return Err(damaged());
            }
            if from == to {
                self.next = until + 1;
                continue;
            }
            // A whole section is read with its header, and checked.
            let whole = from == 0 && to == bytes;
            let header = if whole { PART_HEADER } else { 0 };
            let length = header + (to - from) as usize;
            let start = (at + u64::from(from))
                .checked_sub(header as u64)
                .ok_or_else(damaged)?;
            // What is in the buffer is written over.
            if self.bytes.len() < length + SLACK {
                self.bytes.resize(length + SLACK, 0);
            }
            let file = self.database.file();
            // The sections of a group are one after the other, and then its
            // directory.
            if self.last > final_block && self.ahead < start + READ_AHEAD / 2 {
                let end = (start + READ_AHEAD).min(self.directory as u64);
                let from = self.ahead.max(start);
                if end > from {
                    crate::disk::advise(file, from, (end - from) as u32);
                }
                self.ahead = end;
            }
            Positioned::read_exact_at(file, &mut self.bytes[..length], start)?;
            if whole {
                let part = PartHeader::read(self.bytes[..PART_HEADER].try_into().unwrap())?;
                let expected = (Kind::Section, self.bin, self.pass, number, bytes);
                let found = (
                    part.kind,
                    part.bin,
                    u32::from(part.pass),
                    u64::from(part.number),
                    part.bytes,
                );
                if found != expected {
                    return Err(damaged());
                }
                part.check(&self.bytes[PART_HEADER..length])?;
            }
            (self.at, self.end, self.first, self.until) = (header, length, first, until);
            return Ok(true);
        }
        Ok(false)
    }

    /// Add the records with values up to `upto` to `out`. Returns whether
    /// there are more: false if every one has been taken.
    fn take(&mut self, upto: u64, out: &mut Records, decoded: &mut Decoded) -> io::Result<bool> {
        let size = self.size;
        if self.taken < self.held.len() {
            let held = &self.held;
            let rest = &held.values[self.taken..];
            let n = rest.partition_point(|&value| value <= upto);
            let extra = &held.extra[self.taken * size..][..n * size];
            out.append(&rest[..n], &held.counts[self.taken..][..n], extra);
            self.taken += n;
            if self.taken < held.len() {
                return Ok(true);
            }
        }
        loop {
            if self.at == self.end {
                if self.end != 0 {
                    // Those after the last that had records have none.
                    self.next = self.next.max(self.until + 1);
                    (self.at, self.end) = (0, 0);
                }
                if !self.load()? {
                    self.bytes = Vec::new();
                    return Ok(false);
                }
            }
            let block = Block::new(&self.bytes[self.at..self.end + SLACK], self.shift, size)
                .filter(|block| block.length() <= self.end - self.at)
                .ok_or_else(damaged)?;
            let number = self.first + block.number() as u64;
            if number < self.next || number > self.until {
                return Err(damaged());
            }
            self.at += block.length();
            self.next = number + 1;
            let base = self.base + number.checked_shl(self.shift).unwrap_or(0);
            let n = decoded.decode(&block, base)?;
            let (values, counts) = (&decoded.values[..n], &decoded.counts[..n]);
            let extra = block.extra();
            // Only the first and the last block may have some that are not
            // wanted.
            let start = values.partition_point(|&value| value < self.lo);
            let stop = values.partition_point(|&value| value <= self.hi);
            if stop < n {
                self.past = true;
                (self.at, self.end) = (0, 0);
            }
            let split = start + values[start..stop].partition_point(|&value| value <= upto);
            let (low, high) = (start * size, split * size);
            out.append(&values[start..split], &counts[start..split], &extra[low..high]);
            if split < stop {
                self.held.clear();
                let last = stop * size;
                self.held
                    .append(&values[split..stop], &counts[split..stop], &extra[high..last]);
                self.taken = 0;
                return Ok(true);
            }
            if self.past {
                self.bytes = Vec::new();
                return Ok(false);
            }
        }
    }
}

/// Spans of an input whose values follow one after the other.
struct Run<'a> {
    spans: Vec<Span<'a>>,
    current: usize,
}

impl Run<'_> {
    fn take(&mut self, upto: u64, out: &mut Records, decoded: &mut Decoded) -> io::Result<()> {
        while let Some(span) = self.spans.get_mut(self.current) {
            if span.take(upto, out, decoded)? {
                return Ok(());
            }
            self.current += 1;
        }
        Ok(())
    }
}

/// What a thread makes ranges of a bin with.
struct Scratch {
    decoded: Box<Decoded>,
    /// The records of every input, and others that are made of them.
    inputs: Vec<Records>,
    pool: Vec<Records>,
    kept: Records,
    sorting: Sorting,
}

impl Scratch {
    fn new() -> Self {
        Self {
            decoded: Decoded::new(),
            inputs: Vec::new(),
            pool: Vec::new(),
            kept: Records::default(),
            sorting: Sorting::default(),
        }
    }
}

/// Records that are an input's or made of some.
enum Made<'r> {
    Input(&'r Records),
    Made(Records),
}

impl Made<'_> {
    fn records(&self) -> &Records {
        match self {
            Self::Input(records) => records,
            Self::Made(records) => records,
        }
    }

    fn recycle(self, pool: &mut Vec<Records>) {
        if let Self::Made(mut records) = self {
            records.clear();
            pool.push(records);
        }
    }
}

/// How the bins of the result are made.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Layout {
    /// As those of the inputs, which all are by minimizer.
    Minimizer,
    /// By the top `bits` bits of values.
    Value { bits: u32 },
}

/// A set operation on databases: unions, intersections and differences, as
/// an expression says. The databases are read through once, on several
/// threads, and none is loaded.
///
/// An expression names databases and says what to make of them:
///
/// - `a + b`: the k-mers of either, with the sum of their counts
/// - `a * b`: the k-mers of both, with the smaller of their counts
/// - `a - b`: the k-mers of `a` that `b` does not have, with their counts in
///   `a`
/// - `a ~ b`: the k-mers of `a`, with their counts less those in `b`; those
///   with nothing left are left out
///
/// `*` goes before the others, which go from left to right, and parentheses
/// group. After `+` or `*`, a rule in brackets says how the count of a k-mer
/// of both sides is made: `sum`, `min`, `max`, `left`, `right`, or for `*`
/// also `diff`, the left less the right, which leaves out those with nothing
/// left. A k-mer of one side of `+` keeps its count. So `a +[max] b` has the
/// k-mers of either with the larger of their counts.
///
/// The databases must have the same k, and both or neither canonical k-mers.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use merkat::{Database, SetOperation};
/// let (a, b) = (Database::open("a.merkat")?, Database::open("b.merkat")?);
/// let out = std::fs::File::create("both.merkat")?;
/// let summary = SetOperation::parse("a * b")?
///     .input("a", &a)?
///     .input("b", &b)?
///     .write_binary(std::io::BufWriter::new(out))?;
/// println!("{} k-mers in both", summary.entries);
/// # Ok(())
/// # }
/// ```
pub struct SetOperation<'a> {
    root: Node,
    names: Vec<String>,
    inputs: Vec<Option<&'a Database>>,
    threads: usize,
    filter: CountFilter,
}

impl<'a> SetOperation<'a> {
    /// Read an expression. Errors are of [`io::ErrorKind::InvalidInput`], and
    /// say where in it they are.
    pub fn parse(expression: &str) -> io::Result<Self> {
        let mut parser = Parser {
            text: expression,
            at: 0,
            names: Vec::new(),
        };
        let root = parser.sum()?;
        if parser.peek().is_some() {
            let character = expression[parser.at..].chars().next().unwrap_or(' ');
            return Err(parser.error(format!("unexpected '{character}'")));
        }
        let inputs = vec![None; parser.names.len()];
        Ok(Self {
            root: flatten(root),
            names: parser.names,
            inputs,
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            filter: CountFilter::default(),
        })
    }

    /// The names of databases that the expression has, each once.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Have `name` stand for `database`.
    pub fn input(mut self, name: &str, database: &'a Database) -> io::Result<Self> {
        let Some(index) = self.names.iter().position(|known| known == name) else {
            let message = format!("the expression has no '{name}'");
            return Err(io::Error::new(io::ErrorKind::InvalidInput, message));
        };
        self.inputs[index] = Some(database);
        Ok(self)
    }

    /// Work on up to `threads` threads, at least one [default: all cores].
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    /// Write only k-mers of the result whose counts match `filter`. The
    /// histogram of the summary has all.
    pub fn filter(mut self, filter: CountFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Write the result as a database, and return its summary. Does not
    /// flush; failures may leave partial output.
    pub fn write_binary(&self, mut writer: impl Write) -> io::Result<Summary> {
        let (inputs, header, layout) = self.plan()?;
        let mut writer = DatabaseWriter::new(&mut writer, header)?;
        let summary = self.run(&inputs, header, layout, Some(&mut writer))?;
        writer.finish(&summary)?;
        Ok(summary)
    }

    /// The summary of the result, of which nothing is written.
    pub fn summary(&self) -> io::Result<Summary> {
        let (inputs, header, layout) = self.plan()?;
        self.run(&inputs, header, layout, None)
    }

    /// The inputs, which must be alike, and the header and layout of the
    /// result.
    fn plan(&self) -> io::Result<(Vec<&'a Database>, DatabaseHeader, Layout)> {
        let unnamed = |index: usize| {
            let message = format!("no database for '{}'", self.names[index]);
            io::Error::new(io::ErrorKind::InvalidInput, message)
        };
        let inputs = (0..self.names.len())
            .map(|index| self.inputs[index].ok_or_else(|| unnamed(index)))
            .collect::<io::Result<Vec<_>>>()?;
        let first = inputs[0].header();
        for (index, input) in inputs.iter().enumerate().skip(1) {
            let header = input.header();
            let (a, b) = (&self.names[0], &self.names[index]);
            let message = if header.k != first.k {
                format!("'{a}' has k = {}, but '{b}' k = {}", first.k, header.k)
            } else if header.strand != first.strand {
                let strand = |header: DatabaseHeader| match header.strand {
                    crate::StrandMode::Canonical => "canonical k-mers",
                    crate::StrandMode::Forward => "k-mers of one strand",
                };
                format!("'{a}' has {}, but '{b}' {}", strand(first), strand(header))
            } else {
                continue;
            };
            return Err(io::Error::new(io::ErrorKind::InvalidInput, message));
        }
        let headers = inputs.iter().map(|input| input.header());
        let layout = if headers.clone().all(|header| header.binning == Binning::Minimizer) {
            Layout::Minimizer
        } else {
            let most = match first.keys() {
                Keys::Packed => table::partition_bits(first.value_bits(), PACKED_PARTITION_BITS),
                _ => PACKED_PARTITION_BITS,
            };
            let largest = inputs.iter().map(|input| input.len()).max().unwrap_or(0);
            let mut bits = bin_bits(usize::try_from(largest).unwrap_or(usize::MAX), most);
            // Every bin by minimizer is read a part for every bin of the
            // result, which should be a few blocks.
            for input in inputs.iter() {
                if input.header().binning == Binning::Minimizer {
                    let each = MINIMIZER_BLOCKS * TARGET_RECORDS * BINS as u64;
                    bits = bits.min((input.len() / each).max(1).ilog2());
                }
            }
            Layout::Value { bits }
        };
        let header = match layout {
            Layout::Minimizer => DatabaseHeader {
                binning: Binning::Minimizer,
                bins: BINS as u32,
                ..first
            },
            Layout::Value { bits } => DatabaseHeader {
                binning: Binning::Value,
                bins: 1 << bits,
                ..first
            },
        };
        Ok((inputs, header, layout))
    }

    /// Make every bin, and write it to `writer` if there is one.
    fn run(
        &self,
        inputs: &[&'a Database],
        header: DatabaseHeader,
        layout: Layout,
        writer: Option<&mut DatabaseWriter<'_>>,
    ) -> io::Result<Summary> {
        let tallies = Tallies::default();
        let scratches = Mutex::new(Vec::new());
        let bins = header.bins as usize;
        let written = writer.is_some();
        let mut sink = io::sink();
        let writer: &mut dyn Write = match writer {
            Some(writer) => writer,
            None => &mut sink,
        };
        // About as many chunks as a bin of the inputs has bytes, as they are
        // a bound on its output, unless the output of all of them is larger.
        let mut bytes = 0;
        for input in inputs {
            bytes += input.file().metadata()?.len();
        }
        let each = bytes / bins as u64 / crate::OUTPUT_CHUNK as u64;
        let ahead = (each + 4).min(MOST_AHEAD) as usize;
        write_ordered_ahead(self.threads, bins, ahead, writer, |bin, output| {
            let scratch = scratches.lock().unwrap_or_else(|p| p.into_inner()).pop();
            let mut scratch = scratch.unwrap_or_else(Scratch::new);
            let mut tally = tallies.take();
            let result = self.bin(inputs, header, layout, bin as u32, written, &mut scratch, &mut tally, output);
            tallies.put(tally);
            scratches.lock().unwrap_or_else(|p| p.into_inner()).push(scratch);
            result
        })?;
        Ok(Summary::of(tallies.finish(), self.filter))
    }

    /// The runs of every input that have the values of a bin of the result.
    fn sources(
        &self,
        inputs: &[&'a Database],
        header: DatabaseHeader,
        layout: Layout,
        bin: u32,
    ) -> Vec<Vec<Run<'a>>> {
        let lo = header.base(bin);
        let hi = lo + mask(header.bin_bits());
        let mut sources = Vec::with_capacity(inputs.len());
        for &input in inputs {
            let mut runs: Vec<Run<'a>> = Vec::new();
            // Spans of each pass after one another, as far as they go.
            let mut add = |pass: u32, span: Option<Span<'a>>, alone: bool| {
                let Some(span) = span else { return };
                if alone || runs.len() <= pass as usize {
                    runs.push(Run {
                        spans: vec![span],
                        current: 0,
                    });
                } else {
                    runs[pass as usize].spans.push(span);
                }
            };
            let own = input.header();
            match (own.binning, layout) {
                (Binning::Minimizer, Layout::Minimizer) => {
                    for pass in 0..input.passes(bin) {
                        add(pass, Span::new(input, bin, pass, lo, hi), true);
                    }
                }
                (Binning::Minimizer, Layout::Value { .. }) => {
                    for each in 0..own.bins {
                        for pass in 0..input.passes(each) {
                            add(pass, Span::new(input, each, pass, lo, hi), true);
                        }
                    }
                }
                (Binning::Value, _) => {
                    let bits = own.bin_bits();
                    for each in shr(lo, bits) as u32..=shr(hi, bits) as u32 {
                        let start = own.base(each);
                        let (from, to) = (lo.max(start), hi.min(start + mask(bits)));
                        for pass in 0..input.passes(each) {
                            add(pass, Span::new(input, each, pass, from, to), false);
                        }
                    }
                }
            }
            sources.push(runs);
        }
        sources
    }

    /// Make a bin of the result, a range of values at a time.
    #[allow(clippy::too_many_arguments)]
    fn bin(
        &self,
        inputs: &[&'a Database],
        header: DatabaseHeader,
        layout: Layout,
        bin: u32,
        written: bool,
        scratch: &mut Scratch,
        tally: &mut crate::histogram::Tally,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let mut sources = self.sources(inputs, header, layout, bin);
        // Threads take turns at bins: the system reads what this one does next
        // meanwhile.
        let next = bin as usize + self.threads.min(header.bins as usize);
        if next < header.bins as usize {
            let ahead = self.sources(inputs, header, layout, next as u32);
            let spans = ahead.iter().flatten().flat_map(|run| &run.spans);
            spans.for_each(Span::read_ahead);
        }
        let spans: usize = sources.iter().flatten().map(|run| run.spans.len()).sum();
        if spans == 0 {
            return Ok(());
        }
        // Enough ranges for some ten thousand records each, as the inputs
        // spread evenly, and more for each of many spans.
        let records: u64 = inputs.iter().map(|input| input.len() / u64::from(header.bins)).sum();
        let target = SLICE_RECORDS.max(SPAN_RECORDS * spans as u64);
        let bits = header.bin_bits();
        let slices = (records / target).max(1).next_power_of_two().ilog2().min(bits);
        let slice_bits = bits - slices;
        let group = Group {
            added_bits: slice_bits,
            ..Group::of_bin(&header, bin)
        };
        let mut sections = written.then(|| SectionWriter::new(group, None));
        let order = Order::of(&header);
        let size = header.extra();
        scratch.inputs.resize_with(inputs.len(), Records::default);
        let lo = header.base(bin);
        for slice in 0..1_u64 << slices {
            let upto = lo + slice.checked_shl(slice_bits).unwrap_or(0) + mask(slice_bits);
            let from = upto - mask(slice_bits);
            for (runs, records) in sources.iter_mut().zip(&mut scratch.inputs) {
                records.clear();
                let decoded = scratch.decoded.as_mut();
                take(runs, from, slice_bits, records, decoded, &mut scratch.sorting)?;
            }
            let made = self.evaluate(&self.root, &scratch.inputs, order, size, &mut scratch.pool);
            let records = made.records();
            tally.add_all(&records.counts);
            if let Some(sections) = &mut sections {
                let records = if self.filter.is_all() {
                    records
                } else {
                    let kept = &mut scratch.kept;
                    kept.clear();
                    for (index, &count) in records.counts.iter().enumerate() {
                        if self.filter.matches(count) {
                            kept.push(records, index, size, count);
                        }
                    }
                    kept
                };
                sections.add(&records.values, &records.counts, &records.extra, output)?;
            }
            made.recycle(&mut scratch.pool);
        }
        if let Some(sections) = sections {
            sections.finish(output)?;
        }
        Ok(())
    }

    /// What a node makes of the records of the inputs.
    fn evaluate<'r>(
        &self,
        node: &Node,
        inputs: &'r [Records],
        order: Order,
        size: usize,
        pool: &mut Vec<Records>,
    ) -> Made<'r> {
        let (op, rule, operands) = match node {
            Node::Input(index) => return Made::Input(&inputs[*index]),
            Node::Apply(op, rule, operands) => (*op, *rule, operands),
        };
        let mut made: Vec<Made<'r>> = operands
            .iter()
            .map(|operand| self.evaluate(operand, inputs, order, size, pool))
            .collect();
        // Two at a time, so that many operands take a few rounds.
        while made.len() > 1 {
            let mut next = Vec::with_capacity(made.len().div_ceil(2));
            let mut each = made.into_iter();
            while let Some(a) = each.next() {
                let Some(b) = each.next() else {
                    next.push(a);
                    break;
                };
                let mut out = pool.pop().unwrap_or_default();
                combine(op, rule, order, size, a.records(), b.records(), &mut out);
                a.recycle(pool);
                b.recycle(pool);
                next.push(Made::Made(out));
            }
            made = next;
        }
        made.pop().expect("an operator has operands")
    }
}

/// Add the records of an input with values from `from` on, in a range of
/// `2^bits` values, to `out`, which is empty: those of all its runs, in order.
fn take(
    runs: &mut [Run<'_>],
    from: u64,
    bits: u32,
    out: &mut Records,
    decoded: &mut Decoded,
    sorting: &mut Sorting,
) -> io::Result<()> {
    let upto = from + mask(bits);
    for run in runs.iter_mut() {
        run.take(upto, out, decoded)?;
    }
    // Runs of one input that interleave are of k <= 32, whose values are keys:
    // bins by minimizer, or counted in passes.
    if runs.len() > 1 {
        debug_assert!(out.extra.is_empty());
        sorting.sort(out, from, bits)?;
    }
    Ok(())
}

/// Sorts records whose values are keys.
#[derive(Default)]
struct Sorting {
    order: Vec<u64>,
    sorted: Vec<u64>,
    buckets: Vec<u32>,
    values: Vec<u64>,
    counts: Vec<u64>,
}

impl Sorting {
    /// Sort `records`, of which the values are from `from` on, in a range of
    /// `2^bits`. Values spread evenly, so the top bits of what they are above
    /// `from` find nearly where each goes; their indices go below those.
    fn sort(&mut self, records: &mut Records, from: u64, bits: u32) -> io::Result<()> {
        let n = records.len();
        if n < 2 {
            return Ok(());
        }
        let place = mask(usize::BITS - (n - 1).leading_zeros());
        let up = 64 - bits;
        self.order.clear();
        let values = records.values.iter().enumerate();
        self.order.extend(values.map(|(index, &value)| {
            (value - from).checked_shl(up).unwrap_or(0) & !place | index as u64
        }));
        self.sorted.resize(n, 0);
        sort_updates(&self.order, &mut self.sorted, &mut self.buckets);
        self.values.clear();
        self.counts.clear();
        for &order in &self.sorted {
            let index = (order & place) as usize;
            self.values.push(records.values[index]);
            self.counts.push(records.counts[index]);
        }
        if !self.values.is_sorted_by(|a, b| a < b) {
            // Some agree in the bits that were sorted, or are the same key.
            let mut pairs: Vec<(u64, u64)> = self.values.iter().copied().zip(self.counts.iter().copied()).collect();
            pairs.sort_unstable();
            if pairs.windows(2).any(|pair| pair[0].0 == pair[1].0) {
                return Err(invalid("duplicate key in database"));
            }
            self.values.clear();
            self.counts.clear();
            for (value, count) in pairs {
                self.values.push(value);
                self.counts.push(count);
            }
        }
        std::mem::swap(&mut records.values, &mut self.values);
        std::mem::swap(&mut records.counts, &mut self.counts);
        Ok(())
    }
}

#[cfg(test)]
mod tests;
