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

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::hint::select_unpredictable;
use std::io::{self, Write};
use std::sync::{Mutex, PoisonError};

use crate::block::{Block, SLACK, TARGET_RECORDS, mask};
use crate::database::{
    Binning, DatabaseHeader, DatabaseWriter, Decoded, Group, Keys, Kind, PART_HEADER, PartHeader,
    Positioned, Records, SectionWriter, Summary, compare, damaged, invalid, value_bin_bits,
};
use crate::histogram::Tally;
use crate::lookup;
use crate::sink::{Output, write_ordered_sized};
use crate::sortcount::sort_updates;
use crate::superkmer::BINS;
use crate::{CountFilter, Database};

/// Records of all inputs together that a range of values is made to have.
const SLICE_RECORDS: u64 = 1 << 16;
/// Records that each span of an input should have in a range at least, where
/// an input has many.
const SPAN_RECORDS: u64 = 64;
/// Blocks that each bin by minimizer should have in a bin of the result, at
/// least, where the result is by values.
const MINIMIZER_BLOCKS: u64 = 4;
/// Bytes after a section that the system is asked to read on, where more
/// sections are wanted: reads of single sections leave a disk idle.
const READ_AHEAD: u64 = 4 << 20;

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
        let Some(&rule) = rules.iter().find(|rule| rule.name() == name) else {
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

/// Make `out` what `op` with `rule` makes of `a` and `b`.
fn combine(
    op: Op,
    rule: Rule,
    keys: Keys,
    size: usize,
    a: &Records,
    b: &Records,
    out: &mut Records,
) {
    out.clear();
    if keys != Keys::Packed {
        return combine_keys(op, rule, keys, size, a, b, out);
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
    keys: Keys,
    size: usize,
    a: &Records,
    b: &Records,
    out: &mut Records,
) {
    let (na, nb) = (a.len(), b.len());
    let (mut i, mut j) = (0, 0);
    while i < na && j < nb {
        match compare(keys, size, a, i, b, j) {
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
                // (The rule of '~' is diff.)
                let count = rule.both(a.counts[i], b.counts[j]);
                if let Some(count) = count.filter(|_| op != Op::Subtract) {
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
    group: lookup::Group,
    /// The least value of the group, and bytes of keys beside their values.
    base: u64,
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
        let group = database.group(bin, pass)?;
        let base = header.base(bin);
        debug_assert!(base <= lo && lo <= hi && hi - base <= mask(header.bin_bits()));
        Some(Self {
            database,
            bin,
            pass,
            group,
            base,
            size: header.extra(),
            lo,
            hi,
            next: shr(lo - base, group.shift),
            last: shr(hi - base, group.shift),
            blocks: 1 << (header.bin_bits() - group.shift),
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

    /// The contents of the section that a block is in, and their length.
    fn section(&self, block: u64) -> (u64, u32) {
        let bits = self.database.header().section_bits();
        self.database.section(self.group.first_section + (block >> bits) as usize)
    }

    /// Ask the system to read the sections that are wanted from `start` in the
    /// file on, if they are more than one: one is read soon enough. Sections
    /// of a group are one after the other.
    fn read_on(&mut self, start: u64) {
        let bits = self.database.header().section_bits();
        if self.next >> bits == self.last >> bits || self.ahead >= start + READ_AHEAD / 2 {
            return;
        }
        let (at, bytes) = self.section(self.last);
        let last = if bytes > 0 { at + u64::from(bytes) } else { self.group.directory as u64 };
        let end = (start + READ_AHEAD).min(last);
        let from = self.ahead.max(start);
        if end > from {
            crate::disk::advise(self.database.file(), from, (end - from) as u32);
        }
        self.ahead = end;
    }

    /// Ask the system to read the first sections that are wanted.
    fn read_ahead(&mut self) {
        let (at, bytes) = self.section(self.next);
        if bytes > 0 {
            self.read_on(at.saturating_sub(PART_HEADER as u64));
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
            let (at, bytes) = self.section(self.next);
            if bytes == 0 {
                self.next = until + 1;
                continue;
            }
            // Where the blocks are in the section, as the directory says, if
            // not all of it is wanted.
            let from = if self.next == first {
                0
            } else {
                self.database.block_end(&self.group, self.next - 1)?
            };
            let to = if until == final_block {
                bytes
            } else {
                self.database.block_end(&self.group, until)?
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
            self.read_on(start);
            let file = self.database.file();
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
            let block = Block::new(&self.bytes[self.at..self.end + SLACK], self.group.shift, size)
                .filter(|block| block.length() <= self.end - self.at)
                .ok_or_else(damaged)?;
            let number = self.first + block.number() as u64;
            if number < self.next || number > self.until {
                return Err(damaged());
            }
            self.at += block.length();
            self.next = number + 1;
            let base = self.base + number.checked_shl(self.group.shift).unwrap_or(0);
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

impl<'a> Run<'a> {
    fn new(span: Span<'a>) -> Self {
        Self {
            spans: vec![span],
            current: 0,
        }
    }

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

/// What a thread makes ranges of bins with, and the histogram of what it made.
struct Scratch {
    decoded: Box<Decoded>,
    /// The records of every input, and others that are made of them.
    inputs: Vec<Records>,
    pool: Vec<Records>,
    kept: Records,
    sorting: Sorting,
    tally: Tally,
}

impl Scratch {
    fn new() -> Self {
        Self {
            decoded: Decoded::new(),
            inputs: Vec::new(),
            pool: Vec::new(),
            kept: Records::default(),
            sorting: Sorting::default(),
            tally: Tally::default(),
        }
    }
}

/// The inputs of an operation, which are alike, and the header of its result.
pub(crate) struct Plan<'a> {
    pub(crate) inputs: Vec<&'a Database>,
    pub(crate) header: DatabaseHeader,
}

impl<'a> Plan<'a> {
    /// The plan for `inputs`, which `names` name in errors: they must have
    /// the same k, and both or neither canonical k-mers.
    pub(crate) fn new(inputs: Vec<&'a Database>, names: &[String]) -> io::Result<Self> {
        let Some(first) = inputs.first().map(|input| input.header()) else {
            return Err(invalid_input("no databases".to_owned()));
        };
        for (index, input) in inputs.iter().enumerate().skip(1) {
            let header = input.header();
            let (a, b) = (&names[0], &names[index]);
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
            return Err(invalid_input(message));
        }
        let header = if inputs.iter().all(|input| input.header().binning == Binning::Minimizer) {
            DatabaseHeader {
                binning: Binning::Minimizer,
                bins: BINS as u32,
                ..first
            }
        } else {
            let largest = inputs.iter().map(|input| input.len()).max().unwrap_or(0);
            let mut bits = value_bin_bits(first.k, largest);
            // Every bin by minimizer is read a part for every bin of the
            // result, which should be a few blocks.
            for input in &inputs {
                if input.header().binning == Binning::Minimizer {
                    let each = MINIMIZER_BLOCKS * TARGET_RECORDS * BINS as u64;
                    bits = bits.min((input.len() / each).max(1).ilog2());
                }
            }
            DatabaseHeader {
                binning: Binning::Value,
                bins: 1 << bits,
                ..first
            }
        };
        Ok(Plan { inputs, header })
    }

    /// Bytes of all inputs, which are more than any bin of the result has.
    pub(crate) fn bytes(&self) -> io::Result<u64> {
        let mut bytes = 0;
        for input in &self.inputs {
            bytes += input.file().metadata()?.len();
        }
        Ok(bytes)
    }

    /// The slices of bin `bin` of the result; `None` if no input has records
    /// in it. Threads take turns at bins, `threads` at a time: the system is
    /// asked to read what this thread is going to make next meanwhile.
    pub(crate) fn slices(&self, bin: u32, threads: usize) -> Option<Slices<'a>> {
        let header = self.header;
        let sources = self.sources(bin);
        let next = bin as usize + threads.min(header.bins as usize);
        if next < header.bins as usize {
            let mut ahead = self.sources(next as u32);
            let spans = ahead.iter_mut().flatten().flat_map(|run| &mut run.spans);
            spans.for_each(Span::read_ahead);
        }
        let spans: usize = sources.iter().flatten().map(|run| run.spans.len()).sum();
        if spans == 0 {
            return None;
        }
        // Enough ranges for some ten thousand records each, as the inputs
        // spread evenly, and more for each of many spans.
        let bins = u64::from(header.bins);
        let records: u64 = self.inputs.iter().map(|input| input.len() / bins).sum();
        let target = SLICE_RECORDS.max(SPAN_RECORDS * spans as u64);
        let bits = header.bin_bits();
        let slices = (records / target).max(1).next_power_of_two().ilog2().min(bits);
        Some(Slices {
            sources,
            base: header.base(bin),
            slices: 1 << slices,
            next: 0,
            bits: bits - slices,
            keys: header.keys(),
            size: header.extra(),
        })
    }

    /// The runs of every input that have the values of a bin of the result.
    fn sources(&self, bin: u32) -> Vec<Vec<Run<'a>>> {
        let lo = self.header.base(bin);
        let hi = lo + mask(self.header.bin_bits());
        let mut sources = Vec::with_capacity(self.inputs.len());
        for &input in &self.inputs {
            let own = input.header();
            let mut runs: Vec<Run<'a>> = Vec::new();
            if own.binning == Binning::Minimizer {
                // Groups of bins by minimizer interleave, so each is a run: of
                // the same bin, or of all bins if the result is by values.
                let bins = match self.header.binning {
                    Binning::Minimizer => bin..=bin,
                    Binning::Value => 0..=own.bins - 1,
                };
                for each in bins {
                    for pass in 0..input.passes(each) {
                        runs.extend(Span::new(input, each, pass, lo, hi).map(Run::new));
                    }
                }
            } else {
                // Bins by values follow one after the other: a run has a group
                // of each, as far as they go.
                let bits = own.bin_bits();
                for each in shr(lo, bits) as u32..=shr(hi, bits) as u32 {
                    let start = own.base(each);
                    let (from, to) = (lo.max(start), hi.min(start + mask(bits)));
                    for pass in 0..input.passes(each) {
                        let Some(span) = Span::new(input, each, pass, from, to) else {
                            continue;
                        };
                        match runs.get_mut(pass as usize) {
                            Some(run) => run.spans.push(span),
                            None => runs.push(Run::new(span)),
                        }
                    }
                }
            }
            sources.push(runs);
        }
        sources
    }
}

/// The records of the inputs in a bin of the result, a range of `2^bits`
/// values (a slice) at a time.
pub(crate) struct Slices<'a> {
    sources: Vec<Vec<Run<'a>>>,
    base: u64,
    slices: u64,
    next: u64,
    pub(crate) bits: u32,
    keys: Keys,
    size: usize,
}

impl Slices<'_> {
    /// Have `inputs` hold the records of every input in the next slice, and
    /// return the least value of it; `None` after the last.
    pub(crate) fn next(
        &mut self,
        inputs: &mut Vec<Records>,
        decoded: &mut Decoded,
        sorting: &mut Sorting,
    ) -> io::Result<Option<u64>> {
        if self.next == self.slices {
            return Ok(None);
        }
        let from = self.base + self.next.checked_shl(self.bits).unwrap_or(0);
        self.next += 1;
        inputs.resize_with(self.sources.len(), Records::default);
        for (runs, records) in self.sources.iter_mut().zip(inputs.iter_mut()) {
            records.clear();
            take(runs, from, self.bits, self.keys, self.size, records, decoded, sorting)?;
        }
        Ok(Some(from))
    }
}

fn invalid_input(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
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
    /// Which k-mers of each input are taken.
    taken: Vec<CountFilter>,
    threads: usize,
    filter: CountFilter,
    cap: Option<u64>,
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
        let taken = vec![CountFilter::default(); parser.names.len()];
        Ok(Self {
            root: flatten(root),
            names: parser.names,
            inputs,
            taken,
            threads: std::thread::available_parallelism().map_or(1, usize::from),
            filter: CountFilter::default(),
            cap: None,
        })
    }

    /// The names of databases that the expression has, each once.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Have `name` stand for `database`.
    pub fn input(mut self, name: &str, database: &'a Database) -> io::Result<Self> {
        let Some(index) = self.names.iter().position(|known| known == name) else {
            return Err(invalid_input(format!("the expression has no '{name}'")));
        };
        self.inputs[index] = Some(database);
        Ok(self)
    }

    /// Take only the k-mers of the database of `name` whose counts match
    /// `filter`, as if it had no others [default: all of them].
    pub fn input_filter(mut self, name: &str, filter: CountFilter) -> io::Result<Self> {
        let Some(index) = self.names.iter().position(|known| known == name) else {
            return Err(invalid_input(format!("the expression has no '{name}'")));
        };
        self.taken[index] = filter;
        Ok(self)
    }

    /// Work on up to `threads` threads, at least one [default: all cores].
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads.max(1);
        self
    }

    /// Make the counts of the result that are larger than `most` that, before
    /// [`Self::filter`] and the histogram see them [default: none are].
    pub fn cap(mut self, most: Option<u64>) -> Self {
        self.cap = most;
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
        let plan = self.plan()?;
        let mut writer = DatabaseWriter::new(&mut writer, plan.header)?;
        let summary = self.run(&plan, Some(&mut writer))?;
        writer.finish(&summary)?;
        Ok(summary)
    }

    /// The summary of the result, of which nothing is written.
    pub fn summary(&self) -> io::Result<Summary> {
        self.run(&self.plan()?, None)
    }

    /// The inputs, which must be alike, and the header of the result.
    fn plan(&self) -> io::Result<Plan<'a>> {
        let mut inputs = Vec::with_capacity(self.names.len());
        for (name, input) in self.names.iter().zip(&self.inputs) {
            let input = input.ok_or_else(|| invalid_input(format!("no database for '{name}'")))?;
            inputs.push(input);
        }
        Plan::new(inputs, &self.names)
    }

    /// Make every bin, and write it to `writer` if there is one.
    fn run(&self, plan: &Plan<'a>, writer: Option<&mut DatabaseWriter<'_>>) -> io::Result<Summary> {
        let scratches = Mutex::new(Vec::new());
        let bins = plan.header.bins as usize;
        let written = writer.is_some();
        let mut sink = io::sink();
        let writer: &mut dyn Write = match writer {
            Some(writer) => writer,
            None => &mut sink,
        };
        // What the inputs have in a bin is more than the result has.
        let bytes = plan.bytes()?;
        write_ordered_sized(self.threads, bins, bytes / bins as u64, writer, |bin, output| {
            let lock = || scratches.lock().unwrap_or_else(PoisonError::into_inner);
            let mut scratch = lock().pop().unwrap_or_else(Scratch::new);
            let result = self.bin(plan, bin as u32, written, &mut scratch, output);
            lock().push(scratch);
            result
        })?;
        let mut tally = Tally::default();
        let scratches = scratches.into_inner().unwrap_or_else(PoisonError::into_inner);
        scratches.into_iter().for_each(|scratch| tally.merge(scratch.tally));
        Ok(Summary::of(tally.finish(), self.filter))
    }

    /// Make a bin of the result, a range of values at a time.
    fn bin(
        &self,
        plan: &Plan<'a>,
        bin: u32,
        written: bool,
        scratch: &mut Scratch,
        output: &mut Output<'_>,
    ) -> io::Result<()> {
        let header = plan.header;
        let Some(mut slices) = plan.slices(bin, self.threads) else {
            return Ok(());
        };
        let group = Group {
            added_bits: slices.bits,
            ..Group::of_bin(&header, bin)
        };
        let mut sections = written.then(|| SectionWriter::new(group, None));
        let (keys, size) = (header.keys(), header.extra());
        let (inputs, decoded) = (&mut scratch.inputs, &mut scratch.decoded);
        while slices.next(inputs, decoded, &mut scratch.sorting)?.is_some() {
            for (records, &taken) in inputs.iter_mut().zip(&self.taken) {
                if !taken.is_all() {
                    retain(records, taken, size);
                }
            }
            let mut made = evaluate(&self.root, &inputs[..], keys, size, &mut scratch.pool);
            if let Some(most) = self.cap
                && made.counts.iter().any(|&count| count > most)
            {
                made.to_mut().counts.iter_mut().for_each(|count| *count = (*count).min(most));
            }
            scratch.tally.add_all(&made.counts);
            if let Some(sections) = &mut sections {
                let records = if self.filter.is_all() {
                    &*made
                } else {
                    let kept = &mut scratch.kept;
                    kept.clear();
                    for (index, &count) in made.counts.iter().enumerate() {
                        if self.filter.matches(count) {
                            kept.push(&made, index, size, count);
                        }
                    }
                    kept
                };
                sections.add(&records.values, &records.counts, &records.extra, output)?;
            }
            recycle(made, &mut scratch.pool);
        }
        if let Some(sections) = sections {
            sections.finish(output)?;
        }
        Ok(())
    }
}

/// What a node makes of the records of the inputs.
fn evaluate<'r>(
    node: &Node,
    inputs: &'r [Records],
    keys: Keys,
    size: usize,
    pool: &mut Vec<Records>,
) -> Cow<'r, Records> {
    let (op, rule, operands) = match node {
        Node::Input(index) => return Cow::Borrowed(&inputs[*index]),
        Node::Apply(op, rule, operands) => (*op, *rule, operands),
    };
    let mut made: Vec<Cow<'r, Records>> = operands
        .iter()
        .map(|operand| evaluate(operand, inputs, keys, size, pool))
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
            combine(op, rule, keys, size, &a, &b, &mut out);
            recycle(a, pool);
            recycle(b, pool);
            next.push(Cow::Owned(out));
        }
        made = next;
    }
    made.pop().expect("an operator has operands")
}

/// Keep only the records whose counts match `filter`, of keys with `size`
/// bytes beside their values.
fn retain(records: &mut Records, filter: CountFilter, size: usize) {
    let (least, most) = (filter.min_count, filter.max_count.unwrap_or(u64::MAX));
    let n = records.len();
    let (values, counts) = (&mut records.values[..n], &mut records.counts[..n]);
    // Which records match is as good as random, so nothing branches on it:
    // every record is copied, and the next one goes past it if it matches.
    let mut kept = 0;
    if size == 0 {
        for index in 0..n {
            let count = counts[index];
            values[kept] = values[index];
            counts[kept] = count;
            kept += usize::from(count >= least && count <= most);
        }
    } else {
        for index in 0..n {
            let count = counts[index];
            values[kept] = values[index];
            counts[kept] = count;
            records.extra.copy_within(index * size..(index + 1) * size, kept * size);
            kept += usize::from(count >= least && count <= most);
        }
    }
    records.values.truncate(kept);
    records.counts.truncate(kept);
    records.extra.truncate(kept * size);
}

/// Keep records that were made to be made again.
fn recycle(records: Cow<'_, Records>, pool: &mut Vec<Records>) {
    if let Cow::Owned(mut records) = records {
        records.clear();
        pool.push(records);
    }
}

/// Add the records of an input with values from `from` on, in a range of
/// `2^bits` values, to `out`, which is empty: those of all its runs, in order.
/// Keys are `keys`, with `size` bytes beside their values.
#[allow(clippy::too_many_arguments)]
fn take(
    runs: &mut [Run<'_>],
    from: u64,
    bits: u32,
    keys: Keys,
    size: usize,
    out: &mut Records,
    decoded: &mut Decoded,
    sorting: &mut Sorting,
) -> io::Result<()> {
    let upto = from + mask(bits);
    for run in runs.iter_mut() {
        run.take(upto, out, decoded)?;
    }
    // Runs of one input that interleave are of bins by minimizer, or of bins
    // counted in passes.
    if runs.len() > 1 {
        sorting.sort(out, from, bits, keys, size)?;
    }
    Ok(())
}

/// Sorts records by their keys.
#[derive(Default)]
pub(crate) struct Sorting {
    order: Vec<u64>,
    sorted: Vec<u64>,
    buckets: Vec<u32>,
    values: Vec<u64>,
    counts: Vec<u64>,
    extra: Vec<u8>,
}

impl Sorting {
    /// Sort `records`, of which the values are from `from` on, in a range of
    /// `2^bits`, and keys are `keys` with `size` bytes beside their values.
    /// Values spread evenly, so the top bits of what they are above `from`
    /// find nearly where each goes; their indices go below those.
    fn sort(
        &mut self,
        records: &mut Records,
        from: u64,
        bits: u32,
        keys: Keys,
        size: usize,
    ) -> io::Result<()> {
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
        self.extra.clear();
        for &order in &self.sorted {
            let index = (order & place) as usize;
            self.values.push(records.values[index]);
            self.counts.push(records.counts[index]);
            self.extra
                .extend_from_slice(&records.extra[index * size..][..size]);
        }
        if size > 0 && !self.values.is_sorted_by(|a, b| a < b) {
            // Some agree in the bits that were sorted, or have the same value
            // and differ in what is beside it.
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_unstable_by(|&a, &b| compare(keys, size, records, a, records, b));
            let same = |pair: &[usize]| compare(keys, size, records, pair[0], records, pair[1]);
            if order.windows(2).any(|pair| same(pair) == Ordering::Equal) {
                return Err(invalid("duplicate key in database"));
            }
            (self.values, self.counts, self.extra) = Default::default();
            for index in order {
                self.values.push(records.values[index]);
                self.counts.push(records.counts[index]);
                self.extra
                    .extend_from_slice(&records.extra[index * size..][..size]);
            }
        } else if !self.values.is_sorted_by(|a, b| a < b) {
            // Some agree in the bits that were sorted, or are the same key.
            let counts = self.counts.iter().copied();
            let mut pairs: Vec<(u64, u64)> = self.values.iter().copied().zip(counts).collect();
            pairs.sort_unstable();
            if pairs.windows(2).any(|pair| pair[0].0 == pair[1].0) {
                return Err(invalid("duplicate key in database"));
            }
            (self.values, self.counts) = pairs.into_iter().unzip();
        }
        std::mem::swap(&mut records.values, &mut self.values);
        std::mem::swap(&mut records.counts, &mut self.counts);
        std::mem::swap(&mut records.extra, &mut self.extra);
        Ok(())
    }
}

#[cfg(test)]
mod tests;
