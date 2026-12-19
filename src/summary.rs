//! What was counted, and how, as JSON.

use std::io::{self, Write};
use std::path::Path;

use merkat::DiskCounter;

use crate::{CountArgs, Counted, OutputFormat};

/// `text` as a JSON string.
fn string(text: &str) -> String {
    let mut quoted = String::from("\"");
    for character in text.chars() {
        match character {
            '"' => quoted += "\\\"",
            '\\' => quoted += "\\\\",
            '\n' => quoted += "\\n",
            '\t' => quoted += "\\t",
            '\r' => quoted += "\\r",
            control if control < ' ' => quoted += &format!("\\u{:04x}", control as u32),
            other => quoted.push(other),
        }
    }
    quoted + "\""
}

fn path(path: &Path) -> String {
    string(&path.to_string_lossy())
}

fn or_null<T>(value: Option<T>, text: impl Fn(T) -> String) -> String {
    value.map_or_else(|| "null".to_owned(), text)
}

/// Write one object: what was read, the k-mers found, where they went, and
/// what it took.
pub(crate) fn write(
    args: &CountArgs,
    counted: &Counted,
    elapsed: f64,
    writer: &mut impl Write,
) -> io::Result<()> {
    let histogram = &counted.summary.histogram;
    let inputs: Vec<String> = args.inputs.iter().map(|input| path(input)).collect();
    let mut phases = String::new();
    for (phase, seconds) in &counted.phases {
        phases += &format!("{}: {seconds:.6}, ", string(phase));
    }
    let format = match args.format {
        OutputFormat::Tsv => "tsv",
        OutputFormat::Binary => "binary",
        OutputFormat::Kmc => "kmc",
        OutputFormat::Kff => "kff",
        OutputFormat::Fastk => "fastk",
    };
    let output = or_null(args.output.as_deref(), |output| {
        format!(
            "{{\"path\": {}, \"format\": \"{format}\", \"sorted\": {}}}",
            path(output),
            args.sorted,
        )
    });
    writeln!(
        writer,
        r#"{{
  "version": {version},
  "k": {k},
  "canonical": {canonical},
  "inputs": [{inputs}],
  "only": {only},
  "records": {records},
  "bases": {bases},
  "kmers": {{
    "total": {total},
    "distinct": {distinct},
    "unique": {unique},
    "max_count": {max},
    "written": {written}
  }},
  "min_count": {min_count},
  "max_count": {max_count},
  "output": {output},
  "histogram": {histogram_path},
  "threads": {threads},
  "memory_limit": {memory},
  "temporary_bytes": {temporary},
  "seconds": {{{phases}"total": {elapsed:.6}}}
}}"#,
        version = string(env!("CARGO_PKG_VERSION")),
        k = args.k,
        canonical = !args.forward,
        inputs = inputs.join(", "),
        only = or_null(args.only.as_deref(), path),
        records = counted.input.records,
        bases = counted.input.bases,
        total = histogram.total(),
        distinct = histogram.distinct(),
        unique = histogram.get(1),
        max = histogram.max_count(),
        written = if args.output.is_some() { counted.summary.entries } else { 0 },
        min_count = counted.summary.filter.min_count,
        max_count = or_null(args.filter.max_count, |count| count.to_string()),
        histogram_path = or_null(args.histogram.as_deref(), path),
        threads = args.resources.threads,
        memory = if args.k <= DiskCounter::MAX_K && args.only.is_none() {
            args.resources.memory().to_string()
        } else {
            "null".to_owned()
        },
        temporary = counted.temporary_bytes,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strings_are_escaped() {
        assert_eq!(string("a/b c.fq"), r#""a/b c.fq""#);
        assert_eq!(string("\"\\\n\u{1}é"), r#""\"\\\n\u0001é""#);
    }
}
