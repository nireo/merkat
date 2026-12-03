#!/usr/bin/env python3
"""Compare set operations on two databases with KMC's, on the same machine.

    python3 benches/setops.py reads_1.fastq.gz reads_2.fastq.gz

Both tools count canonical 31-mers of each file, with exact counts, once. Then
union, intersection and subtraction of k-mers run, each writing a database,
one tool after the other, round by round, with a rest after each run, so that
the writes of one do not slow the next. The histograms of the results must be
the same; KMC's would leave out counts above 10,000, and is told otherwise.

KMC is looked for where benches/compare.py has it.
"""

import argparse
from pathlib import Path
import statistics
import subprocess
import sys
import time

from compare import TMP, WORK
from dataset import ROOT, measure, positive

SETOPS = WORK / "setops"
OPERATIONS = [("a + b", "union"), ("a * b", "intersect"), ("a - b", "kmers_subtract")]


def prepare(args):
    SETOPS.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--release", "--bin", "merkat"], cwd=ROOT, check=True)
    merkat = ROOT / "target/release/merkat"
    for name, reads in zip("ab", args.reads):
        database, kmc = SETOPS / f"{name}.merkat", SETOPS / name
        if not database.exists():
            subprocess.run([merkat, "count", "-k", "31", "--format", "binary", "-o", database,
                            reads], check=True)
        if not kmc.with_suffix(".kmc_suf").exists():
            subprocess.run([args.kmc, "-k31", "-ci1", "-cs4294967295", "-fq", "-hp", reads, kmc,
                            TMP], check=True, stdout=subprocess.DEVNULL)
    return merkat


def histogram_rows(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        count, kmers = line.split("\t")
        if int(kmers):
            rows.append((int(count), int(kmers)))
    return rows


def check(merkat, args):
    """The results of both tools have the same histograms."""
    tools = Path(args.kmc).with_name("kmc_tools")
    for expression, operation in OPERATIONS:
        ours = SETOPS / "check.txt"
        subprocess.run([merkat, "ops", expression, f"a={SETOPS / 'a.merkat'}",
                        f"b={SETOPS / 'b.merkat'}", "--histogram", ours], check=True)
        rows = histogram_rows(ours)
        theirs = SETOPS / "check-kmc.txt"
        subprocess.run([tools, "-hp", "simple", SETOPS / "a", SETOPS / "b", operation,
                        SETOPS / "out", "-ci1", "-cs4294967295"], check=True,
                       stdout=subprocess.DEVNULL)
        # Rows are written for every count up to the largest.
        subprocess.run([tools, "-hp", "transform", SETOPS / "out", "histogram", theirs,
                        f"-cx{rows[-1][0]}"], check=True, stdout=subprocess.DEVNULL)
        if rows != histogram_rows(theirs):
            sys.exit(f"{operation}: the histograms differ")
        print(f"{operation}: {sum(kmers for _, kmers in rows):,} k-mers, as KMC has", flush=True)
        theirs.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reads", nargs=2, type=Path)
    parser.add_argument("--kmc", type=Path, default=WORK / "tools/kmc/bin/kmc")
    parser.add_argument("--rounds", type=positive, default=3)
    parser.add_argument("--rest", type=float, default=4.0,
                        help="seconds to wait after each run (default: 4)")
    parser.add_argument("--threads", type=positive, help="for both tools (default: all cores)")
    args = parser.parse_args()
    merkat = prepare(args)
    check(merkat, args)
    tools = Path(args.kmc).with_name("kmc_tools")
    threads = [f"-t{args.threads}"] if args.threads else []
    cases = []
    for expression, operation in OPERATIONS:
        ours = [merkat, "ops", expression, f"a={SETOPS / 'a.merkat'}", f"b={SETOPS / 'b.merkat'}",
                "-o", SETOPS / "out.merkat", *threads]
        theirs = [tools, *threads, "-hp", "simple", SETOPS / "a", SETOPS / "b", operation,
                  SETOPS / "out", "-ci1", "-cs4294967295"]
        cases += [(f"merkat {operation}", ours), (f"kmc {operation}", theirs)]
    results = {label: [] for label, _ in cases}
    for round_index in range(args.rounds):
        for label, command in cases:
            result = measure([str(part) for part in command])
            results[label].append(result)
            print(f"  round {round_index + 1} {label}: {result['wall_seconds']:.2f} s", flush=True)
            time.sleep(args.rest)
    print(f"\n{'case':<26} {'wall med':>9} {'wall min':>9} {'CPU med':>8} {'RSS MB':>8}")
    for label, runs in results.items():
        walls = [run["wall_seconds"] for run in runs]
        cpus = [run["user_seconds"] + run["system_seconds"] for run in runs]
        rss = max(run["peak_rss_bytes"] for run in runs) / 1e6
        print(f"{label:<26} {statistics.median(walls):>8.2f}s {min(walls):>8.2f}s "
              f"{statistics.median(cpus):>7.1f}s {rss:>8.0f}")


if __name__ == "__main__":
    main()
