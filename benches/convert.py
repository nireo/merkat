#!/usr/bin/env python3
"""Compare conversions between merkat databases, KMC databases and KFF files
with KMC's, on the same machine.

    python3 benches/convert.py reads.fastq.gz [-k 31]

Both tools count canonical k-mers of the reads once, with exact counts, and
kmc_tools writes a KFF file of KMC's database. Then every conversion runs, one
after the other, round by round, with a rest after each run. KMC converts
between its databases and KFF files, both ways; sorting its own database
(`kmc_tools transform ... sort`) stands in for writing one from anything else.

First, everything written is checked to hold what was counted: merkat
databases by `merkat dump --sorted`, KMC databases and KFF files by
`kmc_tools transform ... dump -s`, so by another program than wrote them.

KMC is looked for where benches/compare.py has it.
"""

import argparse
import hashlib
from pathlib import Path
import statistics
import subprocess
import sys
import time

from compare import TMP, WORK
from dataset import ROOT, measure, positive

CONVERT = WORK / "convert"


def prepare(args):
    CONVERT.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--release", "--bin", "merkat"], cwd=ROOT, check=True)
    merkat = ROOT / "target/release/merkat"
    stem = CONVERT / f"in{args.k}"
    if not stem.with_suffix(".merkat").exists():
        subprocess.run([merkat, "count", "-k", str(args.k), "--format", "binary",
                        "-o", stem.with_suffix(".merkat"), args.reads], check=True)
    if not stem.with_suffix(".kmc_suf").exists():
        subprocess.run([args.kmc, f"-k{args.k}", "-ci1", "-cs4294967295", "-fq", "-hp",
                        args.reads, stem, TMP], check=True, stdout=subprocess.DEVNULL)
    if not stem.with_suffix(".kff").exists():
        subprocess.run([tools_of(args), "-hp", "transform", stem, "sort", stem, "-okff"],
                       check=True, stdout=subprocess.DEVNULL)
    return merkat, stem


def tools_of(args):
    return Path(args.kmc).with_name("kmc_tools")


def cases(merkat, stem, args):
    """What each tool runs, and what it writes."""
    threads = [f"-t{args.threads}"] if args.threads else []
    ours = [*threads, "-m", args.memory] if args.memory else threads
    tools = [tools_of(args), *threads, "-hp", "transform"]
    out = CONVERT / "out"
    database, kmc, kff = stem.with_suffix(".merkat"), stem.with_suffix(".kmc_pre"), stem.with_suffix(".kff")
    return [
        ("merkat, merkat to KMC", [merkat, "convert", database, "-o", out, "--to", "kmc", *ours],
         out.with_suffix(".kmc_pre")),
        ("merkat, merkat to KFF", [merkat, "convert", database, "-o", out.with_suffix(".kff"),
                                   *ours], out.with_suffix(".kff")),
        ("merkat, KMC to merkat", [merkat, "convert", kmc, "-o", out.with_suffix(".merkat"),
                                   *ours], out.with_suffix(".merkat")),
        ("merkat, KFF to merkat", [merkat, "convert", kff, "-o", out.with_suffix(".merkat"),
                                   *ours], out.with_suffix(".merkat")),
        ("merkat, KMC to KFF", [merkat, "convert", kmc, "-o", out.with_suffix(".kff"), *ours],
         out.with_suffix(".kff")),
        ("KMC, KMC to KFF", [*tools, stem, "sort", out, "-okff"], out.with_suffix(".kff")),
        ("merkat, KFF to KMC", [merkat, "convert", kff, "-o", out, "--to", "kmc", *ours],
         out.with_suffix(".kmc_pre")),
        ("KMC, KFF to KMC", [*tools, kff, "sort", out], out.with_suffix(".kmc_pre")),
        ("KMC, KMC sorted", [*tools, stem, "sort", out], out.with_suffix(".kmc_pre")),
    ]


def digest(merkat, path, args):
    """A hash of the k-mers and counts in `path`, in order."""
    if path.suffix == ".merkat":
        command = [merkat, "dump", "--sorted", path]
    else:
        dump = CONVERT / "check.txt"
        name = path.with_suffix("") if path.suffix == ".kmc_pre" else path
        subprocess.run([tools_of(args), "-hp", "transform", name, "dump", "-s", dump],
                       check=True, stdout=subprocess.DEVNULL)
        command = ["cat", dump]
    hashed = hashlib.sha256()
    with subprocess.Popen(command, stdout=subprocess.PIPE) as child:
        while chunk := child.stdout.read(1 << 20):
            hashed.update(chunk)
    if child.returncode:
        sys.exit(f"{command[0]} exited with {child.returncode}")
    (CONVERT / "check.txt").unlink(missing_ok=True)
    return hashed.hexdigest()


def check(merkat, stem, runs, args):
    """What each conversion writes holds what was counted."""
    expected = digest(merkat, stem.with_suffix(".merkat"), args)
    for path in [stem.with_suffix(".kmc_pre"), stem.with_suffix(".kff")]:
        if digest(merkat, path, args) != expected:
            sys.exit(f"{path.name}: KMC counted other k-mers than merkat")
    for label, command, output in runs:
        subprocess.run([str(part) for part in command], check=True, stdout=subprocess.DEVNULL)
        if digest(merkat, output, args) != expected:
            sys.exit(f"{label}: what was written differs from what was counted")
        print(f"{label}: as counted", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reads", type=Path, help="FASTQ, gzipped or not")
    parser.add_argument("-k", type=positive, default=31)
    parser.add_argument("--kmc", type=Path, default=WORK / "tools/kmc/bin/kmc")
    parser.add_argument("--rounds", type=positive, default=3)
    parser.add_argument("--rest", type=float, default=4.0,
                        help="seconds to wait after each run (default: 4)")
    parser.add_argument("--threads", type=positive, help="for both tools (default: all cores)")
    parser.add_argument("--memory", help="for merkat, such as 1G (default: its own)")
    args = parser.parse_args()
    merkat, stem = prepare(args)
    runs = cases(merkat, stem, args)
    check(merkat, stem, runs, args)
    results = {label: [] for label, _, _ in runs}
    for round_index in range(args.rounds):
        for label, command, _ in runs:
            result = measure([str(part) for part in command])
            results[label].append(result)
            print(f"  round {round_index + 1} {label}: {result['wall_seconds']:.2f} s", flush=True)
            time.sleep(args.rest)
    print(f"\n{'case':<24} {'wall med':>9} {'wall min':>9} {'CPU med':>8} {'RSS MB':>8}")
    for label, runs in results.items():
        walls = [run["wall_seconds"] for run in runs]
        cpus = [run["user_seconds"] + run["system_seconds"] for run in runs]
        rss = max(run["peak_rss_bytes"] for run in runs) / 1e6
        print(f"{label:<24} {statistics.median(walls):>8.2f}s {min(walls):>8.2f}s "
              f"{statistics.median(cpus):>7.1f}s {rss:>8.0f}")


if __name__ == "__main__":
    main()
