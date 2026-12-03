#!/usr/bin/env python3
"""Compare lookups of single k-mers with KMC's, on the same machine and data.

    python3 benches/lookups.py reads.fastq.gz --kmc-source KMC/kmc_api

Both tools count canonical 31-mers of the reads, with exact counts. Looked up
are a million 31-mers of the first 100,000 reads and as many random ones,
shuffled; and all 31-mers along those reads. The programs
run one after the other, round by round, and must find the same counts. KMC
loads its database; merkat maps it, after it has been read once, so that it is
in the system's cache for both.

KMC is looked for where benches/compare.py has it; its API is built from its
sources.
"""

import argparse
import gzip
from pathlib import Path
import random
import statistics
import subprocess
import sys

from compare import TMP, WORK
from dataset import ROOT, measure, positive, wait_idle

LOOKUPS = WORK / "lookups"


def prepare(args):
    LOOKUPS.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--release", "--bin", "merkat", "--example", "lookups"],
                   cwd=ROOT, check=True)
    subprocess.run(
        ["c++", "-O3", "-std=c++14", f"-I{args.kmc_source}", str(ROOT / "benches/lookups.cpp"),
         *map(str, sorted(args.kmc_source.glob("*.cpp"))), "-o", str(LOOKUPS / "kmc_lookups")],
        check=True)
    database, kmc = LOOKUPS / "counts.merkat", LOOKUPS / "counts"
    merkat = ROOT / "target/release/merkat"
    if not database.exists():
        subprocess.run([merkat, "count", "-k", "31", "--format", "binary", "-o", database,
                        args.reads], check=True)
    if not kmc.with_suffix(".kmc_suf").exists():
        subprocess.run([args.kmc, "-k31", "-ci1", "-cs4294967295", "-fq", "-hp", args.reads, kmc, TMP],
                       check=True, stdout=subprocess.DEVNULL)
    queries, reads = LOOKUPS / "queries.txt", LOOKUPS / "reads.fastq"
    if not reads.exists():
        opener = gzip.open if args.reads.suffix == ".gz" else open
        with opener(args.reads, "rb") as source, reads.open("wb") as target:
            for _ in range(400_000):
                target.write(source.readline())
    if not queries.exists():
        rng = random.Random(31)
        lines = [line for line in reads.read_text().splitlines()[1::4] if len(line) >= 31]
        kmers = []
        while len(kmers) < 1_000_000:
            line = rng.choice(lines)
            at = rng.randrange(len(line) - 30)
            if "N" not in line[at:at + 31]:
                kmers.append(line[at:at + 31])
        kmers += ["".join(rng.choices("ACGT", k=31)) for _ in range(len(kmers))]
        rng.shuffle(kmers)
        # KMC does not find other ones.
        complement = str.maketrans("ACGT", "TGCA")
        kmers = [min(kmer, kmer.translate(complement)[::-1]) for kmer in kmers]
        queries.write_text("\n".join(kmers) + "\n")
    return {
        "merkat": [ROOT / "target/release/examples/lookups", database, queries, reads, str(args.threads)],
        "kmc": [LOOKUPS / "kmc_lookups", kmc, queries, reads],
    }


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("reads", type=Path, help="FASTQ file, gzipped or not")
    parser.add_argument("--kmc", type=Path, default=WORK / "tools/kmc/bin/kmc")
    parser.add_argument("--kmc-source", type=Path, required=True, help="directory of kmc_file.cpp")
    parser.add_argument("--threads", type=positive, default=8)
    parser.add_argument("--rounds", type=positive, default=3)
    args = parser.parse_args()
    programs = prepare(args)
    results = {name: [] for name in programs}
    for round_ in range(-1, args.rounds):
        for name, command in programs.items():
            wait_idle(55, samples=1)
            output = subprocess.run(command, check=True, capture_output=True, text=True).stdout
            values = dict(line.split() for line in output.splitlines())
            if round_ >= 0:
                results[name].append(values)
        print(f"round {round_ + 1}/{args.rounds}" if round_ >= 0 else "warm-up", file=sys.stderr)
    for key in ("sum", "along_sum"):
        assert len({row[key] for rows in results.values() for row in rows}) == 1, key
    memory = {name: measure(list(map(str, command)))["peak_rss_bytes"] for name, command in programs.items()}
    for name, rows in results.items():
        print(name, f"peak {memory[name] / 2**30:.2f} GiB")
        for key in rows[0]:
            if not key.endswith("sum"):
                print(f"  {key:>14} {statistics.median(float(row[key]) for row in rows):.4g}")


if __name__ == "__main__":
    main()
