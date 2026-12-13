#!/usr/bin/env python3
"""Estimate how merkat does on an x86 server CPU before Triton (for example on
a Google Colab runtime): which instruction set to build for, how it scales
with threads, and how far it is from KMC on the same machine.

    python3 benches/reads.py --fetch      # C. elegans SRR065390, 5 GB, once
    python3 benches/x86.py                # every experiment that fits
    python3 benches/x86.py --experiments isa threads --rounds 5

Experiments (each one interleaves its cases over --rounds rounds):

  isa        the plain x86-64 build without AVX2 (sse2) and with the AVX2 it
             finds (found), and builds for x86-64-v3 (avx2) and native (AVX-512
             where the CPU has it), on a plain FASTQ subset
  threads    1, 2, 4, ... workers with the native build, on the subset
  kmc        merkat and KMC on all reads, as benches/reads.py runs them;
             needs KMC in target/compare/tools/kmc (or --kmc)

Before timing, every build counts a small subset with --sorted and the
outputs must be identical; that is also the first execution of the AVX-512
code. Results are written to --output after each experiment, with the
machine's CPU model, flags, memory and transparent-huge-page settings.
"""

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys

from compare import INPUTS, OUT, TMP, WORK
from dataset import ROOT, measure, positive

DATA = ROOT / "data/celegans"
FILES = ["SRR065390_1.fastq.gz", "SRR065390_2.fastq.gz"]
BUILDS = WORK / "x86"
X86 = platform.machine() in ("x86_64", "AMD64")


def read(path, default=""):
    try:
        return Path(path).read_text().strip()
    except OSError:
        return default


def machine():
    info = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpus": os.cpu_count(),
        "memory_bytes": os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES"),
        "thp_enabled": read("/sys/kernel/mm/transparent_hugepage/enabled"),
        "thp_defrag": read("/sys/kernel/mm/transparent_hugepage/defrag"),
    }
    cpuinfo = read("/proc/cpuinfo")
    for line in cpuinfo.splitlines():
        key, _, value = line.partition(":")
        if key.strip() == "model name" and "model" not in info:
            info["model"] = value.strip()
        if key.strip() == "flags" and "flags" not in info:
            flags = value.split()
            info["vector_flags"] = sorted(f for f in flags if f.startswith(("avx", "sse4", "bmi")))
    try:
        info["lscpu"] = subprocess.check_output(["lscpu"], text=True)
    except (OSError, subprocess.CalledProcessError):
        pass
    return info


def build(name, rustflags, source=ROOT):
    target = BUILDS / name
    environment = dict(os.environ, RUSTFLAGS=rustflags, CARGO_TARGET_DIR=str(target))
    print(f"building {name} ({rustflags or 'default flags'})", flush=True)
    subprocess.run(["cargo", "build", "--release", "--bin", "merkat"], cwd=source,
                   env=environment, check=True)
    return target / "release/merkat"


def environment(name):
    """What the build called `name` runs with."""
    return {"MERKAT_NO_AVX2": "1"} if name == "sse2" else {}


def subset(reads):
    path = INPUTS / f"celegans-{reads}.fq"
    if not path.exists():
        print(f"writing the first {reads:,} reads to {path}", flush=True)
        partial = path.with_suffix(".partial")
        with gzip.open(DATA / FILES[0], "rb") as source, partial.open("wb") as out:
            for _ in range(4 * reads):
                out.write(source.readline())
        partial.rename(path)
    return path


def merkat_command(binary, inputs, threads, extra=()):
    return [str(binary), "count", "-k", "31", "-t", str(threads), "--format", "binary",
            "--timings", *extra, *map(str, inputs), "-o", str(OUT / "x86.merkat")]


def run(cases, rounds):
    """Run (label, command, environment) cases in rotated order, `rounds`
    times after one untimed warm-up round."""
    results = {label: [] for label, _, _ in cases}
    for round_index in range(rounds + 1):
        shift = round_index % len(cases)
        for label, command, environment in cases[shift:] + cases[:shift]:
            saved = dict(os.environ)
            os.environ.update(environment)
            try:
                result = measure(command)
            finally:
                os.environ.clear()
                os.environ.update(saved)
            if round_index == 0:
                continue
            results[label].append(result)
            print(f"  {label}: {result['wall_seconds']:.2f} s wall, "
                  f"{result['user_seconds'] + result['system_seconds']:.1f} s CPU", flush=True)
    return results


def summary(runs):
    walls = [run["wall_seconds"] for run in runs]
    cpus = [run["user_seconds"] + run["system_seconds"] for run in runs]
    return {
        "median_wall": statistics.median(walls),
        "min_wall": min(walls),
        "median_cpu": statistics.median(cpus),
        "median_system": statistics.median(run["system_seconds"] for run in runs),
        "peak_rss_gib": max(run["peak_rss_bytes"] for run in runs) / 2**30,
    }


def print_table(title, results):
    print(f"\n{title}")
    print(f"  {'case':<28} {'wall med':>9} {'wall min':>9} {'CPU med':>8} {'sys':>6} {'RSS GiB':>8}"
          f"  wall vs first")
    first = None
    for label, runs in results.items():
        if not runs:
            continue
        line = summary(runs)
        first = first or line
        relative = line["median_wall"] / first["median_wall"]
        print(f"  {label:<28} {line['median_wall']:>8.2f}s {line['min_wall']:>8.2f}s "
              f"{line['median_cpu']:>7.1f}s {line['median_system']:>5.1f}s "
              f"{line['peak_rss_gib']:>8.2f}  {relative:>6.2f}x")


def check_outputs(builds, sample):
    """Every build counts the sample to the same sorted output."""
    print("\nchecking that all builds give identical output", flush=True)
    digests = {}
    for name, binary in builds.items():
        out = OUT / f"check-{name}.tsv"
        command = [str(binary), "count", "-k", "31", "-t", "4", "--sorted",
                   str(sample), "-o", str(out)]
        completed = subprocess.run(command, capture_output=True, text=True,
                                   env={**os.environ, **environment(name)})
        if completed.returncode:
            sys.exit(f"{name}: exit {completed.returncode}: {completed.stderr.strip()}")
        digests[name] = hashlib.sha256(out.read_bytes()).hexdigest()
        out.unlink()
    for label, value in digests.items():
        print(f"  {label:<16} {value[:16]}")
    if len(set(digests.values())) != 1:
        sys.exit("outputs differ between builds; do not trust the timings")
    print("  all identical")
    return digests


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--experiments", nargs="+",
                        default=["isa", "threads", "kmc"], choices=["isa", "threads", "kmc"])
    parser.add_argument("--reads", type=positive, default=10_000_000,
                        help="reads in the plain FASTQ subset (default: 10M, 1 Gbp)")
    parser.add_argument("--threads", type=positive,
                        help="merkat workers (default: CPUs minus one on the subset, minus two on "
                             "all reads, which have two input files and so two readers)")
    parser.add_argument("--rounds", type=positive, default=3)
    parser.add_argument("--kmc", type=Path, default=WORK / "tools/kmc/bin/kmc")
    parser.add_argument("--output", type=Path, default=WORK / "x86-results.json")
    args = parser.parse_args()

    missing = [name for name in FILES if not (DATA / name).exists()]
    if missing:
        sys.exit(f"missing {', '.join(missing)} under {DATA}; run benches/reads.py --fetch first")
    for directory in (INPUTS, OUT, TMP, BUILDS):
        directory.mkdir(parents=True, exist_ok=True)
    cpus = os.cpu_count() or 2
    subset_threads = args.threads or max(1, cpus - 1)
    full_threads = args.threads or max(1, cpus - 2)
    info = machine()
    print(f"{info.get('model', platform.processor())}: {cpus} CPUs, "
          f"{info['memory_bytes'] / 2**30:.0f} GiB, THP {info['thp_enabled'] or 'n/a'}")
    print(f"vector flags: {' '.join(info.get('vector_flags', [])) or 'n/a'}", flush=True)

    builds = {"native": build("native", "-C target-cpu=native")}
    if X86:
        plain = build("plain", "-C target-cpu=x86-64")
        builds = {"sse2": plain, "found": plain,
                  "avx2": build("avx2", "-C target-cpu=x86-64-v3"), **builds}
    native = builds["native"]
    sample = subset(min(args.reads, 1_000_000))
    report = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "machine": info,
        "git": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                              text=True).stdout.strip(),
        "output_check": check_outputs(builds, sample),
        "experiments": {},
    }

    def save(name, results, extra=None):
        report["experiments"][name] = {
            **(extra or {}),
            "cases": {label: {"runs": runs, "summary": summary(runs)}
                      for label, runs in results.items() if runs},
        }
        args.output.write_text(json.dumps(report, indent=2))

    reads = subset(args.reads)
    full = [DATA / name for name in FILES]
    memory_gib = info["memory_bytes"] / 2**30

    if "isa" in args.experiments:
        print(f"\n== isa: {args.reads:,} reads, {subset_threads} workers", flush=True)
        cases = [(name, merkat_command(binary, [reads], subset_threads), environment(name))
                 for name, binary in builds.items()]
        results = run(cases, args.rounds)
        save("isa", results, {"threads": subset_threads})
        print_table("instruction sets (native is AVX-512 if the flags above list avx512f)", results)

    if "threads" in args.experiments:
        counts = sorted({1, *[2**i for i in range(1, 8) if 2**i < subset_threads], subset_threads})
        print(f"\n== threads: {args.reads:,} reads, workers {counts}", flush=True)
        cases = [(f"t{threads}", merkat_command(native, [reads], threads), {}) for threads in counts]
        results = run(cases, args.rounds)
        save("threads", results)
        print_table("thread scaling", results)

    if "kmc" in args.experiments:
        if not args.kmc.exists():
            print(f"\n== kmc: skipped, no KMC at {args.kmc}")
        elif memory_gib < 12:
            print(f"\n== kmc: skipped, {memory_gib:.0f} GiB of memory is too little for all reads")
        else:
            print(f"\n== kmc: all reads, {full_threads} threads", flush=True)
            listing = WORK / "x86-kmc.lst"
            listing.write_text("".join(f"{path}\n" for path in full))
            kmc = [str(args.kmc.resolve()), "-k31", "-ci1", "-cs4294967295", "-fq",
                   f"-t{full_threads}", "-hp", f"@{listing}", str(OUT / "x86_kmc"), str(TMP)]
            cases = [("merkat", merkat_command(native, full, full_threads), {}), ("kmc", kmc, {})]
            results = run(cases, max(2, args.rounds - 1))
            save("kmc", results, {"threads": full_threads})
            print_table("merkat and KMC, all reads (6.76 Gbp, gzip)", results)

    shutil.rmtree(TMP, ignore_errors=True)
    print(f"\nSaved {args.output}")


if __name__ == "__main__":
    main()
