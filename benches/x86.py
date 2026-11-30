#!/usr/bin/env python3
"""Estimate how kbolt does on an x86 server CPU before Triton (for example on
a Google Colab runtime): which instruction set to build for, how many tables,
whether huge pages help, how it scales with threads, and how far it is from
KMC on the same machine.

    python3 benches/reads.py --fetch      # C. elegans SRR065390, 5 GB, once
    python3 benches/x86.py                # every experiment that fits
    python3 benches/x86.py --experiments isa bits --rounds 5

Experiments (each one interleaves its cases over --rounds rounds):

  isa        builds for x86-64 (SSE2), x86-64-v3 (AVX2) and native (AVX-512
             where the CPU has it), on a plain FASTQ subset
  bits       KBOLT_TABLE_BITS 11 to 15 with the native build, on the subset
  threads    1, 2, 4, ... workers with the native build, on the subset
             (1 worker takes kbolt's serial path, not the parallel one)
  breakdown  a patched build that stops after extracting and hashing k-mers,
             or after buffering them, to show how much of the CPU time table
             updates take and so what vectorizing extraction could save
  huge       KBOLT_HUGE_PAGES on and off on all reads, at 10 and 11 table
             bits (at the default 13 bits C. elegans tables stay under 2 MiB
             and get no huge pages); needs about 12 GiB of memory
  kmc        kbolt and KMC on all reads, as benches/reads.py runs them;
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


def vmstat():
    fields = {}
    for line in read("/proc/vmstat").splitlines():
        name, _, value = line.partition(" ")
        if name.startswith(("thp_fault", "thp_split_pmd", "compact_stall")):
            fields[name] = int(value)
    return fields


def build(name, rustflags, source=ROOT):
    target = BUILDS / name
    environment = dict(os.environ, RUSTFLAGS=rustflags, CARGO_TARGET_DIR=str(target))
    print(f"building {name} ({rustflags or 'default flags'})", flush=True)
    subprocess.run(["cargo", "build", "--release", "--bin", "kbolt"], cwd=source,
                   env=environment, check=True)
    return target / "release/kbolt"


def breakdown_source():
    """A copy of the crate whose packed counting path stops early when
    KBOLT_EXP is 1 (extract and hash), 2 (extract) or 3 (extract, hash and
    buffer, then drop the buffers)."""
    source = BUILDS / "breakdown-src"
    shutil.rmtree(source, ignore_errors=True)
    source.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(ROOT / name, source / name)
    shutil.copytree(ROOT / "src", source / "src")
    # Benches and tests are not built, but Cargo.toml names the benches.
    shutil.copytree(ROOT / "benches", source / "benches", ignore=shutil.ignore_patterns("*.py", "__pycache__"))
    path = source / "src/parallel.rs"
    text = path.read_text()
    anchor = """            (Self::Packed(table), Buffers::Packed(buffers)) => {
                for record in batch.records() {"""
    if anchor not in text:
        sys.exit("breakdown: src/parallel.rs no longer has the packed counting loop this patch expects")
    patch = """            (Self::Packed(table), Buffers::Packed(buffers)) => {
                static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
                let mode = *MODE.get_or_init(|| {
                    std::env::var("KBOLT_EXP").ok().and_then(|v| v.parse().ok()).unwrap_or(0)
                });
                if mode == 3 {
                    for record in batch.records() {
                        visit_packed(record, k, strand, |key| {
                            table.push(buffers, key);
                            Ok(())
                        })?;
                    }
                    buffers.group.local.iter_mut().for_each(Vec::clear);
                    return Ok(());
                }
                if mode != 0 {
                    let mut sink = 0_u64;
                    for record in batch.records() {
                        visit_packed(record, k, strand, |key| {
                            sink ^= if mode == 1 { table.mixer.mix(key) } else { key };
                            Ok(())
                        })?;
                    }
                    std::hint::black_box(sink);
                    return Ok(());
                }
                for record in batch.records() {"""
    path.write_text(text.replace(anchor, patch, 1))
    return source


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


def kbolt_command(binary, inputs, threads, extra=()):
    return [str(binary), "count", "-k", "31", "-t", str(threads), "--format", "binary",
            "--timings", *extra, *map(str, inputs), "-o", str(OUT / "x86.kbolt")]


def run(cases, rounds, track_vmstat=False):
    """Run (label, command, environment) cases in rotated order, `rounds`
    times after one untimed warm-up round."""
    results = {label: [] for label, _, _ in cases}
    for round_index in range(rounds + 1):
        shift = round_index % len(cases)
        for label, command, environment in cases[shift:] + cases[:shift]:
            saved = dict(os.environ)
            os.environ.update(environment)
            try:
                before = vmstat() if track_vmstat else {}
                result = measure(command)
                if track_vmstat:
                    after = vmstat()
                    result["vmstat"] = {key: after[key] - before.get(key, 0) for key in after}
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
    """Every build, and every setting the experiments change, counts the
    sample to the same sorted output."""
    print("\nchecking that all builds and settings give identical output", flush=True)
    digests = {}
    settings = [("", {}), ("bits11", {"KBOLT_TABLE_BITS": "11"}), ("bits15", {"KBOLT_TABLE_BITS": "15"}),
                ("nohuge", {"KBOLT_HUGE_PAGES": "0"})]
    for name, binary in builds.items():
        for setting, environment in settings:
            if setting and name != "native":
                continue
            out = OUT / f"check-{name}-{setting or 'default'}.kbolt"
            command = [str(binary), "count", "-k", "31", "-t", "4", "--sorted", "--format", "binary",
                       str(sample), "-o", str(out)]
            completed = subprocess.run(command, env=dict(os.environ, **environment),
                                       capture_output=True, text=True)
            if completed.returncode:
                sys.exit(f"{name} {setting}: exit {completed.returncode}: {completed.stderr.strip()}")
            digests[f"{name} {setting}".strip()] = hashlib.sha256(out.read_bytes()).hexdigest()
            out.unlink()
    for label, value in digests.items():
        print(f"  {label:<16} {value[:16]}")
    if len(set(digests.values())) != 1:
        sys.exit("outputs differ between builds or settings; do not trust the timings")
    print("  all identical")
    return digests


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--experiments", nargs="+",
                        default=["isa", "bits", "threads", "breakdown", "huge", "kmc"],
                        choices=["isa", "bits", "threads", "breakdown", "huge", "kmc"])
    parser.add_argument("--reads", type=positive, default=10_000_000,
                        help="reads in the plain FASTQ subset (default: 10M, 1 Gbp)")
    parser.add_argument("--threads", type=positive,
                        help="kbolt workers (default: CPUs minus one on the subset, minus two on "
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
        builds = {"sse2": build("sse2", "-C target-cpu=x86-64"),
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
        cases = [(name, kbolt_command(binary, [reads], subset_threads), {})
                 for name, binary in builds.items()]
        results = run(cases, args.rounds)
        save("isa", results, {"threads": subset_threads})
        print_table("instruction sets (native is AVX-512 if the flags above list avx512f)", results)

    if "bits" in args.experiments:
        print(f"\n== bits: {args.reads:,} reads, {subset_threads} workers", flush=True)
        cases = [(f"bits{bits}" + (" (default)" if bits == 13 else ""),
                  kbolt_command(native, [reads], subset_threads), {"KBOLT_TABLE_BITS": str(bits)})
                 for bits in (13, 11, 12, 14, 15)]
        results = run(cases, args.rounds)
        save("bits", results, {"threads": subset_threads})
        print_table("table count (2^bits tables)", results)

    if "threads" in args.experiments:
        counts = sorted({1, *[2**i for i in range(1, 8) if 2**i < subset_threads], subset_threads})
        print(f"\n== threads: {args.reads:,} reads, workers {counts}", flush=True)
        cases = [(f"t{threads}" + (" (serial path)" if threads == 1 else ""),
                  kbolt_command(native, [reads], threads), {}) for threads in counts]
        results = run(cases, args.rounds)
        save("threads", results)
        print_table("thread scaling", results)

    if "breakdown" in args.experiments:
        threads = max(2, subset_threads)
        print(f"\n== breakdown: {args.reads:,} reads, {threads} workers", flush=True)
        patched = build("breakdown", "-C target-cpu=native", breakdown_source())
        modes = [("full count", "0"), ("extract + hash + buffer", "3"), ("extract + hash", "1"),
                 ("extract only", "2")]
        cases = [(label, kbolt_command(patched, [reads], threads), {"KBOLT_EXP": mode})
                 for label, mode in modes]
        results = run(cases, args.rounds)
        save("breakdown", results, {"threads": threads})
        print_table("where the CPU time goes (compare CPU med; table updates = full minus buffer)",
                    results)

    if "huge" in args.experiments:
        if memory_gib < 12:
            print(f"\n== huge: skipped, {memory_gib:.0f} GiB of memory is too little for all reads")
        else:
            print(f"\n== huge: all reads, {full_threads} workers", flush=True)
            cases = [(f"bits{bits} huge {state}",
                      kbolt_command(native, full, full_threads),
                      {"KBOLT_TABLE_BITS": str(bits), "KBOLT_HUGE_PAGES": value})
                     for bits in (10, 11) for state, value in (("on", "1"), ("off", "0"))]
            results = run(cases, max(2, args.rounds - 1), track_vmstat=True)
            save("huge", results, {"threads": full_threads})
            print_table("transparent huge pages (see thp_fault_alloc in the JSON)", results)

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
            cases = [("kbolt", kbolt_command(native, full, full_threads), {}), ("kmc", kmc, {})]
            results = run(cases, max(2, args.rounds - 1))
            save("kmc", results, {"threads": full_threads})
            print_table("kbolt and KMC, all reads (6.76 Gbp, gzip)", results)

    shutil.rmtree(TMP, ignore_errors=True)
    print(f"\nSaved {args.output}")


if __name__ == "__main__":
    main()
