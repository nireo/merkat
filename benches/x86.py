#!/usr/bin/env python3
"""Measure merkat on an x86 server CPU (for example on Triton, or a Google
Colab runtime): what the instruction sets are worth, how it scales with threads,
and how far it is from KMC and MKC on the same machine.

    python3 benches/reads.py --fetch      # C. elegans SRR065390, 5 GB, once
    python3 benches/x86.py                # every experiment that fits
    python3 benches/x86.py --experiments isa threads --rounds 5

Experiments (each one interleaves its cases over --rounds rounds, after one that
is not timed):

  isa        the default build without AVX2 (sse2) and with the AVX2 it finds
             (found), and builds for x86-64-v3 (avx2) and native (AVX-512 where
             the CPU has it), on a plain FASTQ subset and on all reads, gzipped
  threads    merkat, KMC and MKC with 1, 2, 4, ... threads, on the subset
  kmc        merkat, KMC and MKC on all reads: with the memory they take by
             default, KMC also without temporary files (-r), and all within 4 GiB

merkat is the default build but for isa, as KMC is the binary its authors
release, and all get as many threads as there are CPUs. Before timing, every
build counts a small subset with --sorted, and the others too; the outputs must
be identical. After it, the histograms of all reads must be. Every run has the CPU
time that the hypervisor gave to others (steal) as a share of all, which says
how far to trust it. KMC is needed in target/compare/tools/kmc (or
--kmc), and MKC is left out unless it is in target/compare/tools/mkc (or --mkc).

--ram DIRECTORY keeps the reads, the temporary files and the output in a
directory in memory, such as /dev/shm, so that slow or shared disks are not what
is measured. Results are written to --output after each experiment.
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
PREBUILT = False
SKIP = []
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


def build(name, rustflags=None, source=ROOT):
    target = BUILDS / name
    if PREBUILT:
        return target / "release/merkat"
    environment = dict(os.environ, CARGO_TARGET_DIR=str(target))
    # Even if empty, it would replace the flags of .cargo/config.toml.
    environment.pop("RUSTFLAGS", None)
    if rustflags:
        environment["RUSTFLAGS"] = rustflags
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


def merkat_command(binary, inputs, threads, memory=None):
    limit = ["--memory", f"{memory}G", "--temp-dir", str(TMP)] if memory else []
    return [str(binary), "count", "-k", "31", "-t", str(threads), "--format", "binary",
            "--timings", *limit, *map(str, inputs), "-o", str(OUT / "x86.merkat")]


def kmc_command(kmc, inputs, threads, *extra):
    listing = WORK / f"x86-kmc-{len(inputs)}.lst"
    listing.write_text("".join(f"{path}\n" for path in inputs))
    return [str(kmc), "-k31", "-ci1", "-cs4294967295", "-fq", f"-t{threads}", "-hp", *extra,
            f"@{listing}", str(OUT / "x86_kmc"), str(TMP)]


def mkc_command(mkc, inputs, threads, *extra):
    return [str(mkc), "build", "-k", "31", "-t", str(threads), "-T", str(TMP), *extra,
            "-o", str(OUT / "x86.mkc"), *map(str, inputs)]


def cpu_times():
    """Jiffies that all CPUs had so far, and those of them that were stolen."""
    fields = read("/proc/stat", "cpu").splitlines()[0].split()[1:9]
    times = [int(field) for field in fields]
    return (sum(times), times[7]) if len(times) == 8 else (0, 0)


def clear():
    """Leave no output of a run for the next one to overwrite."""
    for path in [*OUT.glob("x86*"), *TMP.iterdir()]:
        shutil.rmtree(path) if path.is_dir() else path.unlink()


def run(cases, rounds):
    """Run (label, command, environment) cases in rotated order, `rounds`
    times after one untimed warm-up round."""
    cases = [case for case in cases if case[0] not in SKIP]
    results = {label: [] for label, _, _ in cases}
    for round_index in range(rounds + 1):
        shift = round_index % len(cases)
        for label, command, environment in cases[shift:] + cases[:shift]:
            saved = dict(os.environ)
            os.environ.update(environment)
            clear()
            total, stolen = cpu_times()
            try:
                result = measure(command)
            finally:
                os.environ.clear()
                os.environ.update(saved)
            total, stolen = (after - before for after, before in
                             zip(cpu_times(), (total, stolen)))
            result["steal"] = stolen / total if total else 0
            if round_index == 0:
                continue
            results[label].append(result)
            print(f"  {label}: {result['wall_seconds']:.2f} s wall, "
                  f"{result['user_seconds'] + result['system_seconds']:.1f} s CPU, "
                  f"{result['steal']:.1%} stolen", flush=True)
    return results


def summary(runs):
    walls = [run["wall_seconds"] for run in runs]
    cpus = [run["user_seconds"] + run["system_seconds"] for run in runs]
    return {
        "median_wall": statistics.median(walls),
        "min_wall": min(walls),
        "max_wall": max(walls),
        "max_steal": max(run["steal"] for run in runs),
        "median_cpu": statistics.median(cpus),
        "median_system": statistics.median(run["system_seconds"] for run in runs),
        "peak_rss_gib": max(run["peak_rss_bytes"] for run in runs) / 2**30,
    }


def print_table(title, results):
    print(f"\n{title}")
    print(f"  {'case':<28} {'wall med':>9} {'wall min':>9} {'wall max':>9} {'CPU med':>8} {'sys':>6} {'RSS GiB':>8}"
          f" {'steal':>6}  wall vs first")
    first = None
    for label, runs in results.items():
        if not runs:
            continue
        line = summary(runs)
        first = first or line
        relative = line["median_wall"] / first["median_wall"]
        print(f"  {label:<28} {line['median_wall']:>8.2f}s {line['min_wall']:>8.2f}s "
              f"{line['max_wall']:>8.2f}s "
              f"{line['median_cpu']:>7.1f}s {line['median_system']:>5.1f}s "
              f"{line['peak_rss_gib']:>8.2f} {line['max_steal']:>6.1%}  {relative:>6.2f}x")


def quietly(*command):
    subprocess.run([str(part) for part in command], check=True, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)


def digest(path):
    """SHA-256 of a file, in pieces: Linux counts the most memory this script
    ever had as the peak of every tool it starts after that."""
    found = hashlib.sha256()
    with open(path, "rb") as file:
        while piece := file.read(1 << 20):
            found.update(piece)
    return found.hexdigest()


def check_outputs(builds, kmc, mkc, sample):
    """Every build, and KMC, count the sample to the same sorted output."""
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
        digests[name] = digest(out)
        out.unlink()
    if kmc:
        out = OUT / "check-kmc.tsv"
        quietly(*kmc_command(kmc, [sample], 4))
        quietly(kmc.with_name("kmc_tools"), "transform", OUT / "x86_kmc", "dump", "-s", out)
        digests["kmc"] = digest(out)
        out.unlink()
    if mkc:
        out = OUT / "check-mkc.tsv"
        quietly(*mkc_command(mkc, [sample], 4))
        subprocess.run(f"'{mkc}' dump '{OUT / 'x86.mkc'}' | tr ' ' '\\t' | sort > '{out}'",
                       shell=True, check=True, env={**os.environ, "LC_ALL": "C"})
        digests["mkc"] = digest(out)
        out.unlink()
    for label, value in digests.items():
        print(f"  {label:<16} {value[:16]}")
    if len(set(digests.values())) != 1:
        sys.exit("outputs differ between builds; do not trust the timings")
    print("  all identical")
    return digests


def check_histograms(merkat, kmc, inputs, threads):
    """merkat and KMC find as many k-mers of every count in all reads."""
    clear()
    quietly(*merkat_command(merkat, inputs, threads))
    quietly(*kmc_command(kmc, inputs, threads))
    ours, theirs = OUT / "x86-ours.hist", OUT / "x86-theirs.hist"
    quietly(merkat, "histogram", OUT / "x86.merkat", "-o", ours)
    largest = int(ours.read_text().split()[-2])
    quietly(kmc.with_name("kmc_tools"), "transform", OUT / "x86_kmc", "histogram", theirs,
            f"-cx{largest}")
    rows = [[tuple(map(int, line.split())) for line in path.read_text().splitlines()]
            for path in (ours, theirs)]
    ours, theirs = ([row for row in found if row[1]] for found in rows)
    if ours != theirs:
        sys.exit("merkat and KMC counted differently; do not trust the timings")
    distinct, total = sum(row[1] for row in ours), sum(row[0] * row[1] for row in ours)
    print(f"\nmerkat and KMC agree: {distinct:,} distinct k-mers, {total:,} in all", flush=True)
    return {"distinct": distinct, "total": total}


def main():
    global DATA, INPUTS, OUT, TMP, PREBUILT, SKIP
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--experiments", nargs="+",
                        default=["isa", "threads", "kmc"], choices=["isa", "threads", "kmc"])
    parser.add_argument("--reads", type=positive, default=10_000_000,
                        help="reads in the plain FASTQ subset (default: 10M, 1 Gbp)")
    parser.add_argument("--threads", type=positive,
                        help="threads of both tools (default: as many as CPUs)")
    parser.add_argument("--rounds", type=positive, default=5)
    parser.add_argument("--ram", type=Path, metavar="DIRECTORY",
                        help="keep reads, temporary files and output here, in memory")
    parser.add_argument("--thread-counts", nargs="+", type=positive, metavar="T",
                        help="threads to scale over (default: 1, 2, 4, ... and --threads)")
    parser.add_argument("--skip", nargs="+", default=[], metavar="CASE",
                        help="cases to leave out, named as in the tables, such as sse2 'kmc -r'")
    parser.add_argument("--prebuilt", action="store_true",
                        help="use the builds that are in target/compare/x86 as they are")
    parser.add_argument("--kmc", type=Path, default=WORK / "tools/kmc/bin/kmc")
    parser.add_argument("--mkc", type=Path, default=WORK / "tools/mkc/mkc")
    parser.add_argument("--output", type=Path, default=WORK / "x86-results.json")
    args = parser.parse_args()

    missing = [name for name in FILES if not (DATA / name).exists()]
    if missing:
        sys.exit(f"missing {', '.join(missing)} under {DATA}; run benches/reads.py --fetch first")
    PREBUILT, SKIP = args.prebuilt, args.skip
    if args.ram:
        INPUTS, OUT, TMP = (args.ram / name for name in ("inputs", "out", "tmp"))
    for directory in (INPUTS, OUT, TMP, BUILDS):
        directory.mkdir(parents=True, exist_ok=True)
    if args.ram:
        for name in FILES:
            if not (INPUTS / name).exists():
                shutil.copy(DATA / name, INPUTS / name)
        DATA = INPUTS
    cpus = os.cpu_count() or 2
    threads = args.threads or cpus
    info = machine()
    print(f"{info.get('model', platform.processor())}: {cpus} CPUs, "
          f"{info['memory_bytes'] / 2**30:.0f} GiB, THP {info['thp_enabled'] or 'n/a'}")
    print(f"vector flags: {' '.join(info.get('vector_flags', [])) or 'n/a'}", flush=True)

    kmc = args.kmc.resolve() if args.kmc.exists() else None
    if not kmc:
        print(f"no KMC at {args.kmc}: it is left out")
    mkc = args.mkc.resolve() if args.mkc.exists() else None
    if mkc:
        version = subprocess.run([mkc, "--version"], capture_output=True, text=True).stdout
        info["mkc"] = version.strip()
        print(info["mkc"], flush=True)
    default = build("default")
    builds = {"found": default, "native": build("native", "-C target-cpu=native")}
    if X86:
        builds = {"sse2": default, "found": default,
                  "avx2": build("avx2", "-C target-cpu=x86-64-v3"), "native": builds["native"]}
    sample = subset(min(args.reads, 1_000_000))
    report = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "machine": info,
        "git": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                              text=True).stdout.strip(),
        "output_check": check_outputs(builds, kmc, mkc, sample),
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
        for what, inputs in (("plain", [reads]), ("gzip", full)):
            print(f"\n== isa: {what}, {threads} threads", flush=True)
            cases = [(name, merkat_command(binary, inputs, threads), environment(name))
                     for name, binary in builds.items()]
            results = run(cases, args.rounds)
            save(f"isa-{what}", results, {"threads": threads})
            print_table(f"instruction sets, {what} (native is AVX-512 if the flags above "
                        "list avx512f)", results)

    if "threads" in args.experiments:
        counts = args.thread_counts or sorted(
            {1, *[2**i for i in range(1, 8) if 2**i < threads], threads})
        print(f"\n== threads: {args.reads:,} reads, {counts}", flush=True)
        tools = {"merkat": lambda count: merkat_command(default, [reads], count),
                 "kmc": kmc and (lambda count: kmc_command(kmc, [reads], count)),
                 "mkc": mkc and (lambda count: mkc_command(mkc, [reads], count))}
        # All in one, so that whatever slows the machine down does so for all tools.
        cases = [(f"{tool} t{count}", command(count), {})
                 for count in counts for tool, command in tools.items() if command]
        results = run(cases, max(1, args.rounds - 2))
        for tool in tools:
            runs = {label: found for label, found in results.items() if label.startswith(tool)}
            if runs:
                save(f"threads-{tool}", runs)
                print_table(f"thread scaling, {tool}", runs)

    if "kmc" in args.experiments and kmc:
        if memory_gib < 24:
            sys.exit(f"{memory_gib:.0f} GiB of memory is too little to compare on all reads")
        print(f"\n== kmc: all reads, {threads} threads", flush=True)
        cases = [("merkat", merkat_command(default, full, threads), {}),
                 ("kmc", kmc_command(kmc, full, threads), {}),
                 ("kmc -r", kmc_command(kmc, full, threads, "-r"), {}),
                 ("merkat, 4 GiB", merkat_command(default, full, threads, 4), {}),
                 ("kmc, 4 GiB", kmc_command(kmc, full, threads, "-m4"), {})]
        if mkc:
            cases += [("mkc", mkc_command(mkc, full, threads), {}),
                      ("mkc, 4 GiB", mkc_command(mkc, full, threads, "-M", "4096"), {})]
        results = run(cases, args.rounds)
        save("kmc", results, {"threads": threads})
        print_table("merkat and others, all reads (6.76 Gbp, gzip)", results)
        report["agreement"] = check_histograms(default, kmc, full, threads)
        if mkc:
            quietly(*mkc_command(mkc, full, threads))
            report["agreement"]["mkc"] = subprocess.run(
                [mkc, "info", OUT / "x86.mkc"], capture_output=True, text=True, check=True).stdout
            print(f"MKC has:\n{report['agreement']['mkc']}")
        args.output.write_text(json.dumps(report, indent=2))

    shutil.rmtree(TMP, ignore_errors=True)
    print(f"\nSaved {args.output}")


if __name__ == "__main__":
    main()
