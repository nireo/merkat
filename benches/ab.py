#!/usr/bin/env python3
"""Compare builds of merkat (or any commands) on the same work, fairly.

    python3 benches/ab.py base=target/ab/base new=target/release/merkat \\
        --case 'arabidopsis: count -k 31 -t 8 --format binary -o {out} genome.fna'

Every round runs each build once on each case, in an order that rotates from
round to round, so that whatever changes with time (heat, clocks, the state of
the disk) falls on all builds alike. Before each run the machine is waited for
until it is idle. The first build is what the others are compared with: what
counts is the ratio between two runs of the same round, of which the median is
reported with the range that 95% of resampled medians fall in. A difference
whose range includes 1 has not been shown.

`{out}` stands for an output file, in a case or in a build, which is removed
after every run. A case
whose name ends in `!` is preceded by reading its inputs, so that they are in
the system's cache however large the outputs are. `{bin}` in a case, or a
build given as a whole command with `{args}`, can be used to compare different
programs.
"""

import argparse
import json
from pathlib import Path
import random
import re
import shlex
import statistics
import subprocess
import sys
import time

from dataset import ROOT, measure, positive, wait_idle

KEYS = ("wall_seconds", "cpu_seconds", "peak_rss_bytes")


def run(command, out):
    result = measure(command)
    result["cpu_seconds"] = result["user_seconds"] + result["system_seconds"]
    if out.exists() and out.is_file():
        result["output_bytes"] = out.stat().st_size
        out.unlink()
    return result


def median_range(values, seed=1):
    """The median, and the range of 95% of the medians of resampled values."""
    rng = random.Random(seed)
    medians = sorted(
        statistics.median(rng.choices(values, k=len(values))) for _ in range(2000)
    )
    return statistics.median(values), medians[50], medians[-51]


def report(case, builds, runs):
    first = builds[0]
    print(f"\n{case}")
    for build in builds:
        rows = runs[build]
        wall = [row["wall_seconds"] for row in rows]
        cpu = [row["cpu_seconds"] for row in rows]
        rss = max(row["peak_rss_bytes"] for row in rows) / 2**30
        size = rows[-1].get("output_bytes")
        line = (
            f"  {build:>10}  wall {statistics.median(wall):8.3f} s (min {min(wall):8.3f})"
            f"  cpu {statistics.median(cpu):8.2f} s  peak {rss:6.2f} GiB"
        )
        if size is not None:
            line += f"  output {size / 1e6:10.1f} MB"
        if build != first:
            for key, name in (("wall_seconds", "wall"), ("cpu_seconds", "cpu")):
                ratios = [row[key] / base[key] for row, base in zip(rows, runs[first])]
                middle, low, high = median_range(ratios)
                line += f"  {name} x{middle:.3f} [{low:.3f}, {high:.3f}]"
        print(line, flush=True)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("builds", nargs="+", help="name=path (the first is the baseline)")
    parser.add_argument("--case", action="append", required=True, help="name: arguments")
    parser.add_argument("--rounds", type=positive, default=7)
    parser.add_argument("--warmup", type=int, default=1, help="unmeasured rounds first")
    parser.add_argument("--rest", type=float, default=0.0, help="seconds between runs")
    parser.add_argument("--idle", type=float, default=70.0, help="idle CPU to wait for, in percent")
    parser.add_argument("--out", type=Path, default=ROOT / "target/ab/out")
    parser.add_argument("--json", type=Path, help="write every run there")
    args = parser.parse_args()
    builds = dict(build.split("=", 1) for build in args.builds)
    cases = {}
    for case in args.case:
        name, arguments = case.split(":", 1)
        cases[name.strip()] = arguments.strip()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    def command(build, case):
        text = cases[case].replace("{out}", str(args.out))
        target = builds[build]
        if "{args}" in target:
            return shlex.split(target.replace("{args}", text).replace("{out}", str(args.out)))
        if "{bin}" in text:
            return shlex.split(text.replace("{bin}", str(Path(target).resolve())))
        return [str(Path(target).resolve()), *shlex.split(text)]

    runs = {case: {build: [] for build in builds} for case in cases}
    names = list(builds)
    for round_ in range(-args.warmup, args.rounds):
        for at, case in enumerate(cases):
            order = names[(round_ + at) % len(names):] + names[: (round_ + at) % len(names)]
            for build in order:
                if case.endswith("!"):
                    for word in command(build, case):
                        path = Path(word)
                        if path != args.out and path.is_file() and path.stat().st_size > 2**20:
                            subprocess.run(["cat", str(path)], stdout=subprocess.DEVNULL, check=True)
                if args.rest:
                    time.sleep(args.rest)
                wait_idle(args.idle, samples=1)
                result = run(command(build, case), args.out)
                if round_ >= 0:
                    runs[case][build].append(result)
        print(f"round {round_ + 1}/{args.rounds}" if round_ >= 0 else "warm-up", file=sys.stderr, flush=True)
    for case in cases:
        report(case, names, runs[case])
    if args.json:
        args.json.write_text(json.dumps({"builds": builds, "cases": cases, "runs": runs}, indent=1) + "\n")


if __name__ == "__main__":
    main()
