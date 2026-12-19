"""What the benchmarks here share: measuring a command, and summing up runs
(macOS and Linux)."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parent.parent


def positive(value):
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be greater than zero")
    return number


def nonnegative(value):
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("must be zero or greater")
    return number


def capture(*command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def fasta_metadata(path):
    digest = hashlib.sha256()
    records = bases = 0
    with path.open("rb") as source:
        for line in source:
            digest.update(line)
            if line.startswith(b">"):
                records += 1
            else:
                sequence = line.rstrip(b"\r\n")
                if sequence and not records:
                    raise ValueError("input must be an uncompressed FASTA file")
                bases += len(sequence)
    if not records:
        raise ValueError("input must contain at least one FASTA record")
    return {
        "path": str(path),
        "sha256": digest.hexdigest(),
        "bytes": path.stat().st_size,
        "records": records,
        "bases": bases,
    }


def measure(command):
    # wait4 gives this child's own peak RSS, rather than a cumulative maximum
    # across previous children. stderr goes to a file to avoid pipe deadlocks.
    with tempfile.TemporaryFile() as errors:
        started = time.perf_counter()
        with subprocess.Popen(
            command, cwd=ROOT, stdout=subprocess.DEVNULL, stderr=errors
        ) as child:
            while True:
                try:
                    _, status, usage = os.wait4(child.pid, 0)
                    break
                except InterruptedError:
                    continue
            elapsed = time.perf_counter() - started
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode:
                errors.seek(0)
                message = errors.read().decode(errors="replace").strip()
                raise RuntimeError(
                    f"merkat exited with {child.returncode}: {message}"
                )
            errors.seek(0)
            diagnostic = errors.read().decode(errors="replace")
    # Darwin reports bytes; Linux reports KiB.
    rss_bytes = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    result = {
        "wall_seconds": elapsed,
        "user_seconds": usage.ru_utime,
        "system_seconds": usage.ru_stime,
        "peak_rss_bytes": rss_bytes,
    }
    match = re.search(r"^timings: (.*)$", diagnostic, re.MULTILINE)
    if match:
        # Phases are printed as name=seconds, such as counting=1.5s.
        for name, value in re.findall(r"(\w+)=([0-9.]+)s\b", match.group(1)):
            if name != "total":
                result[f"{name}_seconds"] = float(value)
    return result


def wait_idle(percent, samples=2):
    """Block until the CPU has been at least `percent` idle for `samples`
    consecutive seconds, so that other jobs do not distort a timing."""

    def idle():
        if sys.platform == "darwin":
            # The second sample covers the interval; the first is since boot.
            top = capture("top", "-l", "2", "-n", "0", "-s", "1")
            return float(re.findall(r"([0-9.]+)% idle", top)[-1])
        def ticks():
            with open("/proc/stat") as stat:
                fields = [int(field) for field in stat.readline().split()[1:]]
            return fields[3] + fields[4], sum(fields)
        (idle_before, total_before) = ticks()
        time.sleep(1)
        (idle_after, total_after) = ticks()
        return 100 * (idle_after - idle_before) / max(1, total_after - total_before)

    quiet = 0
    while quiet < samples:
        quiet = quiet + 1 if idle() >= percent else 0


def summarize(runs, bases):
    times = [run["wall_seconds"] for run in runs]
    median = statistics.median(times)
    result = {
        "median_seconds": median,
        "mean_seconds": statistics.mean(times),
        "stdev_seconds": statistics.stdev(times) if len(times) > 1 else 0,
        "min_seconds": min(times),
        "max_seconds": max(times),
        "median_million_bases_per_second": bases / median / 1e6,
        "max_peak_rss_bytes": max(run["peak_rss_bytes"] for run in runs),
    }
    for phase in ("splitting", "counting_and_output", "counting", "finishing", "output"):
        key = f"{phase}_seconds"
        if all(key in run for run in runs):
            result[f"median_{key}"] = statistics.median(run[key] for run in runs)
    return result
