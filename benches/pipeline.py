#!/usr/bin/env python3
"""Compare complete CLI runs of two kbolt builds on the Arabidopsis reference
and the synthetic read inputs (plain, gzip, and split into four gzip files)."""

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from dataset import ROOT, fasta_metadata, measure, positive, summarize


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def split_fastq(source, directory):
    """Split the fixed-width synthetic reads into four independent gzip files."""
    # generate_inputs.py uses 150 bases, 150 qualities, and seven structural bytes.
    record_size = 307
    records, remainder = divmod(source.stat().st_size, record_size)
    if remainder or records % 4:
        raise ValueError("expected the fixed-width sampled.fq from generate_inputs.py")
    paths = [directory / f"sampled-part-{index}.fq.gz" for index in range(4)]
    with source.open("rb") as incoming:
        for path in paths:
            remaining = records // 4 * record_size
            with path.open("wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=1) as out:
                    while remaining:
                        block = incoming.read(min(remaining, 1024 * 1024))
                        if not block:
                            raise ValueError("truncated synthetic FASTQ")
                        out.write(block)
                        remaining -= len(block)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/kbolt")
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--gzip-control", type=Path,
                        help="same source built with the previous miniz backend")
    parser.add_argument("--inputs", type=Path, default=ROOT / "target/read-profile/inputs")
    parser.add_argument("--reference", type=Path, default=ROOT / "data/arabidopsis/ncbi_dataset/data/GCF_000001735.4/GCF_000001735.4_TAIR10.1_genomic.fna")
    parser.add_argument("--runs", type=positive, default=3)
    parser.add_argument("--warmup", type=positive, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    binaries = {"current": args.binary.resolve(), "baseline": args.baseline.resolve()}
    if args.gzip_control:
        binaries["miniz-control"] = args.gzip_control.resolve()
    sampled_bases = (args.inputs / "sampled.fq").stat().st_size // 307 * 150
    homopolymer_bases = (args.inputs / "homopolymer.fq").stat().st_size // 307 * 150
    inputs = {
        "arabidopsis": ([args.reference.resolve()], fasta_metadata(args.reference)["bases"]),
        "sampled": ([args.inputs.resolve() / "sampled.fq"], sampled_bases),
        "sampled-gzip": ([args.inputs.resolve() / "sampled.fq.gz"], sampled_bases),
        "homopolymer": ([args.inputs.resolve() / "homopolymer.fq"], homopolymer_bases),
    }
    # Preparation is complete before warmups or measurements begin.
    split = split_fastq(inputs["sampled"][0][0], args.inputs.resolve())
    inputs["four-gzip-files"] = (split, sampled_bases)
    report = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "rustc": subprocess.check_output(["rustc", "-Vv"], text=True),
        "platform": platform.platform(),
        "binaries": {name: {"path": str(path), "sha256": digest(path)} for name, path in binaries.items()},
        "inputs": {name: {"bases": bases, "files": [{"path": str(path), "bytes": path.stat().st_size, "sha256": digest(path)} for path in paths]} for name, (paths, bases) in inputs.items()},
        "source_sha256": {str(path.relative_to(ROOT)): digest(path) for path in [ROOT / "Cargo.toml", ROOT / "Cargo.lock", *sorted((ROOT / "src").glob("*.rs"))]},
        "method": "warm cache; binary output to /dev/null; fresh processes; isolated, rotated rounds; all preparation outside timing; readers excluded from counting worker count",
        "warmup_runs": args.warmup,
        "cases": [],
    }

    def add_case(workload, binary, workers, readers=None):
        command = [str(binaries[binary]), "count", "-k", "31", "-t", str(workers), "--format", "binary", "--timings"]
        if readers is not None:
            command += ["--readers", str(readers)]
        command += [str(path) for path in inputs[workload][0]]
        report["cases"].append({"workload": workload, "binary": binary, "workers": workers, "readers": readers, "command": command, "runs": []})

    for workload in inputs:
        if workload == "four-gzip-files":
            add_case(workload, "baseline", 8)
            for readers in [1, 2, 4]:
                add_case(workload, "current", 8, readers)
        else:
            for binary in ["baseline", "current"]:
                for workers in [1, 2, 4, 8]:
                    add_case(workload, binary, workers)
    if args.gzip_control:
        for workers in [1, 4, 8]:
            add_case("sampled-gzip", "miniz-control", workers)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for case in report["cases"]:
        for _ in range(args.warmup):
            measure(case["command"])
        print("warm", case["workload"], case["binary"], case["workers"], case["readers"], flush=True)
    for index in range(args.runs):
        cases = report["cases"]
        offset = index % len(cases)
        for case in cases[offset:] + cases[:offset]:
            result = measure(case["command"])
            case["runs"].append(result)
            case["summary"] = summarize(case["runs"], inputs[case["workload"]][1])
            print(index + 1, case["workload"], case["binary"], case["workers"], case["readers"], f"{result['wall_seconds']:.4f}s", flush=True)
            args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
