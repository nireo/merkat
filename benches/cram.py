#!/usr/bin/env python3
"""Compare merkat with FastK and KMC on the reads of a CRAM file.

    python3 benches/cram.py --fetch    # 5.4 GB, into data/na12878_cram
    python3 benches/cram.py

The reads are those of NA12878 on chromosomes 1 to 4 (GRCh38), 33.6 Gbp, of the
1000 Genomes high-coverage set: the start of the file, as it is there, and a
container that ends it. All of the genome would take KMC and FastK more disk than
most laptops have.

Every tool counts canonical 31-mers, those seen once too, into its own format,
on 8 threads and within 4 GiB of memory. merkat and FastK read CRAM themselves.
KMC does not, so samtools writes FASTA for it first, on as many threads: that is
timed too, by itself and as part of the whole. (KMC reads no pipes, and hung on the
BAM of these reads, which samtools writes faster.) merkat counts the same FASTA, for
comparison, and has to find what KMC does. FastK counts secondary and
supplementary alignments as reads as well, so it finds a few more k-mers.

Needs samtools and FastK on the PATH, KMC as benches/compare.py says, a release
build of merkat, and up to 90 GB of disk.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import urllib.request

from dataset import ROOT, measure, positive, wait_idle

DATA = ROOT / "data/na12878_cram"
CRAM, GENOME = DATA / "NA12878.chr1-4.cram", DATA / "GRCh38.chr1-4.fa"
WORK = ROOT / "target/cram"
BUCKET = "https://1000genomes.s3.amazonaws.com/"
SOURCES = [
    # Up to the first container of chromosome 5, as the index of the file has it.
    (CRAM, "1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram", 4_478_239_431),
    # Up to the header of chromosome 5.
    (GENOME, "technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa", 892_227_086),
]
END = bytes.fromhex("0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b")
PART = 32 << 20


def fetch(path, source, size):
    if path.exists():
        print(f"{path.name}: already present")
        return
    partial = path.with_name(path.name + ".part")
    with partial.open("wb") as out:
        out.truncate(size)

        def part(start):
            end = min(start + PART, size) - 1
            for attempt in range(8):
                try:
                    request = urllib.request.Request(BUCKET + source, headers={"Range": f"bytes={start}-{end}"})
                    with urllib.request.urlopen(request, timeout=60) as response:
                        content = response.read()
                    if len(content) == end + 1 - start:
                        os.pwrite(out.fileno(), content, start)
                        return
                except OSError:
                    time.sleep(2 + attempt)
            raise OSError(f"{path.name}: bytes {start}-{end} failed")

        with ThreadPoolExecutor(12) as pool:
            list(pool.map(part, range(0, size, PART)))
        if path == CRAM:
            os.pwrite(out.fileno(), END, size)
    partial.rename(path)
    print(f"{path.name}: downloaded")


def cache_reference():
    """The sequences under their checksums, where htslib and FastK look for them."""
    cache = WORK / "reference"
    if not cache.exists():
        making = cache.with_name("reference.part")
        making.mkdir(parents=True, exist_ok=True)
        for record in GENOME.read_bytes().split(b">")[1:]:
            sequence = b"".join(record.split(b"\n")[1:]).upper()
            (making / hashlib.md5(sequence).hexdigest()).write_bytes(sequence)
        making.rename(cache)
    os.environ["REF_PATH"] = os.environ["REF_CACHE"] = f"{cache}/%s"
    if not Path(f"{GENOME}.fai").exists():
        subprocess.run(["samtools", "faidx", GENOME], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fetch", action="store_true", help="download the reads and the genome, and exit")
    parser.add_argument("--merkat", type=Path, default=ROOT / "target/release/merkat")
    parser.add_argument("--kmc", type=Path, default=ROOT / "target/compare/tools/kmc/bin/kmc")
    parser.add_argument("--threads", type=positive, default=8)
    parser.add_argument("--memory", type=positive, default=4, help="GiB for every tool")
    parser.add_argument("--runs", type=positive, default=3)
    parser.add_argument("--idle", type=positive, metavar="P", help="wait until the CPU is P%% idle before each run")
    args = parser.parse_args()
    if args.fetch:
        DATA.mkdir(parents=True, exist_ok=True)
        for source in SOURCES:
            fetch(*source)
        return
    if not (CRAM.exists() and GENOME.exists()):
        sys.exit(f"no reads in {DATA}; run with --fetch first")
    out, tmp = WORK / "out", WORK / "tmp"
    for directory in (out, tmp):
        directory.mkdir(parents=True, exist_ok=True)
    cache_reference()

    if shutil.disk_usage(WORK).free < 90 << 30:
        sys.exit("this may take 90 GB of disk, and there is less")

    fasta, threads, memory = out / "reads.fa", str(args.threads), args.memory
    count = [args.merkat.resolve(), "count", "-k31", "-t", threads, "-m", f"{memory}G", "--temp-dir", tmp]
    commands = {
        "merkat": [*count, "--format", "binary", "--reference", GENOME, CRAM, "-o", out / "cram.merkat"],
        "fastk": ["FastK", "-k31", "-t1", f"-T{threads}", f"-M{memory}", f"-P{tmp}", f"-N{out / 'fastk'}", CRAM],
        "samtools fasta": ["samtools", "fasta", "-n", f"-@{threads}", "--reference", GENOME, "-o", fasta,
                           "-0", fasta, CRAM],
        "kmc, of fasta": [args.kmc, "-k31", "-ci1", "-cs4294967295", "-fa", f"-t{threads}", f"-m{memory}", "-hp",
                          fasta, out / "kmc", tmp],
        "merkat, of fasta": [*count, "--format", "binary", fasta, "-o", out / "fasta.merkat"],
    }
    results = {name: [] for name in commands}
    for run in range(args.runs):
        for name, command in commands.items():
            if args.idle:
                wait_idle(args.idle)
            result = measure([str(part) for part in command])
            if name == "fastk":
                # Not needed any more, and large.
                subprocess.run(["Fastrm", "-f", out / "fastk"], check=True, stdout=subprocess.DEVNULL)
            results[name].append(result)
            cpu = result["user_seconds"] + result["system_seconds"]
            print(f"run {run + 1}, {name}: {result['wall_seconds']:.1f} s, {cpu:.0f} s of CPU time, "
                  f"{result['peak_rss_bytes'] / 2**30:.2f} GiB", flush=True)

    def histogram(name):
        return subprocess.run([args.merkat.resolve(), "histogram", out / name], check=True, capture_output=True).stdout

    kmers = histogram("cram.merkat")
    if kmers != histogram("fasta.merkat"):
        sys.exit("merkat finds other k-mers in the CRAM file than in the FASTA made of it")
    subprocess.run([args.kmc.with_name("kmc_tools"), "-hp", "transform", out / "kmc", "histogram", out / "kmc.hist",
                    "-cx10000"], check=True, capture_output=True)
    rows = [line.split() for line in (out / "kmc.hist").read_text().splitlines()]
    theirs = {int(row[0]): int(row[1]) for row in rows if int(row[1])}
    ours = {int(row[0]): int(row[1]) for row in (line.split() for line in kmers.splitlines())}
    if {key: value for key, value in ours.items() if key < 10000} != {
            key: value for key, value in theirs.items() if key < 10000}:
        sys.exit("merkat and KMC find other k-mers")
    print(f"\nmerkat and KMC agree: {sum(ours.values()):,} different 31-mers, "
          f"{sum(count * number for count, number in ours.items()):,} in all")
    print("\nmedian wall and CPU seconds, peak GiB")
    middle = lambda values: sorted(values)[len(values) // 2]
    summary = {}
    for name, runs in results.items():
        summary[name] = [middle([run["wall_seconds"] for run in runs]),
                         middle([run["user_seconds"] + run["system_seconds"] for run in runs]),
                         max(run["peak_rss_bytes"] for run in runs) / 2**30]
    for tool in ("kmc", "merkat"):
        first, then = summary["samtools fasta"], summary[f"{tool}, of fasta"]
        summary[f"samtools fasta, then {tool}"] = [first[0] + then[0], first[1] + then[1], max(first[2], then[2])]
    for name, (wall, cpu, peak) in summary.items():
        print(f"  {name}: {wall:.1f} s, {cpu:.0f} s, {peak:.2f} GiB")
    (WORK / "results.json").write_text(json.dumps({"summary": summary, "runs": results}, indent=2))
    shutil.rmtree(tmp)
    shutil.rmtree(out)


if __name__ == "__main__":
    main()
