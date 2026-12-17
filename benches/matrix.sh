#!/bin/bash
# A count matrix of the 31-mers of genomes: a database of each and a matrix of
# those, against counting all together with 'matrix -k'. Both must agree.
#
#   python3 benches/make_haplotypes.py REFERENCE.fa PHASED.vcf target/matrix/haplotypes 32   # once
#   benches/matrix.sh target/matrix/haplotypes/*.fa
#
# Needs a release build of merkat. The rows go to /dev/null, so that the disk
# is not what is measured; at the end both are written as sorted TSV for the
# first four files, and compared.
#
# 64 haplotypes of chromosome 22 (3.1 Gbp, of the first 32 samples of a
# pangenome's VCF on CHM13), 43 million rows, Apple M5, 10 threads,
# 2026-12-17:
#   count, then matrix    7.4 s wall   50 s user
#   matrix -k             1.4 s wall   12 s user
# Databases of reads gain no time, as errors leave few whole super-k-mers that
# samples share: 8 sets of 1.25 million reads of C. elegans take 1.5 s both
# ways.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
MERKAT=$ROOT/target/release/merkat
T=${THREADS:-10}
WORK=$(mktemp -d "${TMPDIR:-/tmp}/merkat-matrix.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
NPY=(--packed --format npy -t "$T")
databases() {
  for file in "$@"; do
    "$MERKAT" count -k 31 -t "$T" --format binary "$file" -o "$WORK/$(basename "$file").merkat"
  done
}
apart() { databases "$@"; "$MERKAT" matrix "$WORK"/*.merkat "${NPY[@]}" -o /dev/null; }
together() { "$MERKAT" matrix -k 31 "$@" "${NPY[@]}" -o /dev/null; }
TIMEFORMAT='%R s wall  %U s user'
cat "$@" > /dev/null   # into the page cache
for run in 1 2 3; do
  echo -n "count, then matrix:  "; time apart "$@"
  rm "$WORK"/*.merkat
  echo -n "matrix -k:           "; time together "$@"
done
FEW=("${@:1:4}")
databases "${FEW[@]}"
"$MERKAT" matrix "$WORK"/*.merkat -o - | tail -n +2 | LC_ALL=C sort > "$WORK/apart.tsv"
"$MERKAT" matrix -k 31 "${FEW[@]}" -o - | tail -n +2 | LC_ALL=C sort > "$WORK/together.tsv"
cmp "$WORK/apart.tsv" "$WORK/together.tsv" && echo "the same $(wc -l < "$WORK/apart.tsv" | xargs) rows of ${#FEW[@]} files"
