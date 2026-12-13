#!/bin/bash
# Count only a panel's k-mers in reads, as a pangenome genotyper needs:
# PanGenie counts read k-mers that are in its graph with Jellyfish. Here
# Jellyfish (--if) and merkat (--only) count only the panel's k-mers, and
# merkat and KMC count every k-mer and then keep the panel's. All must agree.
#
#   python3 benches/make_panel.py CHM13.fa.gz target/panel/panel.fa   # once
#   benches/panel.sh R1.fq.gz R2.fq.gz LABEL
#
# Needs jellyfish on the PATH, KMC in target/compare/tools/kmc (see
# benches/compare.py) and a release build of merkat. Results are in
# target/panel/out-LABEL; the counts of every k-mer are deleted at the end,
# since on 7 Gbp of reads merkat's and KMC's alone take 45 GB.
#
# NA12878, a quarter of run SRR8848156 (7.2 Gbp, data/na12878_q), k = 31,
# Apple M5, 10 threads, 2026-12-13:
#   jellyfish --if panel.fa (-s 256M)       132.9 s wall  1131.6 s cpu  1.58 GB
#   merkat count --only panel.db               6.7 s wall    58.0 s cpu  0.69 GB
#   merkat count all + ops intersect          17.6 s wall    98.3 s cpu  6.53 GB
#   KMC count all + kmc_tools intersect      103.7 s wall   376.3 s cpu  7.89 GB
# All agree on the counts of the 28,581,157 panel k-mers in the reads, and
# Jellyfish and merkat --only on all 44,972,305 of the panel, zeros included.
# Decompressing one of the two files with gzip -dc takes 6 s.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
R1=$(realpath "$1"); R2=$(realpath "$2"); LABEL=$3; T=${THREADS:-10}
MERKAT=$ROOT/target/release/merkat
KMC=$ROOT/target/compare/tools/kmc/bin
WORK=$ROOT/target/panel
OUT=$WORK/out-$LABEL
mkdir -p "$OUT" "$WORK/tmp"
cd "$WORK"
measure() {  # name, command...: wall, user+sys and peak memory
  local name=$1; shift
  /usr/bin/time -l "$@" > "$OUT/$name.log" 2> "$OUT/$name.time"
  awk -v n="$name" '/real/{r=$1; u=$3; s=$5} /maximum resident/{m=$1}
    END{printf "%-22s wall %7.1f s   cpu %7.1f s   peak %6.2f GB\n", n, r, u+s, m/2^30}' "$OUT/$name.time"
}
cat "$R1" "$R2" > /dev/null   # into the page cache

# The panel in each tool's format, once
[ -f panel.db ] || "$MERKAT" count -k 31 --format binary panel.fa -o panel.db
[ -f panel_kmc.kmc_pre ] || "$KMC/kmc" -k31 -ci1 -fm -t$T panel.fa panel_kmc tmp > /dev/null 2>&1

# Jellyfish: two decompressors, one per file; a hash of 256M slots is 28%
# faster than one of 64M that the panel nearly fills
printf 'gzip -dc %s\ngzip -dc %s\n' "$R1" "$R2" > "$OUT/generators"
measure jellyfish-only-panel jellyfish count -m 31 -C -s 256M -t $T --if panel.fa \
  -G 2 -g "$OUT/generators" -o "$OUT/jf.jf"

# merkat: only the panel's, with a row for those that no read has
measure merkat-only-panel "$MERKAT" count -k 31 --only panel.db -t $T "$R1" "$R2" -o "$OUT/only.tsv"

# merkat: everything, then the panel's
measure merkat-count-all "$MERKAT" count -k 31 --format binary -t $T "$R1" "$R2" -o "$OUT/reads.db"
measure merkat-intersect "$MERKAT" ops 'r *[left] p' r="$OUT/reads.db" p=panel.db -o "$OUT/hits.db" -t $T

# KMC: everything, then the panel's
printf '%s\n%s\n' "$R1" "$R2" > "$OUT/inputs"
measure kmc-count-all "$KMC/kmc" -k31 -ci1 -cs4294967295 -fq -t$T @"$OUT/inputs" "$OUT/reads_kmc" tmp
measure kmc-intersect "$KMC/kmc_tools" -t$T simple "$OUT/reads_kmc" -ci1 panel_kmc -ci1 \
  intersect "$OUT/hits_kmc" -ocleft

# The same counts from each: of every k-mer of the panel from those that
# count only them, and of the k-mers that the reads have from all
export LC_ALL=C
jellyfish dump -c -t "$OUT/jf.jf" | sort > "$OUT/jf-all.tsv"
sort "$OUT/only.tsv" -o "$OUT/only-all.tsv"
awk '$2 > 0' "$OUT/jf-all.tsv" > "$OUT/jf.tsv"
"$MERKAT" dump "$OUT/hits.db" | sort > "$OUT/merkat.tsv"
"$KMC/kmc_dump" "$OUT/hits_kmc" /dev/stdout | sort > "$OUT/kmc.tsv"
wc -l < "$OUT/jf-all.tsv" | xargs echo "panel k-mers:"
wc -l < "$OUT/jf.tsv" | xargs echo "panel k-mers seen in the reads:"
cmp -s "$OUT/jf-all.tsv" "$OUT/only-all.tsv" && echo "merkat --only = jellyfish" || echo "merkat --only DIFFERS from jellyfish"
cmp -s "$OUT/jf.tsv" "$OUT/merkat.tsv" && echo "merkat = jellyfish" || echo "merkat DIFFERS from jellyfish"
cmp -s "$OUT/jf.tsv" "$OUT/kmc.tsv" && echo "kmc = jellyfish" || echo "kmc DIFFERS from jellyfish"
rm -f "$OUT"/reads.db "$OUT"/reads_kmc.* "$OUT"/jf.jf "$OUT"/*.tsv "$OUT"/hits.db "$OUT"/hits_kmc.*
