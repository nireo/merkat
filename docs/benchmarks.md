# Benchmarks

On an Apple M5 with 10 cores and 24 GB of memory, but for those [on x86
servers](#on-x86-servers). Counting is of canonical 31-mers at 8 threads, the
median of 3 runs.

![Wall time and peak memory of merkat, MKC, KMC 3 and FastK counting 31-mers on an AMD EPYC, an Intel Xeon and an Apple M5, there of a CRAM file too, and how many times faster merkat is than KMC 3 at lookups, filtering, unions and conversions](benchmarks.png)

## Human reads

NA12878 (28.8 Gbp, 8.19 billion distinct 31-mers), every tool limited to 4 GiB:

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **35.4 s** | 278 s | 3.3 GiB |
| KMC | 161.8 s | 811 s | 3.8 GiB |
| FastK | 317.3 s | 1430 s | 5.9 GiB |

## C. elegans reads

SRR065390 (6.76 Gbp, 488 million distinct 31-mers):

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **7.1 s** | 55 s | 5.7 GiB |
| KMC | 33.6 s | 210 s | 11.0 GiB |
| FastK | 44.1 s | 197 s | 9.9 GiB |

## On x86 servers

### 8 threads, Intel Broadwell

A Google Colab machine with 8 threads on 4 cores of an Intel Xeon (Broadwell) at
2.2 GHz, which has AVX2 but not AVX-512, and 50 GB of memory. merkat is the
default build, KMC the 3.2.4 binary that its authors release, and
[MKC](https://github.com/iczelia/mkc) is built from commit `7d9ebc2` and uses AVX2
too. The reads, the temporary files and the outputs were all in memory, so disks
play no part, and the files do not count as memory of the tools. Medians of 5
runs; other machines on the same hardware took at most 0.1% of the CPU time.

All C. elegans reads (6.76 Gbp, gzipped), 8 threads. merkat took turns first with
KMC and then with MKC, which left its own medians within 1% of each other; the
table has the first ones. The runs of merkat and KMC differ by less than 3%, and
those of MKC by about 4%, but for one that took 85 s. The peak memory of MKC is from
one more run. merkat and KMC find the same number of k-mers of every count, and MKC
finds as many distinct k-mers, and as many in all:

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **30.4 s** | 221 s | 5.8 GiB |
| KMC | 100.3 s | 718 s | 11.2 GiB |
| KMC, without temporary files (`-r`) | 101.4 s | 721 s | 13.9 GiB |
| MKC | 58.0 s | 428 s | **0.8 GiB** |
| merkat, within 4 GiB | **30.9 s** | 222 s | 2.6 GiB |
| KMC, within 4 GiB | 98.8 s | 683 s | 3.8 GiB |
| MKC, within 4 GiB | 57.6 s | 428 s | **0.8 GiB** |

The first 10 million reads (1 Gbp) as plain FASTQ. With 4 and 8 threads these are
medians of 5 runs in which the tools took turns, and with 1 and 2 of 3 runs of one
tool after the other. merkat reads the file on one thread more than it is told to
count on, which matters most for few threads:

| Threads | merkat | MKC | KMC |
|---:|---:|---:|---:|
| 1 | **13.2 s** | 48.3 s | 58.5 s |
| 2 | **5.4 s** | 24.3 s | 38.5 s |
| 4 | **3.9 s** | 12.8 s | 17.7 s |
| 8 | **3.8 s** | 10.5 s | 13.2 s |

KMC is at times much slower with 8 threads: three runs of it in a row took 25 to
39 s, for reasons we did not find, and are not in the table.

What the instruction sets are worth, at 8 threads. The default build finds AVX2
when it runs; `MERKAT_NO_AVX2` hides it. Runs on the plain reads differ by up to
12%, so the last two rows are as good as equal:

| | 1 Gbp, plain | 6.76 Gbp, gzipped |
|---|---:|---:|
| Default build, AVX2 hidden | 7.0 s | 53.8 s |
| Default build | 3.7 s | 30.5 s |
| Built for AVX2 (`x86-64-v3`) | 3.4 s | 28.9 s |
| Built for this processor (`native`) | 3.4 s | 28.4 s |

### 44 threads, AMD Genoa

The same programs and reads on a Colab machine with 44 threads on 22 cores of an AMD
EPYC 9B14, which has AVX-512, and 172 GB of memory. All tools took turns, and no CPU
time went to other machines. The counts agree as above.

All C. elegans reads (6.76 Gbp, gzipped), 44 threads, medians of 4 runs. Those of
merkat with its default memory took 4.7 to 5.3 s, and the others differ by less than
5%:

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **5.1 s** | 122 s | 6.9 GiB |
| MKC | 14.3 s | 266 s | **1.3 GiB** |
| KMC | 22.5 s | 258 s | 11.2 GiB |
| merkat, within 4 GiB | **4.5 s** | 130 s | 2.6 GiB |
| MKC, within 4 GiB | 14.3 s | 266 s | **1.2 GiB** |
| KMC, within 4 GiB | 25.1 s | 225 s | 3.7 GiB |

The first 10 million reads (1 Gbp) as one plain FASTQ file, medians of 2 runs. merkat
hardly gains from more than 8 threads here, and MKC overtakes it: a single thread
read and parsed the file in the version measured, where the threads that count do
now:

| Threads | merkat | MKC | KMC |
|---:|---:|---:|---:|
| 4 | **3.1 s** | 6.8 s | 10.7 s |
| 8 | **2.5 s** | 3.6 s | 6.3 s |
| 16 | 2.4 s | **2.2 s** | 4.4 s |
| 22 | 2.4 s | **1.9 s** | 4.0 s |
| 44 | 2.5 s | **1.9 s** | 3.6 s |

AVX-512 gains nothing over AVX2: on the gzipped reads the default build takes 4.8 s,
and those for `x86-64-v3` and `native` 4.7 s; on the plain ones all take 2.3 to 2.4 s.

`python3 benches/x86.py --ram /dev/shm/merkat` measures all of this.

## Small inputs

Wall time:

| Input | Threads | merkat | FastK | KMC | Jellyfish |
|---|---:|---:|---:|---:|---:|
| Arabidopsis genome, 120 Mbp | 1 | **0.80 s** | 6.52 s | 4.12 s | 29.4 s |
|  | 8 | **0.16 s** | 2.02 s | 1.60 s | 6.61 s |
| Synthetic reads, 134 Mbp | 1 | **0.27 s** | 2.08 s | 4.87 s | 6.29 s |
|  | 8 | **0.06 s** | 0.61 s | 1.63 s | 2.82 s |
| Same reads, gzipped | 1 | **0.27 s** | 2.38 s | 4.88 s | 6.64 s |
|  | 8 | **0.09 s** | 0.81 s | 1.94 s | 2.42 s |

## BAM

The first 10 million reads of NA12878 (1.5 Gbp, 852 million distinct 31-mers) in
an unaligned BAM file of 770 MB that `samtools import` made, counted into a
database on 10 threads, median of 3 runs. The counts are the same.

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **2.2 s** | 18 s | 2.1 GiB |
| KMC, `-fbam` | 7.7 s | 52 s | 8.5 GiB |

To a histogram, merkat takes 1.7 s, 1.8 s from the same reads as FASTQ compressed
by `bgzip`, and 1.4 s from uncompressed FASTQ.

## CRAM

The reads of NA12878 on chromosomes 1 to 4 (33.6 Gbp, 1.95 billion distinct
31-mers), 4.5 GB of the CRAM file of the 1000 Genomes high-coverage set, counted
into the format of each tool, every one limited to 4 GiB. KMC does not read CRAM,
so `samtools fasta`, on 8 threads too, writes FASTA for it first:

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **10.5 s** | 65 s | **2.4 GiB** |
| FastK | 147.3 s | 867 s | 6.6 GiB |
| samtools, then KMC | 241.4 s | 1094 s | 3.8 GiB |
| samtools, then merkat | 131.8 s | 287 s | 2.0 GiB |
| `samtools fasta` alone | 95.4 s | 176 s | 0.6 GiB |

merkat counts what reads share with the reference genome once for all of them, which
FASTA no longer tells. Its three runs took 9.5, 10.5 and 14.7 s, all with 61 to 65 s
of CPU time; those of the other tools differ by less than 5%. merkat and KMC find the
same number of k-mers of every count below 10,000, the most that was compared. FastK
counts secondary and supplementary alignments as reads too, so it does a little more.
merkat's peak memory is from later runs, three of CRAM and one of FASTA, since when it
sums the copies of k-mers that occur millions of times early; it is no slower for that.

KMC reads BAM as well, and samtools takes 22 s to write that without qualities. But
KMC hung on it, within 4 GiB and within 12. On a small part of it (5.7 million reads)
it hung in four runs of four within 4 GiB, and in none of three within 12.

## Looking k-mers up

In a database of 263 million 31-mers (C. elegans), half of them present. KMC
loads the database first; merkat opens it as it is, also if it does not fit in
memory.

| | merkat | KMC |
|---|---:|---:|
| Opening the database | **0.3 ms** | 193 ms |
| One k-mer | **108 ns** | 247 ns |
| In a batch | **53 ns** | |
| In a batch, 8 threads | **12 ns** | |
| Along reads, each | **45 ns** | 199 ns |

The human database above is 46.8 GB, twice the memory of this machine. It opens
at once, and looking up four million k-mers in it takes 6 seconds and 1 GB of
memory.

## Reads against a database

The first 10 million C. elegans R2 reads (100 bases each), against the
database of the R1 reads (263 million 31-mers, 1.7 GB,
already in memory), on all 10 cores, median of 3 runs. merkat writes the same
reads as KMC; its peak memory includes the 1.7 GB of the database, which it maps.

| | merkat | KMC |
|---|---:|---:|
| Reads with a k-mer in the database (`filter`) | **3.0 s**, 4.1 GB | 20.5 s, 4.7 GB |
| Cut short at the first k-mer of count < 2 (`--trim`) | **2.9 s**, 4.0 GB | 23.8 s, 4.8 GB |
| Masked (`--mask`) | **2.9 s**, 4.1 GB | 23.7 s, 4.8 GB |
| Counts of every k-mer of every read (`profile`) | 3.0 s, 4.1 GB | |

From gzip, `filter` takes 3.4 s, and 5.8 s writing gzip too. Within 1 GiB beside
the database (`-m 1G`) it takes about 4 s, and 2.6 GB in all.

Reads are cut into super-k-mers, and what is looked up in a bin of the database is
looked up at once. So a database need not stay in memory: that of CHM13 (2.4 billion
31-mers, 14.5 GB, on this machine of 24 GB) is read in order for each batch of
reads. Leaving out the reads that have any of its k-mers, one run each, to `/dev/null`:

| | One k-mer after the other | A bin at a time |
|---|---:|---:|
| 5 million C. elegans reads (0.5 Gbp) | 76 s | **5.7 s** |
| 50,000 simulated HiFi reads (0.75 Gbp) | 96 s | **6.7 s** |

FastK makes profiles as it counts (`-p`). Counting and then `profile`, on 4 threads
each, as it did not finish on 10 here, medians of 2 runs. merkat writes text, and FastK
its own compressed format:

| | k | merkat | FastK |
|---|---:|---:|---:|
| 5 million C. elegans reads | 31 | **2.6 s** | 8.2 s |
|  | 40 | **4.7 s** | 7.7 s |
| 50,000 simulated HiFi reads | 31 | **3.2 s** | 7.9 s |
|  | 40 | **5.8 s** | 8.1 s |

Databases that were converted from another format, and k-mers of more than 128 bases,
are still looked up one after the other, as before.

## Set operations

On the databases of the C. elegans R1 and R2 reads (263 and 330 million
31-mers), each writing a database, on all 10 cores. The tools take
turns, so neither finds the other's input in memory; with the inputs already
there, merkat takes 0.4 to 0.7 s. The results are the same.

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| Union, merkat | **1.53 s** | 4.8 s | 221 MB |
| Union, KMC | 6.47 s | 20.6 s | 2.4 GB |
| Intersection, merkat | **1.05 s** | 3.3 s | 148 MB |
| Intersection, KMC | 6.16 s | 16.8 s | 2.7 GB |
| Subtraction, merkat | **1.04 s** | 3.6 s | 176 MB |
| Subtraction, KMC | 6.25 s | 17.5 s | 2.6 GB |

## Count matrices

Of 8 samples, the first 10 million C. elegans R1 reads in 8 parts (87 million
31-mers each, 142 million in all): a row for every k-mer, with its count in each
sample, on all 10 cores, median of 3 runs.

| | Wall time | Peak memory |
|---|---:|---:|
| TSV (6.8 GB, to `/dev/null`) | 0.66 s | 148 MB |
| NumPy `.npy` (6.7 GB) | 1.13 s | 159 MB |
| `.npy`, `--packed` (3.4 GB) | 0.79 s | 144 MB |
| `.npy`, `--presence --packed` (1.3 GB) | 0.66 s | 132 MB |
| `--min-samples 8` (1.8 million rows) | 0.46 s | 86 MB |

Their union with `ops` takes 0.45 s, and the TSV on one core 3.4 s. Of 64
samples that share no k-mers (154 million), those of at least 2 are found in
0.31 s. MKMC, from KMC's authors, and kmtricks also make matrices, from reads;
they were not compared.

## Conversions

Of the database of the C. elegans R1 reads (263 million 31-mers), on all 10
cores: wall time and peak memory, the median of 3 runs, and
of one within 1 GiB. KMC converts between its databases and KFF files. Every
result holds the k-mers that were counted, as kmc_tools reads them.

| | merkat | merkat, `-m 1G` | KMC |
|---|---:|---:|---:|
| KMC to KFF | **0.70 s**, 486 MB | 0.70 s, 468 MB | 2.03 s, 585 MB |
| KFF to KMC | **1.17 s**, 2.6 GB | 1.73 s, 705 MB | 1.37 s, 770 MB |
| merkat to KMC | 1.43 s, 2.8 GB | 2.41 s, 725 MB | |
| merkat to KFF | 0.93 s, 31 MB | 0.92 s, 31 MB | |
| KMC to merkat | 0.92 s, 3.1 GB | 1.38 s, 525 MB | |
| KFF to merkat | 0.95 s, 3.0 GB | 1.35 s, 354 MB | |

Counting the R1 reads straight into a KMC database takes 4.9 s, and into a KFF
file 4.3 s, against 3.6 s into merkat's own, also within 1 GiB; KMC takes 22 s
for either.

## Longer k-mers

Counted to a histogram on all 10 cores, median of 3 runs: the first 10 million
C. elegans R1 reads (1 Gbp), and 1.6 million simulated 300-base reads (480
Mbp). The histograms are the same as KMC's.

| | k | merkat, `-m 1G` | KMC, `-m4` |
|---|---:|---:|---:|
| C. elegans reads | 41 | **0.96 s**, 0.7 GiB | 4.26 s, 3.6 GiB |
|  | 63 | **0.87 s**, 0.7 GiB | 3.38 s, 3.7 GiB |
| 300-base reads | 129 | **0.68 s**, 0.5 GiB | 3.68 s, 3.5 GiB |
|  | 200 | **0.58 s**, 0.4 GiB | 3.45 s, 3.6 GiB |
|  | 256 | **0.35 s**, 0.3 GiB | 2.55 s, 3.8 GiB |

## Only a panel's k-mers

A pangenome genotyper such as PanGenie wants the counts of the k-mers of its
graph in the reads of a sample, and nothing else. `merkat count --only` counts
only those of a database; Jellyfish does with `--if`, and KMC counts everything
and keeps the panel's. The panel is 1 kb of every 60 kb of CHM13 (45.0M
31-mers), the reads a quarter of NA12878 (7.2 Gbp, gzip), on 10 threads of an
Apple M5.

| | Time | Memory |
|---|---:|---:|
| merkat `count --only` | **6.7 s** | **0.7 GiB** |
| merkat `count`, then `ops` | 17.6 s | 6.5 GiB, and 17 GB on disk |
| KMC, then `kmc_tools` | 103.7 s | 7.9 GiB |
| Jellyfish `--if` | 132.9 s | 1.6 GiB |

All have the same counts of the 28.6M k-mers that the reads have, and merkat
and Jellyfish a count of zero for each of the others. Reading the reads and
finding their minimizers alone takes 3.4 s.

Longer k-mers, up to 256 bases, take as long. Of the same sequences and
reads, the 46.2M 63-mers of the panel take 7.4 s and 1.0 GiB, and its 45.1M
100-mers 6.9 s and 1.7 GiB, in one run of each.

## Running them

The scripts are in `benches/`: `reads.py` for the read sets, `compare.py` for
the small inputs, `lookups.py` for lookups, `setops.py` and `convert.py` for
set operations and conversions against KMC's, `cram.py` for CRAM, `panel.sh` for a panel's k-mers
(with `make_panel.py` for the panel), and `ab.py` to compare two builds of
merkat. `plot_summary.py` draws the figure above from the numbers here.
