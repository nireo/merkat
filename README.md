# merkat

merkat counts k-mers in DNA: every substring of length k, and how often it
occurs. Counts are exact. It reads FASTA and FASTQ, gzipped or not, and BAM,
and works from the command line, Rust, Python, R, C and C++.

It is made for ordinary machines. It stays within the memory you give it, and
puts what does not fit in a temporary file.

## Benchmarks

Counting the 31-mers of 28.8 Gbp of human reads (NA12878) within 4 GiB of
memory, at 8 threads on an Apple M5 with 24 GB:

![Wall time, CPU time and peak memory of merkat, KMC and FastK counting 31-mers in 28.76 Gbp of human reads within 4 GiB of memory](docs/benchmark-human.png)

| | Wall time | Peak memory |
|---|---:|---:|
| merkat | **35.4 s** | 3.3 GiB |
| KMC | 161.8 s | 3.8 GiB |
| FastK | 317.3 s | 5.9 GiB |

Against KMC on C. elegans reads, on the same machine:

| | merkat | KMC |
|---|---:|---:|
| Counting 6.76 Gbp of reads | **7.1 s** | 33.6 s |
| Looking up one k-mer | **108 ns** | 247 ns |
| Filtering 10 million reads by a database | **6.4 s** | 20.5 s |
| Union of two databases | **1.5 s** | 6.5 s |
| Converting a KMC database to KFF | **0.7 s** | 2.0 s |

Counting the same reads on an x86 server, with 8 threads on 4 cores of an Intel
Xeon (Broadwell) at 2.2 GHz:

| | merkat | [MKC](https://github.com/iczelia/mkc) | KMC |
|---|---:|---:|---:|
| Wall time | **30.4 s** | 58.0 s | 100.3 s |
| Peak memory | 5.8 GiB | **0.8 GiB** | 11.2 GiB |
| Wall time within 4 GiB | **30.9 s** | 57.6 s | 98.8 s |

And with 44 threads on 22 cores of an AMD EPYC 9B14 (Genoa):

| | merkat | MKC | KMC |
|---|---:|---:|---:|
| Wall time | **5.1 s** | 14.3 s | 22.5 s |
| Peak memory | 6.9 GiB | **1.3 GiB** | 11.2 GiB |
| Wall time within 4 GiB | **4.5 s** | 14.3 s | 25.1 s |

These reads are gzipped. On a single uncompressed file, merkat gains little from
more than 8 threads, and MKC is faster from 16 on.

[docs/benchmarks.md](docs/benchmarks.md) has all the numbers and how they were
measured.

## Usage

```sh
cargo install --path .

# Count, as KMER<TAB>COUNT
merkat count -k 31 sample_R1.fastq.gz sample_R2.fastq.gz -o counts.tsv

# The reads of a BAM file, each once; also from a pipe
merkat count -k 31 aligned.bam -o counts.tsv

# To a database, within 4 GiB of memory; then back to text, and its histogram
merkat count -k 31 --memory 4G --format binary reads.fastq.gz -o counts.merkat
merkat dump --min-count 2 --sorted counts.merkat > counts.tsv
merkat histogram counts.merkat > counts.hist

# Count only the k-mers of a panel, such as those of a pangenome graph: a
# row for each, in the memory of the panel
merkat count -k 31 --format binary panel.fa -o panel.merkat
merkat count -k 31 --only panel.merkat reads.fastq.gz -o panel-counts.tsv

# Look k-mers up in a database, which need not fit in memory
merkat query counts.merkat -f kmers.txt > found.tsv

# Combine databases: the k-mers of x or y, but not of contamination
merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=contamination.merkat -o clean.merkat

# Leave out the reads that have a k-mer of a database
merkat filter human.merkat reads.fastq.gz --max-kmers 0 -o clean.fastq.gz

# A count matrix: a row for each k-mer, a column for each sample
merkat matrix *.merkat -o matrix.tsv

# KMC databases and KFF files
merkat convert counts.kmc_pre -o counts.merkat
```

- A k-mer and its reverse complement count as one; `--forward` keeps them apart.
- All cores are used unless you set `-t`.
- The other commands are `info`, which says what a database holds, and
  `profile`, which writes the count of every k-mer of every read. `merkat
  <command> --help` explains each one, with examples.

## Python, R, C and C++

```sh
cd bindings/python && maturin develop --release
R CMD INSTALL bindings/r
make -C bindings/c install
```

```python
import merkat

counts = merkat.count_files(["sample_R1.fastq.gz", "sample_R2.fastq.gz"], k=31)
counts["ACGTACGTACGTACGTACGTACGTACGTACG"]
```

```r
library(merkat)

counts <- merkat_count_files(c("sample_R1.fastq.gz", "sample_R2.fastq.gz"), k = 31)
counts["ACGTACGTACGTACGTACGTACGTACGTACG"]
```

```cpp
#include <merkat.hpp>

merkat::Counter counts = merkat::count_files({"sample_R1.fastq.gz", "sample_R2.fastq.gz"}, 31);
counts["ACGTACGTACGTACGTACGTACGTACGTACG"];
```

They can do nearly all that the command line does; their READMEs show how, for
[Python](bindings/python/README.md), [R](bindings/r/README.md), and
[C and C++](bindings/c/README.md).

## Rust

```rust
use merkat::{Counter, StrandMode};

fn main() -> Result<(), merkat::Error> {
    let mut counter = Counter::new(3, StrandMode::Canonical)?;
    counter.add_record(b"ACGT")?;
    counter.add_record(b"acg")?;

    for (kmer, count) in counter.counts() {
        println!("{} {count}", String::from_utf8_lossy(&kmer)); // ACG 3
    }
    Ok(())
}
```

`ParallelCounter` counts on several threads and `DiskCounter` within a memory
limit. `Database` looks k-mers up in a file without loading it.

## Development

```sh
cargo test
cargo clippy --all-targets -- -D warnings
```

On x86-64, one build runs on every processor: its hot loops use AVX2 and BMI2
where it finds them when it runs (`MERKAT_NO_AVX2=1` turns that off). The rest
targets x86-64-v2 in this repository (SSE4.2 and POPCNT, any processor since
2009; see `.cargo/config.toml`), and the plain x86-64 level when installed with
`cargo install`. `RUSTFLAGS="-C target-cpu=native"` builds for one machine,
and is the only way to use AVX-512, though on the EPYC above that was no faster.
