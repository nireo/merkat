# merkat

merkat counts k-mers in DNA: every substring of length k, and how often it
occurs. Counts are exact. It reads FASTA and FASTQ, gzipped or not, BAM and
CRAM, and works from the command line, Rust, Python, R, C and C++.

It is made for ordinary machines. It stays within the memory you give it, and
puts what does not fit in a temporary file.

The [guide](https://nireo.github.io/merkat/) explains how to install merkat and use it.

## Benchmarks

![Wall time and peak memory of merkat, MKC, KMC 3 and FastK counting 31-mers on an AMD EPYC, an Intel Xeon and an Apple M5, there of a CRAM file too, and how many times faster merkat is than KMC 3 at lookups, filtering, unions and conversions](docs/benchmarks.png)

Within 4 GiB of memory on the EPYC, merkat counts the C. elegans reads in 4.5 s,
MKC in 14.3 s and KMC in 25.1 s. Of the CRAM file, KMC's time includes 95 s of
`samtools fasta`, since it does not read CRAM. [docs/benchmarks.md](docs/benchmarks.md)
has all the numbers and how they were measured.

## Usage

```sh
cargo install merkat

# Count, as KMER<TAB>COUNT
merkat count -k 31 sample_R1.fastq.gz sample_R2.fastq.gz -o counts.tsv

# The reads of a BAM file, each once; also from a pipe
merkat count -k 31 aligned.bam -o counts.tsv

# Of a CRAM file, with the genome that it was compressed against
merkat count -k 31 --reference genome.fa aligned.cram -o counts.tsv

# To a database, within 4 GiB of memory; then back to text, and its histogram
merkat count -k 31 --memory 4G --format binary reads.fastq.gz -o counts.merkat
merkat dump --min-count 2 --sorted counts.merkat > counts.tsv
merkat histogram counts.merkat > counts.hist

# Count only the k-mers of a panel, such as those of a pangenome graph: a
# row for each, in the memory of the panel
merkat count -k 31 --only panel.fa reads.fastq.gz -o panel-counts.tsv

# A row for each gene instead: its k-mers found, the least, median and mean
# of their counts, and the same of the k-mers that no other place shares
merkat count -k 31 --only genes.fa --per-sequence reads.fastq.gz -o genes.tsv

# Either works on CRAM too, without making FASTQ of it first
merkat count -k 31 --only panel.fa --reference genome.fa aligned.cram -o panel-counts.tsv

# Look k-mers up in a database, which need not fit in memory
merkat query counts.merkat -f kmers.txt > found.tsv

# Combine databases: the k-mers of x or y, but not of contamination
merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=contamination.merkat -o clean.merkat

# Leave out the reads that have a k-mer of a database
merkat filter human.merkat reads.fastq.gz --max-kmers 0 -o clean.fastq.gz

# A count matrix: a row for each k-mer, a column for each sample
merkat matrix *.merkat -o matrix.tsv

# The same of sequences, with no databases: much faster for many genomes of a
# species
merkat matrix -k 31 genomes/*.fa.gz -o matrix.tsv

# KMC databases, KFF files and FastK tables, for Smudgeplot, GeneScope.FK
# and MerquryFK
merkat convert counts.kmc_pre -o counts.merkat
merkat count -k 31 reads.fastq.gz --format fastk -o counts.ktab

# Smudgeplot's pairs of k-mers a base apart, from any of those, as its own
# hetmers writes them
merkat hetmers counts.ktab -L 12 -o counts.smu
```

- A k-mer and its reverse complement count as one; `--forward` keeps them apart.
- All cores are used unless you set `-t`.
- `--only` counts the k-mers of a FASTA file or database that you give it, and
  passes over all others: for genotyping, gene copy numbers or screening. K-mers
  that the reads do not have get a count of 0.
- CRAM needs `--reference`, the genome that the reads were aligned to, as FASTA
  that is not compressed. Another genome than that is an error. What reads have
  in common with it is counted once rather than for each of them, which makes
  deep files fast. `count` and `matrix -k` read CRAM, from the command line and
  Rust; `filter` and `profile` do not yet.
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
and is the only way to use AVX-512, though on the EPYC above it was no faster.
