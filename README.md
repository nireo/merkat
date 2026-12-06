# merkat

merkat counts k-mers in DNA: every substring of length k, and how often it
occurs. Counts are exact. It reads FASTA and FASTQ, gzipped or not, and works
from the command line, Rust, Python and R.

It is made for ordinary machines. It stays within the memory you give it, and
puts what does not fit in a temporary file.

## Benchmarks

Canonical 31-mers at 8 threads on an Apple M5 with 24 GB of memory, median of 3
runs.

**Human reads** (NA12878, 28.8 Gbp, 8.19 billion distinct 31-mers), every tool
limited to 4 GiB:

![Wall time, CPU time and peak memory of merkat, KMC and FastK counting 31-mers in 28.76 Gbp of human reads within 4 GiB of memory](docs/benchmark-human.png)

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **35.4 s** | 278 s | 3.3 GiB |
| KMC | 161.8 s | 811 s | 3.8 GiB |
| FastK | 317.3 s | 1430 s | 5.9 GiB |

**C. elegans reads** (SRR065390, 6.76 Gbp, 488 million distinct 31-mers):

![Wall time, CPU time and peak memory of merkat, KMC and FastK counting 31-mers in 6.76 Gbp of C. elegans reads](docs/benchmark.png)

| | Wall time | CPU time | Peak memory |
|---|---:|---:|---:|
| merkat | **7.1 s** | 55 s | 5.7 GiB |
| KMC | 33.6 s | 210 s | 11.0 GiB |
| FastK | 44.1 s | 197 s | 9.9 GiB |

**Small inputs**, wall time:

| Input | Threads | merkat | FastK | KMC | Jellyfish |
|---|---:|---:|---:|---:|---:|
| Arabidopsis genome, 120 Mbp | 1 | **0.80 s** | 6.52 s | 4.12 s | 29.4 s |
|  | 8 | **0.16 s** | 2.02 s | 1.60 s | 6.61 s |
| Synthetic reads, 134 Mbp | 1 | **0.27 s** | 2.08 s | 4.87 s | 6.29 s |
|  | 8 | **0.06 s** | 0.61 s | 1.63 s | 2.82 s |
| Same reads, gzipped | 1 | **0.27 s** | 2.38 s | 4.88 s | 6.64 s |
|  | 8 | **0.09 s** | 0.81 s | 1.94 s | 2.42 s |

**Looking k-mers up** in a database of 263 million 31-mers (C. elegans), half of
them present. KMC loads the database first; merkat opens it as it is, also if it
does not fit in memory.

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

**Reads against a database**: the first 10 million C. elegans R2 reads (100
bases each), against the database of the R1 reads (263 million 31-mers, 1.7 GB,
already in memory), on all 10 cores. merkat writes the same reads as KMC; its
peak memory includes the 1.7 GB of the database, which it maps.

| | merkat | KMC |
|---|---:|---:|
| Reads with a k-mer in the database (`filter`) | **6.4 s**, 2.3 GB | 20.5 s, 4.7 GB |
| Cut short at the first k-mer of count < 2 (`--trim`) | **6.4 s**, 2.3 GB | 23.8 s, 4.8 GB |
| Masked (`--mask`) | **6.4 s**, 2.3 GB | 23.7 s, 4.8 GB |
| Counts of every k-mer of every read (`profile`) | 6.4 s, 2.1 GB | |

From gzip, `filter` takes 7.4 s, and writing gzip too 9.0 s.

**Set operations** on the databases of the C. elegans R1 and R2 reads (263 and
330 million 31-mers), each writing a database, on all 10 cores. The tools take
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

**Count matrices** of 8 samples, the first 10 million C. elegans R1 reads in 8
parts (87 million 31-mers each, 142 million in all): a row for every k-mer,
with its count in each sample, on all 10 cores, median of 3 runs.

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

**Conversions** of the database of the C. elegans R1 reads (263 million
31-mers), on all 10 cores: wall time and peak memory, the median of 3 runs, and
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

**Longer k-mers**, counted to a histogram on all 10 cores, median of 3 runs:
the first 10 million C. elegans R1 reads (1 Gbp), and 1.6 million simulated
300-base reads (480 Mbp). The histograms are the same as KMC's.

| | k | merkat, `-m 1G` | KMC, `-m4` |
|---|---:|---:|---:|
| C. elegans reads | 41 | **0.96 s**, 0.7 GiB | 4.26 s, 3.6 GiB |
|  | 63 | **0.87 s**, 0.7 GiB | 3.38 s, 3.7 GiB |
| 300-base reads | 129 | **0.68 s**, 0.5 GiB | 3.68 s, 3.5 GiB |
|  | 200 | **0.58 s**, 0.4 GiB | 3.45 s, 3.6 GiB |
|  | 256 | **0.35 s**, 0.3 GiB | 2.55 s, 3.8 GiB |

## Usage

```sh
cargo install --path .

# Count, as KMER<TAB>COUNT
merkat count -k 31 sample_R1.fastq.gz sample_R2.fastq.gz -o counts.tsv

# Within 4 GiB of memory
merkat count -k 31 --memory 4G reads.fastq.gz -o counts.tsv

# To a compact database, and back to text; what it holds
merkat count -k 31 --format binary reads.fastq.gz -o counts.merkat
merkat dump --min-count 2 --sorted counts.merkat > counts.tsv
merkat dump --prefix ACGT counts.merkat > acgt.tsv
merkat info counts.merkat

# Look k-mers up in a database, which need not fit in memory
merkat query counts.merkat ACGTACGTACGTACGTACGTACGTACGTACG
merkat query counts.merkat -f kmers.txt > found.tsv

# Histogram (k-mer spectrum), from reads or from a database
merkat count -k 21 --histogram reads.hist reads.fastq.gz
merkat histogram counts.merkat > counts.hist

# Combine databases: the k-mers of both, and those of either but not of a third
merkat ops 'a * b' a=sample1.merkat b=sample2.merkat -o shared.merkat
merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=contamination.merkat -o clean.merkat
merkat ops 'a - b' a=x.merkat b=y.merkat --input-min-count b=2 --count-cap 255 -o out.merkat

# Reads against a database: those without any of its k-mers, of pairs of files,
# kept together; and the count of every k-mer of every read
merkat filter human.merkat r1.fq.gz r2.fq.gz --max-kmers 0 -o clean1.fq.gz -p clean2.fq.gz
merkat filter genome.merkat reads.fq.gz --min-count 3 --trim -o trimmed.fq
merkat profile counts.merkat reads.fq.gz -o profile.tsv

# A count matrix: a row for each k-mer, a column for each sample
merkat matrix *.merkat -o matrix.tsv
merkat matrix *.merkat -o matrix.npy --min-count 2 --min-samples 5

# KMC databases and KFF files, counted straight into or converted
merkat count -k 31 --format kmc reads.fastq.gz -o counts  # counts.kmc_pre, counts.kmc_suf
merkat count -k 31 --format kff reads.fastq.gz -o counts.kff
merkat convert counts.kmc_pre -o counts.merkat
merkat convert counts.merkat -o counts.kff --min-count 2
```

- A k-mer and its reverse complement count as one; `--forward` keeps them apart.
- `--min-count` and `--max-count` filter the output, and `--sorted` sorts it.
- `@files.txt` as an input reads the files listed in it, and `-` reads stdin.
- `query` reads a k-mer from the start of every line, and writes a count of 0 for
  those that are not there. Either strand finds a k-mer, unless it was counted
  with `--forward`. Many at a time are much faster than one by one, and `-m` sets
  how many if the database does not fit in memory.
- `filter` keeps the reads of which from `--min-kmers` to `--max-kmers` k-mers
  are found (a number, or with a decimal point a share, such as 0.5), a k-mer
  being found if its count is from `--min-count` to `--max-count`. `--trim` cuts
  every read short where its first k-mer that is not found starts, and `--mask`
  writes N for every base of those. With `-p`, the inputs are pairs of files,
  and the two reads of a pair are kept or left out together. Reads are written
  in their format, as they were read if they are kept whole. `profile` writes a
  line for every read: its name, and the count of each of its k-mers. Outputs
  ending in `.gz` are compressed.
- `ops` reads the databases once and loads none of them. `+` is a union, `*` an
  intersection, `-` leaves out the k-mers of the right, and `~` subtracts its
  counts. `*` goes first. Counts of k-mers on both sides are added by `+` and
  the smaller kept by `*`; `+[max]`, `*[sum]` and the like choose another of
  sum, min, max, left, right, and for `*`, diff. `--input-min-count` and
  `--input-max-count` take only the k-mers of some counts of an input (NAME=N,
  or N for all), and `--count-cap` writes larger counts of the result as the
  cap.
- `info` says what a database holds, a line each: its format, k, strands,
  k-mers, the sum and the largest of their counts, its limits on counts, and
  what was counted; of KMC databases and KFF files, their format, k, strands
  and k-mers. `dump --prefix` writes only the k-mers that start with some bases.
- `count` warns when the input has no k-mer.
- `matrix` reads the databases once, as `ops` does, and writes a row for every
  k-mer that from `--min-samples` to `--max-samples` of them have, with its count
  in each (0 if it is less than `--min-count`), or with `--presence` 1 or 0. A
  sample is named after its file, or `NAME=FILE` names it. The output is TSV,
  or with a `.npy` extension one NumPy structured array of fields `kmer` and
  `counts`, which `numpy.load(path, mmap_mode="r")` maps without reading it;
  `--packed` stores k-mers of up to 32 bases as 64-bit numbers. Rows are in
  the same order for all databases of the same k, but not sorted.
- `convert` reads merkat databases, KMC databases (of KMC 1 or 2, named by either
  file or by what their names start with) and KFF files of any kind of section,
  and writes any of them, as the output's extension or `--to` says. KMC holds
  k-mers of up to 256 bases, and counts up to 4294967295. KFF files are written
  as sorted sections with an index, which kmc_tools reads.
- All cores are used unless you set `-t`.
- Memory is limited when counting k up to 256; longer k-mers are counted in
  memory. `convert` stays within it for any k.

See `merkat <command> --help` for the rest.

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

A database is searched without loading it:

```rust
use merkat::Database;

fn main() -> std::io::Result<()> {
    let database = Database::open("counts.merkat")?.with_threads(8);
    let one = database.get(b"ACGTACGTACGTACGTACGTACGTACGTACG")?;
    let many = database.get_many(["ACGT...", "TGCA..."].map(str::as_bytes))?;
    let coverage = database.counts_along(b"ACGTACGT...")?; // every k-mer of a read
    let reads = database.counts_along_many([&b"ACGTACGT..."[..], b"TTGCA..."])?; // many reads
    println!("{one} {many:?} {coverage:?} {:?}", reads.get(0));
    Ok(())
}
```

`ParallelCounter` counts on several threads, `DiskCounter` within a memory limit,
`Database` looks k-mers up in a file without loading it, `Profile` and `Filter`
look up the reads of files in one, `SetOperation` combines databases, `Matrix` makes count matrices of them, and `Dump` exports them. `Convert` converts between merkat databases,
KMC databases and KFF files, and `Convert::from(counter)` writes what a `Counter`
counted as one of them, letting go of each table once it is written.

## Python

```sh
cd bindings/python && maturin develop --release
```

```python
import merkat

counts = merkat.count_files(["sample_R1.fastq.gz", "sample_R2.fastq.gz"], k=31)

counts["ACGTACGTACGTACGTACGTACGTACGTACG"]
spectrum = counts.histogram()
top20 = counts.top_k(20)
keys, values = counts.to_numpy(min_count=2, packed=True)

# Within a memory limit, to a database
merkat.count_files_to_disk("reads.fastq.gz", "counts.merkat", k=31, memory="2G")
with merkat.open_database("counts.merkat") as db:
    db["ACGTACGTACGTACGTACGTACGTACGTACG"]
    found = db.get_many(kmers)
    coverage = db.counts_along(read)
    coverages = db.counts_along_many(reads)
    for kmer, count in db.items():
        ...

# Reads against a database: those without its k-mers, and the counts along each
merkat.filter_reads("human.merkat", [("r1.fq.gz", "r2.fq.gz")], ("out1.fq.gz", "out2.fq.gz"), max_kmers=0)
merkat.profile(db, "reads.fq.gz", "profile.tsv")

# The k-mers of both, written to a database; returns their spectrum
merkat.ops("a * b", {"a": "x.merkat", "b": db}, "shared.merkat")

# A count matrix, as NumPy arrays: k-mers, and a row of counts for each
kmers, counts = merkat.matrix(["a.merkat", "b.merkat", "c.merkat"], min_samples=2)
merkat.matrix({"x": "a.merkat", "y": db}, "matrix.npy", min_count=2)

# KMC databases and KFF files, counted straight into or converted
merkat.count_files_to_disk("reads.fastq.gz", "counts", k=31, format="kmc")
merkat.convert("counts.kmc_pre", "counts.kff")
```

## R

```sh
R CMD INSTALL bindings/r
```

```r
library(merkat)

counts <- merkat_count_files(c("sample_R1.fastq.gz", "sample_R2.fastq.gz"), k = 31)

counts["ACGTACGTACGTACGTACGTACGTACGTACG"]
spectrum <- merkat_histogram(counts)
top20 <- merkat_top_k(counts, 20)
df <- as.data.frame(counts, min_count = 2)

# Within a memory limit, to a database
merkat_count_files_to_disk("reads.fastq.gz", output = "counts.merkat", k = 31, memory = "2G")
db <- merkat_open_database("counts.merkat")
db[c("ACGTACGTACGTACGTACGTACGTACGTACG")]
coverage <- merkat_database_counts_along(db, read)
coverages <- merkat_database_counts_along_many(db, reads)
chunk <- merkat_database_read(db, n = 100000)
merkat_database_close(db)

# Reads against a database: those without its k-mers, and the counts along each
merkat_filter("human.merkat", c("r1.fq.gz", "r2.fq.gz"), "out1.fq.gz",
              paired_output = "out2.fq.gz", max_kmers = 0)
merkat_profile("counts.merkat", "reads.fq.gz", "profile.tsv")

# The k-mers of both, written to a database; returns their spectrum
merkat_ops("a * b", c(a = "x.merkat", b = "y.merkat"), output = "shared.merkat")

# A count matrix: k-mers as row names, samples as column names
m <- merkat_matrix(c("a.merkat", "b.merkat", x = "c.merkat"), min_samples = 2)

# KMC databases and KFF files, counted straight into or converted
merkat_count_files_to_disk("reads.fastq.gz", output = "counts", k = 31, format = "kmc")
merkat_convert("counts.kmc_pre", "counts.kff")
```

Python and R use every core unless `threads` says otherwise.

## Development

```sh
cargo test
cargo clippy --all-targets -- -D warnings
```

`RUSTFLAGS="-C target-cpu=native"` builds for the machine's own vector
instructions. The benchmarks are in `benches/`: `reads.py` for the read sets,
`compare.py` for the small inputs, `lookups.py` for lookups, `setops.py` and
`convert.py` for set operations and conversions against KMC's, and `ab.py` to
compare two builds.
