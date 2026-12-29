# R

## Install

You need [Rust](https://rustup.rs) 1.95 or newer. Download merkat and install the package:

```sh
git clone https://github.com/nireo/merkat
cd merkat
R CMD INSTALL bindings/r
```

## Count k-mers in memory

```r
library(merkat)

counts <- merkat_count_files(c("R1.fastq.gz", "R2.fastq.gz"), k = 31)

length(counts)                               # the number of different k-mers
counts["ACGTACGTACGTACGTACGTACGTACGTACG"]    # the count of one k-mer
merkat_top_k(counts, 20)                     # the 20 most common k-mers
merkat_histogram(counts)                     # how many k-mers have each count
```

A k-mer that is not in the files has a count of 0.

To get the k-mers as a data frame:

```r
df <- as.data.frame(counts, min_count = 2)
```

Set `min_count` for large files. R keeps every k-mer as a separate string, which uses a
lot of memory.

## Count to a file

For large files, write the counts to a [database](databases.md) and set the memory:

```r
merkat_count_files_to_disk(
  c("R1.fastq.gz", "R2.fastq.gz"),
  output = "counts.merkat",
  k = 31,
  memory = "4G"
)
```

Then open the database. merkat does not load all of it into memory:

```r
db <- merkat_open_database("counts.merkat")
db[c("ACGTACGTACGTACGTACGTACGTACGTACG", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")]
merkat_database_counts_along(db, "ACGTACGTACGTACGTACGTACGTACGTACGTT")
merkat_database_close(db)
```

`merkat_database_counts_along` returns the count of every k-mer in a sequence, in order.
If you have many sequences, use `merkat_database_counts_along_many`.

## Other tasks

These functions do the same as the commands in the guides:

```r
# Remove reads that have a k-mer in the database
merkat_filter("human.merkat", "reads.fastq.gz", "clean.fastq.gz", max_kmers = 0)

# Write the count of every k-mer in every read
merkat_profile("counts.merkat", "reads.fastq.gz", "profile.tsv")

# Combine databases
merkat_ops("a - b", c(a = "x.merkat", b = "y.merkat"), output = "rest.merkat")

# Compare samples
m <- merkat_matrix(c("a.merkat", "b.merkat"), min_samples = 2)

# Convert a file
merkat_convert("counts.merkat", "counts.kff")
```

The guides explain what each function does:

<div class="cards">

- [Filter reads](filter.md)

  `merkat_filter` and `merkat_profile`

- [Combine databases](combine.md)

  `merkat_ops`

- [Compare samples](compare.md)

  `merkat_matrix`

- [Use files from other tools](other-tools.md)

  `merkat_convert`

</div>

## What needs the command line

The R library cannot do these tasks. Use the command line for them:

- Count CRAM files that need a reference genome.
- Count only a set of k-mers (`merkat count --only`).
- Compare samples straight from sequence files (`merkat matrix -k`).
- Make a file for Smudgeplot (`merkat hetmers`).

## Threads

merkat uses all processor cores. Set `threads` to use fewer.
