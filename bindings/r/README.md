# merkat (R bindings)

R bindings for [merkat](https://github.com/nireo/merkat), a fast exact DNA k-mer
counter written in Rust, built with [extendr](https://extendr.github.io).

## Installation

Requires Rust (`rustc` >= 1.95 and `cargo`):

```sh
R CMD INSTALL bindings/r
```

## Usage

```r
library(merkat)

# Count directly from FASTA/FASTQ (plain or gzipped) or BAM files, on every core
counts <- merkat_count_files(c("R1.fastq.gz", "R2.fastq.gz"), k = 31)
print(counts)
length(counts)

# Vectorized lookups directly in Rust memory (no R string interning overhead)
counts[c("ACGTACGTACGTACGTACGTACGTACGTACG", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")]
merkat_get(counts, c("ACGTACGTACGTACGTACGTACGTACGTACG"))

# K-mer spectrum and most abundant k-mers as data.frames
spectrum <- merkat_histogram(counts)
top20 <- merkat_top_k(counts, 20)

# Export filtered counts as a data.frame
df <- as.data.frame(counts, min_count = 2)

# Count huge datasets within a memory budget, then look k-mers up without loading them
distinct <- merkat_count_files_to_disk(
  c("R1.fastq.gz", "R2.fastq.gz"),
  output = "counts.merkat",
  k = 31,
  memory = "2G"
)

db <- merkat_open_database("counts.merkat")
merkat_database_header(db)
db[c("ACGTACGTACGTACGTACGTACGTACGTACG", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")]
coverage <- merkat_database_counts_along(db, "ACGTACGTACGTACGTACGTACGTACGTACGTT")
coverages <- merkat_database_counts_along_many(db, reads)  # a vector for each, on every core
chunk <- merkat_database_read(db, n = 100000)
merkat_database_write_tsv(db, "acgt.tsv", prefix = "ACGT", sorted = TRUE)  # starting so
merkat_database_close(db)

# Reads of files, as `merkat profile` and `merkat filter` read them: a line of
# the counts of the k-mers of every read, or the reads kept, trimmed or masked
# by which of their k-mers are in a database (a merkat_database or a path).
# Outputs whose names end in .gz are compressed. Both return what was read and
# written, as c(reads = , bases = , kmers = , found = , written = , ...).
merkat_profile("counts.merkat", "reads.fastq.gz", "profile.tsv")
merkat_filter("human.merkat", "reads.fastq.gz", "clean.fastq.gz", max_kmers = 0)
merkat_filter("target.merkat", c("r1.fq.gz", "r2.fq.gz"), "out1.fq.gz",
              paired_output = "out2.fq.gz", min_share = 0.5)  # pairs, kept together
merkat_filter("counts.merkat", "reads.fq", "trimmed.fq", min_count = 3, trim = TRUE)

# Union, intersection and differences of databases (see `merkat ops --help`), by name;
# returns the spectrum of the result
spectrum <- merkat_ops("(a + b) - c", c(a = "x.merkat", b = "y.merkat", c = "z.merkat"),
                       output = "out.merkat")
# Only the k-mers of c seen twice or more, and counts of at most 255
merkat_ops("a - c", c(a = "x.merkat", c = "z.merkat"), output = "out.merkat",
           input_min_count = c(c = 2), count_cap = 255)

# A count matrix of databases, one for each sample, in one pass over them: an
# integer matrix with the k-mers as row names and the samples as column names
# (named, or after their files), or a TSV or .npy file
m <- merkat_matrix(c("a.merkat", "b.merkat", x = "c.merkat"), min_samples = 2)
present <- merkat_matrix(c("a.merkat", "b.merkat"), presence = TRUE)
counts <- merkat_matrix(Sys.glob("*.merkat"), kmers = FALSE)  # without row names, faster
merkat_matrix(Sys.glob("*.merkat"), output = "matrix.tsv", min_count = 2)

# KMC databases, KFF files and FastK tables: counted straight into, and
# converted between them and merkat databases, as the extension or `to` says
merkat_count_files_to_disk("reads.fastq.gz", output = "counts", k = 31, format = "kmc")
merkat_convert("counts.kmc_pre", "counts.ktab")
merkat_convert("counts.kmc_pre", "counts.kff", min_count = 2)
merkat_convert("counts.kff", "counts.merkat")
```

## Notes

- Every function works on all cores unless `threads` says otherwise, and
  `memory` is three quarters of the machine's unless set (1 GiB to look k-mers
  up in for `merkat_profile` and `merkat_filter`, or twice the size of the
  database, but no more than a quarter of the machine's).
- All k-mer counts and totals are returned as R `numeric` (`double`), which
  represents integers exactly up to $2^{53}$ without overflowing R's 32-bit
  `integer` type.
- `merkat_counter` keeps the hash table in Rust memory and frees it
  automatically when garbage-collected. For large read sets, avoid calling
  `as.data.frame(counts)` without `min_count`, since R interns every unique
  character string in its global `CHARSXP` cache.

## Testing

```sh
R CMD INSTALL bindings/r
Rscript bindings/r/tests/test_merkat.R
```
