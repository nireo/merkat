# merkat (R bindings)

R bindings for [merkat](https://github.com/nireo/merkat), a fast exact DNA k-mer
counter written in Rust, built with [extendr](https://extendr.github.io).

## Installation

Requires Rust (`rustc` >= 1.85 and `cargo`):

```sh
R CMD INSTALL bindings/r
```

## Usage

```r
library(merkat)

# Count directly from FASTA/FASTQ files (plain or gzipped), on every core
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
chunk <- merkat_database_read(db, n = 100000)
merkat_database_close(db)

# Union, intersection and differences of databases (see ?merkat_ops), by name;
# returns the spectrum of the result
spectrum <- merkat_ops("(a + b) - c", c(a = "x.merkat", b = "y.merkat", c = "z.merkat"),
                       output = "out.merkat")

# A count matrix of databases, one for each sample, in one pass over them: an
# integer matrix with the k-mers as row names and the samples as column names
# (named, or after their files), or a TSV or .npy file
m <- merkat_matrix(c("a.merkat", "b.merkat", x = "c.merkat"), min_samples = 2)
present <- merkat_matrix(c("a.merkat", "b.merkat"), presence = TRUE)
counts <- merkat_matrix(Sys.glob("*.merkat"), kmers = FALSE)  # without row names, faster
merkat_matrix(Sys.glob("*.merkat"), output = "matrix.tsv", min_count = 2)

# KMC databases and KFF files: counted straight into, and converted between
# them and merkat databases, as the extension or `to` says
merkat_count_files_to_disk("reads.fastq.gz", output = "counts", k = 31, format = "kmc")
merkat_convert("counts.kmc_pre", "counts.kff", min_count = 2)
merkat_convert("counts.kff", "counts.merkat")
```

## Notes

- Every function works on all cores unless `threads` says otherwise, and
  `memory` is three quarters of the machine's unless set.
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
