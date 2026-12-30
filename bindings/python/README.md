# merkat (Python bindings)

Python bindings for [merkat](https://github.com/nireo/merkat), a fast exact DNA
k-mer counter written in Rust.

## Usage

```python
import merkat

# Count directly from FASTA/FASTQ (plain or gzipped) or BAM files, on every core
counts = merkat.count_files(["R1.fastq.gz", "R2.fastq.gz"], k=31)

# Fast lookups directly in Rust memory (no Python dict needed)
print(len(counts))
print(counts["ACGTACGTACGTACGTACGTACGTACGTACG"])
print(counts.get_many(["ACGT...", "TGCA..."]))

# K-mer spectrum and most abundant k-mers
spectrum = counts.histogram()
top20 = counts.top_k(20)

# Single-pass bulk export into NumPy arrays (fixed-width ASCII bytes or packed uint64 for k <= 32)
keys, vals = counts.to_numpy(min_count=2)
packed_keys, packed_vals = counts.to_numpy(min_count=2, packed=True)

# Count huge datasets within a memory budget, then look k-mers up without loading them
distinct = merkat.count_files_to_disk(
    ["R1.fastq.gz", "R2.fastq.gz"],
    "counts.merkat",
    k=31,
    memory="2G",
)
with merkat.open_database("counts.merkat") as db:
    print(db["ACGTACGTACGTACGTACGTACGTACGTACG"])
    print(db.get_many(["ACGT...", "TGCA..."]))
    coverage = db.counts_along("ACGTACGT...")
    # Of many reads at once, on every core: a list for each, or the counts of
    # them all and where those of each end, as two uint64 buffers
    coverages = db.counts_along_many(reads)
    counts, ends = db.counts_along_many_buffer(reads)
    db.write_tsv("acgt.tsv", prefix="ACGT", sorted=True)  # the k-mers starting so
    for kmer, count in db.items():
        ...

# Reads of files, as `merkat profile` and `merkat filter` read them: a line of
# the counts of the k-mers of every read, or the reads kept, trimmed or masked
# by which of their k-mers are in a database. Outputs whose names end in .gz
# are compressed. Both return a ReadsSummary of what was read and written.
merkat.profile("counts.merkat", "reads.fastq.gz", "profile.tsv")
merkat.filter_reads("human.merkat", "reads.fastq.gz", "clean.fastq.gz", max_kmers=0)
merkat.filter_reads(db, [("r1.fq.gz", "r2.fq.gz")], ("out1.fq.gz", "out2.fq.gz"),
                    min_kmers=0.5)  # pairs, kept together; a float is a share
merkat.filter_reads(db, "reads.fq", "trimmed.fq", min_count=3, trim=True)

# Union, intersection and differences of databases (see `merkat ops --help`),
# by name: Database objects or paths. Returns the spectrum of the result.
spectrum = merkat.ops("(a + b) - c", {"a": "x.merkat", "b": "y.merkat", "c": "z.merkat"},
                      "out.merkat")
# Only the k-mers of c seen twice or more, and counts of at most 255
merkat.ops("a - c", {"a": "x.merkat", "c": "z.merkat"}, "out.merkat",
           input_min_count={"c": 2}, count_cap=255)

# A count matrix of databases, one for each sample, in one pass over them:
# NumPy arrays of the k-mers and of their counts (a row each, a column for each
# sample), or a TSV or .npy file. Samples are named, or named after their files.
kmers, counts = merkat.matrix(["a.merkat", "b.merkat", "c.merkat"], min_samples=2)
kmers, present = merkat.matrix({"x": "a.merkat", "y": db}, presence=True)
rows, kmers = merkat.matrix(["a.merkat", "b.merkat"], "matrix.npy", min_count=2)

# KMC databases, KFF files and FastK tables: counted straight into, and
# converted between them and merkat databases, as the extension or `to=` says
merkat.count_files_to_disk("reads.fastq.gz", "counts", k=31, format="kmc")
merkat.convert("counts.kmc_pre", "counts.ktab")
merkat.convert("counts.kmc_pre", "counts.kff", min_count=2)
merkat.convert("counts.kff", "counts.merkat")
```

## Notes

- Every function works on all cores unless `threads=` says otherwise, and
  `memory=` is three quarters of the machine's unless set.
- `Counter` is **not** safe for concurrent mutation and reading from multiple
  Python threads; concurrent access raises `RuntimeError` via PyO3's borrow
  checker.
- `to_dict()`, `items()`, `keys()`, and `iter(counter)` materialize Python
  objects for every matching k-mer. For large datasets, prefer `to_numpy()`,
  `histogram()`, `top_k()`, `get_many()`, or `write_binary()` + `open_database()`.
- A `Database` can be used from several threads at the same time. Look many
  k-mers up in one call: that is much faster, above all when the database does
  not fit in memory. `counts_along_many` of 100,000 reads of 100 bases takes
  0.11 s, against 4.2 s for `counts_along` of each (0.07 s as buffers).
- `profile` and `filter_reads` look k-mers up with `memory=` 1 GiB unless set, or
  twice the size of the database, but no more than a quarter of the machine's.
- Wheels target Python's `abi3` (3.11+) limited API (standard GIL builds).

## Development

```sh
cd bindings/python
maturin develop --release
pytest
```
