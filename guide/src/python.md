# Python

## Install

You need Python 3.11 or newer.

```sh
pip install merkat
```

Some functions return NumPy arrays. They need NumPy, which you install separately.

## Count k-mers in memory

```python
import merkat

counts = merkat.count_files(["R1.fastq.gz", "R2.fastq.gz"], k=31)

len(counts)                                # the number of different k-mers
counts["ACGTACGTACGTACGTACGTACGTACGTACG"]  # the count of one k-mer
counts.top_k(20)                           # the 20 most common k-mers
counts.histogram()                         # pairs of a count and a number of k-mers
```

A k-mer that is not in the files has a count of 0.

To count sequences that you already have in Python, use `count_records`:

```python
counts = merkat.count_records(["ACGTTGCA", "ACGTTNCA"], k=5)
counts.to_dict()
```

`to_dict()` makes a Python object for every k-mer, which is slow and uses a lot of memory
for large files. Use `to_numpy()` instead:

```python
kmers, values = counts.to_numpy(min_count=2)
```

## Count to a file

For large files, write the counts to a [database](databases.md) and set the memory:

```python
merkat.count_files_to_disk(
    ["R1.fastq.gz", "R2.fastq.gz"],
    "counts.merkat",
    k=31,
    memory="4G",
)
```

Then open the database. merkat does not load all of it into memory:

```python
with merkat.open_database("counts.merkat") as db:
    db["ACGTACGTACGTACGTACGTACGTACGTACG"]
    db.get_many(["ACGTACGTACGTACGTACGTACGTACGTACG", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"])
```

`get_many` is much faster than many single lookups.

To get the count of every k-mer in a sequence, in order, use `counts_along`. If you have
many sequences, use `counts_along_many`:

```python
db = merkat.open_database("counts.merkat")
db.counts_along("ACGTACGTACGTACGTACGTACGTACGTACGTT")
```

## Other tasks

These functions do the same as the commands in the guides:

```python
# Remove reads that have a k-mer in the database
merkat.filter_reads("human.merkat", "reads.fastq.gz", "clean.fastq.gz", max_kmers=0)

# Write the count of every k-mer in every read
merkat.profile("counts.merkat", "reads.fastq.gz", "profile.tsv")

# Combine databases
merkat.ops("a - b", {"a": "x.merkat", "b": "y.merkat"}, "rest.merkat")

# Compare samples
kmers, table = merkat.matrix(["a.merkat", "b.merkat"], min_samples=2)

# Convert a file
merkat.convert("counts.merkat", "counts.kff")
```

The guides explain what each function does:

<div class="cards">

- [Filter reads](filter.md)

  `filter_reads` and `profile`

- [Combine databases](combine.md)

  `ops`

- [Compare samples](compare.md)

  `matrix`

- [Use files from other tools](other-tools.md)

  `convert`

</div>

## What needs the command line

The Python library cannot do these tasks. Use the command line for them:

- Count CRAM files that need a reference genome.
- Count only a set of k-mers (`merkat count --only`).
- Compare samples straight from sequence files (`merkat matrix -k`).
- Make a file for Smudgeplot (`merkat hetmers`).

## Threads

merkat uses all processor cores. Set `threads=` to use fewer.

Several Python threads can use the same `Database` at the same time. Do not add sequences
to a `Counter` while another thread uses it: merkat raises a `RuntimeError`.
