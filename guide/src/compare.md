# Compare samples

`merkat matrix` makes one table from several samples. The table has a row for each k-mer
and a column for each sample.

## From databases

```sh
merkat matrix a.merkat b.merkat c.merkat -o matrix.tsv
```

The columns get their names from the files. To choose a name, write it before the file:

```sh
merkat matrix liver=a.merkat heart=b.merkat -o matrix.tsv
```

The table looks like this:

| kmer | liver | heart |
|---|---:|---:|
| CGTTC | 0 | 1 |
| CAACG | 2 | 0 |
| AACGT | 3 | 1 |
| TGCAA | 2 | 1 |

Each row has a k-mer and its count in each sample. The count is 0 if the sample does not have
the k-mer. The rows are not in alphabetical order. In the file, tabs separate the columns.

## From sequences

You can also make the table without databases. Set `-k` and give the sequence files:

```sh
merkat matrix -k 31 genomes/*.fa.gz -o matrix.tsv
```

This is much faster when the samples have most of their k-mers in common, such as many
genomes of the same species.

If a sample has several files, give them the same name:

```sh
merkat matrix -k 31 a=a_1.fq.gz a=a_2.fq.gz b=b.fq.gz -o matrix.tsv
```

## Make the table smaller

| Option | Effect |
|---|---|
| `--min-count 2` | Treat a k-mer as missing from a sample if its count there is below 2. |
| `--min-samples 5` | Write only k-mers that at least 5 samples have. |
| `--max-samples 10` | Write only k-mers that at most 10 samples have. |
| `--presence` | Write 1 if the sample has the k-mer and 0 if not, instead of the count. |

## Open the table in NumPy

If the output file ends in `.npy`, merkat writes a NumPy file:

```sh
merkat matrix a.merkat b.merkat -o matrix.npy
```

```python
import numpy as np

table = np.load("matrix.npy", mmap_mode="r")
table["kmer"]    # the k-mers
table["counts"]  # a row for each k-mer, a column for each sample
```

`mmap_mode="r"` opens the file without loading all of it into memory.

With `--presence`, the second field is called `presence` and stores eight samples in each
byte. Use `np.unpackbits` to get one value per sample.
