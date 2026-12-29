# Read a database

A database is a file with k-mers and their counts. You make one with
`--format binary`:

```sh
merkat count -k 31 --format binary reads.fastq.gz -o counts.merkat
```

## Look up k-mers

```sh
merkat query counts.merkat ACGTACGTACGTACGTACGTACGTACGTACG
```

merkat prints the k-mer, a tab and its count. The count is 0 if the k-mer is not in the
database. The k-mer must have the same length as the k-mers in the database.

To look up many k-mers, put them in a file, one per line:

```sh
merkat query counts.merkat -f kmers.txt -o found.tsv
```

<div class="columns">
<div>

For example, if `kmers.txt` has:

```text
ACGTT
TGCAA
GGGGG
```

</div>
<div>

then `found.tsv` has:

```text
ACGTT	3
TGCAA	2
GGGGG	0
```

</div>
</div>

merkat does not load the whole database, so the database can be larger than your
memory.

## Write the database as text

```sh
merkat dump counts.merkat -o counts.tsv
```

You can choose what to write:

| Option | Effect |
|---|---|
| `--min-count 2` | Write only k-mers with a count of 2 or more. |
| `--max-count 100` | Write only k-mers with a count of 100 or less. |
| `--prefix ACGT` | Write only k-mers that start with `ACGT`. |
| `--sorted` | Write k-mers in alphabetical order. |

`--prefix` compares the k-mers as the database stores them. By default, that is the
[canonical](first-count.md#understand-the-result) form.

## Make a histogram

```sh
merkat histogram counts.merkat -o counts.hist
```

Each line has a count, a tab and the number of different k-mers with that count.
merkat leaves out counts that no k-mer has. To include them, use `--full`.

## See what a database contains

```sh
merkat info counts.merkat
```

For the database from [Count your first k-mers](first-count.md), merkat prints:

```text
format	merkat 4
k	5
canonical	true
kmers	4
total	9
unique	0
largest	3
min_count	1
max_count	-
counted	4
counted_total	9
```

| Name | Meaning |
|---|---|
| `kmers` | The number of different k-mers in the database. |
| `total` | The sum of their counts. |
| `unique` | The number of k-mers with a count of 1. |
| `largest` | The largest count. |
| `min_count`, `max_count` | The limits you set when you made the database. `-` means no limit. |
| `counted`, `counted_total` | The same as `kmers` and `total`, but including the k-mers that the limits left out. |
