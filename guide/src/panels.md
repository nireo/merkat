# Count only the k-mers you need

Sometimes you only want the counts of certain k-mers, such as those of a set of genes.
Put the sequences in a FASTA file and pass it with `--only`:

```sh
merkat count -k 31 --only genes.fa reads.fastq.gz -o counts.tsv
```

merkat counts the k-mers that are in `genes.fa` and skips all others. This usually
needs much less memory than counting everything. The file can also be a merkat database with the
same k.

The output has a line for every k-mer in `genes.fa`. If a k-mer is not in the reads,
its count is 0.

`--only` works for k up to 256.

## Get one line per sequence

Use `--per-sequence` to get one line for each sequence in the FASTA file:

```sh
merkat count -k 31 --only genes.fa --per-sequence reads.fastq.gz -o genes.tsv
```

| Column | Meaning |
|---|---|
| `sequence` | The name of the sequence. |
| `kmers` | The number of k-mers in the sequence. |
| `found` | How many of them are in the reads. |
| `min`, `median`, `mean` | The smallest, median and mean count of the k-mers. |
| `unique` | The number of k-mers that occur in only one place in the whole FASTA file. |
| `unique_found`, `unique_min`, `unique_median`, `unique_mean` | The same values as above, but only for the unique k-mers. |

Two similar genes share many k-mers. A read from one gene then also adds to the counts
of the other. The `unique` columns avoid this problem, because they use only k-mers that
belong to one place.

If a sequence has no unique k-mers, `unique_min`, `unique_median` and `unique_mean` are
`NA`.

## Example

This example uses `reads.fa` from [Count your first k-mers](first-count.md). Save this
text as `genes.fa`:

```text
>geneA
ACGTTG
>geneB
GGGGGG
```

Then run:

```sh
merkat count -k 5 --only genes.fa --sorted reads.fa
```

```text
AACGT	3
CAACG	2
CCCCC	0
```

`geneB` has only one distinct k-mer, `GGGGG`. merkat writes its canonical form,
`CCCCC`. It is not in the reads, so its count is 0.
