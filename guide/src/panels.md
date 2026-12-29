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

This example counts the k-mers of two short genes in the reads from
[Count your first k-mers](first-count.md).

<div class="columns">
<div>

The genes, `genes.fa`:

```text
>geneA
ACGTTG
>geneB
GGGGGG
```

</div>
<div>

The reads, `reads.fa`:

```text
>read1
ACGTTGCA
>read2
ACGTTGCA
>read3
ACGTTNCA
```

</div>
</div>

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

With `--per-sequence`, the first columns of the result are:

| sequence | kmers | found | min | median | mean |
|---|---:|---:|---:|---:|---:|
| geneA | 2 | 2 | 2 | 2.5 | 2.50 |
| geneB | 2 | 0 | 0 | 0 | 0.00 |

## Speed

<table class="bars" style="--max: 132.9">
<caption>Time to count 45 million chosen k-mers, shorter is better</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 6.7"></span>6.7 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 103.7"></span>103.7 s</td></tr>
<tr><th scope="row">Jellyfish</th><td><span style="--value: 132.9"></span>132.9 s</td></tr>
</table>

The reads are from a human sample and have 7.2 billion bases. Each tool used 10 threads on an
Apple M5. KMC has no such option, so it counted all k-mers and then kept the chosen ones.
