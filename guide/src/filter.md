# Filter reads

`merkat filter` keeps or removes reads by the k-mers they contain. It looks up the k-mers
of each read in a database.

It reads FASTA, FASTQ and BAM files. It writes FASTA and FASTQ reads in the format they
came in, and BAM reads as FASTQ. If the name of the output file ends in `.gz`, merkat
compresses it.

## Remove reads

This example removes every read that has a k-mer in common with the human genome. First
make a database of the genome, then filter the reads:

```sh
merkat count -k 31 --format binary human.fa.gz -o human.merkat
merkat filter human.merkat reads.fastq.gz --max-kmers 0 -o clean.fastq.gz
```

`--max-kmers 0` means that merkat keeps a read only if none of its k-mers are in the
database.

## Keep reads

By default, merkat keeps a read if at least one of its k-mers is in the database:

```sh
merkat filter target.merkat reads.fastq.gz -o matching.fastq.gz
```

Use `--min-kmers` to ask for more. A whole number is a number of k-mers. A number with a
decimal point is a share of the k-mers in the read, so `0.5` means half of them:

```sh
merkat filter target.merkat reads.fastq.gz --min-kmers 0.5 -o matching.fastq.gz
```

## Filter pairs of reads

If your reads come in pairs, give both input files, and an output file for each:

```sh
merkat filter human.merkat r1.fq.gz r2.fq.gz --max-kmers 0 -o clean1.fq.gz -p clean2.fq.gz
```

merkat checks the k-mers of both reads together. It then keeps or removes both, so the
two output files still match.

## Cut or mask reads

K-mers with a low count often contain sequencing errors. You can remove those parts
and keep the rest of the read. First count the reads, then use the counts to filter the
same reads:

```sh
merkat count -k 31 --format binary reads.fastq.gz -o reads.merkat
merkat filter reads.merkat reads.fastq.gz --min-count 3 --trim -o trimmed.fastq.gz
```

With `--min-count 3`, merkat ignores k-mers in the database that have a count below 3.

- `--trim` keeps the start of each read, up to the last k-mer before the first missing
  one. If the first k-mer of the read is missing, merkat removes the read.
- `--mask` replaces every base of each missing k-mer with `N`. It keeps all reads.

This example uses 5-mers. The database has all k-mers of `good`, the first two of `error`, and
none of `other`:

<div class="columns three">
<div>

The reads:

```text
>good
ACGTTGCA
>error
ACGTTGGA
>other
CCCCCCCC
```

</div>
<div>

With `--trim`:

```text
>good
ACGTTGCA
>error
ACGTTG
```

</div>
<div>

With `--mask`:

```text
>good
ACGTTGCA
>error
ACNNNNNN
>other
NNNNNNNN
```

</div>
</div>

## Get the counts of each read

`merkat profile` does not change the reads. It writes the count of every k-mer in every
read:

```sh
merkat profile reads.merkat reads.fastq.gz -o profile.tsv
```

Each line has the name of a read, then the counts of its k-mers in order, with tabs
between them. For the reads and the database in
[Count your first k-mers](first-count.md), the output is:

```text
read1	3	2	2	2
read2	3	2	2	2
read3	3	0	0	0
```

K-mers that contain an `N` have a count of 0.

## Speed

<table class="bars" style="--max: 20.5">
<caption>Time to filter 10 million reads, shorter is better</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 6.4"></span>6.4 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 20.5"></span>20.5 s</td></tr>
</table>

The reads are 100 bases long, and the database has 263 million k-mers. Both tools ran on all
10 cores of an Apple M5.
