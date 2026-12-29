# merkat

merkat counts k-mers in DNA. A k-mer is a piece of a sequence that is k bases long.
merkat finds every k-mer in your files and tells you how many times each one occurs. The
counts are exact.

<div class="start">

[Install merkat](install.md) [Count your first k-mers](first-count.md)

</div>

## Example

<div class="columns">
<div>

A file with three reads, `reads.fa`:

```text
>read1
ACGTTGCA
>read2
ACGTTGCA
>read3
ACGTTNCA
```

</div>
<div>

Count the k-mers that are 5 bases long:

```sh
merkat count -k 5 --sorted reads.fa
```

```text
AACGT	3
CAACG	2
GCAAC	2
TGCAA	2
```

</div>
</div>

[Count your first k-mers](first-count.md) explains this result.

## What you can do

<div class="cards">

- [Count k-mers](count.md)

  Read FASTA, FASTQ, BAM and CRAM files. Write text or a database.

- [Read a database](databases.md)

  Look up k-mers without loading the whole file into memory.

- [Count only the k-mers you need](panels.md)

  Get the counts for a set of genes and skip everything else.

- [Combine databases](combine.md)

  Add, compare or subtract the k-mers of several files.

- [Filter reads](filter.md)

  Keep, remove, cut or mask reads by the k-mers they contain.

- [Compare samples](compare.md)

  Make one table with a column for each sample.

</div>

merkat also reads and writes the files of [KMC, FastK and other tools](other-tools.md).

## Speed and memory

You can set how much memory merkat uses. If the data does not fit, merkat puts the rest in
a temporary file on disk. This lets you count large files on an ordinary computer.

This chart shows the time to count the 31-mers of a human sample on an Apple M5. The sample
has 28.8 billion bases. Each tool used 8 threads and had a memory limit of 4 GiB.

<table class="bars" style="--max: 317.3">
<caption>Time to count, shorter is better</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 35.4"></span>35.4 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 161.8"></span>161.8 s</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 317.3"></span>317.3 s</td></tr>
</table>

[Benchmarks](benchmarks.md) has more results and explains how they were measured.

## Use merkat in your code

| Language | Count a file |
|---|---|
| [Python](python.md) | `merkat.count_files("reads.fastq.gz", k=31)` |
| [R](r.md) | `merkat_count_files("reads.fastq.gz", k = 31)` |
| [C++](c.md) | `merkat::count_files({"reads.fastq.gz"}, 31)` |
| [Rust](rust.md) | `counter.add_file("reads.fastq.gz")` |

There is also a library for [C](c.md#c).
