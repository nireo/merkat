# merkat

merkat counts k-mers in DNA. A k-mer is a piece of a sequence that is k bases
long. merkat finds every k-mer in your files and tells you how many times each
one occurs.

The counts are exact. merkat does not estimate or skip k-mers.

## What merkat can do

- [Count k-mers](count.md) in FASTA, FASTQ, BAM and CRAM files.
- Save the counts in a file and [look them up](databases.md) later.
- [Count only the k-mers you need](panels.md), such as those of a set of genes.
- [Combine](combine.md) the counts of several files.
- [Filter reads](filter.md) by the k-mers they contain.
- [Compare samples](compare.md) in one table.
- [Read and write files](other-tools.md) of KMC, FastK and other tools.

You can use merkat from the command line, [Python](python.md), [R](r.md),
[C and C++](c.md) and [Rust](rust.md).

## Memory

You can set how much memory merkat uses. If the data does not fit, merkat puts
the rest in a temporary file on disk. This lets you count large files on an
ordinary computer.

## Next step

[Install merkat](install.md), then [count your first k-mers](first-count.md).
