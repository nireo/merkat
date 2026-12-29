# Use files from other tools

merkat reads and writes the files of several other k-mer tools:

| Format | Files | `--format` and `--to` |
|---|---|---|
| merkat database | `counts.merkat` | `binary` in `count`, `merkat` in `convert` |
| KMC database | `counts.kmc_pre` and `counts.kmc_suf` | `kmc` |
| KFF file | `counts.kff` | `kff` |
| FastK table | `counts.ktab` and hidden files next to it | `fastk` |

## Convert a file

```sh
merkat convert counts.kmc_pre -o counts.merkat
merkat convert counts.merkat -o counts.kff
```

merkat uses the end of the output name to choose the format. You can also set it with
`--to`:

```sh
merkat convert counts.kff -o counts --to kmc
```

Most merkat commands need a merkat database, so convert files from other tools first.
`merkat info` and `merkat hetmers` read all four formats.

## Count straight into another format

```sh
merkat count -k 31 reads.fastq.gz --format fastk -o counts.ktab
```

## Limits of each format

- **KMC:** k can be at most 256. The largest count is 4,294,967,295.
- **KFF:** For k up to 256, `merkat count` writes counts of at most 4,294,967,295.
- **FastK:** k must be at least 5. The largest count is 32,767. The k-mers must be
  canonical, so you cannot use `--forward`.

If a count is too large for the format, merkat writes the largest count that the format
allows.

A FastK table has hidden files, whose names start with a dot. If you move the table, move
those files too.

## Make a file for Smudgeplot

[Smudgeplot](https://github.com/KamilSJaron/smudgeplot) uses pairs of k-mers that differ
at one base. `merkat hetmers` counts these pairs and writes the `.smu` file that Smudgeplot
reads:

```sh
merkat hetmers counts.merkat -L 12 -o counts.smu
smudgeplot all counts.smu -o counts
```

`-L 12` leaves out k-mers with a count below 12, because they are probably sequencing
errors. The right number depends on your data. Use a
[histogram](databases.md#make-a-histogram) to choose it.

The k-mers must be canonical and have at most 64 bases.
