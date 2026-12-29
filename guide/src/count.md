# Count k-mers

```sh
merkat count -k 31 sample_R1.fastq.gz sample_R2.fastq.gz -o counts.tsv
```

`-k` sets the length of the k-mers. `-o` sets the output file. Without `-o`,
merkat prints the counts.

If you give several files, merkat adds their counts together.

## Input files

merkat reads FASTA, FASTQ, [BAM and CRAM](bam-cram.md) files. FASTA and FASTQ files
can be compressed with gzip. merkat looks at the content of the file to find its
format, so the file name does not matter.

Use `-` to read from another program:

```sh
cat reads.fastq | merkat count -k 31 - -o counts.tsv
```

If you have many files, write their names in a text file, one per line. Then put
`@` before the name of that file:

```sh
merkat count -k 31 @files.txt -o counts.tsv
```

merkat treats lowercase and uppercase bases the same. It skips k-mers that contain
anything other than A, C, G and T.

## Output formats

| Option | Output |
|---|---|
| `--format tsv` | Text with a k-mer, a tab and its count on each line. This is the default. |
| `--format binary` | A merkat [database](databases.md). Use this if you want to work with the counts later. |
| `--format kmc`, `kff` or `fastk` | A file for [another tool](other-tools.md). |

The name of the output file does not change the format. For example,
`-o counts.merkat` writes text unless you also use `--format binary`.

## Leave out rare k-mers

A sequencing error usually makes k-mers that occur only once or a few times. To
write only the k-mers that occur at least twice, use `--min-count`:

```sh
merkat count -k 31 --min-count 2 reads.fastq.gz -o counts.tsv
```

`--max-count` sets the largest count to write.

## Set the memory

```sh
merkat count -k 31 --memory 4G --format binary reads.fastq.gz -o counts.merkat
```

merkat then uses about 4 GiB of memory. It puts the data that does not fit in a
temporary file. The counts are the same with any memory setting.

- By default, merkat uses up to three quarters of your computer's memory.
- `--temp-dir` sets the folder for temporary files. Use a disk that has enough free
  space.
- The memory setting works for k up to 256. You can count longer k-mers, but merkat
  must then keep all of them in memory.

## Set the number of threads

merkat uses all processor cores. To use fewer, set `-t`:

```sh
merkat count -k 31 -t 4 reads.fastq.gz -o counts.tsv
```

## Make a histogram

A histogram shows how many k-mers have each count. To make one without saving the
k-mers, run:

```sh
merkat count -k 31 reads.fastq.gz --histogram counts.hist
```

Each line has a count, a tab and the number of different k-mers with that count. This is
the result for the small file in [Count your first k-mers](first-count.md):

<div class="columns">
<div>

The k-mers:

```text
AACGT	3
CAACG	2
GCAAC	2
TGCAA	2
```

</div>
<div>

The histogram:

```text
2	3
3	1
```

</div>
</div>

Three k-mers occur twice, and one k-mer occurs three times.

If you also set `-o`, merkat writes both the k-mers and the histogram. The histogram
includes all k-mers, also those that `--min-count` leaves out.

## Count each strand separately

By default, merkat counts a k-mer and its reverse complement as one. To keep them
apart, use `--forward`:

```sh
merkat count -k 31 --forward genome.fa -o counts.tsv
```

## Save information about the run

`--summary` writes a JSON file with the settings, the number of reads and bases, and
the number of k-mers:

```sh
merkat count -k 31 reads.fastq.gz -o counts.tsv --summary summary.json
```
