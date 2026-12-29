# Count BAM and CRAM files

You do not need to convert BAM or CRAM files to FASTQ first.

## BAM

```sh
merkat count -k 31 aligned.bam -o counts.tsv
```

## CRAM

Most CRAM files do not store complete reads. They store how each read differs from a
reference genome. merkat needs the same genome to restore the reads:

```sh
merkat count -k 31 --reference genome.fa aligned.cram -o counts.tsv
```

- The genome must be a FASTA file that is not compressed.
- If the genome is not the one that was used to make the CRAM file, merkat stops with
  an error.
- If the genome has an index (`genome.fa.fai`) in the same folder, merkat uses it.
- merkat reads CRAM versions 3.0 and 3.1.

`merkat count` and `merkat matrix -k` read CRAM files. `merkat filter` and
`merkat profile` do not.

When many reads match the same part of the genome, merkat counts that part once for all of
them. This makes it fast on CRAM files with many reads.

<table class="bars" style="--max: 241.4">
<caption>Time to count the 31-mers of a human CRAM file, shorter is better</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 10.5"></span>10.5 s</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 147.3"></span>147.3 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 241.4"></span>241.4 s</td></tr>
</table>

The file has 33.6 billion bases. Each tool had a memory limit of 4 GiB on an Apple M5. KMC
does not read CRAM files, so its time includes converting the file with `samtools`.

## Which reads merkat counts

A BAM or CRAM file can list the same read more than once, for example if the read matches
several places in the genome. merkat counts each read once: it skips secondary and
supplementary alignments.

merkat counts all other reads, including:

- reads that did not align to the genome
- reads marked as duplicates
- reads marked as failing quality checks

To leave some of these out, filter the file with `samtools` first. This example leaves
out duplicates:

```sh
samtools view -u -F 0x400 aligned.bam | merkat count -k 31 - -o counts.tsv
```
