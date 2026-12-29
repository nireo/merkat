# Count your first k-mers

This page uses a very small file, so you can check the results yourself.

## Make a file

Save this text as `reads.fa`:

```text
>read1
ACGTTGCA
>read2
ACGTTGCA
>read3
ACGTTNCA
```

This is a FASTA file with three reads.

## Count the k-mers

Count all k-mers that are 5 bases long:

```sh
merkat count -k 5 --sorted reads.fa
```

merkat prints each k-mer and its count:

```text
AACGT	3
CAACG	2
GCAAC	2
TGCAA	2
```

`--sorted` puts the k-mers in alphabetical order. Without it, merkat is faster
but the order is not alphabetical.

## Understand the result

`read1` starts with `ACGTT`, but the result has `AACGT`. This is because DNA has
two strands. `AACGT` is the reverse complement of `ACGTT`: it is the same piece
of DNA, read from the other strand.

A sequencer can read either strand, so merkat counts both forms as one k-mer. It
writes the form that comes first in the alphabet. This form is called the
**canonical** k-mer.

`read3` contains an `N`, which means that the base is unknown. merkat skips every
k-mer that contains an `N`, so it counts only `ACGTT` from this read.

## Save the counts

Save the counts in a database, which is a file that merkat can search:

```sh
merkat count -k 5 --format binary reads.fa -o counts.merkat
```

Now look up a k-mer. You can use either form:

```sh
merkat query counts.merkat ACGTT GGGGG
```

```text
ACGTT	3
GGGGG	0
```

A count of 0 means that the k-mer is not in the database.

## Next step

<div class="cards">

- [Count k-mers](count.md)

  Use merkat on your own files, and set the memory and the output.

- [Read a database](databases.md)

  Look up k-mers, make a histogram or write the counts as text.

- [Use a library](index.md#use-merkat-in-your-code)

  Count k-mers in Python, R, C, C++ or Rust.

</div>
