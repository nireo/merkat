# Combine databases

`merkat ops` makes a new database from others. You give each database a short name and
write an expression with those names.

This example keeps the k-mers that are in `x.merkat` or `y.merkat`, but not in
`contamination.merkat`:

```sh
merkat ops '(a + b) - c' a=x.merkat b=y.merkat c=contamination.merkat -o clean.merkat
```

Put the expression in quotes, because some of its characters have a special meaning in
the shell.

All databases must have the same k. They must also all count strands the same way, so
you cannot mix databases made with and without `--forward`.

## Operations

| Expression | Which k-mers the result has | Their counts |
|---|---|---|
| `a + b` | Those in `a`, `b` or both | The sum of both counts |
| `a * b` | Those in both | The smaller count |
| `a - b` | Those in `a` but not in `b` | The count in `a` |
| `a ~ b` | Those in `a` with a larger count than in `b` | The count in `a` minus the count in `b` |

This example shows the result of each operation for a few k-mers. The columns `a` and `b` have the counts in
the two databases, and a dash means that the k-mer is not there:

| k-mer | `a` | `b` | `a + b` | `a * b` | `a - b` | `a ~ b` |
|---|---:|---:|---:|---:|---:|---:|
| `AACGT` | 3 | 1 | 4 | 1 | – | 2 |
| `CAACG` | 2 | – | 2 | – | 2 | 2 |
| `CGTTC` | – | 1 | 1 | – | – | – |
| `TGCAA` | 2 | 1 | 3 | 1 | – | 1 |

merkat does `*` first, then the others from left to right. Use parentheses to change the
order.

## Choose how to count shared k-mers

When a k-mer is in both databases, `+` and `*` must make one count from two. You can
choose how, with a rule in square brackets:

```sh
merkat ops 'a +[max] b' a=x.merkat b=y.merkat -o largest.merkat
```

| Rule | Count |
|---|---|
| `sum` | The sum of both counts. This is the default for `+`. |
| `min` | The smaller count. This is the default for `*`. |
| `max` | The larger count. |
| `left` | The count on the left side. |
| `right` | The count on the right side. |
| `diff` | The left count minus the right count. Only `*` has this rule. It leaves out k-mers where the result is not above 0. |

## Leave out k-mers by their count

`--input-min-count` ignores rare k-mers in the input. Here, merkat removes from `a` only
the k-mers that occur at least twice in `b`:

```sh
merkat ops 'a - b' a=x.merkat b=y.merkat --input-min-count b=2 -o rest.merkat
```

`--min-count` and `--max-count` set limits on the counts in the result.

## Get only a histogram

If you only want to know how many k-mers the result has, leave out `-o`:

```sh
merkat ops 'a * b' a=x.merkat b=y.merkat --histogram shared.hist
```
