# merkat for C and C++

A library of [merkat](https://github.com/nireo/merkat), which counts DNA k-mers
exactly and fast: `merkat.h` for C99 and later, and `merkat.hpp`, which wraps it
with classes and exceptions for C++17 and later.

## Installation

Requires Rust (`cargo`; CI uses 1.95), a C compiler and GNU make:

```sh
cd bindings/c
make
make install PREFIX=$HOME/.local   # /usr/local if left out
```

This installs `merkat.h`, `merkat.hpp`, `libmerkat` as a shared and a static
library, and a pkg-config file:

```sh
cc count.c $(pkg-config --cflags --libs merkat) -o count
```

To link it statically, name `libmerkat.a`, and what it needs itself: `-lpthread
-lm -ldl` on Linux, and `-liconv` on macOS. Without make, `cargo build --release`
builds both libraries in `target/release`.

## C++

```cpp
#include <iostream>
#include <merkat.hpp>

int main() {
    // Count FASTA, FASTQ (gzipped or not) or BAM files in memory, on every core
    merkat::Counter counts = merkat::count_files({"R1.fastq.gz", "R2.fastq.gz"}, 31);
    std::cout << counts["ACGTACGTACGTACGTACGTACGTACGTACG"] << '\n';
    for (const merkat::Entry &entry : counts.entries(2))  // seen twice or more
        std::cout << entry.kmer << '\t' << entry.count << '\n';

    // Or straight to a file, within 4 GiB of memory
    merkat::Options options;
    options.memory = std::uint64_t{4} << 30;
    merkat::count_files_to({"R1.fastq.gz"}, 31, "counts.merkat", {}, true, options);

    // Look k-mers up in it without loading it
    merkat::Database database("counts.merkat");
    std::vector<std::uint64_t> coverage = database.counts_along("ACGTACGT...");

    // Combine databases, and leave out the reads that have a k-mer of one
    merkat::Database human("human.merkat");
    merkat::ops("a - b", {{"a", database}, {"b", human}}, "rest.merkat");
    merkat::Filter filter;
    filter.max_kmers = merkat::Limit::kmers(0);
    merkat::filter_reads(human, {"R1.fastq.gz"}, filter, "clean.fastq.gz");
}
```

## C

```c
#include <merkat.h>
#include <stdio.h>

int main(void) {
    const char *paths[] = {"R1.fastq.gz", "R2.fastq.gz"};
    merkat_options options = {0};  /* zeros are defaults */
    options.memory = (uint64_t)4 << 30;

    merkat_counter *counter = NULL;
    if (merkat_count_files(paths, 2, 31, true, &options, &counter) != MERKAT_OK) {
        fprintf(stderr, "%s\n", merkat_error_message());
        return 1;
    }
    uint64_t count = merkat_counter_get(counter, "ACGTACGTACGTACGTACGTACGTACGTACG", 31);
    printf("%llu\n", (unsigned long long)count);
    merkat_counter_free(counter);
}
```

[`merkat.h`](include/merkat.h) documents every function, and
[`examples`](examples) has a program for each language.

## What there is

| | |
|---|---|
| Counting | `count_files`, `count_files_to`, `count_files_histogram`, and counters to add sequences to |
| Databases | open, look up one or many k-mers, or those along sequences, iterate, write as text, verify |
| Files | `convert` (merkat, KMC, KFF, FastK), `ops`, `profile`, `filter_reads`, `write_matrix` |

- Looking up many k-mers in one call is much faster than one at a time.
- A counter or database may be used by several threads, as long as none changes it.
- The progress callback may stop counting, and in C++ throw.
- Counting only the k-mers of a panel (`merkat count --only`) is left to the
  command line.

The API may still change between versions, and a program must use the header of
the library that it runs with. Linux and macOS are tested; on Windows the code
compiles, but has not been tried.

## Testing

```sh
make test
```
