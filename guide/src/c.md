# C and C++

The library has two headers: `merkat.h` for C, and `merkat.hpp` for C++17 or newer.

The functions may still change between versions. Always use the header from the same
version as the library.

## Install

You need [Rust](https://rustup.rs) 1.95 or newer, a C compiler and GNU make:

```sh
git clone https://github.com/nireo/merkat
cd merkat/bindings/c
make
make install PREFIX=$HOME/.local
```

Without `PREFIX`, `make install` uses `/usr/local`.

The install includes a pkg-config file. If you chose your own `PREFIX`, tell pkg-config
where to find it:

```sh
export PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig
```

On Linux, your programs also need to find the library when they run:

```sh
export LD_LIBRARY_PATH=$HOME/.local/lib
```

## C++

```cpp
#include <iostream>
#include <merkat.hpp>

int main() {
    // Count in memory
    merkat::Counter counts = merkat::count_files({"R1.fastq.gz", "R2.fastq.gz"}, 31);
    std::cout << counts["ACGTACGTACGTACGTACGTACGTACGTACG"] << '\n';

    // Count to a database with about 4 GiB of memory
    merkat::Options options;
    options.memory = std::uint64_t{4} << 30;
    merkat::count_files_to({"R1.fastq.gz"}, 31, "counts.merkat", {}, true, options);

    // Get the count of every k-mer in a sequence
    merkat::Database database("counts.merkat");
    for (std::uint64_t count : database.counts_along("ACGTACGTACGTACGTACGTACGTACGTACGTT"))
        std::cout << count << '\n';
}
```

```sh
c++ -std=c++17 count.cpp $(pkg-config --cflags --libs merkat) -o count
```

If something goes wrong, the C++ functions throw an exception.

## C

```c
#include <merkat.h>
#include <stdio.h>

int main(void) {
    const char *paths[] = {"R1.fastq.gz", "R2.fastq.gz"};
    merkat_options options = {0};  /* 0 means the default */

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

```sh
cc count.c $(pkg-config --cflags --libs merkat) -o count
```

## All functions

[`merkat.h`](https://github.com/nireo/merkat/blob/master/bindings/c/include/merkat.h)
describes every function. The
[examples](https://github.com/nireo/merkat/tree/master/bindings/c/examples) folder has a
complete program for each language.

The library can also convert files, combine databases, filter reads and compare samples.

## What needs the command line

The C and C++ library cannot do these tasks. Use the command line for them:

- Count CRAM files that need a reference genome.
- Count only a set of k-mers (`merkat count --only`).
- Compare samples straight from sequence files (`merkat matrix -k`).
- Make a file for Smudgeplot (`merkat hetmers`).

## Systems

merkat is tested on Linux and macOS. The library compiles on Windows, but nobody has
tested it there.
