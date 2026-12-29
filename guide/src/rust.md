# Rust

## Install

```sh
cargo add merkat --no-default-features
```

`--no-default-features` leaves out the parts that only the command line needs.

## Count sequences

```rust
use merkat::{Counter, StrandMode};

fn main() -> Result<(), merkat::Error> {
    let mut counter = Counter::new(3, StrandMode::Canonical)?;
    counter.add_record(b"ACGT")?;
    counter.add_record(b"acg")?;

    for (kmer, count) in counter.counts() {
        println!("{} {count}", String::from_utf8_lossy(&kmer)); // ACG 3
    }
    Ok(())
}
```

`StrandMode::Canonical` counts a k-mer and its reverse complement as one.
`StrandMode::Forward` counts them separately.

## Count files

`ParallelCounter` counts on several threads. This example uses 8 threads and reads up to
2 files at the same time:

```rust
use merkat::{ParallelCounter, StrandMode};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let counter = ParallelCounter::new(31, StrandMode::Canonical, 8)?;
    counter.add_files(&["R1.fastq.gz", "R2.fastq.gz"], 2)?;
    let counts = counter.finish()?;

    println!("{}", counts.get(b"ACGTACGTACGTACGTACGTACGTACGTACG"));
    Ok(())
}
```

## Look up k-mers in a database

`Database` opens a [database](databases.md) without loading all of it into memory:

```rust
use merkat::Database;

fn main() -> std::io::Result<()> {
    let database = Database::open("counts.merkat")?;
    println!("{}", database.get(b"ACGTACGTACGTACGTACGTACGTACGTACG")?);
    Ok(())
}
```

## Other types

<div class="cards">

- [Count within a memory limit](count.md#set-the-memory)

  `DiskCounter`

- [Count only the k-mers you need](panels.md)

  `PanelCounter`

- [Combine databases](combine.md)

  `SetOperation`

- [Filter reads](filter.md)

  `Filter` and `Profile`

- [Compare samples](compare.md)

  `Matrix` and `MatrixCounter`

- [Use files from other tools](other-tools.md)

  `Convert`

</div>

The [API documentation](api/merkat/index.html) describes every type and function.
