# Install merkat

## Command line

You need [Rust](https://rustup.rs) 1.95 or newer. Then run:

```sh
cargo install merkat
```

To install the newest code from GitHub instead, run:

```sh
cargo install --git https://github.com/nireo/merkat merkat
```

Check that it works:

```sh
merkat --version
```

## Libraries

Each library has its own page with install steps:

<div class="cards">

- [Python](python.md#install)

  Python 3.11 or newer.

- [R](r.md#install)

  Needs Rust to build.

- [C and C++](c.md#install)

  Needs Rust and GNU make to build.

- [Rust](rust.md#install)

  Add it with `cargo add`.

</div>

## Make merkat faster on your computer

merkat checks your processor when it starts and uses the fast instructions it
finds. You do not need to set anything.

You can also build merkat for your own processor only:

```sh
RUSTFLAGS="-C target-cpu=native" cargo install merkat
```

This program may not run on other computers.

## Next step

<div class="start">

[Count your first k-mers](first-count.md)

</div>
