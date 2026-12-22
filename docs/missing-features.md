# Missing features

What merkat lacks to replace KMC 3 entirely, and what each feature should do
better than KMC's version. "Better" lines are goals, not results. KMC facts are
from version 3.2.4's help, documentation and issue tracker.

Priorities: **P1** needed to replace KMC, **P2** expected, **P3** goes beyond it.

| # | Feature | Priority | KMC | merkat |
|---|---|---|---|---|
| 1 | Histogram | P1 | yes | **done** |
| 2 | Database transforms | P1 | yes | `dump` filters and sorts; no database to database |
| 3 | Set operations | P1 | yes | **done** |
| 4 | Lookups without loading the database | P1 | loads it into memory | **done** |
| 5 | Limited memory for k > 32 | P1 | k ≤ 256 | **done** (k ≤ 256) |
| 6 | KMC and KFF files | P1 | yes | **done** |
| 7 | Packages and binaries | P1 | yes | build from source |
| 8 | Python and R up to date | P1 | Python, compiled by hand | **done** |
| 9 | Read filtering | P2 | yes | **done** |
| 10 | BAM input | P2 | yes | **done** |
| 11 | Command-line gaps | P2 | yes | **done** but bzip2 and zstd |
| 12 | Counts along reads | P3 | API only, in memory | **done** |
| 13 | Count matrix over samples | P3 | no; MKMC, a tool of its own | **done** |
| 14 | Adding to a database | P3 | recount or union | no |

## The database format

Version 4 has k-mers of every length in hash order, in blocks
that follow from the hash, with the bin of every section, a directory of blocks
and an index. Features 3, 9, 12, 13 and 14 have what they need from it, except:

- [ ] optional omission of counts, for k-mer sets

Breaking it again is fine: older versions are no longer read either.

## P1: needed to replace KMC

### 1. Histogram

- **KMC:** `kmc_tools transform db histogram`; `-w` counts without output.
- **Missing:** any command. Today it takes piping TSV through other tools.
- **Add:** `merkat count --histogram FILE`, with or without a database, and
  `merkat histogram DB`. The output must work in GenomeScope unchanged.
- **Better:** straight from counting, with no database written; no 10,000 default
  cutoff; empty rows left out on request (KMC #124).

### 2. Database transforms

- **KMC:** `reduce`, `sort`, `compact`, `set_counts`, `dump -s`.
- **Missing:** everything but a plain `dump`.
- **Add:** `merkat filter-counts`, `sort`, `info`; `dump --min-count --max-count
  --sorted`; dumping k-mers with a given prefix (KMC #112).
- **Better:** parallel, several outputs from one pass, limited memory throughout.
- **Done:** `dump` takes limits on counts and sorts, and is 21 times faster than
  KMC's on 8 threads, 5 times on one (263 million k-mers to /dev/null).

### 3. Set operations

- **KMC:** `simple` (two inputs) and `complex` (an expression over many):
  intersect, union, k-mer subtract, count subtract, with the count taken as min,
  max, sum, diff, left or right.
- **Add:** the same operations in one command, for any number of databases:
  `merkat ops "(a + b) * c - d" -o out.merkat`, with a count rule per operator.
- **Better:** each bin merged on its own, in parallel and in little memory; exact
  counts (KMC caps at 255 unless told otherwise); several outputs per pass;
  expressions on the command line instead of only in a file; a histogram or
  just the number of k-mers as the result; a clear error for databases whose
  k or strand mode differ.
- **Done:** `merkat ops`, `SetOperation`, and `ops` in Python and R: union,
  intersection, both subtractions and every count rule, for any number of
  databases in one expression, in bins on all threads and some 200 MB. The
  histograms of the results are KMC's. C. elegans R1 and R2 (263 and 330
  million 31-mers), the tools taking turns: union 1.53 s (KMC 6.47 s), 
  intersection 1.05 s (6.16 s), subtraction 1.04 s (6.25 s), 4 to 5 times less
  CPU and a tenth of the memory; 0.4 to 0.7 s with the inputs in memory.
  Inputs by minimizer with others by values (from Python or R, k <= 32) take
  3.5 times the CPU, as their bins are sorted together.
- **Left:** several outputs from one pass (`kmc_tools simple` has them), limits
  on the counts of each input (`-ci`, `-cx` per input), and counts capped at a
  maximum (`-cs`).

### 4. Lookups without loading the database

- **KMC:** `OpenForRA` reads the whole database into memory. Users with large ones
  ask for an alternative (KMC #159, a 1.4 TB database).
- **Add:**
  - `Database::open(path)`: opens at once, maps the file, loads almost nothing
  - `get` and `get_many`; `contains`
  - `merkat query DB`, taking k-mers or sequences from a file or stdin
  - the same in the Python and R bindings
  - an option to load the database, for those with the memory
- **Better:** opens without reading the file; memory that does not grow with the
  database; safe to share between threads; batches sorted and merged with the
  file, so that each block is read once, and databases larger than memory work.
- **Done:** `Database` in Rust, Python and R, and `merkat query`. 263 million k-mers:
  opens in 0.3 ms (KMC loads for 193 ms), 108 ns for one (KMC 247), 53 ns in a batch
  (12 on 8 threads), 45 ns along reads (KMC 199). A 46.8 GB human database on 24 GB
  of memory: 4 million k-mers in 4.8 s. Left out: an option to load the database.

### 5. Limited memory for k > 32

- **KMC:** any k up to 256, within `-m` (strictly so with `-sm`).
- **Done:** `count` cuts reads into super-k-mers and counts bins by sorting for
  every k up to 256, within `--memory` or not: records of longer k hold more
  words, and a bin's k-mers become updates of a database value and the rest of
  the key, sorted as words (`src/sortcount/long.rs`). Every output works within
  the limit: TSV, `--sorted` (through `LongSorter`), databases (binned by
  minimizer, as for k <= 32, and looked up, combined and dumped as any other),
  KMC, KFF, the histogram, `--min-count` and `--max-count`. `dump --sorted`
  sorts k > 32 within `--memory` too. Longer k are still counted in tables.
  On the first 10 million C. elegans reads (1 Gbp, 10 cores): 41-mers in 1.0 s
  and under 1 GB (tables: 2.3 s, 3.4 GB), 63-mers in 0.9 s and 735 MB (2.0 s,
  4.0 GB), within `-m 256M` in 1.0 s. Simulated 300-base reads (480 Mbp): 129-,
  200- and 256-mers in 0.6, 0.5 and 0.3 s within 2 GiB, under 510 MB, where KMC
  takes 3.4, 3.4 and 2.6 s and 6 to 7.5 GB; the histograms are KMC's.

### 6. KMC and KFF files

- **KMC:** writes both, and can count from its own databases (`-fkmc`).
- **Missing:** both. This is what existing pipelines are tied to: vg's haplotype
  sampling wants KFF; MetaGraph, Cuttlefish and kmersGWAS read KMC output.
- **Add:** `--format kff` and `--format kmc`; `merkat convert` between all of them,
  reading included.
- **Better:** counting straight to either format, without a conversion step.
- **Note:** canonical k-mers and their order already match KMC's (checked for k = 20
  and 31). Work from the specifications (KMC's `API.pdf`, kff-reference): KMC's
  code is GPL and merkat is MIT.
- **Done:** `merkat convert` between merkat databases, KMC databases and KFF files,
  every way, with `--min-count` and `--max-count`, sorting within `--memory` for
  any k; `count --format kmc` and `--format kff` write either straight from
  counting. It reads KMC 1 and 2 databases, compacted or reduced, and KFF files
  of raw and minimizer sections, of any encoding, counter size and strand, with
  or without an index. It writes the first version of KMC's format, as kmc_tools
  does, and KFF files of sorted raw sections with an index and a footer.
  Checked against KMC 3.2.4: what each writes, the other reads, for k from 1 to
  256 on both strands, through kmc_tools and the KMC API; sorted dumps of 263
  million 31-mers and 96 million 63-mers are identical every way round.
  On the 263 million 31-mers of the C. elegans R1 reads, on 10 cores: KMC to KFF
  in 0.70 s (KMC 2.03 s), KFF to KMC in 1.17 s (KMC 1.37 s), and to or from
  merkat's own in 0.9 to 1.4 s; within `-m 1G`, under 730 MB and 2.4 s. Counting
  straight into either takes 4.3 to 4.9 s, also within 1 GiB, where KMC takes 22 s
  (`benches/convert.py`, and docs/benchmarks.md).
- **Left:** KMC databases as input to `count` (`-fkmc`); `convert` them first.
  KMC counts stop at 4294967295, as KMC's own do, and so do KFF counts of
  `count` for k ≤ 256.

### 7. Packages and binaries

- **KMC:** Bioconda, and binaries for Linux, macOS (x64, arm64 both) and Windows.
- **Missing:** releases. `Cargo.toml` lacks the description and license that
  crates.io requires.
- **Done:** CI: clippy, tests on Linux x86-64 (SSE2, AVX2), Linux Arm and macOS,
  ASan, and the Python and R bindings. One x86 binary that picks AVX2 when it
  runs.
- **Add:** release binaries for Linux, macOS and Windows; crates.io; wheels on
  PyPI for every platform (the module is abi3, so one per platform serves every
  Python); a Bioconda recipe; R from r-universe.
- **Better:** `pip install` and `conda install` with nothing to compile. KMC's
  Python module must be compiled by the user and is, by its README, very slow.

### 8. Python and R up to date

- **KMC:** a Python module that users compile themselves, and nothing for R.
- **Missing:** what the command line has gained since the bindings were written:
  - every core by default: the bindings take one thread unless told otherwise
  - KMC and KFF: `count_files_to_disk` writes databases and TSV only, and
    nothing converts between merkat, KMC and KFF
  - counting in memory (`count_files`, `Counter`) of k > 32 uses tables, which
    take three to four times the time of `count` and ten times the memory for
    k <= 128, and beyond 128 a map of byte strings: 129-mers of 120 Mbp of
    300-base reads take 4.7 s and 8.9 GB, where `count` takes 0.17 s and 154 MB
- **Add:** every core by default; `format="kmc"` and `"kff"`, and `convert`
  between all three, in both; in-memory counting of k > 32 from the bins that
  `count` sorts, and compact tables up to 256 bases.
- **Better:** as fast as the command line, from either language.
- **Done:** every function takes all cores unless told otherwise, and `memory`
  three quarters of the machine's, as `count` does; `count_files_to_disk`
  (`merkat_count_files_to_disk`) writes KMC databases and KFF files too, and
  `convert` (`merkat_convert`) converts between all three, with limits on
  counts. They take the time of the command line and write the same bytes:
  31-mers of 10 million C. elegans reads into KMC in 1.7 s and KFF in 1.2 s,
  their database to KFF in 0.6 s. Counting in memory goes through the bins of
  `count` for k up to 256, into compact tables of 10 to 64 bytes a k-mer, each
  built at once at its final size; the k-mers waiting for their table are kept
  in mapped blocks, which go back to the system as the tables are built. On
  all 10 cores, `count_files` of the 1.6 million 300-base reads takes 1.1 s
  and 4.0 GB for 129-mers (was 120 s and 11.9 GB) and 1.1 s and 5.0 GB for
  200-mers (was 95 s and 15.4 GB); of the 10 million C. elegans reads, 1.3 s
  and 2.1 GB for 41-mers (was 2.0 s and 3.4 GB), and 0.8 s and 1.5 GB for
  31-mers (was 0.9 s and 2.6 GB).
- **Left:** the bins cost a few milliseconds however small the input: 6 ms for
  1,000 reads, where the tables took 1 ms for k > 32 (k <= 32 always took 7).

## P2: expected

### 9. Read filtering

- **KMC:** `kmc_tools filter`: drop reads, trim at the first bad k-mer, or mask.
- **Add:** `merkat filter DB reads`, with all three, by number or share of k-mers.
- **Better:** read pairs kept together (KMC #68); wrapped FASTA (KMC #57); gzip
  output (asked about in KMC #20); no database in memory.
- **Done:** `merkat filter`, `Filter` in Rust, `merkat.filter_reads` in Python
  and `merkat_filter` in R: reads kept by a number or share of their k-mers
  found (counts from `--min-count` to `--max-count`), trimmed or masked, with
  KMC's semantics and the same output; pairs kept together; FASTA wrapped or
  not; gzip in and out. 10 million reads of 100 bases against a 1.7 GB database
  of 31-mers, on 10 cores: 6.4 s and 2.3 GB (KMC 20.5 s and 4.7 GB); trimmed
  6.4 s (KMC 23.8), masked 6.4 s (KMC 23.7); from gzip into gzip 9.2 s.
- **Left:** writing BAM; reads of BAM files are written as FASTQ.

### 10. BAM input

- **KMC:** BAM, with an open report of crashes on long reads (KMC #230).
- **Add:** BAM, detected from its content like the other formats. It is made of
  gzip members, which merkat reads already; what is missing is the record parser.
- **Better:** long reads that work; a stated rule for secondary and supplementary
  alignments, so that no base is counted twice; BAM for filtering (KMC #66).
- **Done:** every command that reads FASTQ reads BAM, also from a pipe. Secondary
  and supplementary alignments are left out, and reads of the reverse strand are
  turned back: what `merkat filter` writes of a BAM file is, byte for byte, what
  `samtools fastq` does. Its blocks are decompressed on several threads, two at
  once by each (`src/bgzf.rs`), which FASTQ compressed by `bgzip` gains from too.
  Counting 10 million reads of 150 bases into a database takes 2.2 s and KMC
  7.7 s (docs/benchmarks.md).
- **Done too:** `count --reference genome.fa` reads CRAM 3.0 and 3.1, which KMC
  does not (`src/cram.rs`). The threads that count decode it, without names and
  qualities, and the checksums of the reference are compared, so that another
  genome is an error. Counts are those of `samtools fasta`, for files of every
  kind that samtools 1.25 writes but those below. Of both strands, stretches of
  reads that are as the reference are not taken from each read: the reference
  is counted once, by how many reads have each of its k-mers. On 20 Mbp of
  NA12878 at 36x (612 million 31-mers, 2 threads of an Apple M5) that takes 0.97 s
  of CPU time, 2.1 s without it, and 5.7 s by way of `samtools fasta`. With
  `--only` and a panel of 3.4 million k-mers it takes 1.1 s, 2.8 s and 5.9 s.
  Chromosomes 1 to 4 take 10.5 s on 8 threads, FastK 147 s, and samtools and KMC
  241 s (docs/benchmarks.md).
- **Left:** CRAM whose bases are compressed with bzip2 or lzma, which are errors
  (the `small` and `archive` profiles of samtools use bzip2); CRAM in `filter`
  and `profile`, and a reference in the bindings; counting by the reference
  with `--forward` and in `matrix`, which take every read as it is; a benchmark
  of a whole genome.

### 11. Command-line gaps

- [x] all cores by default, `--max-count`, `@file` lists, `--summary` as JSON
- [x] `--min-count` with `--sorted` for every k
- [x] binary output to stdout with limited memory
- [x] limits on counts and histograms in Python and R
- [ ] bzip2 and zstd input (KMC dropped bzip2)
- [x] dumping k-mers with a given prefix, and an `info` command
- [x] limits on the counts of each input of `ops`, and a cap on counts (KMC's
  `-ci`, `-cx` and `-cs`)
- [x] `merkat profile` (feature 12)
- [x] a warning, not silence, for input without any k-mer
- [x] all cores by default in Python and R (feature 8)

## P3: beyond KMC

### 12. Counts along reads

- **KMC:** `GetCountersForRead`, in C++ and with the database in memory.
- **Add:** `merkat profile DB reads`: the count of every k-mer of every read, as
  text or compact binary; the same in Rust, Python (NumPy) and R.
- **Better:** works on databases larger than memory; cuts reads into super-k-mers
  as counting does, so that neighbouring k-mers go to the same bin.
- **Done:** `Database::counts_along` in Rust, `counts_along` and
  `counts_along_buffer` in Python and `merkat_database_counts_along` in R, on
  databases larger than memory: 45 ns a k-mer (KMC 199).
- **Done too:** `merkat profile`, `Profile` in Rust, `merkat.profile` in Python
  and `merkat_profile` in R write the counts along every read of files, a line
  each: 6.4 s for 10 million reads of 100 bases on 10 cores. Many reads in one
  call, on all threads: `Database::counts_along_many`, `counts_along_many`
  (and `_buffer`) in Python, `merkat_database_counts_along_many` in R; 100,000
  reads from Python in 0.11 s, against 4.2 s one at a time.
- **Left:** compact binary output.

### 13. Count matrix over samples

- **KMC:** nothing in KMC itself (KMC #185 asks for it). MKMC, from its authors,
  counts each sample with KMC and merges the databases into a matrix, as text or
  its own KMCDB format; kmtricks also builds matrices from reads.
- **Add:** `merkat matrix a.merkat b.merkat ... -o out`, one row per k-mer and one
  column per sample, with a minimum count and number of samples; sparse and
  NumPy-readable output.
- **Better:** one merge over all samples, bin by bin, in limited memory.
- **Done:** `merkat matrix`, `Matrix` in Rust, `merkat.matrix` in Python (NumPy
  arrays that are views of the rows) and `merkat_matrix` in R: TSV or `.npy`,
  counts or presence, limits on counts and on the number of samples. It reads
  the databases as `ops` does, and merges the samples' records by taking the
  least of their next keys or in buckets by value, whichever takes fewer steps
  for how many samples the rows have. 8 samples of 87 million 31-mers (142
  million rows) on 10 cores: TSV in 0.66 s, `.npy` in 1.13 s, the rows of all 8
  in 0.46 s, in under 160 MB; their union takes 0.45 s.
- **Done:** `merkat matrix -k`, `MatrixCounter` in Rust: the matrix of sequences
  with no databases, for k up to 256, within a memory limit. Super-k-mers that
  samples share are expanded once, so genomes of a species take little more than
  one of them: 64 haplotypes of chromosome 22 in 1.4 s, against 7.4 s for a
  database of each and their matrix, and in 1.6 s within 1 GB. Samples of reads
  take as long either way (`benches/matrix.sh`).
- **Left:** sparse output, for many samples that share few k-mers; `matrix -k` in
  Python and R; a comparison with MKMC, kmtricks and GGCAT, which merges equal
  super-k-mers of many genomes too, but keeps only which have them.

### 14. Adding to a database

- **KMC:** count the new files, then union (KMC #243 asks for more).
- **Add:** `merkat count --add-to DB reads`, and per-file databases plus their total
  from one run.

## Not planned

- Estimated histograms (`-e`): exact first, and only if someone still needs them.
- Homopolymer compression (`-hc`): approximate and experimental in KMC itself.
- KMC's tuning flags: signature length, number of bins, RAM-only mode, threads per
  stage. merkat should choose these by itself.

## Where merkat is ahead already

Exact counts without a cap; format and compression detected from the content
(KMC's `-fa` failed on wrapped FASTA in a test, and needs `-fm`); Python and R
bindings that count and query; an MIT license; counting speed and memory (see
docs/benchmarks.md).

## Suggested order

1. Histogram (1) and command-line gaps (11): done.
2. Lookups (4) and set operations (3): done.
3. KFF and KMC files (6): done.
4. Limited memory for k > 32 (5): done.
5. Python and R up to date (8): done.
6. The count matrix (13): done.
7. Packages (7), so that nothing needs compiling.
8. Read filtering (9), `merkat profile` (12) and the other command-line gaps
   (11): done, but bzip2 and zstd input.
9. BAM (10): done.
10. Adding to a database (14), transforms (2).
