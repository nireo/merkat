library(merkat)

assert_true <- function(cond, msg = "assertion failed") {
  if (!isTRUE(cond)) stop(msg, call. = FALSE)
}

assert_equal <- function(actual, expected, msg = NULL) {
  if (!identical(actual, expected)) {
    stop(
      paste0(
        if (!is.null(msg)) paste0(msg, ": ") else "",
        "expected ", paste(deparse(expected), collapse = " "),
        ", got ", paste(deparse(actual), collapse = " ")
      ),
      call. = FALSE
    )
  }
}

assert_error <- function(expr, pattern = NULL) {
  res <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (is.null(res)) {
    stop("expected an error, but expression succeeded", call. = FALSE)
  }
  if (!is.null(pattern) && !grepl(pattern, res, ignore.case = TRUE)) {
    stop(sprintf("error %s did not match %s", sQuote(res), sQuote(pattern)), call. = FALSE)
  }
}

revcomp <- function(seq) {
  comp <- chartr("ACGTacgt", "TGCAtgca", seq)
  paste(rev(strsplit(comp, "", fixed = TRUE)[[1L]]), collapse = "")
}

ref_counts <- function(records, k, canonical = TRUE) {
  env <- new.env(hash = TRUE, parent = emptyenv())
  for (rec in records) {
    if (is.na(rec) || nchar(rec) < k) next
    up <- toupper(rec)
    chars <- strsplit(up, "", fixed = TRUE)[[1L]]
    for (i in seq_len(length(chars) - k + 1L)) {
      sub <- chars[i:(i + k - 1L)]
      if (any(!(sub %in% c("A", "C", "G", "T")))) next
      kmer <- paste(sub, collapse = "")
      if (canonical) {
        rc <- revcomp(kmer)
        if (rc < kmer) kmer <- rc
      }
      cur <- env[[kmer]]
      env[[kmer]] <- if (is.null(cur)) 1 else cur + 1
    }
  }
  ks <- sort(ls(env))
  if (length(ks) == 0L) {
    return(data.frame(kmer = character(0), count = numeric(0), stringsAsFactors = FALSE))
  }
  vals <- vapply(ks, function(x) env[[x]], numeric(1), USE.NAMES = FALSE)
  data.frame(kmer = ks, count = vals, stringsAsFactors = FALSE)
}

sort_df <- function(df) {
  if (nrow(df) == 0L) return(data.frame(kmer = character(0), count = numeric(0)))
  o <- order(df$kmer)
  out <- df[o, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# 1. All backends (packed, wide, bytes) & both strand modes
records <- c(
  paste(rep("acgtACGTtgcaTGCA", 12), collapse = ""),
  paste(rep("A", 160), collapse = ""),
  paste(rep("T", 160), collapse = ""),
  paste(rep("ACGTTN", 30), collapse = ""),
  "AC",
  "",
  NA_character_
)

for (k in c(1, 3, 31, 32, 33, 48, 64, 65, 97, 128, 129)) {
  for (canonical in c(TRUE, FALSE)) {
    expected <- ref_counts(records, k, canonical = canonical)

    c <- merkat_counter(k, canonical = canonical)
    assert_equal(merkat_k(c), as.integer(k))
    assert_equal(merkat_is_canonical(c), canonical)
    assert_equal(length(c), 0L)
    assert_equal(merkat_len(c), 0)

    merkat_add_records(c, records)
    assert_equal(length(c), nrow(expected))
    assert_equal(merkat_len(c), as.double(nrow(expected)))

    df <- sort_df(as.data.frame(c))
    assert_equal(df, expected, sprintf("k=%d canonical=%s", k, canonical))

    # Vectorized lookups: present, lowercase, revcomp, absent, invalid, wrong length, NA
    sample_kmers <- head(expected$kmer, 20)
    sample_exp <- head(expected$count, 20)
    assert_equal(c[sample_kmers], sample_exp)
    assert_equal(merkat_get(c, tolower(sample_kmers)), sample_exp)

    rc_kmers <- vapply(sample_kmers, revcomp, character(1), USE.NAMES = FALSE)
    if (canonical) {
      assert_equal(c[rc_kmers], sample_exp)
    }

    bad <- c(paste(rep("N", k), collapse = ""), "", paste(rep("A", k + 1), collapse = ""), NA_character_)
    got_bad <- c[bad]
    assert_equal(got_bad[1:3], c(0, 0, 0))
    assert_true(is.na(got_bad[4]))
  }
}

# 2. Parallel count_records and merge (including swap & self-merge error)
recs_par <- rep(c(
  paste(rep("ACGTACGTACGT", 20), collapse = ""),
  paste(rep("TGCATGCATGCA", 15), collapse = ""),
  paste(rep("acgtnacgt", 10), collapse = "")
), 20)
exp_par <- ref_counts(recs_par, 31, canonical = TRUE)

c1 <- merkat_count_records(recs_par, k = 31, canonical = TRUE, threads = 1)
c4 <- merkat_count_records(recs_par, k = 31, canonical = TRUE, threads = 4)
assert_equal(sort_df(as.data.frame(c1)), exp_par)
assert_equal(sort_df(as.data.frame(c4)), exp_par)

left <- merkat_count_records(recs_par[1:5], k = 31)
right <- merkat_count_records(recs_par[6:length(recs_par)], k = 31)
merkat_merge(left, right)
assert_equal(sort_df(as.data.frame(left)), exp_par)
assert_equal(length(right), 0L)
assert_error(merkat_merge(left, left), "itself")

incompat <- merkat_counter(31, canonical = FALSE)
merkat_add_records(incompat, paste(rep("A", 31), collapse = ""))
assert_error(merkat_merge(left, incompat))
assert_equal(length(incompat), 1L)

# 3. Histogram, top_k, and filtered export
recs_h <- c(
  rep(paste(rep("ACGT", 20), collapse = ""), 10),
  rep(paste(rep("TGCA", 20), collapse = ""), 4),
  rep(paste(rep("AAAA", 20), collapse = ""), 2),
  paste(rep("CCCC", 20), collapse = "")
)

for (k in c(3, 31, 45, 130)) {
  c <- merkat_count_records(recs_h, k = k, threads = 2)
  ref <- ref_counts(recs_h, k)

  tab <- table(ref$count)
  exp_hist <- data.frame(
    count = as.numeric(names(tab)),
    frequency = as.numeric(tab),
    stringsAsFactors = FALSE
  )
  assert_equal(merkat_histogram(c), exp_hist, sprintf("hist k=%d", k))

  ord <- order(-ref$count, ref$kmer)
  exp_top <- ref[ord, , drop = FALSE]
  rownames(exp_top) <- NULL
  assert_equal(nrow(merkat_top_k(c, 0)), 0L)
  assert_equal(merkat_top_k(c, 5), head(exp_top, 5))
  assert_equal(merkat_top_k(c, nrow(ref) + 10), exp_top)

  ref_ge5 <- ref[ref$count >= 5, , drop = FALSE]
  rownames(ref_ge5) <- NULL
  assert_equal(merkat_count_filtered(c, min_count = 5), as.double(nrow(ref_ge5)))
  assert_equal(sort_df(as.data.frame(c, min_count = 5)), ref_ge5)

  ref_mid <- ref[ref$count >= 2 & ref$count <= 10, , drop = FALSE]
  rownames(ref_mid) <- NULL
  assert_equal(merkat_count_filtered(c, min_count = 2, max_count = 10), as.double(nrow(ref_mid)))
  assert_equal(sort_df(merkat_to_data_frame(c, min_count = 2, max_count = 10)), ref_mid)

  assert_equal(merkat_count_filtered(c, min_count = 10, max_count = 2), 0)
  assert_equal(nrow(as.data.frame(c, min_count = 10, max_count = 2)), 0L)
}

# 4. File counting (FASTA + gzipped FASTQ), binary/TSV I/O, DatabaseReader, disk counting
tmp <- tempfile("merkat_r_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

fa <- file.path(tmp, "reads1.fa")
fq_gz <- file.path(tmp, "reads2.fq.gz")
writeLines(c(">r1", "ACGTACGTACGT", ">r2", "TTTTGGGGCCCC"), fa)
gz_con <- gzfile(fq_gz, "wb")
writeLines(c(
  "@q1", "acgtacgtacgt", "+", "!!!!!!!!!!!!",
  "@q2", "ACGTNNNNACGT", "+", "############"
), gz_con)
close(gz_con)

exp_files <- ref_counts(c("ACGTACGTACGT", "TTTTGGGGCCCC", "acgtacgtacgt", "ACGTNNNNACGT"), 5)

cf1 <- merkat_count_files(c(fa, fq_gz), k = 5, threads = 1)
cf4 <- merkat_count_files(c(fa, fq_gz), k = 5, threads = 4, readers = 2)
assert_equal(sort_df(as.data.frame(cf1)), exp_files)
assert_equal(sort_df(as.data.frame(cf4)), exp_files)

c_inc <- merkat_counter(5)
stats <- merkat_add_files(c_inc, c(fa, fq_gz))
assert_equal(stats, c(records = 4, bases = 48))
assert_equal(sort_df(as.data.frame(c_inc)), exp_files)

# Print methods
out_c <- capture.output(print(cf4))
assert_true(grepl("k=5, canonical=TRUE", out_c))

# TSV & binary I/O + filtering
tsv_path <- file.path(tmp, "counts.tsv")
bin_path <- file.path(tmp, "counts.merkat")
bin_filt <- file.path(tmp, "counts_ge2.merkat")
dumped_tsv <- file.path(tmp, "dumped.tsv")

merkat_write_tsv(cf4, tsv_path)
tsv_df <- read.table(tsv_path, sep = "\t", col.names = c("kmer", "count"), stringsAsFactors = FALSE)
tsv_df$count <- as.numeric(tsv_df$count)
assert_equal(sort_df(tsv_df), exp_files)

merkat_write_binary(cf4, bin_path)
loaded <- merkat_read_binary(bin_path)
assert_equal(sort_df(as.data.frame(loaded)), exp_files)

merkat_write_binary(cf4, bin_filt, min_count = 2)
loaded_filt <- merkat_read_binary(bin_filt)
exp_ge2 <- exp_files[exp_files$count >= 2, , drop = FALSE]
rownames(exp_ge2) <- NULL
assert_equal(sort_df(as.data.frame(loaded_filt)), exp_ge2)

# Databases: lookups, chunked reads, export, closing, damage
db <- merkat_open_database(bin_path, threads = 2)
h <- merkat_database_header(db)
assert_equal(h$k, 5L)
assert_true(h$canonical)
assert_equal(h$entries, as.double(nrow(exp_files)))
assert_equal(c(h$min_count, h$max_count), c(1, Inf))
assert_equal(length(db), nrow(exp_files))
assert_equal(capture.output(print(db)), sprintf("<merkat_database: k=5, canonical=TRUE, entries=%d>", nrow(exp_files)))
assert_equal(db[exp_files$kmer], exp_files$count)
assert_equal(merkat_get(db, tolower(exp_files$kmer)), exp_files$count)
rc_kmers <- vapply(exp_files$kmer, revcomp, character(1), USE.NAMES = FALSE)
assert_equal(db[rc_kmers], exp_files$count)
bad <- db[c("NNNNN", "", "ACGTAC", NA_character_)]
assert_equal(bad[1:3], c(0, 0, 0))
assert_true(is.na(bad[4]))
assert_equal(merkat_database_counts_along(db, "ACGTACGTNACGTA"), db[substring("ACGTACGTNACGTA", 1:10, 5:14)])
assert_equal(merkat_database_counts_along(db, "ACGT"), numeric(0))
merkat_database_verify(db)

read_all <- function(db) {
  chunks <- list()
  repeat {
    chunk <- merkat_database_read(db, n = 3)
    if (nrow(chunk) == 0L) break
    chunks[[length(chunks) + 1L]] <- chunk
  }
  do.call(rbind, chunks)
}
assert_equal(sort_df(read_all(db)), exp_files)
assert_equal(nrow(merkat_database_read(db)), 0L)
merkat_database_rewind(db)
assert_equal(sort_df(read_all(db)), exp_files)

read_tsv <- function(path) {
  df <- read.table(path, sep = "\t", col.names = c("kmer", "count"), stringsAsFactors = FALSE)
  df$count <- as.numeric(df$count)
  df
}
merkat_database_write_tsv(db, dumped_tsv)
assert_equal(sort_df(read_tsv(dumped_tsv)), exp_files)
merkat_database_write_tsv(db, dumped_tsv, min_count = 2, sorted = TRUE)
assert_equal(read_tsv(dumped_tsv), exp_ge2)
for (prefix in c("A", "cg")) {
  merkat_database_write_tsv(db, dumped_tsv, sorted = TRUE, prefix = prefix)
  chosen <- exp_files[startsWith(exp_files$kmer, toupper(prefix)), ]
  rownames(chosen) <- NULL
  assert_equal(read_tsv(dumped_tsv), chosen, prefix)
}
assert_error(merkat_database_write_tsv(db, dumped_tsv, prefix = "AAAAAA"), "more than k")
assert_error(merkat_database_write_tsv(db, dumped_tsv, prefix = "AN"), "A, C, G and T")
assert_error(merkat_database_write_tsv(db, bin_path), "input")

merkat_database_close(db)
merkat_database_close(db)
assert_equal(capture.output(print(db)), "<merkat_database: closed>")
assert_error(db["ACGTA"], "closed")
assert_error(merkat_database_read(db), "closed")
assert_error(merkat_get(1, "ACGTA"), "merkat_counter")
assert_error(merkat_open_database(bin_path, threads = 0))

# All kinds of keys, and both strand modes
for (k in c(1, 31, 32, 33, 64, 129)) {
  for (canonical in c(TRUE, FALSE)) {
    counter <- merkat_counter(k, canonical = canonical)
    merkat_add_records(counter, records)
    path <- file.path(tmp, "keys.merkat")
    merkat_write_binary(counter, path)
    db <- merkat_open_database(path)
    kmers <- as.data.frame(counter)$kmer
    queries <- c(kmers, vapply(kmers, revcomp, character(1), USE.NAMES = FALSE))
    assert_equal(db[queries], counter[queries], sprintf("k=%d canonical=%s", k, canonical))
    seq <- records[1]
    n <- nchar(seq) - k + 1
    assert_equal(merkat_database_counts_along(db, seq), counter[substring(seq, seq_len(n), seq_len(n) + k - 1)])
    sequences <- na.omit(c(records, tolower(records[1]), "", substr(records, 3, 200), "ACGTNACGT"))
    sequences <- as.character(sequences)
    alongs <- lapply(sequences, function(s) if (nchar(s) == 0) numeric(0) else merkat_database_counts_along(db, s))
    assert_equal(merkat_database_counts_along_many(db, sequences), alongs, sprintf("many, k=%d", k))
    assert_equal(merkat_database_counts_along_many(db, character()), list())
    assert_error(merkat_database_counts_along_many(db, records), "NA")
    merkat_database_close(db)
  }
}

# The same, counted within a memory budget
records_fa <- file.path(tmp, "records.fa")
writeLines(as.vector(rbind(">r", records)), records_fa)
for (k in c(31, 33, 64, 129)) {
  for (canonical in c(TRUE, FALSE)) {
    counter <- merkat_counter(k, canonical = canonical)
    merkat_add_records(counter, records)
    path <- file.path(tmp, "keys_disk.merkat")
    merkat_count_files_to_disk(records_fa, output = path, k = k, memory = "64M", canonical = canonical)
    db <- merkat_open_database(path)
    kmers <- as.data.frame(counter)$kmer
    queries <- c(kmers, vapply(kmers, revcomp, character(1), USE.NAMES = FALSE))
    assert_equal(db[queries], counter[queries], sprintf("on disk, k=%d canonical=%s", k, canonical))
    merkat_database_close(db)
  }
}

# KMC databases and KFF files: counted into, without a memory limit, and
# converted every way round
read_db <- function(path) {
  db <- merkat_open_database(path)
  rows <- merkat_database_read(db, n = 1e6)
  merkat_database_close(db)
  sort_df(rows)
}
same_rows <- function(actual, expected, msg) {
  assert_equal(actual$kmer, expected$kmer, msg)
  assert_equal(as.double(actual$count), as.double(expected$count), msg)
}
for (k in c(5, 31, 40, 100)) {
  counter <- merkat_counter(k)
  merkat_add_records(counter, records)
  expected <- sort_df(as.data.frame(counter))
  n <- as.double(nrow(expected))
  stem <- file.path(tmp, sprintf("counted%d", k))
  kff <- paste0(stem, ".kff")
  assert_equal(merkat_count_files_to_disk(records_fa, output = stem, k = k, format = "kmc"), n)
  assert_true(file.exists(paste0(stem, ".kmc_pre")) && file.exists(paste0(stem, ".kmc_suf")))
  assert_equal(merkat_count_files_to_disk(records_fa, output = kff, k = k, format = "kff"), n)
  ktab <- paste0(stem, ".ktab")
  assert_equal(merkat_count_files_to_disk(records_fa, output = ktab, k = k, format = "fastk"), n)
  assert_true(file.exists(file.path(tmp, sprintf(".counted%d.ktab.1", k))))
  for (source in c(stem, paste0(stem, ".kmc_suf"), kff, ktab)) {
    out <- paste0(source, ".merkat")
    assert_equal(merkat_convert(source, out, threads = 2), n)
    same_rows(read_db(out), expected, sprintf("k=%d from %s", k, basename(source)))
  }
  again <- file.path(tmp, sprintf("again%d", k))
  assert_equal(merkat_convert(paste0(kff, ".merkat"), paste0(again, ".kff")), n)
  assert_equal(merkat_convert(paste0(again, ".kff"), again, to = "kmc", memory = "64M"), n)
  assert_equal(merkat_convert(paste0(again, ".kmc_pre"), paste0(again, ".ktab")), n)
  assert_equal(merkat_convert(paste0(again, ".ktab"), paste0(again, ".merkat")), n)
  same_rows(read_db(paste0(again, ".merkat")), expected, sprintf("k=%d round trip", k))
  limited <- expected[expected$count >= 2, ]
  out <- paste0(again, "_limited.merkat")
  assert_equal(merkat_convert(kff, out, min_count = 2, temp_dir = tmp), as.double(nrow(limited)))
  same_rows(read_db(out), sort_df(limited), sprintf("k=%d limited", k))
  assert_error(
    merkat_count_files_to_disk(records_fa, output = stem, k = k, format = "kmc", sorted = TRUE),
    "sorted"
  )
  assert_error(merkat_convert(kff, paste0(stem, "_same.kff")), "already")
  assert_error(merkat_convert(kff, file.path(tmp, "counts.txt")), "extension")
  assert_error(merkat_convert(stem, paste0(stem, ".kmc_suf"), to = "kff"), "input")
  assert_error(merkat_convert(kff, file.path(tmp, "x"), to = "csv"), "format")
  assert_error(
    merkat_count_files_to_disk(records_fa, output = ktab, k = k, canonical = FALSE, format = "fastk"),
    "canonical"
  )
}
assert_error(merkat_convert(file.path(tmp, "missing.kff"), file.path(tmp, "x.merkat")))

# A truncated or damaged database is refused, or found by verifying
broken_path <- file.path(tmp, "broken.merkat")
raw_bytes <- readBin(bin_path, "raw", n = file.info(bin_path)$size)
writeBin(raw_bytes[seq_len(length(raw_bytes) - 2L)], broken_path)
assert_error(merkat_open_database(broken_path))
damaged <- raw_bytes
damaged[71] <- xor(damaged[71], as.raw(1))
writeBin(damaged, broken_path)
assert_error(merkat_database_verify(merkat_open_database(broken_path)), "damaged")

# Disk-backed counting (binary & sorted TSV, string & numeric memory)
disk_bin <- file.path(tmp, "disk.merkat")
disk_tsv <- file.path(tmp, "disk_sorted.tsv")
n_bin <- merkat_count_files_to_disk(
  c(fa, fq_gz),
  output = disk_bin,
  k = 5,
  memory = "64M",
  threads = 2,
  temp_dir = tmp,
  format = "binary"
)
assert_equal(n_bin, as.double(nrow(exp_files)))
db_disk <- merkat_open_database(disk_bin)
assert_equal(sort_df(merkat_database_read(db_disk, n = 100)), exp_files)
assert_equal(db_disk[exp_files$kmer], exp_files$count)
merkat_database_close(db_disk)
assert_error(
  merkat_count_files_to_disk(fa, output = disk_bin, k = 5, memory = "64M", sorted = TRUE),
  "not sorted"
)

# The spectrum, from the database and without one, and limits on counts.
tab <- table(exp_files$count)
rows <- data.frame(count = as.numeric(names(tab)), frequency = as.numeric(tab))
db_hist <- merkat_open_database(disk_bin)
assert_equal(merkat_database_histogram(db_hist), rows)
merkat_database_close(db_hist)
assert_equal(merkat_count_files_histogram(c(fa, fq_gz), k = 5, memory = "64M", threads = 2), rows)
n_limited <- merkat_count_files_to_disk(
  c(fa, fq_gz), output = disk_bin, k = 5, memory = "64M", min_count = 2, max_count = 3
)
assert_equal(n_limited, as.double(sum(exp_files$count >= 2 & exp_files$count <= 3)))
db_hist <- merkat_open_database(disk_bin)
assert_equal(merkat_database_histogram(db_hist, all_counted = TRUE), rows)
limits <- merkat_database_header(db_hist)
assert_equal(c(limits$min_count, limits$max_count), c(2, 3))
merkat_database_close(db_hist)

n_tsv <- merkat_count_files_to_disk(
  c(fa, fq_gz),
  output = disk_tsv,
  k = 5,
  memory = 64 * 1024 * 1024,
  threads = 2,
  temp_dir = tmp,
  format = "tsv",
  sorted = TRUE
)
assert_equal(n_tsv, as.double(nrow(exp_files)))
disk_tsv_df <- read.table(disk_tsv, sep = "\t", col.names = c("kmer", "count"), stringsAsFactors = FALSE)
disk_tsv_df$count <- as.numeric(disk_tsv_df$count)
assert_equal(disk_tsv_df, exp_files)

# Guard against overwriting input file and missing parent directory
orig_fa <- readLines(fa)
assert_error(
  merkat_count_files_to_disk(fa, output = fa, k = 5, memory = "64M", format = "tsv"),
  "input"
)
assert_equal(readLines(fa), orig_fa)
assert_error(
  merkat_count_files_to_disk(fa, output = file.path(tmp, "missing_dir", "out.merkat"), k = 5, memory = "64M")
)

# Set operations on databases.
ops_a <- file.path(tmp, "ops_a.merkat")
ops_b <- file.path(tmp, "ops_b.merkat")
ops_out <- file.path(tmp, "ops_out.merkat")
merkat_write_binary(merkat_count_records(c("ACGTTGCAAGGCTTACGATCG", "AAAAAAAA"), k = 5), ops_a)
merkat_write_binary(merkat_count_records(c("GGCTTACGATCGATCGGATTA", "AAAAAAA"), k = 5), ops_b)
read_all <- function(path) {
  db <- merkat_open_database(path)
  rows <- sort_df(merkat_database_read(db, n = 1000))
  merkat_database_close(db)
  rows
}
a_rows <- read_all(ops_a)
b_rows <- read_all(ops_b)
both <- merge(a_rows, b_rows, by = "kmer")
spectrum_of <- function(counts) {
  tab <- table(counts)
  data.frame(count = as.numeric(names(tab)), frequency = as.numeric(tab))
}
rows <- merkat_ops("a *[max] b", c(a = ops_a, b = ops_b), output = ops_out, threads = 2)
assert_equal(rows, spectrum_of(pmax(both$count.x, both$count.y)))
made <- read_all(ops_out)
assert_equal(made$kmer, sort(both$kmer))
assert_equal(made$count, pmax(both$count.x, both$count.y)[order(both$kmer)])
only_a <- a_rows[!(a_rows$kmer %in% b_rows$kmer), ]
assert_equal(merkat_ops("x - y", list(x = ops_a, y = ops_b)), spectrum_of(only_a$count))
union_rows <- merkat_ops("a + b", c(a = ops_a, b = ops_b), output = ops_out, min_count = 2)
assert_equal(sum(union_rows$frequency), as.double(nrow(a_rows) + nrow(b_rows) - nrow(both)))
assert_true(nrow(read_all(ops_out)) > 0 && all(read_all(ops_out)$count >= 2))
assert_error(merkat_ops("a +", c(a = ops_a)), "expected a name")
assert_error(merkat_ops("a + b", c(a = ops_a)), "no database for 'b'")
assert_error(merkat_ops("a", c(ops_a)), "must name every file")
assert_error(merkat_ops("a", c(a = ops_a), output = ops_a), "must not be an input")
assert_error(merkat_ops("a", c(a = file.path(tmp, "missing.merkat"))))
# Inputs limited, a number for all or by name, and counts capped.
union_of <- function(a, b) {
  all <- rbind(a, b)
  rows <- aggregate(count ~ kmer, data = all, FUN = sum)
  rows[order(rows$kmer), ]
}
limited <- union_of(a_rows[a_rows$count >= 2, ], b_rows[b_rows$count == 1, ])
rows <- merkat_ops("a + b", c(a = ops_a, b = ops_b), output = ops_out,
                   input_min_count = c(a = 2), input_max_count = c(b = 1))
assert_equal(rows, spectrum_of(limited$count))
made <- read_all(ops_out)
assert_equal(made$kmer, limited$kmer)
assert_equal(made$count, limited$count)
rows <- merkat_ops("a + b", c(a = ops_a, b = ops_b), output = ops_out, input_min_count = 2,
                   count_cap = 2)
capped <- union_of(a_rows[a_rows$count >= 2, ], b_rows[b_rows$count >= 2, ])
assert_equal(read_all(ops_out)$count, pmin(capped$count, 2))
assert_error(merkat_ops("a", c(a = ops_a), input_min_count = c(c = 2)), "'c', which is not a database")
assert_error(merkat_ops("a", c(a = ops_a), input_max_count = c(1, 2)), "one number")
assert_error(merkat_ops("a", c(a = ops_a), count_cap = 0), "count_cap")

# Count matrices of databases.
ops_c <- file.path(tmp, "ops_c.merkat")
merkat_write_binary(merkat_count_records(c("TTTTGGGGCCCCAAAA", "ACGTTGCAAGG"), k = 5), ops_c)
c_rows <- read_all(ops_c)
every <- sort(unique(c(a_rows$kmer, b_rows$kmer, c_rows$kmer)))
want <- sapply(list(a_rows, b_rows, c_rows), function(rows) {
  counts <- rows$count[match(every, rows$kmer)]
  as.integer(ifelse(is.na(counts), 0, counts))
})
dimnames(want) <- list(every, c("x", "ops_b", "ops_c"))
samples <- c(x = ops_a, ops_b, ops_c)
in_order <- function(m) m[order(rownames(m)), , drop = FALSE]
m <- merkat_matrix(samples, threads = 2)
assert_true(is.integer(m))
assert_equal(in_order(m), want)
assert_equal(rownames(merkat_matrix(samples, threads = 1)), rownames(m))
unnamed <- merkat_matrix(samples, kmers = FALSE)
assert_true(is.null(rownames(unnamed)))
assert_equal(unname(unnamed), unname(m))
assert_equal(colnames(unnamed), colnames(want))
shared <- want[rowSums(want > 0) >= 2, , drop = FALSE]
assert_true(nrow(shared) > 0 && nrow(shared) < nrow(want))
assert_equal(in_order(merkat_matrix(samples, min_samples = 2)), shared)
twice <- want >= 2
twice <- twice[rowSums(twice) > 0, , drop = FALSE]
present <- merkat_matrix(samples, min_count = 2, presence = TRUE)
assert_true(is.logical(present))
assert_equal(in_order(present), twice)
tsv_out <- file.path(tmp, "matrix.tsv")
made <- merkat_matrix(samples, output = tsv_out, min_samples = 2)
assert_equal(made, c(rows = as.double(nrow(shared)), kmers = as.double(length(every))))
read_back <- as.matrix(read.delim(tsv_out, row.names = 1))
assert_equal(read_back[rownames(shared), , drop = FALSE], shared)
npy_out <- file.path(tmp, "matrix.npy")
made <- merkat_matrix(samples, output = npy_out)
assert_equal(made[["rows"]], as.double(length(every)))
assert_equal(readBin(npy_out, "raw", 6), c(as.raw(0x93), charToRaw("NUMPY")))
assert_error(merkat_matrix(c(ops_a, ops_a)), "two samples are named 'ops_a'")
assert_error(merkat_matrix(samples, min_samples = 2, max_samples = 1), "less than")
assert_error(merkat_matrix(samples, output = ops_a), "must not be an input")
assert_error(merkat_matrix(samples, format = "npy"), "format")
assert_error(merkat_matrix(samples, output = tsv_out, format = "csv"), "format")
assert_error(merkat_matrix(c(ops_a, file.path(tmp, "missing.merkat"))), "missing.merkat")
assert_error(merkat_matrix(character()), "paths")

# Reads profiled and filtered by their k-mers
set.seed(7)
genome <- paste(sample(c("A", "C", "G", "T"), 4000, replace = TRUE), collapse = "")
other <- paste(sample(c("A", "C", "G", "T"), 4000, replace = TRUE), collapse = "")
k <- 21
counter <- merkat_counter(k)
merkat_add_records(counter, genome)
genome_db <- file.path(tmp, "genome.merkat")
merkat_write_binary(counter, genome_db)
starts <- (seq_len(200) * 37) %% 3500 + 1
lengths <- 15 + (seq_len(200) * 13) %% 140
reads <- ifelse(seq_len(200) %% 4 == 0, substring(other, starts, starts + lengths - 1),
                substring(genome, starts, starts + lengths - 1))
names <- sprintf("r%d", seq_along(reads))
fastq <- function(names, reads) {
  quality <- vapply(nchar(reads), function(n) strrep("I", n), character(1))
  as.vector(rbind(paste0("@", names, " about it"), reads, "+", quality))
}
reads_fq <- file.path(tmp, "reads.fq")
writeLines(fastq(names, reads), reads_fq)
db <- merkat_open_database(genome_db)
alongs <- merkat_database_counts_along_many(db, reads)
profile_tsv <- file.path(tmp, "profile.tsv")
summary <- merkat_profile(db, reads_fq, profile_tsv, threads = 2)
lines <- vapply(seq_along(reads), function(i) paste(c(names[i], alongs[[i]]), collapse = "\t"), character(1))
assert_equal(readLines(profile_tsv), lines)
assert_equal(summary[["reads"]], 200)
assert_equal(summary[["kmers"]], as.double(sum(lengths(alongs))))
assert_equal(summary[["found"]], as.double(sum(unlist(alongs) > 0)))
summary <- merkat_profile(genome_db, reads_fq, file.path(tmp, "profile.tsv.gz"), memory = "64M")
assert_equal(readLines(gzfile(file.path(tmp, "profile.tsv.gz"))), lines)

hits <- vapply(alongs, function(a) sum(a > 0), numeric(1))
all <- lengths(alongs)
kept_fq <- file.path(tmp, "kept.fq")
kept <- function(keep, ...) {
  summary <- merkat_filter(db, reads_fq, kept_fq, ...)
  assert_equal(readLines(kept_fq), fastq(names[keep], reads[keep]), paste(names(list(...)), collapse = " "))
  assert_equal(summary[["written"]], as.double(sum(keep)))
}
kept(hits >= 1)
kept(hits == 0, max_kmers = 0)
kept(all > 0 & hits >= 0.5 * all, min_share = 0.5)
kept(hits >= 5 & hits <= 50, min_kmers = 5, max_kmers = 50)
kept(all > 0 & hits == all, min_share = 1)
first_absent <- vapply(alongs, function(a) if (all(a > 0)) NA_real_ else as.double(which(a == 0)[1]), numeric(1))
trimmed <- ifelse(is.na(first_absent), reads, substr(reads, 1, first_absent + k - 2))
keep <- all > 0 & (is.na(first_absent) | first_absent > 1)
summary <- merkat_filter(genome_db, reads_fq, kept_fq, trim = TRUE)
assert_equal(readLines(kept_fq), fastq(names[keep], trimmed[keep]))
merkat_filter(db, reads_fq, file.path(tmp, "masked.fq.gz"), mask = TRUE, min_count = 2)
masked <- readLines(gzfile(file.path(tmp, "masked.fq.gz")))
assert_equal(masked[c(TRUE, FALSE, FALSE, FALSE)], paste0("@", names, " about it"))
assert_equal(nchar(masked[c(FALSE, TRUE, FALSE, FALSE)]), nchar(reads))

# Pairs, kept together
mates <- c(reads[101:200], reads[1:100])
mates_fq <- file.path(tmp, "mates.fq")
writeLines(fastq(names, mates), mates_fq)
outs <- file.path(tmp, c("out1.fq", "out2.fq"))
summary <- merkat_filter(db, c(reads_fq, mates_fq), outs[1], paired_output = outs[2], max_kmers = 0)
mate_hits <- c(hits[101:200], hits[1:100])
keep <- hits + mate_hits == 0
assert_equal(readLines(outs[1]), fastq(names[keep], reads[keep]))
assert_equal(readLines(outs[2]), fastq(names[keep], mates[keep]))
assert_equal(summary[["reads"]], 400)
short_fq <- file.path(tmp, "short.fq")
writeLines(fastq(names[1:10], reads[1:10]), short_fq)
assert_error(merkat_filter(db, c(reads_fq, short_fq), outs[1], paired_output = outs[2]), "fewer reads than")
assert_error(merkat_filter(db, reads_fq, outs[1], paired_output = outs[2]), "pairs")
assert_error(merkat_filter(db, c(reads_fq, mates_fq), outs[1], paired_output = paste0(outs[2], ".gz")), "gz")
assert_error(merkat_filter(db, reads_fq, kept_fq, min_kmers = 1, min_share = 0.5), "not both")
assert_error(merkat_filter(db, reads_fq, kept_fq, min_share = 1.5), "from 0 to 1")
assert_error(merkat_filter(db, reads_fq, kept_fq, trim = TRUE, mask = TRUE), "not both")
assert_error(merkat_filter(db, reads_fq, kept_fq, trim = TRUE, max_kmers = 0), "trim")
assert_error(merkat_filter(db, reads_fq, kept_fq, min_count = 0), "min_count")
assert_error(merkat_filter(db, reads_fq, reads_fq), "input")
assert_error(merkat_profile(db, file.path(tmp, "missing.fq"), profile_tsv), "missing.fq")
assert_error(merkat_profile(reads_fq, reads_fq, profile_tsv), "merkat database")
merkat_database_close(db)

# 5. Argument validation & error handling
assert_error(merkat_counter(0))
assert_error(merkat_counter(-1))
assert_error(merkat_counter(3.5))
assert_error(merkat_count_files(fa, k = 5, threads = 0))
assert_error(merkat_count_files(fa, k = 5, threads = 1, readers = 0))
assert_error(merkat_count_files(fa, k = 5, threads = 2, readers = 0))
assert_error(merkat_count_files(c(fa, NA_character_), k = 5))
assert_error(merkat_count_files(file.path(tmp, "missing.fa"), k = 5))
assert_error(merkat_count_files_to_disk(fa, output = disk_bin, k = 257, memory = "64M"))
assert_error(merkat_count_files_to_disk(fa, output = disk_bin, k = 5, memory = "1M"))
assert_error(merkat_count_files_to_disk(fa, output = disk_bin, k = 5, memory = "64M", readers = 0))
assert_error(merkat_get("not_a_counter", "ACG"))

cat("All R merkat tests passed!\n")
