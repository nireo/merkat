# Internal helper: unwrap an extendr `result_list` into a value or clean R stop().
.unwrap <- function(res) {
  if (!is.null(res$err)) {
    stop(res$err, call. = FALSE)
  }
  res$ok
}

# Internal helper: attach data.frame attributes in O(1) without copying columns.
.as_df <- function(cols) {
  n <- if (length(cols) > 0L) length(cols[[1L]]) else 0L
  structure(cols, class = "data.frame", row.names = .set_row_names(n))
}

.check_scalar_logical <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a single non-NA logical value", name), call. = FALSE)
  }
  x
}

.check_scalar_numeric <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be a single non-NA numeric value", name), call. = FALSE)
  }
  as.double(x)
}

.check_optional_numeric <- function(x, name) {
  if (is.null(x)) {
    return(NULL)
  }
  .check_scalar_numeric(x, name)
}

.check_scalar_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop(sprintf("`%s` must be a single non-empty character string", name), call. = FALSE)
  }
  x
}

.check_memory <- function(memory) {
  if (is.null(memory)) {
    return(NULL)
  }
  if (length(memory) != 1L || is.na(memory) || !(is.character(memory) || is.numeric(memory))) {
    stop("`memory` must be a single numeric byte count or size string such as '2G'", call. = FALSE)
  }
  memory
}

.check_character_vec <- function(x, name) {
  if (!is.character(x)) {
    stop(sprintf("`%s` must be a character vector", name), call. = FALSE)
  }
  x
}

#' Create an empty merkat k-mer counter
#' @export
merkat_counter <- function(k, canonical = TRUE, capacity = 0) {
  k <- .check_scalar_numeric(k, "k")
  canonical <- .check_scalar_logical(canonical, "canonical")
  capacity <- .check_scalar_numeric(capacity, "capacity")
  .unwrap(.Call(wrap__rust_merkat_counter, k, canonical, capacity))
}

#' Get k-mer length of a counter
#' @export
merkat_k <- function(counter) {
  .unwrap(.Call(wrap__rust_merkat_k, counter))
}

#' Check whether a counter combines reverse complements
#' @export
merkat_is_canonical <- function(counter) {
  .unwrap(.Call(wrap__rust_merkat_is_canonical, counter))
}

#' Number of distinct k-mers in a counter (returned as numeric/double)
#' @export
merkat_len <- function(counter) {
  .unwrap(.Call(wrap__rust_merkat_len, counter))
}

#' @export
length.merkat_counter <- function(x) {
  merkat_len(x)
}

#' @export
print.merkat_counter <- function(x, ...) {
  cat(sprintf(
    "<merkat_counter: k=%d, canonical=%s, distinct=%.0f>\n",
    merkat_k(x),
    if (merkat_is_canonical(x)) "TRUE" else "FALSE",
    merkat_len(x)
  ))
  invisible(x)
}

#' Add DNA sequence records (character vector) into a counter
#' @export
merkat_add_records <- function(counter, records) {
  records <- .check_character_vec(records, "records")
  .unwrap(.Call(wrap__rust_merkat_add_records, counter, records))
  invisible(counter)
}

#' Stream FASTA/FASTQ (plain or gzipped) or BAM files into a counter
#' @export
merkat_add_files <- function(counter, paths) {
  paths <- path.expand(.check_character_vec(paths, "paths"))
  .unwrap(.Call(wrap__rust_merkat_add_files, counter, paths))
}

#' Merge counts from source into target (emptying source)
#' @export
merkat_merge <- function(target, source) {
  .unwrap(.Call(wrap__rust_merkat_merge, target, source))
  invisible(target)
}

#' Count k-mers directly from FASTA/FASTQ (plain or gzipped) or BAM files
#' @export
merkat_count_files <- function(
  paths,
  k,
  canonical = TRUE,
  threads = NULL,
  readers = 2,
  capacity = 0
) {
  paths <- path.expand(.check_character_vec(paths, "paths"))
  k <- .check_scalar_numeric(k, "k")
  canonical <- .check_scalar_logical(canonical, "canonical")
  threads <- .check_optional_numeric(threads, "threads")
  readers <- .check_scalar_numeric(readers, "readers")
  capacity <- .check_scalar_numeric(capacity, "capacity")
  .unwrap(.Call(wrap__rust_merkat_count_files, paths, k, canonical, threads, readers, capacity))
}

#' Count k-mers from a character vector of DNA sequences
#' @export
merkat_count_records <- function(
  records,
  k,
  canonical = TRUE,
  threads = NULL,
  capacity = 0
) {
  records <- .check_character_vec(records, "records")
  k <- .check_scalar_numeric(k, "k")
  canonical <- .check_scalar_logical(canonical, "canonical")
  threads <- .check_optional_numeric(threads, "threads")
  capacity <- .check_scalar_numeric(capacity, "capacity")
  .unwrap(.Call(wrap__rust_merkat_count_records, records, k, canonical, threads, capacity))
}

#' Count k-mers from files within a memory budget on disk (k <= 256)
#'
#' Writes a merkat database (`"binary"`), text (`"tsv"`), a KMC database
#' (`"kmc"`: two files, named by `output` with `.kmc_pre` and `.kmc_suf`), a
#' KFF file (`"kff"`) or a FastK table (`"fastk"`: a stub that `output` names
#' and a hidden part beside it). `memory` defaults to three quarters of the machine's, and
#' `threads` to every core. Returns the number of k-mers written.
#' @export
merkat_count_files_to_disk <- function(
  paths,
  output,
  k,
  memory = NULL,
  canonical = TRUE,
  threads = NULL,
  readers = 2,
  temp_dir = NULL,
  format = c("binary", "tsv", "kmc", "kff", "fastk"),
  sorted = FALSE,
  min_count = 1,
  max_count = NULL
) {
  paths <- path.expand(.check_character_vec(paths, "paths"))
  output <- path.expand(.check_scalar_string(output, "output"))
  k <- .check_scalar_numeric(k, "k")
  memory <- .check_memory(memory)
  canonical <- .check_scalar_logical(canonical, "canonical")
  threads <- .check_optional_numeric(threads, "threads")
  readers <- .check_scalar_numeric(readers, "readers")
  if (!is.null(temp_dir)) {
    temp_dir <- path.expand(.check_scalar_string(temp_dir, "temp_dir"))
  }
  format <- match.arg(format)
  sorted <- .check_scalar_logical(sorted, "sorted")
  min_count <- .check_scalar_numeric(min_count, "min_count")
  if (!is.null(max_count)) {
    max_count <- .check_scalar_numeric(max_count, "max_count")
  }
  .unwrap(.Call(
    wrap__rust_merkat_count_files_to_disk,
    paths,
    output,
    k,
    memory,
    canonical,
    threads,
    readers,
    temp_dir,
    format,
    sorted,
    min_count,
    max_count
  ))
}

#' Compute the k-mer count spectrum of files within a memory budget (k <= 256)
#' @export
merkat_count_files_histogram <- function(
  paths,
  k,
  memory = NULL,
  canonical = TRUE,
  threads = NULL,
  readers = 2,
  temp_dir = NULL
) {
  paths <- path.expand(.check_character_vec(paths, "paths"))
  k <- .check_scalar_numeric(k, "k")
  memory <- .check_memory(memory)
  canonical <- .check_scalar_logical(canonical, "canonical")
  threads <- .check_optional_numeric(threads, "threads")
  readers <- .check_scalar_numeric(readers, "readers")
  if (!is.null(temp_dir)) {
    temp_dir <- path.expand(.check_scalar_string(temp_dir, "temp_dir"))
  }
  .as_df(.unwrap(.Call(
    wrap__rust_merkat_count_files_histogram,
    paths,
    k,
    memory,
    canonical,
    threads,
    readers,
    temp_dir
  )))
}

#' Vectorized lookup of k-mer counts, in a counter or an open database
#' @export
merkat_get <- function(counter, kmers) {
  kmers <- .check_character_vec(kmers, "kmers")
  .unwrap(.Call(wrap__rust_merkat_get, counter, kmers))
}

#' @export
`[.merkat_counter` <- function(x, i) {
  merkat_get(x, i)
}

#' Compute the k-mer count spectrum (histogram) as a data.frame
#' @export
merkat_histogram <- function(counter) {
  .as_df(.unwrap(.Call(wrap__rust_merkat_histogram, counter)))
}

#' Return up to n most abundant k-mers as a data.frame
#' @export
merkat_top_k <- function(counter, n = 20) {
  n <- .check_scalar_numeric(n, "n")
  .as_df(.unwrap(.Call(wrap__rust_merkat_top_k, counter, n)))
}

#' Count distinct k-mers falling within [min_count, max_count]
#' @export
merkat_count_filtered <- function(counter, min_count = 1, max_count = NULL) {
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  .unwrap(.Call(wrap__rust_merkat_count_filtered, counter, min_count, max_count))
}

#' Export k-mers and counts matching optional count bounds as a data.frame
#' @export
merkat_to_data_frame <- function(counter, min_count = 1, max_count = NULL) {
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  .as_df(.unwrap(.Call(wrap__rust_merkat_to_list, counter, min_count, max_count)))
}

#' @export
as.data.frame.merkat_counter <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...,
  min_count = 1,
  max_count = NULL
) {
  df <- merkat_to_data_frame(x, min_count = min_count, max_count = max_count)
  if (!is.null(row.names)) {
    attr(df, "row.names") <- row.names
  }
  df
}

#' Write headerless KMER<TAB>COUNT TSV file
#' @export
merkat_write_tsv <- function(counter, path, min_count = 1, max_count = NULL) {
  path <- path.expand(.check_scalar_string(path, "path"))
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  .unwrap(.Call(wrap__rust_merkat_write_tsv, counter, path, min_count, max_count))
  invisible(path)
}

#' Write a .merkat binary count database
#' @export
merkat_write_binary <- function(counter, path, min_count = 1, max_count = NULL) {
  path <- path.expand(.check_scalar_string(path, "path"))
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  .unwrap(.Call(wrap__rust_merkat_write_binary, counter, path, min_count, max_count))
  invisible(path)
}

#' Load a .merkat binary database into memory
#' @export
merkat_read_binary <- function(path) {
  path <- path.expand(.check_scalar_string(path, "path"))
  .unwrap(.Call(wrap__rust_merkat_read_binary, path))
}

#' Open a .merkat binary database to look k-mers up in
#'
#' The database is not loaded, so it may be larger than memory.
#' @export
merkat_open_database <- function(path, threads = NULL) {
  path <- path.expand(.check_scalar_string(path, "path"))
  threads <- .check_optional_numeric(threads, "threads")
  .unwrap(.Call(wrap__rust_merkat_open_database, path, threads))
}

#' What a merkat_database holds: k, strands, and how many k-mers of which counts
#' @export
merkat_database_header <- function(db) {
  .unwrap(.Call(wrap__rust_merkat_database_header, db))
}

#' The counts of all k-mers of a sequence, from its first on
#'
#' K-mers with other bases than A, C, G and T have a count of 0.
#' @export
merkat_database_counts_along <- function(db, sequence) {
  sequence <- .check_scalar_string(sequence, "sequence")
  .unwrap(.Call(wrap__rust_merkat_database_counts_along, db, sequence))
}

#' The counts of all k-mers of many sequences, a numeric vector for each
#'
#' As `merkat_database_counts_along` of each, but looked up together, on all
#' the threads of the database: much faster for many short sequences.
#' @export
merkat_database_counts_along_many <- function(db, sequences) {
  if (!is.character(sequences)) {
    stop("`sequences` must be a character vector", call. = FALSE)
  }
  .unwrap(.Call(wrap__rust_merkat_database_counts_along_many, db, sequences))
}

#' The k-mer count spectrum a merkat_database has stored, as a data.frame
#'
#' `all_counted` includes the k-mers that were counted but, by limits on their
#' counts, left out of the database.
#' @export
merkat_database_histogram <- function(db, all_counted = FALSE) {
  all_counted <- .check_scalar_logical(all_counted, "all_counted")
  .as_df(.unwrap(.Call(wrap__rust_merkat_database_histogram, db, all_counted)))
}

#' Read the next n entries of a merkat_database, or fewer at its end, as a
#' data.frame
#' @export
merkat_database_read <- function(db, n = 100000) {
  n <- .check_scalar_numeric(n, "n")
  .as_df(.unwrap(.Call(wrap__rust_merkat_database_read, db, n)))
}

#' Make the union, intersection or difference of databases
#'
#' `expression` says what to make of the databases by their names: `a + b` has
#' the k-mers of either, `a * b` those of both, `a - b` those of `a` that `b`
#' does not have, and `a ~ b` those of `a` with the counts in `b` subtracted,
#' if more is left. `*` goes first, the others from left to right, and
#' parentheses group. After `+` or `*`, a rule in brackets says how the count
#' of a k-mer of both sides is made: `sum` (the default of `+`), `min` (that of
#' `*`), `max`, `left`, `right`, or for `*` also `diff`; `a +[max] b`, for
#' instance. `databases` names the files, as `c(a = "x.merkat", b =
#' "y.merkat")`. The result is written to `output` if there is one, with the
#' k-mers whose counts are within limits. Returns its count spectrum as a
#' data.frame, of all its k-mers.
#'
#' `input_min_count` and `input_max_count` take only the k-mers of some counts
#' of the databases: a number for all, or numbers named after some of them, as
#' `c(b = 2)`. `count_cap` makes larger counts of the result that, before
#' `min_count`, `max_count` and the spectrum see them.
#' @export
merkat_ops <- function(expression, databases, output = NULL, threads = NULL,
                       min_count = 1, max_count = NULL, input_min_count = NULL,
                       input_max_count = NULL, count_cap = NULL) {
  expression <- .check_scalar_string(expression, "expression")
  databases <- unlist(databases)
  if (!is.character(databases) || is.null(names(databases)) || any(names(databases) == "")) {
    stop("`databases` must name every file, as c(a = \"x.merkat\")", call. = FALSE)
  }
  paths <- path.expand(unname(databases))
  if (!is.null(output)) {
    output <- path.expand(.check_scalar_string(output, "output"))
  }
  threads <- .check_optional_numeric(threads, "threads")
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  count_cap <- .check_optional_numeric(count_cap, "count_cap")
  input_min_count <- .per_input(input_min_count, names(databases), "input_min_count")
  input_max_count <- .per_input(input_max_count, names(databases), "input_max_count")
  .as_df(.unwrap(.Call(
    wrap__rust_merkat_ops, expression, names(databases), paths, output, threads,
    min_count, max_count, input_min_count, input_max_count, count_cap
  )))
}

# A limit of every database of `names`, NA for none: a number for all, or
# numbers named after some of them.
.per_input <- function(x, names, what) {
  limits <- rep(NA_real_, length(names))
  if (is.null(x)) {
    return(limits)
  }
  if (!is.numeric(x) || anyNA(x)) {
    stop(sprintf("`%s` must be a number, or numbers named after databases", what), call. = FALSE)
  }
  if (is.null(names(x))) {
    if (length(x) != 1L) {
      stop(sprintf("`%s` must be one number, or name the databases", what), call. = FALSE)
    }
    return(rep(as.double(x), length(names)))
  }
  unknown <- setdiff(names(x), names)
  if (length(unknown) > 0L) {
    stop(sprintf("`%s` names '%s', which is not a database", what, unknown[1]), call. = FALSE)
  }
  limits[match(names(x), names)] <- as.double(x)
  limits
}

#' Make a count matrix of databases, one for each sample
#'
#' A row for every k-mer that from `min_samples` to `max_samples` of the
#' samples have, with its count in each, made in one pass over the databases,
#' none of which is loaded. `databases` are their files, as `c(a = "x.merkat",
#' "y.merkat")`: a sample without a name is named after its file, without the
#' extension. They must have the same k, and both or neither canonical k-mers.
#'
#' A sample has a k-mer if its count is at least `min_count`; its cell is 0
#' otherwise. With `presence`, cells say only whether it has it. Rows are in an
#' order that is the same for all databases of the same k, but not sorted.
#'
#' With `output`, the matrix is written there, as TSV or as a NumPy `.npy`
#' file, as `format` or the extension says, and `c(rows = , kmers = )` is
#' returned: the rows written, and the k-mers of all the samples. Without it,
#' the matrix is returned, with the k-mers as row names (unless `kmers` is
#' `FALSE`, which saves the time R takes to make them, about a second for a
#' million) and the samples as column names: of integers, or of doubles if a
#' count is too large for them, or logical with `presence`.
#' @export
merkat_matrix <- function(databases, output = NULL, min_count = 1, min_samples = 1,
                          max_samples = NULL, presence = FALSE, kmers = TRUE,
                          threads = NULL, format = NULL) {
  databases <- unlist(databases)
  if (!is.character(databases) || length(databases) == 0L || anyNA(databases)) {
    stop("`databases` must be the paths of the databases", call. = FALSE)
  }
  names <- names(databases)
  if (is.null(names)) {
    names <- rep("", length(databases))
  }
  unnamed <- is.na(names) | names == ""
  names[unnamed] <- tools::file_path_sans_ext(basename(databases[unnamed]))
  paths <- path.expand(unname(databases))
  if (!is.null(output)) {
    output <- path.expand(.check_scalar_string(output, "output"))
  }
  if (!is.null(format)) {
    format <- .check_scalar_string(format, "format")
  }
  min_count <- .check_scalar_numeric(min_count, "min_count")
  min_samples <- .check_scalar_numeric(min_samples, "min_samples")
  max_samples <- .check_optional_numeric(max_samples, "max_samples")
  presence <- .check_scalar_logical(presence, "presence")
  kmers <- .check_scalar_logical(kmers, "kmers")
  threads <- .check_optional_numeric(threads, "threads")
  made <- .unwrap(.Call(
    wrap__rust_merkat_matrix, names, paths, output, format, min_count, min_samples,
    max_samples, presence, kmers, threads
  ))
  if (is.null(output)) made else invisible(made)
}

#' Have merkat_database_read start from the first entry again
#' @export
merkat_database_rewind <- function(db) {
  .unwrap(.Call(wrap__rust_merkat_database_rewind, db))
  invisible(db)
}

#' Write the k-mers of a merkat_database within limits on their counts to a TSV
#' file, in alphabetical order if `sorted`
#'
#' With a `prefix`, only the k-mers that start with it are written: canonical
#' k-mers are the smaller of a k-mer and its reverse complement.
#' @export
merkat_database_write_tsv <- function(db, path, min_count = 1, max_count = NULL, sorted = FALSE,
                                      prefix = NULL) {
  path <- path.expand(.check_scalar_string(path, "path"))
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  sorted <- .check_scalar_logical(sorted, "sorted")
  if (!is.null(prefix)) prefix <- .check_scalar_string(prefix, "prefix")
  .unwrap(.Call(wrap__rust_merkat_database_write_tsv, db, path, min_count, max_count, sorted,
                prefix))
  invisible(path)
}

#' Verify the checksums of a merkat_database, which takes reading all of it
#' @export
merkat_database_verify <- function(db) {
  .unwrap(.Call(wrap__rust_merkat_database_verify, db))
  invisible(db)
}

#' Close a merkat_database
#' @export
merkat_database_close <- function(db) {
  .unwrap(.Call(wrap__rust_merkat_database_close, db))
  invisible(NULL)
}

#' @export
`[.merkat_database` <- function(x, i) {
  merkat_get(x, i)
}

#' @export
length.merkat_database <- function(x) {
  merkat_database_header(x)$entries
}

#' @export
print.merkat_database <- function(x, ...) {
  if (.unwrap(.Call(wrap__rust_merkat_database_is_open, x))) {
    h <- merkat_database_header(x)
    cat(sprintf(
      "<merkat_database: k=%d, canonical=%s, entries=%.0f>\n",
      h$k,
      if (h$canonical) "TRUE" else "FALSE",
      h$entries
    ))
  } else {
    cat("<merkat_database: closed>\n")
  }
  invisible(x)
}

#' Convert a merkat database, KMC database, KFF file or FastK table to another
#'
#' `to` is `"merkat"`, `"kmc"`, `"kff"` or `"fastk"`, or else the extension of
#' `output` says (`.merkat`, `.kmc_pre` or `.kmc_suf`, `.kff`, `.ktab`). A KMC database is named
#' by either of its files or by what their names start with. Sorting stays
#' within `memory` (three quarters of the machine's unless set), and what does
#' not fit waits in a temporary file in `temp_dir`. Returns the number of
#' k-mers written.
#' @export
merkat_convert <- function(input, output, to = NULL, threads = NULL, memory = NULL,
                           temp_dir = NULL, min_count = 1, max_count = NULL) {
  input <- path.expand(.check_scalar_string(input, "input"))
  output <- path.expand(.check_scalar_string(output, "output"))
  if (!is.null(to)) {
    to <- .check_scalar_string(to, "to")
  }
  threads <- .check_optional_numeric(threads, "threads")
  memory <- .check_memory(memory)
  if (!is.null(temp_dir)) {
    temp_dir <- path.expand(.check_scalar_string(temp_dir, "temp_dir"))
  }
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  .unwrap(.Call(
    wrap__rust_merkat_convert, input, output, to, threads, memory, temp_dir,
    min_count, max_count
  ))
}

.reads_inputs <- function(database, inputs) {
  if (!inherits(database, "merkat_database")) {
    database <- path.expand(.check_scalar_string(database, "database"))
  }
  inputs <- .check_character_vec(inputs, "inputs")
  list(database = database, inputs = path.expand(inputs))
}

#' Write the counts of the k-mers of every read of files
#'
#' A line for every read of the FASTA, FASTQ or BAM files `inputs`, gzip or not,
#' as `merkat profile` writes: its name, and then the count in `database` (a
#' merkat_database, or the path of one) of each of its k-mers from the first
#' on, separated by tabs. `output` is compressed if its name ends in `.gz`.
#' Returns what was read, as `c(reads = , bases = , kmers = , found = , ...)`.
#' @export
merkat_profile <- function(database, inputs, output, threads = NULL, memory = NULL) {
  read <- .reads_inputs(database, inputs)
  output <- path.expand(.check_scalar_string(output, "output"))
  threads <- .check_optional_numeric(threads, "threads")
  if (!is.null(memory)) memory <- .check_memory(memory)
  invisible(unlist(.unwrap(.Call(
    wrap__rust_merkat_profile, read$database, read$inputs, output, threads, memory
  ))))
}

#' Write the reads of files that their k-mers say to keep
#'
#' As `merkat filter`: a k-mer is found if its count in `database` (a
#' merkat_database, or the path of one) is from `min_count` to `max_count`.
#' Reads are kept if from `min_kmers` to `max_kmers` of their k-mers are found,
#' or from `min_share` to `max_share` of them (such as 0.5); by default, if at
#' least one is, or none with a maximum. With `trim`, every read is cut short
#' where its first k-mer that is not found starts instead, and with `mask`,
#' written with N for every base of the k-mers that are not.
#'
#' With `paired_output`, `inputs` are pairs of files, the first reads and the
#' second, one after the other; the first reads go to `output` and the second
#' to `paired_output`, and the two reads of a pair are kept or left out
#' together. Reads of BAM files are written as FASTQ. Outputs are compressed if their names end in `.gz`. Returns what
#' was read and written, as `c(reads = , bases = , kmers = , found = , written
#' = , written_bases = , masked = )`.
#' @export
merkat_filter <- function(database, inputs, output, paired_output = NULL,
                          min_count = 1, max_count = NULL, min_kmers = NULL,
                          max_kmers = NULL, min_share = NULL, max_share = NULL,
                          trim = FALSE, mask = FALSE, threads = NULL, memory = NULL) {
  read <- .reads_inputs(database, inputs)
  output <- path.expand(.check_scalar_string(output, "output"))
  if (!is.null(paired_output)) {
    paired_output <- path.expand(.check_scalar_string(paired_output, "paired_output"))
  }
  min_count <- .check_scalar_numeric(min_count, "min_count")
  max_count <- .check_optional_numeric(max_count, "max_count")
  min_kmers <- .check_optional_numeric(min_kmers, "min_kmers")
  max_kmers <- .check_optional_numeric(max_kmers, "max_kmers")
  min_share <- .check_optional_numeric(min_share, "min_share")
  max_share <- .check_optional_numeric(max_share, "max_share")
  trim <- .check_scalar_logical(trim, "trim")
  mask <- .check_scalar_logical(mask, "mask")
  threads <- .check_optional_numeric(threads, "threads")
  if (!is.null(memory)) memory <- .check_memory(memory)
  invisible(unlist(.unwrap(.Call(
    wrap__rust_merkat_filter, read$database, read$inputs, output, paired_output,
    min_count, max_count, min_kmers, max_kmers, min_share, max_share, trim, mask,
    threads, memory
  ))))
}
