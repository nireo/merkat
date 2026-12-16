/* merkat: fast, exact counting of DNA k-mers. https://github.com/nireo/merkat
 *
 * - Functions that can fail return MERKAT_OK (zero) or what went wrong, of
 *   which merkat_error_message() has the details. What they give back, they
 *   write where their last arguments point, and only if they succeed.
 * - The options, output and other structs mean the defaults where they are all
 *   zeros, as after `merkat_options options = {0};`. A NULL pointer to one
 *   means the defaults too.
 * - Every object has a function that frees it, which takes NULL as well.
 * - Objects may be used from any thread. One that no function is changing, as
 *   its argument is const everywhere, may be used from several at a time.
 * - K-mers are of A, C, G and T, read in either case and written in upper
 *   case. Paths are UTF-8 on Windows and any bytes elsewhere.
 */
#ifndef MERKAT_H
#define MERKAT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- Errors ------------------------------------------------------------- */

typedef enum merkat_status {
    MERKAT_OK = 0,
    /* What was asked for makes no sense, such as a k of zero. */
    MERKAT_INVALID_ARGUMENT = 1,
    /* Reading or writing failed, or there is no such file. */
    MERKAT_IO_ERROR = 2,
    /* A file is damaged, or not in the format that it should be in. */
    MERKAT_INVALID_DATA = 3,
    /* A count would be more than 64 bits hold. */
    MERKAT_OVERFLOW = 4,
    MERKAT_OUT_OF_MEMORY = 5,
    /* The progress callback said to stop. */
    MERKAT_CANCELLED = 6,
    /* A bug in merkat, or a thread that could not start. Free the objects that
     * were being changed. */
    MERKAT_INTERNAL_ERROR = 7
} merkat_status;

/* What went wrong in the last function that failed on this thread, or "". It
 * is valid until the next one fails. */
const char *merkat_error_message(void);

/* The version of the library, such as "0.1.0". */
const char *merkat_version(void);

/* ---- Options ------------------------------------------------------------ */

/* How far reading has come: the records and bases of a file so far. */
typedef struct merkat_progress {
    /* The file, where several are read at once, or NULL. */
    const char *path;
    uint64_t records;
    uint64_t bases;
} merkat_progress;

/* Called about once a second by every thread that reads a file to count, so
 * maybe by several at the same time. Counting stops with MERKAT_CANCELLED if it returns false.
 * It must not throw or jump out. */
typedef bool (*merkat_progress_fn)(const merkat_progress *progress, void *user);

/* What to work with. None of this changes a result. */
typedef struct merkat_options {
    /* Threads, or 0 for one on every core. */
    size_t threads;
    /* Bytes of memory to stay within, at least 64 MiB, or 0: for three quarters
     * of the machine's, and for merkat_profile and merkat_filter_reads, 1 GiB.
     * Counters are always in memory, whatever it takes. */
    uint64_t memory;
    /* Where to put what does not fit in memory, or NULL for where the system
     * has temporary files. */
    const char *temp_dir;
    /* Files to read at the same time when counting, or 0 for 2. */
    size_t readers;
    /* Called while files are counted, with `user`, unless it is NULL. */
    merkat_progress_fn progress;
    void *user;
} merkat_options;

typedef enum merkat_format {
    /* What the extension of the output says: .merkat, .tsv or .txt, .kmc_pre or
     * .kmc_suf, .kff, or .ktab. */
    MERKAT_FORMAT_AUTO = 0,
    /* A merkat database. */
    MERKAT_FORMAT_MERKAT = 1,
    /* KMER<TAB>COUNT lines. */
    MERKAT_FORMAT_TSV = 2,
    /* A KMC database, of two files that the output's name begins. */
    MERKAT_FORMAT_KMC = 3,
    /* A KFF file. */
    MERKAT_FORMAT_KFF = 4,
    /* A FastK table, of a stub that the output names and a hidden part beside
     * it. */
    MERKAT_FORMAT_FASTK = 5
} merkat_format;

/* What to write of what was counted. */
typedef struct merkat_output {
    merkat_format format;
    /* Write only k-mers with counts from min_count to max_count; a max_count
     * of 0 is no limit. */
    uint64_t min_count;
    uint64_t max_count;
    /* Write text in alphabetical order. Other formats have their own. */
    bool sorted;
} merkat_output;

/* ---- Histograms --------------------------------------------------------- */

/* How many k-mers were seen how many times. */
typedef struct merkat_histogram merkat_histogram;

typedef struct merkat_histogram_row {
    uint64_t count;
    /* The distinct k-mers with that count. */
    uint64_t kmers;
} merkat_histogram_row;

/* The rows, in ascending order of their counts, and how many there are. They
 * are valid until the histogram is freed. */
const merkat_histogram_row *merkat_histogram_rows(const merkat_histogram *histogram,
                                                  size_t *rows);
void merkat_histogram_free(merkat_histogram *histogram);

/* ---- Entries ------------------------------------------------------------ */

/* Goes through the k-mers of a counter or a database once, in no particular
 * order. */
typedef struct merkat_entries merkat_entries;

/* The next k-mer, as a string of k bases that is valid until the next call, and
 * its count. At the end the k-mer is NULL:
 *
 *     while ((status = merkat_entries_next(entries, &kmer, &count)) == MERKAT_OK && kmer)
 */
merkat_status merkat_entries_next(merkat_entries *entries, const char **kmer, uint64_t *count);

/* The next k-mers, `capacity` at most: k bases each, with nothing between or
 * after them, to `kmers`, and their counts to `counts`. `read` is how many
 * there were, and 0 only at the end. Faster than one at a time. */
merkat_status merkat_entries_read(merkat_entries *entries, size_t capacity, char *kmers,
                                  uint64_t *counts, size_t *read);
void merkat_entries_free(merkat_entries *entries);

/* ---- Counters: counts in memory ----------------------------------------- */

typedef struct merkat_counter merkat_counter;

typedef struct merkat_input_stats {
    uint64_t records;
    uint64_t bases;
} merkat_input_stats;

/* An empty counter of k-mers of any length from 1. If `canonical`, a k-mer and
 * its reverse complement count as one, the smaller of them. */
merkat_status merkat_counter_new(size_t k, bool canonical, merkat_counter **counter);

/* Count the k-mers of FASTA, FASTQ (gzipped or not) or BAM files. */
merkat_status merkat_count_files(const char *const *paths, size_t files, size_t k, bool canonical,
                                 const merkat_options *options, merkat_counter **counter);

/* Load a merkat database into memory. */
merkat_status merkat_counter_read(const char *path, merkat_counter **counter);
void merkat_counter_free(merkat_counter *counter);

/* Count the k-mers of a sequence. Those with other bases are left out. */
merkat_status merkat_counter_add(merkat_counter *counter, const char *sequence, size_t length);

/* Count the k-mers of a file too, on one thread. `stats` may be NULL. */
merkat_status merkat_counter_add_file(merkat_counter *counter, const char *path,
                                      merkat_input_stats *stats);

/* Add the counts of `other`, of the same k and strands, which is empty then. */
merkat_status merkat_counter_merge(merkat_counter *counter, merkat_counter *other);

size_t merkat_counter_k(const merkat_counter *counter);
bool merkat_counter_canonical(const merkat_counter *counter);
/* The number of distinct k-mers. */
uint64_t merkat_counter_len(const merkat_counter *counter);

/* The count of a k-mer, of either strand if canonical: 0 if it was not seen,
 * is not of k bases, or has other bases than A, C, G and T. */
uint64_t merkat_counter_get(const merkat_counter *counter, const char *kmer, size_t length);

/* The counts of many k-mers, of k bases each with nothing between them. Faster
 * than one at a time. */
merkat_status merkat_counter_get_many(const merkat_counter *counter, const char *kmers,
                                      size_t number, uint64_t *counts);

/* The counts of many k-mers of up to 32 bases, of two bits each: A is 0, C 1, G
 * 2 and T 3, and the last base is in the lowest bits. */
merkat_status merkat_counter_get_packed(const merkat_counter *counter, const uint64_t *kmers,
                                        size_t number, uint64_t *counts);

merkat_status merkat_counter_histogram(const merkat_counter *counter,
                                       merkat_histogram **histogram);

/* The `number` most abundant k-mers, or all if there are fewer, from the most
 * abundant on: k bases each to `kmers`, and their counts to `counts`. `found`
 * is how many there are. */
merkat_status merkat_counter_top(const merkat_counter *counter, size_t number, char *kmers,
                                 uint64_t *counts, size_t *found);

/* The k-mers with counts from min_count to max_count (0 is no limit). The
 * counter must not be changed or freed before the entries are. */
merkat_status merkat_counter_entries(const merkat_counter *counter, uint64_t min_count,
                                     uint64_t max_count, merkat_entries **entries);

/* Write a merkat database or text. `written`, the number of k-mers, may be
 * NULL. */
merkat_status merkat_counter_write(const merkat_counter *counter, const char *path,
                                   const merkat_output *output, uint64_t *written);

/* ---- Counting within a limit of memory ---------------------------------- */

/* Count the k-mers of files, of up to 256 bases, straight to a file. `written`,
 * the number of k-mers, may be NULL. */
merkat_status merkat_count_files_to(const char *const *paths, size_t files, size_t k,
                                    bool canonical, const merkat_options *options,
                                    const char *path, const merkat_output *output,
                                    uint64_t *written);

/* Count the k-mers of files, of up to 256 bases, and keep only how many there
 * are of every count. */
merkat_status merkat_count_files_histogram(const char *const *paths, size_t files, size_t k,
                                           bool canonical, const merkat_options *options,
                                           merkat_histogram **histogram);

/* ---- Databases: counts in a file ---------------------------------------- */

/* A merkat database that k-mers are looked up in without loading it, so it may
 * be larger than memory. The file must not be changed while it is open. */
typedef struct merkat_database merkat_database;

/* Open a database, to look many k-mers up in on that many threads, or on one
 * for every core if `threads` is 0. */
merkat_status merkat_database_open(const char *path, size_t threads, merkat_database **database);
void merkat_database_free(merkat_database *database);

size_t merkat_database_k(const merkat_database *database);
bool merkat_database_canonical(const merkat_database *database);
/* The number of distinct k-mers. */
uint64_t merkat_database_len(const merkat_database *database);

/* As of a counter. Many k-mers at a time are looked up many times faster, above
 * all if the database does not fit in memory. */
merkat_status merkat_database_get(const merkat_database *database, const char *kmer,
                                  size_t length, uint64_t *count);
merkat_status merkat_database_get_many(const merkat_database *database, const char *kmers,
                                       size_t number, uint64_t *counts);
merkat_status merkat_database_get_packed(const merkat_database *database, const uint64_t *kmers,
                                         size_t number, uint64_t *counts);

/* The count of every k-mer of every sequence, from its first on, and 0 for those
 * with other bases than A, C, G and T. A sequence has length - k + 1 of them,
 * or none if it is shorter than k; those of all sequences follow each other in
 * `counts`. */
merkat_status merkat_database_counts_along(const merkat_database *database,
                                           const char *const *sequences, const size_t *lengths,
                                           size_t number, uint64_t *counts);

/* The histogram stored in the database: of its k-mers, or if `all_counted` also
 * of those that limits on their counts left out of it. */
merkat_status merkat_database_histogram(const merkat_database *database, bool all_counted,
                                        merkat_histogram **histogram);

/* All k-mers. The database may be freed before the entries are. */
merkat_status merkat_database_entries(const merkat_database *database, merkat_entries **entries);

/* Write the k-mers as text: only those that start with `prefix`, unless it is
 * NULL. Sorting stays within the memory of the options. */
merkat_status merkat_database_write_tsv(const merkat_database *database, const char *path,
                                        const char *prefix, const merkat_output *output,
                                        const merkat_options *options);

/* Check the checksums of the whole file. */
merkat_status merkat_database_verify(const merkat_database *database);

/* ---- Files -------------------------------------------------------------- */

/* Convert between merkat databases, KMC databases, KFF files and FastK tables.
 * `written`, the number of k-mers, may be NULL. */
merkat_status merkat_convert(const char *input, const char *path, const merkat_output *output,
                             const merkat_options *options, uint64_t *written);

/* A database of an expression. */
typedef struct merkat_operand {
    const char *name;
    const merkat_database *database;
    /* Take only its k-mers with counts from min_count to max_count; a max_count
     * of 0 is no limit. */
    uint64_t min_count;
    uint64_t max_count;
} merkat_operand;

/* Make the union, intersection or difference of databases, such as of
 * "(a + b) - c" (see `merkat ops --help`), and write the database to `path`,
 * unless it is NULL. Counts above `count_cap` become that, unless it is 0.
 * `histogram` is of the result, with the k-mers that `output` leaves out, and
 * may be NULL. */
merkat_status merkat_ops(const char *expression, const merkat_operand *operands, size_t number,
                         uint64_t count_cap, const char *path, const merkat_output *output,
                         const merkat_options *options, merkat_histogram **histogram);

typedef struct merkat_reads_summary {
    /* The reads, and their bases. */
    uint64_t reads;
    uint64_t bases;
    /* Their k-mers, and those of them that were found. */
    uint64_t kmers;
    uint64_t found;
    /* The reads written, and their bases, of which `masked` were masked. */
    uint64_t written;
    uint64_t written_bases;
    uint64_t masked;
} merkat_reads_summary;

/* Write a line for every read of files: its name, and the count of each of its
 * k-mers. Outputs are gzipped if their names end in .gz. `summary` may be
 * NULL. */
merkat_status merkat_profile(const merkat_database *database, const char *const *paths,
                             size_t files, const char *path, const merkat_options *options,
                             merkat_reads_summary *summary);

typedef enum merkat_limit_kind {
    MERKAT_LIMIT_NONE = 0,
    /* A number of k-mers. */
    MERKAT_LIMIT_KMERS = 1,
    /* A share of the k-mers of a read, from 0 to 1. */
    MERKAT_LIMIT_SHARE = 2
} merkat_limit_kind;

typedef struct merkat_limit {
    merkat_limit_kind kind;
    double value;
} merkat_limit;

typedef enum merkat_action {
    /* Keep the reads of which from min_kmers to max_kmers k-mers are found: at
     * least one, if there is no limit. */
    MERKAT_KEEP = 0,
    /* Cut reads short where their first k-mer that is not found starts. */
    MERKAT_TRIM = 1,
    /* Write N for every base of the k-mers that are not found. */
    MERKAT_MASK = 2
} merkat_action;

/* Which reads to write, and what of them. */
typedef struct merkat_filter {
    /* A k-mer is found if its count in the database is from min_count to
     * max_count; a max_count of 0 is no limit. */
    uint64_t min_count;
    uint64_t max_count;
    merkat_action action;
    merkat_limit min_kmers;
    merkat_limit max_kmers;
} merkat_filter;

/* Write the reads of files that their k-mers say to keep. With a `second`
 * output, the files are in pairs, of the first reads and the second, and the
 * two reads of a pair are kept or left out together; else it is NULL.
 * `summary` may be NULL. */
merkat_status merkat_filter_reads(const merkat_database *database, const char *const *paths,
                                  size_t files, const merkat_filter *filter, const char *first,
                                  const char *second, const merkat_options *options,
                                  merkat_reads_summary *summary);

/* Which rows and cells a count matrix has. */
typedef struct merkat_matrix {
    /* Counts below this are as if not there. */
    uint64_t min_count;
    /* Only the k-mers that so many samples have; a max_samples of 0 is no
     * limit. */
    size_t min_samples;
    size_t max_samples;
    /* Write 1 for every count. */
    bool presence;
} merkat_matrix;

/* Write a count matrix: a row for every k-mer, and a column for every database,
 * with its name, or that of its file if `names` is NULL. It is a NumPy file if
 * `path` ends in .npy, and else text. `rows`, and `kmers`, the distinct k-mers
 * of all databases, may be NULL. */
merkat_status merkat_write_matrix(const merkat_database *const *databases,
                                  const char *const *names, size_t number,
                                  const merkat_matrix *matrix, const char *path,
                                  const merkat_options *options, uint64_t *rows,
                                  uint64_t *kmers);

#ifdef __cplusplus
}
#endif

#endif
