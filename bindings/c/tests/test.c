/* Tests of merkat.h: every function, against counts made the slow way. Files go
 * to the directory that is the only argument. */
#define _POSIX_C_SOURCE 200809L
#include "merkat.h"

#include <pthread.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

#define CHECK(condition)                                                                           \
    do {                                                                                           \
        if (!(condition)) {                                                                        \
            fprintf(stderr, "%s:%d: %s\n  last error: %s\n", __FILE__, __LINE__, #condition,       \
                    merkat_error_message());                                                       \
            exit(1);                                                                               \
        }                                                                                          \
    } while (0)
#define OK(call) CHECK((call) == MERKAT_OK)
#define FAILS(call, with, about)                                                                   \
    do {                                                                                           \
        CHECK((call) == (with));                                                                   \
        CHECK(strstr(merkat_error_message(), about) != NULL);                                      \
    } while (0)

enum { READS = 400, LENGTH = 90, MOST = READS * LENGTH };

static const char *directory;
static char reads[READS][LENGTH + 1];

/* The paths of the two files of reads. */
static const char *halves[2];

/* The path of a file of the tests, in one of a few buffers that take turns. */
static const char *in(const char *name) {
    static char paths[16][1024];
    static int turn;
    char *path = paths[turn++ % 16];
    snprintf(path, 1024, "%s/%s", directory, name);
    return path;
}

/* Reads of a genome short enough that most k-mers come many times. */
static void make_reads(void) {
    static char genome[2000];
    uint64_t state = 42;
    for (int i = 0; i < (int)sizeof genome; i++) {
        state = state * 6364136223846793005u + 1442695040888963407u;
        genome[i] = "ACGT"[state >> 62];
    }
    for (int i = 0; i < READS; i++) {
        state = state * 6364136223846793005u + 1442695040888963407u;
        memcpy(reads[i], genome + (state >> 33) % (sizeof genome - LENGTH), LENGTH);
        if (i % 7 == 0)
            reads[i][i % LENGTH] = 'N';
        if (i % 5 == 0)
            for (int j = 0; j < LENGTH; j++)
                reads[i][j] = (char)(reads[i][j] | 0x20); /* lower case */
    }
}

static void write_reads(const char *path, int from, int to) {
    FILE *file = fopen(path, "w");
    CHECK(file != NULL);
    for (int i = from; i < to; i++)
        fprintf(file, ">read%d\n%s\n", i, reads[i]);
    CHECK(fclose(file) == 0);
}

typedef struct kmer_count {
    char kmer[80];
    uint64_t count;
} kmer_count;

static kmer_count expected[2 * MOST];
static size_t distinct;

static int by_kmer(const void *a, const void *b) {
    return strcmp(((const kmer_count *)a)->kmer, ((const kmer_count *)b)->kmer);
}

static int by_count(const void *a, const void *b) {
    const kmer_count *left = a, *right = b;
    if (left->count != right->count)
        return left->count < right->count ? 1 : -1;
    return by_kmer(a, b);
}

/* Count reads by sorting all of their k-mers. */
static void expect(size_t k, bool canonical, int from, int to) {
    size_t number = 0;
    for (int i = from; i < to; i++) {
        for (size_t start = 0; start + k <= LENGTH; start++) {
            char forward[80] = {0}, reverse[80] = {0};
            bool valid = true;
            for (size_t j = 0; j < k; j++) {
                char base = (char)(reads[i][start + j] & ~0x20);
                valid = valid && base != 'N';
                forward[j] = base;
                reverse[k - 1 - j] = "TGCA"[strcspn("ACG", (char[]){base, 0})];
            }
            if (!valid)
                continue;
            bool flip = canonical && strcmp(reverse, forward) < 0;
            memcpy(expected[number].kmer, flip ? reverse : forward, 80);
            expected[number++].count = 1;
        }
    }
    qsort(expected, number, sizeof *expected, by_kmer);
    distinct = 0;
    for (size_t i = 0; i < number; i++) {
        if (distinct > 0 && strcmp(expected[distinct - 1].kmer, expected[i].kmer) == 0)
            expected[distinct - 1].count++;
        else
            expected[distinct++] = expected[i];
    }
}

static uint64_t expected_count(const char *kmer) {
    kmer_count key = {{0}, 0};
    snprintf(key.kmer, sizeof key.kmer, "%s", kmer);
    const kmer_count *found = bsearch(&key, expected, distinct, sizeof *expected, by_kmer);
    return found ? found->count : 0;
}

static size_t expected_within(uint64_t least, uint64_t most) {
    size_t number = 0;
    for (size_t i = 0; i < distinct; i++)
        number += expected[i].count >= least && expected[i].count <= most;
    return number;
}

static void check_histogram(merkat_histogram *histogram, uint64_t least, uint64_t most) {
    size_t number = 0;
    const merkat_histogram_row *rows = merkat_histogram_rows(histogram, &number);
    uint64_t kmers = 0;
    for (size_t i = 0; i < number; i++) {
        CHECK(i == 0 || rows[i - 1].count < rows[i].count);
        CHECK(rows[i].count >= least && rows[i].count <= most);
        CHECK(rows[i].kmers == expected_within(rows[i].count, rows[i].count));
        kmers += rows[i].kmers;
    }
    CHECK(kmers == expected_within(least, most));
    merkat_histogram_free(histogram);
}

/* Every k-mer within the limits comes once, one at a time and many. */
static void check_entries(merkat_entries *entries, size_t k, uint64_t least, uint64_t most) {
    enum { CAPACITY = 7 };
    char kmers[CAPACITY * 80];
    uint64_t counts[CAPACITY], count = 0;
    const char *kmer = NULL;
    size_t seen = 0, number = 0;
    while (seen < 10) {
        OK(merkat_entries_next(entries, &kmer, &count));
        if (kmer == NULL)
            break;
        CHECK(strlen(kmer) == k);
        CHECK(count == expected_count(kmer) && count >= least && count <= most);
        seen++;
    }
    do {
        OK(merkat_entries_read(entries, CAPACITY, kmers, counts, &number));
        for (size_t i = 0; i < number; i++) {
            char one[80] = {0};
            memcpy(one, kmers + i * k, k);
            CHECK(counts[i] == expected_count(one) && counts[i] >= least && counts[i] <= most);
        }
        seen += number;
    } while (number > 0);
    CHECK(seen == expected_within(least, most));
    OK(merkat_entries_next(entries, &kmer, &count));
    CHECK(kmer == NULL);
    FAILS(merkat_entries_read(entries, 0, kmers, counts, &number), MERKAT_INVALID_ARGUMENT,
          "capacity");
    merkat_entries_free(entries);
}

/* Lines of `KMER<TAB>COUNT`, in order if `sorted`. */
static void check_text(const char *path, uint64_t least, uint64_t most, const char *prefix,
                       bool sorted) {
    FILE *file = fopen(path, "r");
    CHECK(file != NULL);
    char kmer[80], last[80] = "";
    unsigned long long count;
    size_t lines = 0, wanted = 0;
    while (fscanf(file, "%79s %llu", kmer, &count) == 2) {
        CHECK(count == expected_count(kmer) && count >= least && count <= most);
        CHECK(strncmp(kmer, prefix, strlen(prefix)) == 0);
        CHECK(!sorted || strcmp(last, kmer) < 0);
        memcpy(last, kmer, sizeof last);
        lines++;
    }
    fclose(file);
    for (size_t i = 0; i < distinct; i++)
        wanted += strncmp(expected[i].kmer, prefix, strlen(prefix)) == 0 &&
                  expected[i].count >= least && expected[i].count <= most;
    CHECK(lines == wanted);
}

static uint64_t pack(const char *kmer) {
    uint64_t packed = 0;
    for (; *kmer; kmer++)
        packed = packed << 2 | (uint64_t)(strchr("ACGT", *kmer) - "ACGT");
    return packed;
}

/* All expected k-mers with nothing between them, and one more that is none. */
static char *join(size_t k) {
    char *kmers = malloc((distinct + 1) * k);
    CHECK(kmers != NULL);
    for (size_t i = 0; i < distinct; i++)
        memcpy(kmers + i * k, expected[i].kmer, k);
    memset(kmers + distinct * k, 'N', k);
    return kmers;
}

static void check_counts(const uint64_t *counts) {
    for (size_t i = 0; i < distinct; i++)
        CHECK(counts[i] == expected[i].count);
    CHECK(counts[distinct] == 0);
}

static void check_counter(const merkat_counter *counter, size_t k, bool canonical) {
    CHECK(merkat_counter_k(counter) == k);
    CHECK(merkat_counter_canonical(counter) == canonical);
    CHECK(merkat_counter_len(counter) == distinct);
    CHECK(merkat_counter_get(counter, expected[0].kmer, k) == expected[0].count);
    CHECK(merkat_counter_get(counter, expected[0].kmer, k - 1) == 0);

    char *kmers = join(k);
    uint64_t *counts = malloc((distinct + 1) * sizeof *counts);
    CHECK(counts != NULL);
    OK(merkat_counter_get_many(counter, kmers, distinct + 1, counts));
    check_counts(counts);
    if (k <= 32) {
        uint64_t *packed = malloc((distinct + 1) * sizeof *packed);
        CHECK(packed != NULL);
        for (size_t i = 0; i < distinct; i++)
            packed[i] = pack(expected[i].kmer);
        packed[distinct] = k < 32 ? UINT64_MAX : packed[0];
        memset(counts, 0xff, (distinct + 1) * sizeof *counts);
        OK(merkat_counter_get_packed(counter, packed, distinct + (k < 32), counts));
        if (k == 32)
            counts[distinct] = 0;
        check_counts(counts);
        free(packed);
    } else {
        FAILS(merkat_counter_get_packed(counter, NULL, 0, NULL), MERKAT_INVALID_ARGUMENT, "32");
    }

    /* More than there are: all. */
    size_t found = 0;
    OK(merkat_counter_top(counter, distinct + 1, kmers, counts, &found));
    CHECK(found == distinct);
    static kmer_count ordered[2 * MOST];
    memcpy(ordered, expected, distinct * sizeof *ordered);
    qsort(ordered, distinct, sizeof *ordered, by_count);
    for (size_t i = 0; i < distinct; i++)
        CHECK(counts[i] == ordered[i].count && !memcmp(kmers + i * k, ordered[i].kmer, k));
    OK(merkat_counter_top(counter, 3, kmers, counts, &found));
    CHECK(found == 3 && counts[2] == ordered[2].count);
    free(counts);
    free(kmers);

    merkat_histogram *histogram = NULL;
    OK(merkat_counter_histogram(counter, &histogram));
    check_histogram(histogram, 1, UINT64_MAX);
    merkat_entries *entries = NULL;
    OK(merkat_counter_entries(counter, 0, 0, &entries));
    check_entries(entries, k, 1, UINT64_MAX);
    OK(merkat_counter_entries(counter, 3, 9, &entries));
    check_entries(entries, k, 3, 9);
}

static void check_database(const char *path, size_t k, bool canonical, uint64_t least,
                           uint64_t most) {
    merkat_database *database = NULL;
    OK(merkat_database_open(path, 3, &database));
    CHECK(merkat_database_k(database) == k);
    CHECK(merkat_database_canonical(database) == canonical);
    CHECK(merkat_database_len(database) == expected_within(least, most));
    OK(merkat_database_verify(database));

    uint64_t count = 99;
    OK(merkat_database_get(database, "ACGTN", 5, &count));
    CHECK(count == 0);
    char *kmers = join(k);
    uint64_t *counts = malloc((distinct + 1) * sizeof *counts);
    uint64_t *packed = malloc((distinct + 1) * sizeof *packed);
    CHECK(counts != NULL && packed != NULL);
    OK(merkat_database_get_many(database, kmers, distinct + 1, counts));
    CHECK(counts[distinct] == 0);
    for (size_t i = 0; i < distinct; i++) {
        bool kept = expected[i].count >= least && expected[i].count <= most;
        CHECK(counts[i] == (kept ? expected[i].count : 0));
        OK(merkat_database_get(database, kmers + i * k, k, &count));
        CHECK(count == counts[i]);
        packed[i] = pack(expected[i].kmer);
    }
    if (k <= 32) {
        uint64_t *again = malloc(distinct * sizeof *again);
        CHECK(again != NULL);
        OK(merkat_database_get_packed(database, packed, distinct, again));
        CHECK(memcmp(counts, again, distinct * sizeof *again) == 0);
        free(again);
    } else {
        FAILS(merkat_database_get_packed(database, packed, 1, counts), MERKAT_INVALID_ARGUMENT,
              "32");
    }
    free(packed);
    free(counts);
    free(kmers);

    merkat_histogram *histogram = NULL;
    OK(merkat_database_histogram(database, false, &histogram));
    check_histogram(histogram, least, most);
    OK(merkat_database_histogram(database, true, &histogram));
    check_histogram(histogram, 1, UINT64_MAX);
    merkat_entries *entries = NULL;
    OK(merkat_database_entries(database, &entries));
    merkat_database_free(database);
    check_entries(entries, k, least, most);
}

typedef struct seen_progress {
    uint64_t calls, records;
    bool stop;
} seen_progress;

static bool on_progress(const merkat_progress *progress, void *user) {
    seen_progress *seen = user;
    seen->calls++;
    seen->records = progress->records;
    return !seen->stop;
}

static void test_counting(size_t k, bool canonical) {
    expect(k, canonical, 0, READS);

    merkat_counter *counter = NULL, *other = NULL;
    OK(merkat_counter_new(k, canonical, &counter));
    CHECK(merkat_counter_len(counter) == 0);
    for (int i = 0; i < READS / 2; i++)
        OK(merkat_counter_add(counter, reads[i], LENGTH));
    OK(merkat_counter_add(counter, NULL, 0));
    OK(merkat_counter_new(k, canonical, &other));
    merkat_input_stats stats = {0};
    OK(merkat_counter_add_file(other, halves[1], &stats));
    CHECK(stats.records == READS - READS / 2 && stats.bases == stats.records * LENGTH);
    OK(merkat_counter_merge(counter, other));
    CHECK(merkat_counter_len(other) == 0 && merkat_counter_k(other) == k);
    check_counter(counter, k, canonical);
    FAILS(merkat_counter_merge(counter, counter), MERKAT_INVALID_ARGUMENT, "itself");
    merkat_counter_free(other);

    /* Written, and read again. */
    uint64_t written = 0;
    OK(merkat_counter_write(counter, in("counter.merkat"), NULL, &written));
    CHECK(written == distinct);
    check_database(in("counter.merkat"), k, canonical, 1, UINT64_MAX);
    merkat_output some = {0};
    some.format = MERKAT_FORMAT_TSV;
    some.min_count = 2;
    some.max_count = 20;
    some.sorted = true;
    OK(merkat_counter_write(counter, in("counter.out"), &some, &written));
    CHECK(written == expected_within(2, 20));
    check_text(in("counter.out"), 2, 20, "", true);
    OK(merkat_counter_write(counter, in("counter.txt"), NULL, NULL));
    check_text(in("counter.txt"), 1, UINT64_MAX, "", false);
    merkat_counter_free(counter);
    OK(merkat_counter_read(in("counter.merkat"), &counter));
    check_counter(counter, k, canonical);
    merkat_counter_free(counter);

    /* Files, with the defaults, and with nothing left to them. */
    OK(merkat_count_files(halves, 2, k, canonical, NULL, &counter));
    check_counter(counter, k, canonical);
    merkat_counter_free(counter);
    seen_progress seen = {0};
    merkat_options options = {0};
    options.threads = 1;
    options.memory = 64 << 20;
    options.temp_dir = directory;
    options.readers = 1;
    options.progress = on_progress;
    options.user = &seen;
    OK(merkat_count_files(halves, 2, k, canonical, &options, &counter));
    check_counter(counter, k, canonical);
    merkat_counter_free(counter);

    OK(merkat_count_files_to(halves, 2, k, canonical, NULL, in("files.merkat"), NULL, &written));
    CHECK(written == distinct);
    check_database(in("files.merkat"), k, canonical, 1, UINT64_MAX);
    some.format = MERKAT_FORMAT_AUTO;
    some.sorted = false;
    OK(merkat_count_files_to(halves, 2, k, canonical, &options, in("some.merkat"), &some,
                             &written));
    CHECK(written == expected_within(2, 20));
    check_database(in("some.merkat"), k, canonical, 2, 20);
    some.sorted = true;
    OK(merkat_count_files_to(halves, 2, k, canonical, &options, in("some.tsv"), &some, NULL));
    check_text(in("some.tsv"), 2, 20, "", true);
    merkat_histogram *histogram = NULL;
    OK(merkat_count_files_histogram(halves, 2, k, canonical, &options, &histogram));
    check_histogram(histogram, 1, UINT64_MAX);

    /* There and back again. */
    some.sorted = false;
    OK(merkat_convert(in("files.merkat"), in("there.kff"), NULL, NULL, &written));
    CHECK(written == distinct);
    OK(merkat_convert(in("there.kff"), in("there"), &(merkat_output){.format = MERKAT_FORMAT_KMC},
                      &options, NULL));
    OK(merkat_convert(in("there.kmc_pre"), in("back.merkat"), &some, NULL, &written));
    CHECK(written == expected_within(2, 20));
    merkat_database *database = NULL;
    OK(merkat_database_open(in("back.merkat"), 0, &database));
    CHECK(merkat_database_len(database) == written);
    merkat_database_free(database);

    OK(merkat_database_open(in("files.merkat"), 0, &database));
    some.sorted = true;
    OK(merkat_database_write_tsv(database, in("dump"), "ac", &some, &options));
    check_text(in("dump"), 2, 20, "AC", true);
    OK(merkat_database_write_tsv(database, in("dump"), NULL, NULL, NULL));
    check_text(in("dump"), 1, UINT64_MAX, "", false);

    /* Sequences of all lengths, one of them shorter than k. */
    const char *sequences[] = {reads[0], NULL, reads[1], "ACGT", reads[2]};
    const size_t lengths[] = {LENGTH, 0, k, 4, LENGTH - 1};
    uint64_t counts[3 * LENGTH];
    OK(merkat_database_counts_along(database, sequences, lengths, 5, counts));
    const uint64_t *next = counts;
    for (int i = 0; i < 5; i++) {
        for (size_t start = 0; start + k <= lengths[i]; start++) {
            uint64_t count = 0;
            OK(merkat_database_get(database, sequences[i] + start, k, &count));
            CHECK(*next++ == count);
        }
    }
    CHECK(next == counts + (LENGTH - k + 1) + 1 + (LENGTH - 1 - k + 1));
    merkat_database_free(database);
}

/* The lines of a file that start with `start`. */
static int lines_of(const char *path, char start) {
    FILE *file = fopen(path, "r");
    CHECK(file != NULL);
    int lines = 0;
    bool fresh = true;
    for (int byte; (byte = getc(file)) != EOF; fresh = byte == '\n')
        lines += fresh && (start == 0 || byte == start);
    fclose(file);
    return lines;
}

static void test_files(void) {
    merkat_database *databases[2] = {NULL, NULL};
    OK(merkat_count_files_to(&halves[0], 1, 21, true, NULL, in("a.merkat"), NULL, NULL));
    OK(merkat_count_files_to(&halves[1], 1, 21, true, NULL, in("b.merkat"), NULL, NULL));
    OK(merkat_database_open(in("a.merkat"), 0, &databases[0]));
    OK(merkat_database_open(in("b.merkat"), 0, &databases[1]));

    /* The sum of the halves is the whole. */
    merkat_operand operands[] = {{"a", databases[0], 0, 0}, {"b", databases[1], 0, 0}};
    merkat_histogram *histogram = NULL;
    expect(21, true, 0, READS);
    OK(merkat_ops("a + b", operands, 2, 0, in("sum.merkat"), NULL, NULL, &histogram));
    check_histogram(histogram, 1, UINT64_MAX);
    check_database(in("sum.merkat"), 21, true, 1, UINT64_MAX);

    /* Through a FastK table and back. */
    uint64_t there = 0, back = 0;
    OK(merkat_convert(in("sum.merkat"), in("sum.ktab"), NULL, NULL, &there));
    OK(merkat_convert(in("sum.ktab"), in("sum-back.merkat"), NULL, NULL, &back));
    CHECK(there > 0 && back == there);
    check_database(in("sum-back.merkat"), 21, true, 1, UINT64_MAX);
    merkat_output output = {0};
    output.min_count = 2;
    output.max_count = 8;
    OK(merkat_ops("a + b", operands, 2, 0, in("some.merkat"), &output, NULL, NULL));
    check_database(in("some.merkat"), 21, true, 2, 8);
    OK(merkat_ops("a + b", operands, 2, 1, NULL, NULL, NULL, &histogram));
    size_t rows = 0;
    const merkat_histogram_row *row = merkat_histogram_rows(histogram, &rows);
    CHECK(rows == 1 && row->count == 1 && row->kmers == distinct);
    merkat_histogram_free(histogram);
    /* Nothing of `a` is seen so often, so `b` is what is left. */
    operands[0].min_count = 1000000;
    expect(21, true, READS / 2, READS);
    OK(merkat_ops("a + b", operands, 2, 0, NULL, NULL, NULL, &histogram));
    check_histogram(histogram, 1, UINT64_MAX);
    size_t of_b = distinct;

    FAILS(merkat_ops("a +", operands, 2, 0, NULL, NULL, NULL, NULL), MERKAT_INVALID_ARGUMENT, "");
    FAILS(merkat_ops("a", operands, 2, 0, NULL, NULL, NULL, NULL), MERKAT_INVALID_ARGUMENT, "'b'");

    /* Matrices. */
    const merkat_database *samples[] = {databases[0], databases[1]};
    const char *names[] = {"one", "two"};
    uint64_t written = 0, kmers = 0;
    expect(21, true, 0, READS);
    OK(merkat_write_matrix(samples, names, 2, NULL, in("matrix.tsv"), NULL, &written, &kmers));
    CHECK(written == distinct && kmers == distinct);
    CHECK(lines_of(in("matrix.tsv"), 0) == (int)distinct + 1);
    merkat_matrix both = {0};
    both.min_count = 1;
    both.min_samples = 2;
    both.max_samples = 2;
    both.presence = true;
    OK(merkat_write_matrix(samples, NULL, 2, &both, in("matrix.npy"), NULL, &written, NULL));
    size_t of_a;
    expect(21, true, 0, READS / 2);
    of_a = distinct;
    CHECK(written == of_a + of_b - kmers);
    both.max_samples = 1;
    FAILS(merkat_write_matrix(samples, names, 2, &both, in("matrix.npy"), NULL, NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "max_samples");
    names[1] = "one";
    FAILS(merkat_write_matrix(samples, names, 2, NULL, in("matrix.npy"), NULL, NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "one");

    /* Reads: all of the first half are in `a`, but for those of few k-mers. */
    merkat_reads_summary summary = {0};
    OK(merkat_profile(databases[0], halves, 2, in("profile.tsv"), NULL, &summary));
    CHECK(summary.reads == READS && summary.bases == (uint64_t)READS * LENGTH);
    CHECK(summary.found > 0 && summary.found <= summary.kmers);
    CHECK(lines_of(in("profile.tsv"), 0) == READS);
    merkat_options options = {0};
    options.threads = 2;
    options.memory = 64 << 20;
    OK(merkat_filter_reads(databases[0], halves, 1, NULL, in("kept.fa"), NULL, &options, &summary));
    CHECK(summary.reads == READS / 2 && summary.written == READS / 2 && summary.masked == 0);
    CHECK(lines_of(in("kept.fa"), '>') == READS / 2);
    merkat_filter filter = {0};
    filter.max_kmers.kind = MERKAT_LIMIT_KMERS; /* none */
    OK(merkat_filter_reads(databases[0], halves, 1, &filter, in("none.fa"), NULL, NULL, &summary));
    CHECK(summary.written == 0);
    filter.max_kmers.kind = MERKAT_LIMIT_NONE;
    filter.min_kmers.kind = MERKAT_LIMIT_SHARE;
    filter.min_kmers.value = 0.5;
    OK(merkat_filter_reads(databases[0], halves, 2, &filter, in("one.fa"), in("two.fa"), NULL,
                           &summary));
    CHECK(summary.written % 2 == 0 && summary.written > 0);
    CHECK(lines_of(in("one.fa"), '>') == lines_of(in("two.fa"), '>'));
    filter.min_kmers.value = 1.5;
    FAILS(merkat_filter_reads(databases[0], halves, 1, &filter, in("x.fa"), NULL, NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "min_kmers");
    filter.min_kmers.kind = MERKAT_LIMIT_NONE;
    filter.min_count = 3;
    filter.max_count = 1000;
    filter.action = MERKAT_MASK;
    OK(merkat_filter_reads(databases[0], halves, 1, &filter, in("masked.fa"), NULL, NULL,
                           &summary));
    CHECK(summary.written == READS / 2 && summary.written_bases == summary.bases);
    CHECK(summary.masked > 0);
    filter.action = MERKAT_TRIM;
    OK(merkat_filter_reads(databases[0], halves, 1, &filter, in("trimmed.fa"), NULL, NULL,
                           &summary));
    CHECK(summary.written_bases < summary.bases && summary.masked == 0);

    merkat_database_free(databases[0]);
    merkat_database_free(databases[1]);
}

static void test_failures(void) {
    merkat_counter *counter = NULL, *other = NULL;
    merkat_database *database = NULL;

    FAILS(merkat_counter_new(0, true, &counter), MERKAT_INVALID_ARGUMENT, "k must be");
    CHECK(counter == NULL);
    FAILS(merkat_counter_new(5, true, NULL), MERKAT_INVALID_ARGUMENT, "counter is NULL");
    FAILS(merkat_counter_add(NULL, "ACGT", 4), MERKAT_INVALID_ARGUMENT, "counter is NULL");
    OK(merkat_counter_new(5, true, &counter));
    FAILS(merkat_counter_add(counter, NULL, 4), MERKAT_INVALID_ARGUMENT, "sequence is NULL");
    OK(merkat_counter_new(5, false, &other));
    OK(merkat_counter_add(other, "ACGTACGT", 8));
    FAILS(merkat_counter_merge(counter, other), MERKAT_INVALID_ARGUMENT, "strand");
    CHECK(merkat_counter_len(other) == 4);
    FAILS(merkat_counter_write(counter, in("none/x.merkat"), NULL, NULL), MERKAT_IO_ERROR, "none");
    FAILS(merkat_counter_write(counter, in("unknown.bin"), NULL, NULL), MERKAT_INVALID_ARGUMENT,
          "unknown.bin");
    FAILS(merkat_counter_write(counter, in("x.kff"), NULL, NULL), MERKAT_INVALID_ARGUMENT,
          "convert");
    merkat_output output = {0};
    output.sorted = true;
    FAILS(merkat_counter_write(counter, in("x.merkat"), &output, NULL), MERKAT_INVALID_ARGUMENT,
          "sorted");
    output.min_count = 5;
    output.max_count = 4;
    FAILS(merkat_counter_write(counter, in("x.tsv"), &output, NULL), MERKAT_INVALID_ARGUMENT,
          "max_count");
    /* The message stays until something else fails. */
    OK(merkat_counter_add(counter, "ACGT", 4));
    CHECK(strstr(merkat_error_message(), "max_count") != NULL);
    merkat_counter_free(counter);
    merkat_counter_free(other);

    /* The input, as an output too. */
    FAILS(merkat_count_files_to(halves, 1, 5, true, NULL, halves[0],
                                &(merkat_output){.format = MERKAT_FORMAT_TSV}, NULL),
          MERKAT_INVALID_ARGUMENT, "input");
    FAILS(merkat_count_files_to(halves, 1, 257, true, NULL, in("x.merkat"), NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "256");
    FAILS(merkat_count_files_to(halves, 1, 4, true, NULL, in("x.ktab"), NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "5 bases");
    FAILS(merkat_count_files_to(halves, 1, 21, false, NULL, in("x.ktab"), NULL, NULL),
          MERKAT_INVALID_ARGUMENT, "canonical");
    merkat_options options = {0};
    options.memory = 1;
    FAILS(merkat_count_files(halves, 1, 5, true, &options, &counter), MERKAT_INVALID_ARGUMENT,
          "64 MiB");

    const char *missing[] = {in("missing.fa")};
    FAILS(merkat_count_files(missing, 1, 5, true, NULL, &counter), MERKAT_IO_ERROR, "missing.fa");
    FAILS(merkat_database_open(in("missing.merkat"), 0, &database), MERKAT_IO_ERROR,
          "missing.merkat");
    FAILS(merkat_database_open(halves[0], 0, &database), MERKAT_INVALID_DATA, "first.fa");
    FAILS(merkat_counter_read(halves[0], &counter), MERKAT_INVALID_DATA, "first.fa");

    /* Nothing to do, or nothing there. */
    merkat_counter_free(NULL);
    merkat_database_free(NULL);
    merkat_entries_free(NULL);
    merkat_histogram_free(NULL);
    CHECK(merkat_counter_k(NULL) == 0 && merkat_counter_len(NULL) == 0);
    CHECK(merkat_database_k(NULL) == 0 && merkat_database_len(NULL) == 0);
    size_t rows = 1;
    CHECK(merkat_histogram_rows(NULL, &rows) == NULL && rows == 0);
}

/* Write reads to a pipe, the last of them after more than a second. */
static void *write_slowly(void *path) {
    FILE *file = fopen(path, "w");
    CHECK(file != NULL);
    for (int i = 0; i < 100000; i++) {
        if (i == 50000) {
            fflush(file);
            nanosleep(&(struct timespec){1, 200000000}, NULL);
        }
        fprintf(file, ">read%d\n%s\n", i, reads[i % READS]);
    }
    fclose(file); /* which fails if counting was cancelled */
    return NULL;
}

/* Counting says how far it is, and stops when told to. */
static void test_progress(void) {
    static char path[1024];
    snprintf(path, sizeof path, "%s", in("pipe"));
    const char *slow[] = {path};
    signal(SIGPIPE, SIG_IGN);
    for (int round = 0; round < 5; round++) {
        remove(path);
        CHECK(mkfifo(path, 0600) == 0);
        pthread_t writer;
        CHECK(pthread_create(&writer, NULL, write_slowly, path) == 0);
        seen_progress seen = {0};
        merkat_options options = {0};
        options.threads = round % 2 == 0 ? 1 : 4;
        options.progress = on_progress;
        options.user = &seen;
        seen.stop = round >= 2;
        merkat_counter *counter = NULL;
        if (round == 4)
            FAILS(merkat_count_files_to(slow, 1, 21, true, &options, in("x.merkat"), NULL, NULL),
                  MERKAT_CANCELLED, "cancelled");
        else if (seen.stop)
            FAILS(merkat_count_files(slow, 1, 21, true, &options, &counter), MERKAT_CANCELLED,
                  "cancelled");
        else
            OK(merkat_count_files(slow, 1, 21, true, &options, &counter));
        CHECK(seen.calls >= 1 && seen.records > 0 && seen.records <= 100000);
        CHECK((counter != NULL) == !seen.stop);
        merkat_counter_free(counter);
        CHECK(pthread_join(writer, NULL) == 0);
    }
    remove(path);
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: %s DIRECTORY\n", argv[0]);
        return 2;
    }
    directory = argv[1];
    CHECK(strcmp(merkat_error_message(), "") == 0);
    CHECK(strchr(merkat_version(), '.') != NULL);
    make_reads();
    static char paths[2][1024];
    for (int i = 0; i < 2; i++) {
        snprintf(paths[i], sizeof paths[i], "%s", in(i == 0 ? "first.fa" : "second.fa"));
        halves[i] = paths[i];
        write_reads(halves[i], i * READS / 2, (i + 1) * READS / 2);
    }
    const size_t lengths[] = {5, 21, 32, 33, 70};
    for (size_t i = 0; i < sizeof lengths / sizeof *lengths; i++) {
        test_counting(lengths[i], true);
        test_counting(lengths[i], false);
    }
    test_files();
    test_failures();
    test_progress();
    puts("C: all tests passed");
    return 0;
}
