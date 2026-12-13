/* Count the k-mers of a file of reads to a merkat database, within 1 GiB of
 * memory, and print how many there are of every count.
 *
 *     count 31 reads.fastq.gz counts.merkat
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

#include "merkat.h"

static int fail(void) {
    fprintf(stderr, "error: %s\n", merkat_error_message());
    return 1;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        fprintf(stderr, "usage: %s K READS DATABASE\n", argv[0]);
        return 2;
    }
    const char *reads[] = {argv[2]};
    merkat_options options = {0};
    options.memory = (uint64_t)1 << 30;

    uint64_t kmers = 0;
    if (merkat_count_files_to(reads, 1, strtoul(argv[1], NULL, 10), true, &options, argv[3], NULL,
                              &kmers) != MERKAT_OK)
        return fail();
    fprintf(stderr, "%" PRIu64 " distinct k-mers\n", kmers);

    merkat_database *database = NULL;
    merkat_histogram *histogram = NULL;
    if (merkat_database_open(argv[3], 0, &database) != MERKAT_OK)
        return fail();
    if (merkat_database_histogram(database, false, &histogram) != MERKAT_OK)
        return fail();
    size_t number = 0;
    const merkat_histogram_row *rows = merkat_histogram_rows(histogram, &number);
    for (size_t i = 0; i < number; i++)
        printf("%" PRIu64 "\t%" PRIu64 "\n", rows[i].count, rows[i].kmers);
    merkat_histogram_free(histogram);
    merkat_database_free(database);
    return 0;
}
