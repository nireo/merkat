// Times lookups in a KMC database, for benches/lookups.py.
//
//     lookups DATABASE QUERIES READS
//
// Built against the API in the sources of KMC. Prints what examples/lookups.rs
// does, as far as KMC has it.

#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "kmc_file.h"

static double seconds_since(std::chrono::steady_clock::time_point started) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::fprintf(stderr, "usage: lookups DATABASE QUERIES READS\n");
        return 1;
    }
    auto started = std::chrono::steady_clock::now();
    CKMCFile database;
    if (!database.OpenForRA(argv[1])) {
        std::fprintf(stderr, "cannot open %s\n", argv[1]);
        return 1;
    }
    std::printf("open_seconds %f\n", seconds_since(started));

    std::string line;
    std::vector<CKmerAPI> queries;
    CKmerAPI kmer(database.KmerLength());
    for (std::ifstream file(argv[2]); std::getline(file, line);) {
        kmer.from_string(line);
        queries.push_back(kmer);
    }
    std::vector<std::string> reads;
    std::size_t number = 0;
    for (std::ifstream file(argv[3]); std::getline(file, line);) {
        if (number++ % 4 == 1) reads.push_back(line);
    }

    for (int round = 0; round < 2; round++) {
        uint64 sum = 0;
        started = std::chrono::steady_clock::now();
        for (auto &query : queries) {
            uint32 count;
            if (database.CheckKmer(query, count)) sum += count;
        }
        if (round == 0) continue;
        std::printf("single_ns %f\n", seconds_since(started) * 1e9 / queries.size());
        std::printf("sum %llu\n", static_cast<unsigned long long>(sum));
    }

    uint64 along = 0, kmers = 0;
    std::vector<uint32> counts;
    started = std::chrono::steady_clock::now();
    for (auto &read : reads) {
        database.GetCountersForRead(read, counts);
        for (auto count : counts) along += count;
        kmers += counts.size();
    }
    std::printf("along_ns %f\n", seconds_since(started) * 1e9 / kmers);
    std::printf("along_sum %llu\n", static_cast<unsigned long long>(along));
}
