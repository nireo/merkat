// Print the counts that a merkat database has of the k-mers of sequences.
//
//     lookup counts.merkat ACGTTGCATGCATCGGCATTACGGATTACAG...
#include <iostream>
#include <string>
#include <vector>

#include "merkat.hpp"

int main(int argc, char **argv) {
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " DATABASE SEQUENCE..." << std::endl;
        return 2;
    }
    try {
        const merkat::Database database(argv[1]);
        const std::vector<std::string> sequences(argv + 2, argv + argc);
        for (const auto &counts : database.counts_along_many(sequences)) {
            for (const std::uint64_t count : counts)
                std::cout << count << ' ';
            std::cout << '\n';
        }
    } catch (const merkat::Error &error) {
        std::cerr << "error: " << error.what() << std::endl;
        return 1;
    }
}
