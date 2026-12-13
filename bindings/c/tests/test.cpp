// Tests of merkat.hpp: what it adds to merkat.h, of which tests/test.c tests
// the results. Files go to the directory that is the only argument.
#include "merkat.hpp"

#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <sys/stat.h>
#include <thread>
#include <type_traits>

#define CHECK(condition)                                                                           \
    do {                                                                                           \
        if (!(condition)) {                                                                        \
            std::cerr << __FILE__ << ":" << __LINE__ << ": " << #condition << std::endl;           \
            std::exit(1);                                                                          \
        }                                                                                          \
    } while (0)

template <typename F> void fails(merkat_status status, const std::string &about, F &&call) {
    try {
        call();
    } catch (const merkat::Error &error) {
        if (error.status() == status && std::string(error.what()).find(about) != std::string::npos)
            return;
        std::cerr << "failed otherwise: " << error.what() << std::endl;
        std::exit(1);
    }
    std::cerr << "did not fail: " << about << std::endl;
    std::exit(1);
}

using Counts = std::map<std::string, std::uint64_t>;

static Counts collect(merkat::Entries entries) {
    Counts counts;
    for (const merkat::Entry &entry : entries)
        CHECK(counts.emplace(entry.kmer, entry.count).second);
    return counts;
}

static std::string contents(const std::string &path) {
    std::ifstream file(path, std::ios::binary);
    CHECK(file.good());
    std::ostringstream text;
    text << file.rdbuf();
    return text.str();
}

// A counter whose entries would outlive it is refused when compiled.
template <typename T, typename = void> struct HasEntries : std::false_type {};
template <typename T>
struct HasEntries<T, std::void_t<decltype(std::declval<T>().entries())>> : std::true_type {};
static_assert(HasEntries<merkat::Counter &>::value && !HasEntries<merkat::Counter>::value);
static_assert(HasEntries<merkat::Database>::value);
static_assert(std::is_nothrow_move_constructible_v<merkat::Counter> &&
              !std::is_copy_constructible_v<merkat::Counter> &&
              !std::is_convertible_v<merkat_counter *, merkat::Counter>);

int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    const std::string directory = std::string(argv[1]) + "/";
    CHECK(!merkat::version().empty());

    // Counters.
    merkat::Counter counter(3);
    CHECK(counter.empty() && counter.k() == 3 && counter.canonical());
    CHECK(counter.entries().begin() == counter.entries().end());
    counter.add("ACGTTNacg");
    const Counts expected = {{"ACG", 3}, {"AAC", 1}};
    CHECK(collect(counter.entries()) == expected);
    CHECK((collect(counter.entries(2)) == Counts{{"ACG", 3}}));
    CHECK((collect(counter.entries(1, 2)) == Counts{{"AAC", 1}}));
    CHECK(counter["CGT"] == 3 && counter.get("GTT") == 1 && counter["AC"] == 0);
    CHECK((counter.get_many({"CGT", "AC", "AAAA", "AAC"}) ==
           std::vector<std::uint64_t>{3, 0, 0, 1}));
    CHECK((counter.get_packed({0b000110, 0}) == std::vector<std::uint64_t>{3, 0}));
    const merkat::Histogram histogram = counter.histogram();
    CHECK(histogram.size() == 2 && histogram[1].count == 3 && histogram[1].kmers == 1);
    const std::vector<merkat::KmerCount> top = counter.top(SIZE_MAX);
    CHECK(top.size() == 2 && top[0].kmer == "ACG" && top[0].count == 3 && top[1].kmer == "AAC");
    CHECK(counter.top(1).size() == 1 && counter.top(0).empty());

    merkat::Counter other(3);
    other.add("TTT");
    counter.merge(other);
    CHECK(other.empty() && counter["AAA"] == 1);
    other.add("AAA");
    counter.merge(std::move(other));
    CHECK(counter["AAA"] == 2 && counter.size() == 3);
    merkat::Counter moved = std::move(counter);
    counter = merkat::Counter(4, false);
    CHECK(moved.size() == 3 && counter.k() == 4 && !counter.canonical());

    // Loops that use standard algorithms, and reading many at a time.
    merkat::Entries entries = moved.entries();
    const auto add = [](std::uint64_t sum, const merkat::Entry &entry) {
        return sum + entry.count;
    };
    CHECK(std::accumulate(entries.begin(), entries.end(), std::uint64_t{0}, add) == 6);
    std::string kmers(2 * 3, '\0');
    std::vector<std::uint64_t> counts(2);
    merkat::Entries batches = moved.entries();
    CHECK(batches.read(2, kmers.data(), counts.data()) == 2 && moved[kmers.substr(3)] == counts[1]);
    CHECK(batches.read(2, kmers.data(), counts.data()) == 1);
    CHECK(batches.read(2, kmers.data(), counts.data()) == 0);

    // Files.
    const std::string first = directory + "left.fa", second = directory + "right.fa";
    std::ofstream(first) << ">1\nACGTTGCA\n>2\nACGTT\n";
    std::ofstream(second) << ">1\nACGTT\n>2\nGGGGGGG\n";
    CHECK(moved.add_file(first).records == 2);
    merkat::Counter whole = merkat::count_files({first, second}, 5);
    CHECK(whole["ACGTT"] == 3 && whole["CCCCC"] == 3 && whole["GGGGG"] == 3);
    const merkat::Counter forward = merkat::count_files({first, second}, 5, false);
    CHECK(forward["CCCCC"] == 0 && forward["GGGGG"] == 3);

    const std::string path = directory + "whole.merkat";
    CHECK(whole.write(path) == whole.size());
    const merkat::Counter again = merkat::Counter::read(path);
    CHECK(collect(again.entries()) == collect(whole.entries()));
    const merkat::Database database(path);
    CHECK(database.k() == 5 && database.canonical() && database.size() == whole.size());
    database.verify();
    CHECK(collect(database.entries()) == collect(whole.entries()));
    CHECK(database["AACGT"] == 3 && database.get("AACGN") == 0);
    CHECK((database.get_many({"AACGT", "A"}) == std::vector<std::uint64_t>{3, 0}));
    CHECK((database.get_packed({0b0000011011}) == std::vector<std::uint64_t>{3}));
    CHECK((database.counts_along("ACGTTNCCCCC") ==
           std::vector<std::uint64_t>{3, 0, 0, 0, 0, 0, 3}));
    CHECK(database.counts_along("ACG").empty());
    CHECK((database.counts_along_many({"ACGTT", "", "NACGTT"}) ==
           std::vector<std::vector<std::uint64_t>>{{3}, {}, {0, 3}}));
    CHECK(database.counts_along_many({}).empty());
    CHECK(database.histogram().size() == whole.histogram().size());

    merkat::Output text;
    text.format = merkat::Format::Tsv;
    text.min_count = 2;
    text.sorted = true;
    merkat::Options options;
    options.threads = 2;
    options.memory = std::uint64_t{64} << 20;
    options.temp_dir = directory;
    const std::string out = directory + "out";
    CHECK(whole.write(out, text) == 2);
    CHECK(contents(out) == "AACGT\t3\nCCCCC\t3\n");
    CHECK(merkat::count_files_to({first, second}, 5, out, text, true, options) == 2);
    CHECK(contents(out) == "AACGT\t3\nCCCCC\t3\n");
    database.write_tsv(out, text, "CC", options);
    CHECK(contents(out) == "CCCCC\t3\n");
    CHECK(merkat::count_files_histogram({first, second}, 5).back().kmers == 2);
    const std::string kff = directory + "whole.kff", back = directory + "back.merkat";
    CHECK(merkat::convert(path, kff) == whole.size());
    CHECK(merkat::convert(kff, back) == whole.size());
    CHECK(collect(merkat::Database(back).entries()) == collect(whole.entries()));

    // Databases together.
    const std::string sum = directory + "sum.merkat";
    const merkat::Histogram doubled = merkat::ops("a + b", {{"a", database}, {"b", database}}, sum);
    CHECK(doubled.back().count == 6 && merkat::Database(sum)["AACGT"] == 6);
    CHECK(merkat::ops("a - b", {{"a", database}, {"b", database, 2}}).back().count == 1);
    const std::string table = directory + "matrix.tsv";
    merkat::Matrix both;
    both.min_count = 2;
    both.min_samples = 2;
    const auto written = merkat::write_matrix({{"x", database}, {"y", database}}, table, both);
    CHECK(written.rows == 2 && contents(table).find("x\ty\n") != std::string::npos);

    // Reads.
    CHECK(merkat::profile(database, {first}, out).reads == 2);
    CHECK(contents(out).find("2\t3\n") != std::string::npos);
    merkat::Filter filter;
    filter.min_count = 2;
    filter.min_kmers = merkat::Limit::share(1);
    CHECK(merkat::filter_reads(database, {first}, filter, out).written == 1);
    filter.min_kmers = merkat::Limit::kmers(1);
    CHECK(merkat::filter_reads(database, {first}, filter, out).written == 2);
    CHECK(merkat::filter_reads(database, {first, second}, filter, out, out + "2").written == 4);
    filter.min_kmers.reset();
    filter.action = merkat::Action::Mask;
    CHECK(merkat::filter_reads(database, {first}, filter, out).masked == 7);

    // Errors, and that nothing leaks past them.
    fails(MERKAT_INVALID_ARGUMENT, "k must be", [] { merkat::Counter zero(std::size_t{0}); });
    fails(MERKAT_IO_ERROR, "missing", [&] { merkat::Database none(directory + "missing"); });
    fails(MERKAT_INVALID_DATA, "left.fa", [&] { merkat::Counter::read(first); });
    fails(MERKAT_INVALID_ARGUMENT, "readers", [&] {
        merkat::Options none;
        none.readers = 0;
        merkat::count_files({first}, 5, true, none);
    });

    // Progress, which may stop counting or throw. It comes about once a second,
    // so reads come slowly, through a pipe.
    std::signal(SIGPIPE, SIG_IGN);
    const std::string pipe = directory + "pipe";
    const auto watch = [&](std::function<bool(const merkat::Progress &)> progress) {
        std::remove(pipe.c_str());
        CHECK(mkfifo(pipe.c_str(), 0600) == 0);
        std::thread writer([&] {
            std::ofstream file(pipe);
            for (int i = 0; i < 100000; i++) {
                if (i == 50000) {
                    file.flush();
                    std::this_thread::sleep_for(std::chrono::milliseconds(1200));
                }
                file << ">" << i << "\nACGATCGATCAGCTAGCATCAGCATCATCAGCACTACTATCTACTACGACGAGAGG\n";
            }
        });
        merkat::Options watched;
        watched.progress = std::move(progress);
        std::exception_ptr thrown;
        try {
            merkat::count_files({pipe}, 21, true, watched);
        } catch (...) {
            thrown = std::current_exception();
        }
        writer.join();
        std::remove(pipe.c_str());
        if (thrown)
            std::rethrow_exception(thrown);
    };
    int calls = 0;
    watch([&](const merkat::Progress &progress) {
        calls++;
        return progress.records > 0 && progress.bases > progress.records;
    });
    CHECK(calls > 0);
    fails(MERKAT_CANCELLED, "cancelled", [&] { watch([](const auto &) { return false; }); });
    bool caught = false;
    try {
        watch([](const auto &) -> bool { throw std::out_of_range("mine"); });
    } catch (const std::out_of_range &error) {
        caught = std::string(error.what()) == "mine";
    }
    CHECK(caught);

    // One database, and the messages of its errors, on several threads.
    std::vector<std::thread> threads;
    for (int i = 0; i < 4; i++) {
        threads.emplace_back([&, i] {
            const std::string missing = directory + "missing" + std::to_string(i);
            for (int round = 0; round < 200; round++) {
                CHECK(database["AACGT"] == 3 && whole["AACGT"] == 3);
                fails(MERKAT_IO_ERROR, missing, [&] { merkat::Database none(missing); });
            }
        });
    }
    for (std::thread &thread : threads)
        thread.join();
    std::cout << "C++: all tests passed" << std::endl;
}
