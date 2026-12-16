// merkat for C++17 and later: merkat.h with classes and exceptions. What a
// function does is documented there, under the name with `merkat_` before it.
// https://github.com/nireo/merkat
//
//     merkat::Counter counts = merkat::count_files({"reads.fastq.gz"}, 31);
//     for (const merkat::Entry &entry : counts.entries(2))
//         std::cout << entry.kmer << '\t' << entry.count << '\n';
//
// Functions that fail throw merkat::Error. What is left out of Options, Output
// and the like has its default.
#ifndef MERKAT_HPP
#define MERKAT_HPP

#include "merkat.h"

#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <iterator>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace merkat {

class Error : public std::runtime_error {
public:
    Error(merkat_status status, const std::string &message)
        : std::runtime_error(message), status_(status) {}

    // What went wrong, such as MERKAT_INVALID_ARGUMENT.
    merkat_status status() const noexcept { return status_; }

private:
    merkat_status status_;
};

inline std::string version() { return merkat_version(); }

// How far reading has come. `path` is empty unless several files are read.
struct Progress {
    std::string_view path;
    std::uint64_t records;
    std::uint64_t bases;
};

// What to work with: none of this changes a result.
struct Options {
    // 0 is one on every core.
    std::size_t threads = 0;
    // Bytes, or 0 for three quarters of the machine's (1 GiB for `profile` and
    // `filter_reads`).
    std::uint64_t memory = 0;
    // Empty is where the system has temporary files.
    std::string temp_dir = {};
    // Files to read at the same time.
    std::size_t readers = 2;
    // Called about once a second while files are counted, by one thread at a
    // time, but not always the same. Counting stops if it returns false or
    // throws, and what was counting throws that too.
    std::function<bool(const Progress &)> progress = {};
};

enum class Format {
    // What the extension of the output says.
    Auto = MERKAT_FORMAT_AUTO,
    Merkat = MERKAT_FORMAT_MERKAT,
    Tsv = MERKAT_FORMAT_TSV,
    Kmc = MERKAT_FORMAT_KMC,
    Kff = MERKAT_FORMAT_KFF,
    Fastk = MERKAT_FORMAT_FASTK,
};

// What to write of what was counted.
struct Output {
    Format format = Format::Auto;
    std::uint64_t min_count = 1;
    // 0 is no limit, here and wherever there is a max_count.
    std::uint64_t max_count = 0;
    // Of text only.
    bool sorted = false;
};

using InputStats = merkat_input_stats;
using ReadsSummary = merkat_reads_summary;
// So many distinct k-mers (`kmers`) were seen `count` times.
using HistogramRow = merkat_histogram_row;
using Histogram = std::vector<HistogramRow>;

// A k-mer and its count. `kmer` is valid until the next one is read.
struct Entry {
    std::string_view kmer;
    std::uint64_t count;
};

struct KmerCount {
    std::string kmer;
    std::uint64_t count;
};

namespace detail {

inline void check(merkat_status status) {
    if (status != MERKAT_OK)
        throw Error(status, merkat_error_message());
}

template <auto Free> struct Deleter {
    template <typename T> void operator()(T *object) const noexcept { Free(object); }
};
template <typename T, auto Free> using Handle = std::unique_ptr<T, Deleter<Free>>;

using HistogramHandle = Handle<merkat_histogram, merkat_histogram_free>;

inline Histogram rows(merkat_histogram *histogram) {
    HistogramHandle handle(histogram);
    std::size_t number = 0;
    const merkat_histogram_row *rows = merkat_histogram_rows(handle.get(), &number);
    return Histogram(rows, rows + number);
}

// As C takes strings, for as long as `strings` are there.
inline std::vector<const char *> pointers(const std::vector<std::string> &strings) {
    std::vector<const char *> pointers;
    pointers.reserve(strings.size());
    for (const std::string &string : strings)
        pointers.push_back(string.c_str());
    return pointers;
}

inline merkat_output convert(const Output &output) {
    merkat_output converted = {};
    converted.format = static_cast<merkat_format>(output.format);
    converted.min_count = output.min_count;
    converted.max_count = output.max_count;
    converted.sorted = output.sorted;
    return converted;
}

// Options as C takes them, for as long as both are there.
class Work {
public:
    explicit Work(const Options &options) : progress_(options.progress) {
        if (options.readers == 0)
            throw Error(MERKAT_INVALID_ARGUMENT, "readers must be greater than zero");
        converted_.threads = options.threads;
        converted_.memory = options.memory;
        converted_.temp_dir = options.temp_dir.empty() ? nullptr : options.temp_dir.c_str();
        converted_.readers = options.readers;
        if (progress_) {
            converted_.progress = report;
            converted_.user = this;
        }
    }
    Work(const Work &) = delete;
    Work &operator=(const Work &) = delete;

    const merkat_options *get() const { return &converted_; }

    // As `check`, but throws what the callback did.
    void check(merkat_status status) const {
        if (thrown_)
            std::rethrow_exception(thrown_);
        detail::check(status);
    }

private:
    static bool report(const merkat_progress *progress, void *user) {
        Work &work = *static_cast<Work *>(user);
        try {
            std::lock_guard<std::mutex> lock(work.mutex_);
            if (work.stopped_)
                return false;
            try {
                const char *path = progress->path ? progress->path : "";
                work.stopped_ = !work.progress_({path, progress->records, progress->bases});
            } catch (...) {
                work.thrown_ = std::current_exception();
                work.stopped_ = true;
            }
            return !work.stopped_;
        } catch (...) {
            return false;
        }
    }

    const std::function<bool(const Progress &)> &progress_;
    merkat_options converted_ = {};
    std::mutex mutex_;
    std::exception_ptr thrown_;
    bool stopped_ = false;
};

// K-mers as C takes them: of k bases each, with nothing between them. Those of
// other lengths have no count, and become k-mers of N, which have none either.
inline std::string joined(const std::vector<std::string> &kmers, std::size_t k) {
    std::string joined;
    joined.reserve(kmers.size() * k);
    for (const std::string &kmer : kmers) {
        if (kmer.size() == k)
            joined += kmer;
        else
            joined.append(k, 'N');
    }
    return joined;
}

} // namespace detail

// The k-mers of a Counter or a Database, to go through once, as with
// `for (const merkat::Entry &entry : entries)`, in no particular order.
class Entries {
public:
    class iterator {
    public:
        using iterator_category = std::input_iterator_tag;
        using value_type = Entry;
        using difference_type = std::ptrdiff_t;
        using pointer = const Entry *;
        using reference = const Entry &;

        iterator() = default;
        reference operator*() const { return entries_->entry_; }
        pointer operator->() const { return &entries_->entry_; }
        iterator &operator++() {
            if (!entries_->next())
                entries_ = nullptr;
            return *this;
        }
        void operator++(int) { ++*this; }
        friend bool operator==(const iterator &a, const iterator &b) {
            return a.entries_ == b.entries_;
        }
        friend bool operator!=(const iterator &a, const iterator &b) { return !(a == b); }

    private:
        friend class Entries;
        explicit iterator(Entries *entries) : entries_(entries) {}
        Entries *entries_ = nullptr;
    };

    Entries(merkat_entries *entries, std::size_t k) : handle_(entries), k_(k) {}

    // Reads the first of those that are left.
    iterator begin() { return iterator(next() ? this : nullptr); }
    iterator end() { return iterator(); }

    // Read the next k-mers, `capacity` at most, to `kmers`, of k bases each with
    // nothing between them, and their counts to `counts`, and return how many
    // there were: 0 only at the end. Not to be mixed with a loop over this.
    std::size_t read(std::size_t capacity, char *kmers, std::uint64_t *counts) {
        std::size_t number = 0;
        detail::check(merkat_entries_read(handle_.get(), capacity, kmers, counts, &number));
        return number;
    }

    std::size_t k() const noexcept { return k_; }

private:
    bool next() {
        const char *kmer = nullptr;
        detail::check(merkat_entries_next(handle_.get(), &kmer, &entry_.count));
        entry_.kmer = kmer ? std::string_view(kmer, k_) : std::string_view();
        return kmer != nullptr;
    }

    detail::Handle<merkat_entries, merkat_entries_free> handle_;
    std::size_t k_;
    Entry entry_ = {};
};

// Counts in memory. A Counter that was moved from can only be assigned to or
// destroyed, and the same goes for a Database.
class Counter {
public:
    explicit Counter(std::size_t k, bool canonical = true) {
        merkat_counter *counter = nullptr;
        detail::check(merkat_counter_new(k, canonical, &counter));
        handle_.reset(counter);
    }
    // Take what a function of merkat.h gave, to free it.
    static Counter adopt(merkat_counter *counter) noexcept { return Counter(Adopt{counter}); }

    // Load a merkat database.
    static Counter read(const std::string &path) {
        merkat_counter *counter = nullptr;
        detail::check(merkat_counter_read(path.c_str(), &counter));
        return adopt(counter);
    }

    void add(std::string_view sequence) {
        detail::check(merkat_counter_add(c_ptr(), sequence.data(), sequence.size()));
    }
    InputStats add_file(const std::string &path) {
        InputStats stats = {};
        detail::check(merkat_counter_add_file(c_ptr(), path.c_str(), &stats));
        return stats;
    }
    // Add the counts of `other`, which is empty then.
    void merge(Counter &other) { detail::check(merkat_counter_merge(c_ptr(), other.c_ptr())); }
    void merge(Counter &&other) { merge(other); }

    std::size_t k() const noexcept { return merkat_counter_k(c_ptr()); }
    bool canonical() const noexcept { return merkat_counter_canonical(c_ptr()); }
    std::uint64_t size() const noexcept { return merkat_counter_len(c_ptr()); }
    bool empty() const noexcept { return size() == 0; }

    // The count of a k-mer, or 0.
    std::uint64_t operator[](std::string_view kmer) const noexcept {
        return merkat_counter_get(c_ptr(), kmer.data(), kmer.size());
    }
    std::uint64_t get(std::string_view kmer) const noexcept { return (*this)[kmer]; }
    std::vector<std::uint64_t> get_many(const std::vector<std::string> &kmers) const {
        std::vector<std::uint64_t> counts(kmers.size());
        const std::string joined = detail::joined(kmers, k());
        detail::check(merkat_counter_get_many(c_ptr(), joined.data(), kmers.size(), counts.data()));
        return counts;
    }
    std::vector<std::uint64_t> get_packed(const std::vector<std::uint64_t> &kmers) const {
        std::vector<std::uint64_t> counts(kmers.size());
        detail::check(
            merkat_counter_get_packed(c_ptr(), kmers.data(), kmers.size(), counts.data()));
        return counts;
    }

    Histogram histogram() const {
        merkat_histogram *histogram = nullptr;
        detail::check(merkat_counter_histogram(c_ptr(), &histogram));
        return detail::rows(histogram);
    }
    // The most abundant k-mers, from the most abundant on.
    std::vector<KmerCount> top(std::size_t number) const {
        if (number > size())
            number = static_cast<std::size_t>(size());
        std::string kmers(number * k(), '\0');
        std::vector<std::uint64_t> counts(number);
        std::size_t found = 0;
        detail::check(merkat_counter_top(c_ptr(), number, kmers.data(), counts.data(), &found));
        std::vector<KmerCount> top;
        top.reserve(found);
        for (std::size_t i = 0; i < found; i++)
            top.push_back({kmers.substr(i * k(), k()), counts[i]});
        return top;
    }
    // The k-mers with counts in a range. The counter must stay as it is for as
    // long as they are used.
    Entries entries(std::uint64_t min_count = 1, std::uint64_t max_count = 0) const & {
        merkat_entries *entries = nullptr;
        detail::check(merkat_counter_entries(c_ptr(), min_count, max_count, &entries));
        return Entries(entries, k());
    }
    Entries entries(std::uint64_t = 1, std::uint64_t = 0) const && = delete;

    // Write a merkat database or text, and return the number of k-mers in it.
    std::uint64_t write(const std::string &path, const Output &output = {}) const {
        const merkat_output converted = detail::convert(output);
        std::uint64_t written = 0;
        detail::check(merkat_counter_write(c_ptr(), path.c_str(), &converted, &written));
        return written;
    }

    // To use with merkat.h.
    merkat_counter *c_ptr() noexcept { return handle_.get(); }
    const merkat_counter *c_ptr() const noexcept { return handle_.get(); }

private:
    struct Adopt {
        merkat_counter *counter;
    };
    explicit Counter(Adopt adopted) noexcept : handle_(adopted.counter) {}

    detail::Handle<merkat_counter, merkat_counter_free> handle_;
};

// A merkat database that k-mers are looked up in without loading it.
class Database {
public:
    // Many k-mers are looked up on `threads` threads, or on one for every core.
    explicit Database(const std::string &path, std::size_t threads = 0) {
        merkat_database *database = nullptr;
        detail::check(merkat_database_open(path.c_str(), threads, &database));
        handle_.reset(database);
    }

    std::size_t k() const noexcept { return merkat_database_k(c_ptr()); }
    bool canonical() const noexcept { return merkat_database_canonical(c_ptr()); }
    std::uint64_t size() const noexcept { return merkat_database_len(c_ptr()); }
    bool empty() const noexcept { return size() == 0; }

    // The count of a k-mer, or 0. Many at a time are much faster.
    std::uint64_t operator[](std::string_view kmer) const {
        std::uint64_t count = 0;
        detail::check(merkat_database_get(c_ptr(), kmer.data(), kmer.size(), &count));
        return count;
    }
    std::uint64_t get(std::string_view kmer) const { return (*this)[kmer]; }
    std::vector<std::uint64_t> get_many(const std::vector<std::string> &kmers) const {
        std::vector<std::uint64_t> counts(kmers.size());
        const std::string joined = detail::joined(kmers, k());
        detail::check(
            merkat_database_get_many(c_ptr(), joined.data(), kmers.size(), counts.data()));
        return counts;
    }
    std::vector<std::uint64_t> get_packed(const std::vector<std::uint64_t> &kmers) const {
        std::vector<std::uint64_t> counts(kmers.size());
        detail::check(
            merkat_database_get_packed(c_ptr(), kmers.data(), kmers.size(), counts.data()));
        return counts;
    }

    // The count of every k-mer of a sequence, from its first on.
    std::vector<std::uint64_t> counts_along(std::string_view sequence) const {
        std::vector<std::uint64_t> counts(kmers_of(sequence.size()));
        const char *data = sequence.data();
        const std::size_t length = sequence.size();
        detail::check(merkat_database_counts_along(c_ptr(), &data, &length, 1, counts.data()));
        return counts;
    }
    // Those of many sequences, which is much faster than one at a time.
    std::vector<std::vector<std::uint64_t>>
    counts_along_many(const std::vector<std::string> &sequences) const {
        std::vector<std::size_t> lengths;
        lengths.reserve(sequences.size());
        std::size_t total = 0;
        for (const std::string &sequence : sequences) {
            lengths.push_back(sequence.size());
            total += kmers_of(sequence.size());
        }
        std::vector<std::uint64_t> counts(total);
        detail::check(merkat_database_counts_along(c_ptr(), detail::pointers(sequences).data(),
                                                   lengths.data(), sequences.size(),
                                                   counts.data()));
        std::vector<std::vector<std::uint64_t>> split;
        split.reserve(sequences.size());
        auto start = counts.cbegin();
        for (const std::size_t length : lengths) {
            const auto end = start + static_cast<std::ptrdiff_t>(kmers_of(length));
            split.emplace_back(start, end);
            start = end;
        }
        return split;
    }

    // With `all_counted`, also of the k-mers that limits left out of it.
    Histogram histogram(bool all_counted = false) const {
        merkat_histogram *histogram = nullptr;
        detail::check(merkat_database_histogram(c_ptr(), all_counted, &histogram));
        return detail::rows(histogram);
    }
    Entries entries() const {
        merkat_entries *entries = nullptr;
        detail::check(merkat_database_entries(c_ptr(), &entries));
        return Entries(entries, k());
    }

    // Write the k-mers that start with `prefix` as text.
    void write_tsv(const std::string &path, const Output &output = {},
                   const std::string &prefix = {}, const Options &options = {}) const {
        const merkat_output converted = detail::convert(output);
        detail::Work work(options);
        work.check(merkat_database_write_tsv(c_ptr(), path.c_str(), prefix.c_str(), &converted,
                                             work.get()));
    }
    // Throws if the file is damaged.
    void verify() const { detail::check(merkat_database_verify(c_ptr())); }

    // To use with merkat.h.
    const merkat_database *c_ptr() const noexcept { return handle_.get(); }

private:
    std::size_t kmers_of(std::size_t length) const noexcept {
        return length < k() ? 0 : length - k() + 1;
    }

    detail::Handle<merkat_database, merkat_database_free> handle_;
};

inline Counter count_files(const std::vector<std::string> &paths, std::size_t k,
                           bool canonical = true, const Options &options = {}) {
    detail::Work work(options);
    merkat_counter *counter = nullptr;
    work.check(merkat_count_files(detail::pointers(paths).data(), paths.size(), k, canonical,
                                  work.get(), &counter));
    return Counter::adopt(counter);
}

// Count straight to a file, within the memory of the options, and return the
// number of k-mers in it.
inline std::uint64_t count_files_to(const std::vector<std::string> &paths, std::size_t k,
                                    const std::string &path, const Output &output = {},
                                    bool canonical = true, const Options &options = {}) {
    const merkat_output converted = detail::convert(output);
    detail::Work work(options);
    std::uint64_t written = 0;
    work.check(merkat_count_files_to(detail::pointers(paths).data(), paths.size(), k, canonical,
                                     work.get(), path.c_str(), &converted, &written));
    return written;
}

inline Histogram count_files_histogram(const std::vector<std::string> &paths, std::size_t k,
                                       bool canonical = true, const Options &options = {}) {
    detail::Work work(options);
    merkat_histogram *histogram = nullptr;
    work.check(merkat_count_files_histogram(detail::pointers(paths).data(), paths.size(), k,
                                            canonical, work.get(), &histogram));
    return detail::rows(histogram);
}

// Convert between merkat databases, KMC databases, KFF files and FastK tables,
// and return the number of k-mers written.
inline std::uint64_t convert(const std::string &input, const std::string &path,
                             const Output &output = {}, const Options &options = {}) {
    const merkat_output converted = detail::convert(output);
    detail::Work work(options);
    std::uint64_t written = 0;
    work.check(
        merkat_convert(input.c_str(), path.c_str(), &converted, work.get(), &written));
    return written;
}

// A database of an expression, of which only k-mers with counts in a range are
// taken. It must be there for as long as this.
struct Operand {
    std::string name;
    const Database &database;
    std::uint64_t min_count = 1;
    std::uint64_t max_count = 0;
};

// Make what `expression` says of the databases, such as "(a + b) - c", write it
// to `path` unless that is empty, and return its histogram. Counts above
// `count_cap` become that, unless it is 0.
inline Histogram ops(const std::string &expression, const std::vector<Operand> &operands,
                     const std::string &path = {}, const Output &output = {},
                     std::uint64_t count_cap = 0, const Options &options = {}) {
    std::vector<merkat_operand> converted;
    converted.reserve(operands.size());
    for (const Operand &operand : operands)
        converted.push_back({operand.name.c_str(), operand.database.c_ptr(), operand.min_count,
                             operand.max_count});
    const merkat_output limits = detail::convert(output);
    detail::Work work(options);
    merkat_histogram *histogram = nullptr;
    work.check(merkat_ops(expression.c_str(), converted.data(), converted.size(), count_cap,
                          path.empty() ? nullptr : path.c_str(), &limits, work.get(), &histogram));
    return detail::rows(histogram);
}

// Write the count of each k-mer of every read of files.
inline ReadsSummary profile(const Database &database, const std::vector<std::string> &paths,
                            const std::string &path, const Options &options = {}) {
    detail::Work work(options);
    ReadsSummary summary = {};
    work.check(merkat_profile(database.c_ptr(), detail::pointers(paths).data(), paths.size(),
                              path.c_str(), work.get(), &summary));
    return summary;
}

// A number of the k-mers of a read, or a share of them, from 0 to 1.
struct Limit : merkat_limit {
    static Limit kmers(std::uint64_t number) {
        return Limit{{MERKAT_LIMIT_KMERS, static_cast<double>(number)}};
    }
    static Limit share(double share) { return Limit{{MERKAT_LIMIT_SHARE, share}}; }
};

enum class Action {
    // Keep reads by how many of their k-mers are found, from `min_kmers` to
    // `max_kmers`: at least one if neither is given.
    Keep = MERKAT_KEEP,
    // Cut reads short where their first k-mer that is not found starts.
    Trim = MERKAT_TRIM,
    // Write N for every base of the k-mers that are not found.
    Mask = MERKAT_MASK,
};

struct Filter {
    // K-mers with such counts in the database are found.
    std::uint64_t min_count = 1;
    std::uint64_t max_count = 0;
    Action action = Action::Keep;
    std::optional<Limit> min_kmers = {};
    std::optional<Limit> max_kmers = {};
};

// Write the reads of files that their k-mers say to keep. With a `second`
// output, the files are in pairs, and the two reads of a pair stay together.
inline ReadsSummary filter_reads(const Database &database, const std::vector<std::string> &paths,
                                 const Filter &filter, const std::string &first,
                                 const std::string &second = {}, const Options &options = {}) {
    merkat_filter converted = {};
    converted.min_count = filter.min_count;
    converted.max_count = filter.max_count;
    converted.action = static_cast<merkat_action>(filter.action);
    if (filter.min_kmers)
        converted.min_kmers = *filter.min_kmers;
    if (filter.max_kmers)
        converted.max_kmers = *filter.max_kmers;
    detail::Work work(options);
    ReadsSummary summary = {};
    work.check(merkat_filter_reads(database.c_ptr(), detail::pointers(paths).data(), paths.size(),
                                   &converted, first.c_str(),
                                   second.empty() ? nullptr : second.c_str(), work.get(),
                                   &summary));
    return summary;
}

// A column of a count matrix. The database must be there for as long as this.
struct Sample {
    std::string name;
    const Database &database;
};

struct Matrix {
    // Counts below this are as if not there.
    std::uint64_t min_count = 1;
    // Only the k-mers that so many samples have; a max_samples of 0 is no limit.
    std::size_t min_samples = 1;
    std::size_t max_samples = 0;
    // Write 1 for every count.
    bool presence = false;
};

struct MatrixSummary {
    std::uint64_t rows;
    // The distinct k-mers of all databases.
    std::uint64_t kmers;
};

// Write a count matrix, as a NumPy file if `path` ends in .npy, and else text.
inline MatrixSummary write_matrix(const std::vector<Sample> &samples, const std::string &path,
                                  const Matrix &matrix = {}, const Options &options = {}) {
    std::vector<const merkat_database *> databases;
    std::vector<const char *> names;
    for (const Sample &sample : samples) {
        databases.push_back(sample.database.c_ptr());
        names.push_back(sample.name.c_str());
    }
    merkat_matrix converted = {};
    converted.min_count = matrix.min_count;
    converted.min_samples = matrix.min_samples;
    converted.max_samples = matrix.max_samples;
    converted.presence = matrix.presence;
    detail::Work work(options);
    MatrixSummary summary = {};
    work.check(merkat_write_matrix(databases.data(), names.data(), samples.size(), &converted,
                                   path.c_str(), work.get(), &summary.rows, &summary.kmers));
    return summary;
}

} // namespace merkat

#endif
