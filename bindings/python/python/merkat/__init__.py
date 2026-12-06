"""Fast exact DNA k-mer counting, backed by Rust."""

from merkat._merkat import (
    Counter,
    Database,
    InputStats,
    ReadsSummary,
    __version__,
    convert,
    count_files,
    count_files_histogram,
    count_files_to_disk,
    count_records,
    filter_reads,
    open_database,
    ops,
    profile,
    read_binary,
)
from merkat._matrix import matrix

__all__ = [
    "Counter",
    "Database",
    "InputStats",
    "ReadsSummary",
    "__version__",
    "convert",
    "count_files",
    "count_files_histogram",
    "count_files_to_disk",
    "count_records",
    "filter_reads",
    "matrix",
    "open_database",
    "ops",
    "profile",
    "read_binary",
]
