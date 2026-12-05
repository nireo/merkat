"""Fast exact DNA k-mer counting, backed by Rust."""

from merkat._merkat import (
    Counter,
    Database,
    InputStats,
    __version__,
    convert,
    count_files,
    count_files_histogram,
    count_files_to_disk,
    count_records,
    open_database,
    ops,
    read_binary,
)

__all__ = [
    "Counter",
    "Database",
    "InputStats",
    "__version__",
    "convert",
    "count_files",
    "count_files_histogram",
    "count_files_to_disk",
    "count_records",
    "open_database",
    "ops",
    "read_binary",
]
