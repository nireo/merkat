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
from merkat._matrix import matrix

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
    "matrix",
    "open_database",
    "ops",
    "read_binary",
]
