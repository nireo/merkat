from collections.abc import Iterable, Iterator, Mapping
import os
import sys
from typing import Any, Literal, TypeVar, overload

if sys.version_info >= (3, 12):
    from collections.abc import Buffer
else:
    from typing_extensions import Buffer

__version__: str

PathLike = str | os.PathLike[str]
SeqLike = str | bytes | bytearray | memoryview | Buffer
_T = TypeVar("_T")

class InputStats:
    @property
    def records(self) -> int: ...
    @property
    def bases(self) -> int: ...
    def __repr__(self) -> str: ...
    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...

class ReadsSummary:
    @property
    def reads(self) -> int: ...
    @property
    def bases(self) -> int: ...
    @property
    def kmers(self) -> int: ...
    @property
    def found(self) -> int: ...
    @property
    def written(self) -> int: ...
    @property
    def written_bases(self) -> int: ...
    @property
    def masked(self) -> int: ...
    def __repr__(self) -> str: ...
    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...

class Database:
    def __init__(self, path: PathLike, *, threads: int | None = None) -> None: ...
    @property
    def k(self) -> int: ...
    @property
    def canonical(self) -> bool: ...
    @property
    def min_count(self) -> int: ...
    @property
    def max_count(self) -> int | None: ...
    def __len__(self) -> int: ...
    def __bool__(self) -> bool: ...
    def __contains__(self, kmer: SeqLike) -> bool: ...
    def __getitem__(self, kmer: SeqLike) -> int: ...
    def __iter__(self) -> Iterator[str]: ...
    def __repr__(self) -> str: ...
    @overload
    def get(self, kmer: SeqLike) -> int: ...
    @overload
    def get(self, kmer: SeqLike, default: _T) -> int | _T: ...
    def get_many(self, kmers: Iterable[SeqLike]) -> list[int]: ...
    def get_packed(self, key: int) -> int: ...
    def get_packed_many(self, keys: Buffer | Iterable[int]) -> list[int]: ...
    def get_packed_many_buffer(self, keys: Buffer | Iterable[int]) -> bytearray: ...
    def counts_along(self, sequence: SeqLike) -> list[int]: ...
    def counts_along_buffer(self, sequence: SeqLike) -> bytearray: ...
    def counts_along_many(self, sequences: Iterable[SeqLike]) -> list[list[int]]: ...
    def counts_along_many_buffer(
        self, sequences: Iterable[SeqLike]
    ) -> tuple[bytearray, bytearray]: ...
    def histogram(self, *, all_counted: bool = False) -> list[tuple[int, int]]: ...
    def items(self) -> Iterator[tuple[str, int]]: ...
    def write_tsv(
        self,
        path: PathLike,
        *,
        min_count: int = 1,
        max_count: int | None = None,
        sorted: bool = False,
        prefix: str | None = None,
    ) -> None: ...
    def verify(self) -> None: ...
    def close(self) -> None: ...
    def __enter__(self) -> Database: ...
    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: Any,
    ) -> bool: ...

class Counter:
    def __init__(
        self,
        k: int,
        *,
        canonical: bool = True,
        capacity: int = 0,
    ) -> None: ...
    @property
    def k(self) -> int: ...
    @property
    def canonical(self) -> bool: ...
    def __len__(self) -> int: ...
    def __bool__(self) -> bool: ...
    def __contains__(self, kmer: SeqLike) -> bool: ...
    def __getitem__(self, kmer: SeqLike) -> int: ...
    def __iter__(self) -> Iterator[str]: ...
    def __repr__(self) -> str: ...
    def add_record(self, sequence: SeqLike) -> None: ...
    def add_records(self, records: Iterable[SeqLike]) -> None: ...
    def add_file(self, path: PathLike) -> InputStats: ...
    def add_files(self, paths: PathLike | Iterable[PathLike]) -> InputStats: ...
    def merge(self, other: Counter) -> None: ...
    @overload
    def get(self, kmer: SeqLike) -> int: ...
    @overload
    def get(self, kmer: SeqLike, default: _T) -> int | _T: ...
    def get_many(self, kmers: Iterable[SeqLike]) -> list[int]: ...
    def get_packed(self, key: int) -> int: ...
    def get_packed_many(self, keys: Buffer | Iterable[int]) -> list[int]: ...
    def get_packed_many_buffer(self, keys: Buffer | Iterable[int]) -> bytearray: ...
    def histogram(self) -> list[tuple[int, int]]: ...
    def top_k(self, n: int) -> list[tuple[str, int]]: ...
    def count_filtered(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> int: ...
    def items(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> list[tuple[str, int]]: ...
    def keys(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> list[str]: ...
    def values(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> list[int]: ...
    def to_dict(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> dict[str, int]: ...
    def to_packed_buffers(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> tuple[bytearray, bytearray]: ...
    def to_ascii_buffers(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> tuple[bytearray, bytearray]: ...
    def to_numpy(
        self,
        *,
        min_count: int = 1,
        max_count: int | None = None,
        packed: bool = False,
    ) -> tuple[Any, Any]: ...
    def write_tsv(
        self,
        path: PathLike,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> None: ...
    def write_binary(
        self,
        path: PathLike,
        *,
        min_count: int = 1,
        max_count: int | None = None,
    ) -> None: ...
    @staticmethod
    def read_binary(path: PathLike) -> Counter: ...

def count_files(
    paths: PathLike | Iterable[PathLike],
    k: int,
    *,
    canonical: bool = True,
    threads: int | None = None,
    readers: int = 2,
    capacity: int = 0,
) -> Counter: ...

def count_files_to_disk(
    paths: PathLike | Iterable[PathLike],
    output: PathLike,
    k: int,
    *,
    memory: int | str | None = None,
    canonical: bool = True,
    threads: int | None = None,
    readers: int = 2,
    temp_dir: PathLike | None = None,
    format: Literal["binary", "tsv", "kmc", "kff", "fastk"] = "binary",
    sorted: bool = False,
    min_count: int = 1,
    max_count: int | None = None,
) -> int: ...

def count_files_histogram(
    paths: PathLike | Iterable[PathLike],
    k: int,
    *,
    memory: int | str | None = None,
    canonical: bool = True,
    threads: int | None = None,
    readers: int = 2,
    temp_dir: PathLike | None = None,
) -> list[tuple[int, int]]: ...

def count_records(
    records: Iterable[SeqLike],
    k: int,
    *,
    canonical: bool = True,
    threads: int | None = None,
    capacity: int = 0,
) -> Counter: ...

def convert(
    input: PathLike,
    output: PathLike,
    *,
    to: Literal["binary", "merkat", "kmc", "kff", "fastk"] | None = None,
    threads: int | None = None,
    memory: int | str | None = None,
    temp_dir: PathLike | None = None,
    min_count: int = 1,
    max_count: int | None = None,
) -> int: ...

def read_binary(path: PathLike) -> Counter: ...
def open_database(path: PathLike, *, threads: int | None = None) -> Database: ...
def ops(
    expression: str,
    databases: Mapping[str, Database | PathLike],
    output: PathLike | None = None,
    *,
    threads: int | None = None,
    min_count: int = 1,
    max_count: int | None = None,
    input_min_count: int | Mapping[str, int] | None = None,
    input_max_count: int | Mapping[str, int] | None = None,
    count_cap: int | None = None,
) -> list[tuple[int, int]]: ...

def profile(
    database: Database | PathLike,
    inputs: PathLike | Iterable[PathLike],
    output: PathLike,
    *,
    threads: int | None = None,
    memory: int | str | None = None,
) -> ReadsSummary: ...
@overload
def filter_reads(
    database: Database | PathLike,
    inputs: PathLike | Iterable[PathLike],
    output: PathLike,
    *,
    min_count: int = 1,
    max_count: int | None = None,
    min_kmers: int | float | None = None,
    max_kmers: int | float | None = None,
    trim: bool = False,
    mask: bool = False,
    threads: int | None = None,
    memory: int | str | None = None,
) -> ReadsSummary: ...
@overload
def filter_reads(
    database: Database | PathLike,
    inputs: Iterable[tuple[PathLike, PathLike] | PathLike],
    output: tuple[PathLike, PathLike],
    *,
    min_count: int = 1,
    max_count: int | None = None,
    min_kmers: int | float | None = None,
    max_kmers: int | float | None = None,
    trim: bool = False,
    mask: bool = False,
    threads: int | None = None,
    memory: int | str | None = None,
) -> ReadsSummary: ...

class _MatrixRows(Buffer):
    def __buffer__(self, flags: int, /) -> memoryview: ...

def _matrix(
    databases: Mapping[str, Database | PathLike] | Iterable[Database | PathLike],
    output: PathLike | None = None,
    *,
    format: str | None = None,
    min_count: int = 1,
    min_samples: int = 1,
    max_samples: int | None = None,
    presence: bool = False,
    packed: bool = False,
    threads: int | None = None,
) -> tuple[Any, ...]: ...
