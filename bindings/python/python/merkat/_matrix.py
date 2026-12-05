"""Count matrices of databases, one for each sample."""

from __future__ import annotations

import os
from collections.abc import Iterable, Mapping
from typing import Any, Literal, overload

from merkat._merkat import Database, _matrix

PathLike = str | os.PathLike[str]
Databases = Mapping[str, Database | PathLike] | Iterable[Database | PathLike]


@overload
def matrix(
    databases: Databases,
    output: None = None,
    *,
    min_count: int = 1,
    min_samples: int = 1,
    max_samples: int | None = None,
    presence: bool = False,
    packed: bool = False,
    threads: int | None = None,
) -> tuple[Any, Any]: ...


@overload
def matrix(
    databases: Databases,
    output: PathLike,
    *,
    format: Literal["tsv", "npy"] | None = None,
    min_count: int = 1,
    min_samples: int = 1,
    max_samples: int | None = None,
    presence: bool = False,
    packed: bool = False,
    threads: int | None = None,
) -> tuple[int, int]: ...


def matrix(
    databases: Databases,
    output: PathLike | None = None,
    *,
    format: Literal["tsv", "npy"] | None = None,
    min_count: int = 1,
    min_samples: int = 1,
    max_samples: int | None = None,
    presence: bool = False,
    packed: bool = False,
    threads: int | None = None,
) -> tuple[Any, Any] | tuple[int, int]:
    """A count matrix of databases, one for each sample: a row for every k-mer
    that from ``min_samples`` to ``max_samples`` of them have, with its count
    in each, made in one pass over the databases, none of which is loaded.

    ``databases`` maps the names of the samples to ``Database`` objects or
    paths, or is a sequence of them, each named after its file. They must have
    the same k, and both or neither canonical k-mers.

    A sample has a k-mer if its count is at least ``min_count``; its cell is 0
    otherwise. With ``presence``, cells say only whether it has it. Rows are in
    an order that is the same for all databases of the same k, but not sorted.

    With ``output``, the matrix is written there, as TSV or as a NumPy ``.npy``
    file (as ``format`` or the extension says), and ``(rows, kmers)`` is
    returned: the rows written, and the k-mers of all the samples.

    Without it, the matrix is returned as NumPy arrays ``(kmers, counts)``:
    ``kmers`` of their bases (``S{k}``), or with ``packed`` and k <= 32 of
    their 64-bit keys (as ``Database.get_packed`` takes them), and ``counts``
    of a row for each, of a column for each sample, of the smallest unsigned
    integers that hold every count of the databases, or booleans with
    ``presence``. Both are views of the rows, which are not copied.
    """
    made = _matrix(
        databases,
        None if output is None else os.fspath(output),
        format=format,
        min_count=min_count,
        min_samples=min_samples,
        max_samples=max_samples,
        presence=presence,
        packed=packed,
        threads=threads,
    )
    if output is not None:
        return made
    import numpy as np

    rows, k, packed, count_bytes, samples = made
    kmer = "<u8" if packed else f"S{k}"
    if count_bytes == 0:
        cells = ("presence", "u1", ((samples + 7) // 8,))
    else:
        cells = ("counts", f"<u{count_bytes}", (samples,))
    table = np.frombuffer(rows, dtype=np.dtype([("kmer", kmer), cells]))
    if count_bytes == 0:
        counts = np.unpackbits(table["presence"], axis=1, count=samples).view(bool)
    else:
        counts = table["counts"]
    return table["kmer"], counts
