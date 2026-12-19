import array
import gzip
import pickle
import sys
import threading
import time
from collections import Counter as PyCounterRef
from pathlib import Path
from unittest.mock import patch

import pytest

import merkat


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def reference_counts(records: list[str], k: int, canonical: bool = True) -> dict[str, int]:
    counts: PyCounterRef[str] = PyCounterRef()
    for rec in records:
        upper = rec.upper()
        for i in range(len(upper) - k + 1):
            kmer = upper[i : i + k]
            if any(c not in "ACGT" for c in kmer):
                continue
            if canonical:
                kmer = min(kmer, revcomp(kmer))
            counts[kmer] += 1
    return dict(counts)


def encode_2bit(kmer: str) -> int:
    table = {"A": 0, "C": 1, "G": 2, "T": 3}
    val = 0
    for ch in kmer.upper():
        val = (val << 2) | table[ch]
    return val


@pytest.mark.parametrize("k", [1, 3, 31, 32, 33, 48, 64, 65, 97, 128, 129])
@pytest.mark.parametrize("canonical", [True, False])
def test_basic_counting_and_queries_all_backends(k: int, canonical: bool) -> None:
    records = [
        "acgtACGTtgcaTGCA" * 12,
        "A" * 160,
        "T" * 160,
        "ACGTTN" * 30,
        "AC",
        "",
    ]
    expected = reference_counts(records, k, canonical)

    c = merkat.Counter(k, canonical=canonical)
    assert c.k == k
    assert c.canonical is canonical
    assert len(c) == 0
    assert not bool(c)
    assert c["A" * k] == 0
    assert ("A" * k) not in c

    c.add_record(records[0])
    c.add_records(r.encode() if i % 2 else r for i, r in enumerate(records[1:]))

    assert len(c) == len(expected)
    assert bool(c) == (len(expected) > 0)
    assert c.to_dict() == expected
    assert dict(c.items()) == expected
    assert set(c.keys()) == set(expected.keys())
    assert set(iter(c)) == set(expected.keys())
    assert sorted(c.values()) == sorted(expected.values())

    sample_keys = list(expected.keys())[:25]
    queries: list[str | bytes] = []
    expected_q: list[int] = []
    for kmer in sample_keys:
        cnt = expected[kmer]
        assert kmer in c
        assert c[kmer] == cnt
        assert c[kmer.lower()] == cnt
        assert c[kmer.encode()] == cnt
        assert c[bytearray(kmer.encode())] == cnt
        assert c[memoryview(kmer.encode())] == cnt
        assert c.get(kmer) == cnt

        queries.extend([kmer, kmer.lower(), kmer.encode()])
        expected_q.extend([cnt, cnt, cnt])

        rc = revcomp(kmer)
        rc_cnt = cnt if canonical else expected.get(rc, 0)
        assert c[rc] == rc_cnt
        queries.append(rc)
        expected_q.append(rc_cnt)

    # Absent / invalid / wrong length queries.
    bad_kmer = "N" * k
    assert bad_kmer not in c
    assert c[bad_kmer] == 0
    assert c.get(bad_kmer) == 0
    assert c.get(bad_kmer, -1) == -1
    assert c.get(bad_kmer, None) is None
    assert c[""] == 0
    assert c["A" * (k + 1)] == 0
    queries.extend([bad_kmer, "", "A" * (k + 1)])
    expected_q.extend([0, 0, 0])

    assert c.get_many(queries) == expected_q

    # Packed lookups for k <= 32, ValueError for k > 32.
    if k <= 32:
        packed_keys = [encode_2bit(kmer) for kmer in sample_keys]
        packed_expected = [expected[kmer] for kmer in sample_keys]
        for pk, pe in zip(packed_keys, packed_expected):
            assert c.get_packed(pk) == pe
        assert c.get_packed_many(packed_keys) == packed_expected
        assert c.get_packed_many(array.array("Q", packed_keys)) == packed_expected

        # Packed bytearray round-trip (from to_packed_buffers back into get_packed_many).
        pkeys_buf, pcounts_buf = c.to_packed_buffers()
        assert c.get_packed_many(pkeys_buf) == list(memoryview(pcounts_buf).cast("Q"))
        assert c.get_packed_many_buffer(pkeys_buf) == pcounts_buf

        if k < 32:
            with pytest.raises(ValueError):
                c.get_packed(1 << (2 * k))
    else:
        with pytest.raises(ValueError):
            c.get_packed(0)
        with pytest.raises(ValueError):
            c.get_packed_many([0])


def test_packed_buffer_endianness_dtypes_and_ndim() -> None:
    np = pytest.importorskip("numpy")

    c = merkat.count_records(["ACGTACGTACGT", "TTTTGGGGCCCC"], 5, canonical=True)
    pkeys, pcounts = c.to_numpy(packed=True)
    expected = pcounts.tolist()

    # Native, explicit little-endian, explicit big-endian, strided, and reversed uint64.
    assert c.get_packed_many(pkeys) == expected
    assert c.get_packed_many(pkeys.astype("<u8")) == expected
    assert c.get_packed_many(pkeys.astype(">u8")) == expected
    assert c.get_packed_many(pkeys[::-1]) == expected[::-1]
    assert c.get_packed_many(pkeys[::2]) == expected[::2]

    # Signed int64 (native & big-endian) works for non-negative keys, rejects negative.
    assert c.get_packed_many(pkeys.astype("<i8")) == expected
    assert c.get_packed_many(pkeys.astype(">i8")) == expected
    with pytest.raises(ValueError):
        c.get_packed_many(np.array([-1], dtype=np.int64))

    # Vectorized buffer output matches.
    out_buf = c.get_packed_many_buffer(pkeys.astype(">u8"))
    assert np.frombuffer(out_buf, dtype=np.uint64).tolist() == expected

    # Byte buffer with non-multiple-of-8 length is rejected (not iterated byte-by-byte).
    with pytest.raises(ValueError):
        c.get_packed_many(bytearray(5))

    # 2-D buffer is rejected.
    with pytest.raises(ValueError):
        c.get_packed_many(np.zeros((2, 2), dtype=np.uint64))

    # Unsupported dtypes (float64, uint32) raise TypeError instead of falling back.
    with pytest.raises(TypeError):
        c.get_packed_many(np.zeros(4, dtype=np.float64))
    with pytest.raises(TypeError):
        c.get_packed_many(np.zeros(4, dtype=np.uint32))


def test_sequence_buffers_and_large_records_release_gil() -> None:
    c = merkat.Counter(4, canonical=True)
    c.add_record(bytearray(b"ACGTACGT"))
    c.add_record(memoryview(b"ACGTACGT"))
    assert c["ACGT"] == 4

    # Large record (> 1 MiB batch threshold) counted without copying and with GIL released.
    big = "ACGT" * 400_000  # 1.6 Mbp
    ticks = 0
    stop = False

    def ticker() -> None:
        nonlocal ticks
        while not stop:
            ticks += 1
            time.sleep(0.001)

    t = threading.Thread(target=ticker)
    t.start()
    c_big = merkat.Counter(31, canonical=True)
    c_big.add_record(big)
    c_big.add_records([big])
    c_par = merkat.count_records([big], 31, canonical=True, threads=2)
    stop = True
    t.join()

    assert c_big.len if hasattr(c_big, "len") else len(c_big) == len(c_par)
    assert c_big[big[:31]] == 2 * c_par[big[:31]]
    assert ticks > 0


def test_count_records_parallel_merge_and_pickle() -> None:
    records = ["ACGTACGTACGT" * 20, "TGCATGCATGCA" * 15, "acgtnacgt" * 10] * 50
    expected = reference_counts(records, 31, canonical=True)

    c1 = merkat.count_records(records, 31, canonical=True, threads=1)
    c4 = merkat.count_records(records, 31, canonical=True, threads=4)
    assert c1.to_dict() == expected
    assert c4.to_dict() == expected

    # Merge small into large AND large into small (tests swap optimization).
    left = merkat.count_records(records[:10], 31, canonical=True)
    right = merkat.count_records(records[10:], 31, canonical=True)
    left.merge(right)
    assert left.to_dict() == expected
    assert len(right) == 0

    with pytest.raises(ValueError, match="itself"):
        left.merge(left)

    incompatible = merkat.Counter(31, canonical=False)
    incompatible.add_record("A" * 31)
    with pytest.raises(ValueError):
        left.merge(incompatible)
    assert len(incompatible) == 1  # untouched on error

    # Pickle round-trip.
    restored = pickle.loads(pickle.dumps(left))
    assert restored.k == left.k
    assert restored.canonical == left.canonical
    assert restored.to_dict() == expected


def test_histogram_top_k_and_filters() -> None:
    records = (
        ["ACGT" * 20] * 10
        + ["TGCA" * 20] * 4
        + ["AAAA" * 20] * 2
        + ["CCCC" * 20]
    )
    for k in [3, 31, 45, 130]:
        c = merkat.count_records(records, k, canonical=True, threads=2)
        ref = reference_counts(records, k, canonical=True)

        ref_hist: PyCounterRef[int] = PyCounterRef(ref.values())
        assert c.histogram() == sorted(ref_hist.items())

        sorted_ref = sorted(ref.items(), key=lambda kv: (-kv[1], kv[0]))
        assert c.top_k(0) == []
        assert c.top_k(5) == sorted_ref[:5]
        assert c.top_k(len(ref) + 10) == sorted_ref

        ref_ge5 = {kmer: cnt for kmer, cnt in ref.items() if cnt >= 5}
        assert c.count_filtered(min_count=5) == len(ref_ge5)
        assert c.to_dict(min_count=5) == ref_ge5
        assert dict(c.items(min_count=5)) == ref_ge5
        assert set(c.keys(min_count=5)) == set(ref_ge5.keys())
        assert sorted(c.values(min_count=5)) == sorted(ref_ge5.values())

        ref_mid = {kmer: cnt for kmer, cnt in ref.items() if 2 <= cnt <= 10}
        assert c.count_filtered(min_count=2, max_count=10) == len(ref_mid)
        assert c.to_dict(min_count=2, max_count=10) == ref_mid

        assert c.count_filtered(min_count=10, max_count=2) == 0
        assert c.items(min_count=10, max_count=2) == []


@pytest.mark.parametrize("k", [3, 31, 32, 45, 130])
def test_numpy_and_buffer_export(k: int) -> None:
    np = pytest.importorskip("numpy")

    records = ["ACGTACGTACGT" * 15, "GGGAAACCC" * 20] * 5
    c = merkat.count_records(records, k, canonical=True)
    ref = reference_counts(records, k, canonical=True)

    keys_arr, counts_arr = c.to_numpy(packed=False)
    assert keys_arr.dtype == np.dtype(f"S{k}")
    assert counts_arr.dtype == np.uint64
    assert len(keys_arr) == len(ref)
    assert {k_b.decode("ascii"): int(cnt) for k_b, cnt in zip(keys_arr, counts_arr)} == ref

    keys_f, counts_f = c.to_numpy(min_count=6, packed=False)
    ref_f = {kmer: cnt for kmer, cnt in ref.items() if cnt >= 6}
    assert {k_b.decode("ascii"): int(cnt) for k_b, cnt in zip(keys_f, counts_f)} == ref_f

    keys_e, counts_e = c.to_numpy(min_count=10**9, packed=False)
    assert len(keys_e) == 0 and len(counts_e) == 0

    if k <= 32:
        pkeys, pcounts = c.to_numpy(packed=True)
        assert pkeys.dtype == np.uint64
        assert pcounts.dtype == np.uint64
        assert len(pkeys) == len(ref)
        assert c.get_packed_many(pkeys) == pcounts.tolist()
    else:
        with pytest.raises(ValueError):
            c.to_numpy(packed=True)
        with pytest.raises(ValueError):
            c.to_packed_buffers()


def test_to_numpy_without_numpy_installed() -> None:
    c = merkat.count_records(["ACGT"], 3)
    with patch.dict(sys.modules, {"numpy": None}):
        with pytest.raises(ModuleNotFoundError):
            c.to_numpy()


def test_file_counting_binary_tsv_and_database_reader(tmp_path: Path) -> None:
    fa = tmp_path / "reads1.fa"
    fq_gz = tmp_path / "reads2.fq.gz"

    fa.write_text(">r1\nACGTACGTACGT\n>r2\nTTTTGGGGCCCC\n")
    with gzip.open(fq_gz, "wt") as fh:
        fh.write("@q1\nacgtacgtacgt\n+\n!!!!!!!!!!!!\n")
        fh.write("@q2\nACGTNNNNACGT\n+\n############\n")

    expected = reference_counts(
        ["ACGTACGTACGT", "TTTTGGGGCCCC", "acgtacgtacgt", "ACGTNNNNACGT"],
        k=5,
        canonical=True,
    )

    c_single = merkat.count_files(fa, 5)
    assert c_single.to_dict() == reference_counts(["ACGTACGTACGT", "TTTTGGGGCCCC"], 5)

    c_serial = merkat.count_files([str(fa), fq_gz], 5, threads=1)
    c_parallel = merkat.count_files([fa, fq_gz], 5, threads=4, readers=2)
    assert c_serial.to_dict() == expected
    assert c_parallel.to_dict() == expected

    c_inc = merkat.Counter(5)
    s1 = c_inc.add_file(fa)
    assert s1.records == 2 and s1.bases == 24
    s2 = c_inc.add_files([fq_gz])
    assert s2.records == 2 and s2.bases == 24
    assert s1 == s2
    assert hash(s1) == hash(s2)
    assert (s1 == "not stats") is False
    assert c_inc.to_dict() == expected

    tsv_path = tmp_path / "counts.tsv"
    bin_path = tmp_path / "counts.merkat"
    bin_filt_path = tmp_path / "counts_ge2.merkat"
    dumped_tsv = tmp_path / "dumped.tsv"

    c_parallel.write_tsv(tsv_path)
    tsv_parsed = {
        line.split("\t")[0]: int(line.split("\t")[1])
        for line in tsv_path.read_text().splitlines()
    }
    assert tsv_parsed == expected

    c_parallel.write_binary(bin_path)
    loaded = merkat.read_binary(bin_path)
    assert loaded.to_dict() == expected
    assert merkat.Counter.read_binary(bin_path).to_dict() == expected

    with merkat.open_database(bin_path) as db:
        assert db.k == 5
        assert db.canonical is True
        assert (db.min_count, db.max_count) == (1, None)
        assert len(db) == len(expected)
        assert db
        assert repr(db) == f"Database(k=5, canonical=True, len={len(expected)})"
        assert dict(db.items()) == expected
        assert set(db) == set(expected)
        # Two iterators do not get in each other's way.
        assert all(a == b for a, b in zip(db.items(), db.items(), strict=True))
        db.verify()

    # A closed database says so, but an iterator goes on.
    db_closed = merkat.Database(bin_path)
    remaining = db_closed.items()
    db_closed.close()
    db_closed.close()
    assert dict(remaining) == expected
    assert repr(db_closed) == "Database(closed)"
    for use in (
        lambda: db_closed["ACGTA"],
        lambda: "ACGTA" in db_closed,
        lambda: len(db_closed),
        lambda: db_closed.items(),
        lambda: db_closed.get_many(["ACGTA"]),
        lambda: db_closed.write_tsv(dumped_tsv),
    ):
        with pytest.raises(ValueError, match="closed"):
            use()

    # A truncated or damaged database is refused, or found by verifying.
    broken_path = tmp_path / "broken.merkat"
    raw = bin_path.read_bytes()
    broken_path.write_bytes(raw[:-2])
    with pytest.raises(OSError):
        merkat.open_database(broken_path)
    broken_path.write_bytes(raw[:70] + bytes([raw[70] ^ 1]) + raw[71:])
    with merkat.open_database(broken_path) as db, pytest.raises(OSError):
        db.verify()

    def rows(path: Path) -> list[tuple[str, int]]:
        lines = path.read_text().splitlines()
        return [(line.split("\t")[0], int(line.split("\t")[1])) for line in lines]

    with merkat.Database(bin_path, threads=2) as db:
        db.write_tsv(dumped_tsv)
        assert dict(rows(dumped_tsv)) == expected
        db.write_tsv(dumped_tsv, min_count=2, max_count=3, sorted=True)
        limited = {kmer: count for kmer, count in expected.items() if 2 <= count <= 3}
        assert rows(dumped_tsv) == sorted(limited.items())
        for prefix in ["A", "cg", "T" * db.k]:
            db.write_tsv(dumped_tsv, prefix=prefix, sorted=True)
            chosen = {kmer: count for kmer, count in expected.items() if kmer.startswith(prefix.upper())}
            assert rows(dumped_tsv) == sorted(chosen.items())
        with pytest.raises(ValueError, match="more than k"):
            db.write_tsv(dumped_tsv, prefix="A" * (db.k + 1))
        with pytest.raises(ValueError, match="A, C, G and T"):
            db.write_tsv(dumped_tsv, prefix="AN")
        with pytest.raises(ValueError, match="input"):
            db.write_tsv(bin_path)
    assert bin_path.read_bytes() == raw
    with pytest.raises(ValueError):
        merkat.open_database(bin_path, threads=0)

    c_parallel.write_binary(bin_filt_path, min_count=2)
    loaded_filt = merkat.read_binary(bin_filt_path)
    assert loaded_filt.to_dict() == {k: v for k, v in expected.items() if v >= 2}

    # Disk-backed counting (binary & sorted TSV, string & int memory).
    disk_bin = tmp_path / "disk.merkat"
    disk_tsv = tmp_path / "disk_sorted.tsv"
    n_bin = merkat.count_files_to_disk(
        [fa, fq_gz],
        disk_bin,
        k=5,
        memory="64M",
        threads=2,
        temp_dir=tmp_path,
        format="binary",
    )
    assert n_bin == len(expected)
    with merkat.open_database(disk_bin) as db:
        assert dict(db.items()) == expected
    with pytest.raises(ValueError, match="not sorted"):
        merkat.count_files_to_disk(fa, disk_bin, k=5, memory="64M", sorted=True)

    # The spectrum, from the database and without one, and limits on counts.
    spectrum: dict[int, int] = {}
    for count in expected.values():
        spectrum[count] = spectrum.get(count, 0) + 1
    rows = sorted(spectrum.items())
    with merkat.open_database(disk_bin) as db:
        assert db.histogram() == db.histogram(all_counted=True) == rows
    assert merkat.count_files_histogram([fa, fq_gz], 5, memory="64M", threads=2) == rows
    n_limited = merkat.count_files_to_disk(
        [fa, fq_gz], disk_bin, k=5, memory="64M", min_count=2, max_count=3
    )
    limited = {k: v for k, v in expected.items() if 2 <= v <= 3}
    assert n_limited == len(limited)
    with merkat.open_database(disk_bin) as db:
        assert len(db) == len(limited)
        assert (db.min_count, db.max_count) == (2, 3)
        assert db.histogram() == [row for row in rows if 2 <= row[0] <= 3]
        assert db.histogram(all_counted=True) == rows
        assert dict(db.items()) == limited
        assert db.get_many(expected) == [limited.get(kmer, 0) for kmer in expected]

    n_tsv = merkat.count_files_to_disk(
        [fa, fq_gz],
        disk_tsv,
        k=5,
        memory=64 * 1024 * 1024,
        threads=2,
        temp_dir=tmp_path,
        format="tsv",
        sorted=True,
    )
    assert n_tsv == len(expected)
    tsv_rows = [
        (line.split("\t")[0], int(line.split("\t")[1]))
        for line in disk_tsv.read_text().splitlines()
    ]
    assert tsv_rows == sorted(expected.items())

    # Guard against overwriting an input file.
    orig_fa = fa.read_text()
    with pytest.raises(ValueError, match="input"):
        merkat.count_files_to_disk(fa, fa, 5, memory="64M", format="tsv")
    assert fa.read_text() == orig_fa

    # Missing output parent directory fails upfront.
    with pytest.raises(FileNotFoundError):
        merkat.count_files_to_disk(fa, tmp_path / "nonexistent_dir" / "out.merkat", 5, memory="64M")


def test_validation_and_error_handling(tmp_path: Path) -> None:
    assert isinstance(merkat.__version__, str) and len(merkat.__version__) > 0
    assert "canonical=True" in repr(merkat.Counter(3))

    with pytest.raises(ValueError):
        merkat.Counter(0)
    with pytest.raises(ValueError):
        merkat.count_files([], 31, threads=0)
    with pytest.raises(ValueError):
        merkat.count_files([], 31, threads=1, readers=0)
    with pytest.raises(ValueError):
        merkat.count_files([], 31, threads=2, readers=0)
    with pytest.raises(ValueError):
        merkat.count_records([], 31, threads=0)
    with pytest.raises(FileNotFoundError):
        merkat.count_files(tmp_path / "missing.fa", 31)
    with pytest.raises(TypeError):
        merkat.Counter(3).add_record(12345)  # type: ignore[arg-type]

    # Passing bare str/bytes/bytearray to iterable APIs raises TypeError instead of silently iterating chars.
    c = merkat.Counter(3)
    for bad in ("ACGTACGT", b"ACGTACGT", bytearray(b"ACGTACGT")):
        with pytest.raises(TypeError):
            c.add_records(bad)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            merkat.count_records(bad, 3)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            c.get_many(bad)  # type: ignore[arg-type]

    with pytest.raises(TypeError):
        merkat.count_files(b"reads.fa", 31)  # type: ignore[arg-type]

    with pytest.raises(ValueError):
        merkat.count_files_to_disk([], tmp_path / "out.merkat", 257, memory="64M")
    with pytest.raises(ValueError):
        merkat.count_files_to_disk([], tmp_path / "out.merkat", 5, memory="1M")
    with pytest.raises(ValueError):
        merkat.count_files_to_disk([], tmp_path / "out.merkat", 5, memory="64M", readers=0)
    with pytest.raises(ValueError):
        merkat.count_files_to_disk([], tmp_path / "out.merkat", 5, memory="64M", format="csv")  # type: ignore[arg-type]


@pytest.mark.parametrize("k", [1, 5, 31, 32, 33, 64, 129, 200])
@pytest.mark.parametrize("canonical", [True, False])
@pytest.mark.parametrize("on_disk", [False, True])
def test_database_lookups(tmp_path: Path, k: int, canonical: bool, on_disk: bool) -> None:
    records = ["acgtACGTtgcaTGCA" * 12, "A" * 160, "ACGTTN" * 30, "GATTACA" * 40]
    expected = reference_counts(records, k, canonical)
    path = tmp_path / "counts.merkat"
    if on_disk:
        fasta = tmp_path / "reads.fa"
        fasta.write_text("".join(f">r\n{record}\n" for record in records))
        merkat.count_files_to_disk(fasta, path, k, memory="64M", canonical=canonical)
    else:
        merkat.count_records(records, k, canonical=canonical).write_binary(path)

    with merkat.Database(path, threads=2) as db:
        assert (db.k, db.canonical, len(db)) == (k, canonical, len(expected))
        for kmer, count in expected.items():
            assert kmer in db
            assert db[kmer] == db[kmer.lower()] == db.get(kmer) == count
            assert db[kmer.encode()] == db[bytearray(kmer.encode())] == count
            assert db[revcomp(kmer)] == (count if canonical else expected.get(revcomp(kmer), 0))
        for absent in ("N" * k, "", "A" * (k + 1)):
            assert absent not in db
            assert db[absent] == db.get(absent) == 0
            assert db.get(absent, None) is None
            assert db.get(absent, -1) == -1
        kmers = list(expected) + ["N" * k, "", "A" * (k + 1)]
        counts = list(expected.values()) + [0, 0, 0]
        # More than are looked up one by one.
        assert db.get_many(kmers * 200) == counts * 200
        assert db.get_many(iter(kmers)) == counts
        assert db.get_many([]) == []
        with pytest.raises(TypeError):
            db.get_many("ACGT")  # type: ignore[arg-type]
        for record in records:
            upper = record.upper()
            along = [db[upper[i : i + k]] for i in range(len(upper) - k + 1)]
            assert db.counts_along(record) == along
            buffer = db.counts_along_buffer(record.encode())
            assert memoryview(buffer).cast("Q").tolist() == along
        assert db.counts_along("AC"[: k - 1]) == []
        # Many sequences at once, of every kind and length, short ones too.
        sequences = [*records, "AC"[: k - 1], records[0].encode(), "", *(r[i:] for r in records for i in (1, 7))]
        alongs = [db.counts_along(sequence) for sequence in sequences]
        assert db.counts_along_many(sequences) == alongs
        assert db.counts_along_many(iter(sequences * 30)) == alongs * 30
        assert db.counts_along_many([]) == []
        counts_buffer, ends_buffer = db.counts_along_many_buffer(sequences)
        flat, ends = memoryview(counts_buffer).cast("Q").tolist(), memoryview(ends_buffer).cast("Q").tolist()
        assert ends == [sum(map(len, alongs[: i + 1])) for i in range(len(alongs))]
        assert [flat[a:b] for a, b in zip([0, *ends], ends)] == alongs
        with pytest.raises(TypeError):
            db.counts_along_many("ACGT")  # type: ignore[arg-type]

        if k <= 32:
            keys = [encode_2bit(kmer) for kmer in expected]
            assert [db.get_packed(key) for key in keys] == list(expected.values())
            assert db.get_packed_many(keys) == list(expected.values())
            buffer = db.get_packed_many_buffer(array.array("Q", keys))
            assert memoryview(buffer).cast("Q").tolist() == list(expected.values())
            if k < 32:
                with pytest.raises(ValueError):
                    db.get_packed(1 << (2 * k))
        else:
            for use in (lambda: db.get_packed(0), lambda: db.get_packed_many([0])):
                with pytest.raises(ValueError, match="k <= 32"):
                    use()


def test_database_is_shared_by_threads(tmp_path: Path) -> None:
    sequence = "".join("ACGT"[hash((7, i)) % 4] for i in range(20_000))
    path = tmp_path / "counts.merkat"
    counts = merkat.count_records([sequence], 21)
    counts.write_binary(path)
    kmers = [sequence[i : i + 21] for i in range(len(sequence) - 20)]
    expected = counts.get_many(kmers)
    results: list[list[int]] = []
    with merkat.Database(path) as db:
        threads = [
            threading.Thread(target=lambda: results.append(db.get_many(kmers))) for _ in range(4)
        ]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        assert db.counts_along(sequence) == expected
    assert results == [expected] * 4


@pytest.mark.parametrize("k", [5, 31, 40])
def test_ops_combine_databases(tmp_path: Path, k: int) -> None:
    samples = [
        ["ACGTTGCAAGGCTTACGATCGATCGGATTACAGG" * 3, "A" * 60],
        ["GGCTTACGATCGATCGGATTACAGGCCCATTAGA" * 2, "A" * 50],
        ["TTTTGGGGCCCCAAAA" * 5],
    ]
    expected = [reference_counts(records, k, True) for records in samples]
    paths = []
    for index, records in enumerate(samples):
        path = tmp_path / f"{index}.merkat"
        merkat.count_records(records, k).write_binary(path)
        paths.append(path)
    a, b, c = expected
    union = PyCounterRef(a) + PyCounterRef(b)
    both = {kmer: max(count, b[kmer]) for kmer, count in a.items() if kmer in b}

    def spectrum(counts: dict[str, int]) -> list[tuple[int, int]]:
        return sorted(PyCounterRef(counts.values()).items())

    out = tmp_path / "out.merkat"
    with merkat.Database(paths[0]) as first:
        rows = merkat.ops("x + y", {"x": first, "y": paths[1]}, out, threads=2)
        assert rows == spectrum(union)
        with merkat.Database(out) as made:
            assert dict(made.items()) == union
        # Without an output, only the spectrum.
        assert merkat.ops("x *[max] y", {"x": first, "y": str(paths[1])}) == spectrum(both)
    rows = merkat.ops("(a + b) - c", dict(zip("abc", paths)), out, min_count=2)
    left = {kmer: count for kmer, count in union.items() if kmer not in c}
    assert rows == spectrum(left)
    with merkat.Database(out) as made:
        assert dict(made.items()) == {kmer: count for kmer, count in left.items() if count >= 2}

    # Inputs limited, an int for all or by name, and counts capped.
    def limited(counts: dict[str, int], least: int, most: int | None = None) -> PyCounterRef:
        return PyCounterRef({kmer: n for kmer, n in counts.items() if n >= least and (most is None or n <= most)})

    databases = dict(zip("abc", paths))
    made = limited(a, 2) + limited(b, 2, 3) + limited(c, 2)
    rows = merkat.ops("a + b + c", databases, out, input_min_count=2, input_max_count={"b": 3})
    assert rows == spectrum(made)
    capped = {kmer: min(count, 3) for kmer, count in made.items()}
    rows = merkat.ops("a + b + c", databases, out, input_min_count={"a": 2, "b": 2, "c": 2},
                      input_max_count={"b": 3}, count_cap=3, min_count=3)
    assert rows == spectrum(capped)
    with merkat.Database(out) as result:
        assert dict(result.items()) == {kmer: count for kmer, count in capped.items() if count == 3}
    with pytest.raises(ValueError, match="'d', which is not a database"):
        merkat.ops("a", {"a": paths[0]}, input_min_count={"d": 2})
    with pytest.raises(TypeError, match="input_max_count"):
        merkat.ops("a", {"a": paths[0]}, input_max_count="2")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="count_cap"):
        merkat.ops("a", {"a": paths[0]}, count_cap=0)

    with pytest.raises(ValueError, match="expected a name"):
        merkat.ops("a +", {"a": paths[0]})
    # What is wrong is found before the output is written over.
    out.write_bytes(b"keep me")
    with pytest.raises(ValueError, match="no database for 'b'"):
        merkat.ops("a + b", {"a": paths[0]}, out)
    assert out.read_bytes() == b"keep me"
    with pytest.raises(ValueError, match="the expression has no 'c'"):
        merkat.ops("a", {"a": paths[0], "c": paths[1]})
    with pytest.raises(ValueError, match="must not be an input"):
        merkat.ops("a", {"a": paths[0]}, paths[0])
    with pytest.raises(TypeError):
        merkat.ops("a", {"a": 7})  # type: ignore[dict-item]
    with pytest.raises(OSError):
        merkat.ops("a", {"a": tmp_path / "missing.merkat"})


@pytest.mark.parametrize("k", [5, 31, 40, 100])
def test_matrix_of_databases(tmp_path: Path, k: int) -> None:
    np = pytest.importorskip("numpy")
    samples = [
        ["ACGTTGCAAGGCTTACGATCGATCGGATTACAGG" * 3, "A" * 60],
        ["GGCTTACGATCGATCGGATTACAGGCCCATTAGA" * 2, "A" * 50],
        ["TTTTGGGGCCCCAAAA" * 5, "ACGTTGCAAGGCTTACGATCGATCGGATTACAGG" * 4],
    ]
    expected = [reference_counts(records, k, True) for records in samples]
    paths = []
    for index, records in enumerate(samples):
        path = tmp_path / f"{index}.merkat"
        merkat.count_records(records, k).write_binary(path)
        paths.append(path)
    every = set().union(*expected)
    want = {kmer: [counts.get(kmer, 0) for counts in expected] for kmer in every}

    def rows_of(kmers, cells) -> dict[str, list[int]]:  # type: ignore[no-untyped-def]
        rows = {kmer.decode(): [int(cell) for cell in row] for kmer, row in zip(kmers, cells)}
        assert len(rows) == len(kmers)
        return rows

    kmers, counts = merkat.matrix(paths, threads=2)
    assert kmers.dtype == np.dtype(f"S{k}")
    assert counts.dtype == np.uint8 and counts.shape == (len(want), 3)
    assert rows_of(kmers, counts) == want
    # The same rows in the same order, on any number of threads.
    again, _ = merkat.matrix(paths, threads=1)
    assert again.tolist() == kmers.tolist()
    # Names, Database objects, and the limits of rows and cells.
    shared = {kmer: row for kmer, row in want.items() if sum(cell > 0 for cell in row) >= 2}
    assert shared and len(shared) < len(want)
    with merkat.Database(paths[0]) as first:
        kmers, counts = merkat.matrix({"x": first, "y": str(paths[1]), "z": paths[2]}, min_samples=2)
    assert rows_of(kmers, counts) == shared
    kmers, present = merkat.matrix(paths, min_count=2, presence=True)
    assert present.dtype == bool
    twice = {kmer: [int(cell >= 2) for cell in row] for kmer, row in want.items() if max(row) >= 2}
    assert rows_of(kmers, present) == twice
    counts[:] = 0  # Arrays of the rows may be changed.
    if k <= 32:
        keys, counts = merkat.matrix(paths, packed=True, max_samples=1)
        assert keys.dtype == np.uint64
        assert len(keys) == sum(sum(cell > 0 for cell in row) == 1 for row in want.values())
        with merkat.Database(paths[0]) as first:
            assert first.get_packed_many(np.ascontiguousarray(keys)) == counts[:, 0].tolist()

    # Written as TSV or as NumPy's .npy, as the extension or `format` says.
    tsv = tmp_path / "m.tsv"
    assert merkat.matrix(paths, tsv) == (len(want), len(want))
    lines = tsv.read_text().splitlines()
    assert lines[0] == "kmer\t0\t1\t2"
    assert {line.split("\t")[0]: [int(cell) for cell in line.split("\t")[1:]] for line in lines[1:]} == want
    for path, format in [(tmp_path / "m.npy", None), (tmp_path / "m.out", "npy")]:
        assert merkat.matrix(paths, path, format=format, min_samples=2) == (len(shared), len(want))
        loaded = np.load(path)
        assert rows_of(loaded["kmer"], loaded["counts"]) == shared

    with pytest.raises(TypeError, match="a mapping"):
        merkat.matrix(paths[0])
    with pytest.raises(TypeError, match="a mapping"):
        merkat.matrix(str(paths[0]))
    with pytest.raises(TypeError):
        merkat.matrix([7])  # type: ignore[list-item]
    with pytest.raises(ValueError, match="format"):
        merkat.matrix(paths, format="npy")  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="format"):
        merkat.matrix(paths, tmp_path / "m.csv", format="csv")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="less than"):
        merkat.matrix(paths, min_samples=3, max_samples=2)
    with pytest.raises(ValueError, match="must not be an input"):
        merkat.matrix(paths, paths[0])
    with pytest.raises(ValueError, match="two samples are named '0'"):
        merkat.matrix([paths[0], paths[0]])
    with pytest.raises(OSError):
        merkat.matrix([tmp_path / "missing.merkat"])
    other = tmp_path / "other.merkat"
    merkat.count_records(samples[0], k + 1).write_binary(other)
    with pytest.raises(ValueError, match=f"'0' has k = {k}, but 'other' k = {k + 1}"):
        merkat.matrix([paths[0], other])


@pytest.mark.parametrize("k", [5, 31, 40, 100])
def test_kmc_and_kff_files(tmp_path: Path, k: int) -> None:
    records = [
        "ACGTTGCAAGGCTTACGATCGATCGGATTACAGGTTACGATCGA" * 4,
        "GGCTTACGATCGATCGGATTACAGGCCCATTAGACCATTAGACT" * 3,
        "A" * 150,
    ]
    fasta = tmp_path / "reads.fa"
    fasta.write_text("".join(f">r{i}\n{record}\n" for i, record in enumerate(records)))
    expected = reference_counts(records, k, True)

    def read(path: Path) -> dict[str, int]:
        with merkat.open_database(path) as db:
            return dict(db.items())

    # Counted straight into a KMC database and a KFF file, without a memory limit.
    assert merkat.count_files_to_disk(fasta, tmp_path / "counted", k, format="kmc") == len(expected)
    assert (tmp_path / "counted.kmc_pre").exists() and (tmp_path / "counted.kmc_suf").exists()
    assert merkat.count_files_to_disk(fasta, tmp_path / "counted.kff", k, format="kff") == len(expected)
    # A FastK table: the stub, and its part hidden beside it.
    assert merkat.count_files_to_disk(fasta, tmp_path / "counted.ktab", k, format="fastk") == len(expected)
    assert (tmp_path / ".counted.ktab.1").exists()
    with pytest.raises(ValueError, match="sorted"):
        merkat.count_files_to_disk(fasta, tmp_path / "x", k, format="kmc", sorted=True)
    with pytest.raises(ValueError, match="canonical"):
        merkat.count_files_to_disk(fasta, tmp_path / "x.ktab", k, canonical=False, format="fastk")

    # Every way round: KMC (by either file or the stem), KFF, FastK and merkat.
    for source in ["counted", "counted.kmc_suf", "counted.kff", "counted.ktab"]:
        out = tmp_path / f"{source}.merkat"
        assert merkat.convert(tmp_path / source, out, threads=2) == len(expected)
        assert read(out) == expected
    assert merkat.convert(tmp_path / "counted.kff.merkat", tmp_path / "again.kff") == len(expected)
    assert merkat.convert(tmp_path / "again.kff", tmp_path / "again", to="kmc", memory="64M") == len(expected)
    assert merkat.convert(tmp_path / "again.kmc_pre", tmp_path / "again.ktab") == len(expected)
    assert merkat.convert(tmp_path / "again.ktab", tmp_path / "again.merkat") == len(expected)
    assert read(tmp_path / "again.merkat") == expected

    # Limits on counts.
    limited = {kmer: count for kmer, count in expected.items() if count >= 2}
    out = tmp_path / "limited.merkat"
    assert merkat.convert(tmp_path / "counted.kff", out, min_count=2, temp_dir=tmp_path) == len(limited)
    assert read(out) == limited

    with pytest.raises(ValueError, match="already"):
        merkat.convert(tmp_path / "counted.kff", tmp_path / "same.kff")
    with pytest.raises(ValueError, match="extension"):
        merkat.convert(tmp_path / "counted.kff", tmp_path / "counts.txt")
    with pytest.raises(ValueError, match="input"):
        merkat.convert(tmp_path / "counted", tmp_path / "counted.kmc_suf", to="kff")
    with pytest.raises(ValueError, match="format"):
        merkat.convert(tmp_path / "counted.kff", tmp_path / "x", to="csv")  # type: ignore[arg-type]
    with pytest.raises(FileNotFoundError):
        merkat.convert(tmp_path / "missing.kff", tmp_path / "x.merkat")


def fastq(reads: list[tuple[str, str]]) -> str:
    return "".join(f"@{name} about it\n{sequence}\n+\n{'I' * len(sequence)}\n" for name, sequence in reads)


@pytest.mark.parametrize("k", [11, 31, 40])
def test_reads_are_profiled_and_filtered(tmp_path: Path, k: int) -> None:
    genome = "".join("ACGT"[hash((k, i)) % 4] for i in range(5_000))
    other = "".join("ACGT"[hash((k, i, 1)) % 4] for i in range(5_000))
    path = tmp_path / "genome.merkat"
    merkat.count_records([genome, genome[1000:2000]], k).write_binary(path)
    reads = []
    for i in range(300):
        source = other if i % 4 == 0 else genome
        start, length = (i * 37) % 4_000, 20 + (i * 13) % 150
        sequence = source[start : start + length]
        if i % 5 == 0:
            sequence = sequence[:10] + "N" + sequence[11:]
        reads.append((f"r{i}", sequence.lower() if i % 9 == 0 else sequence))
    first = tmp_path / "first.fq"
    first.write_text(fastq(reads[:200]))
    second = tmp_path / "second.fq.gz"
    second.write_bytes(gzip.compress(fastq(reads[200:]).encode()))
    inputs = [first, second]

    with merkat.Database(path) as db:
        alongs = db.counts_along_many([sequence for _, sequence in reads])
        # A line of the counts of every read.
        out = tmp_path / "profile.tsv"
        summary = merkat.profile(db, inputs, out, threads=2)
        expected = "".join("\t".join([name, *map(str, along)]) + "\n" for (name, _), along in zip(reads, alongs))
        assert out.read_text() == expected
        found = sum(count > 0 for along in alongs for count in along)
        assert (summary.reads, summary.kmers, summary.found) == (len(reads), sum(map(len, alongs)), found)
        assert summary.bases == sum(len(sequence) for _, sequence in reads)
        assert merkat.profile(path, inputs, tmp_path / "profile.tsv.gz", memory="64M") == summary
        assert gzip.decompress((tmp_path / "profile.tsv.gz").read_bytes()).decode() == expected

        def kept(keep, **limits) -> None:
            out = tmp_path / "kept.fq"
            summary = merkat.filter_reads(db, inputs, out, **limits)
            expected = [read for read, along in zip(reads, alongs) if keep(sum(count > 0 for count in along), len(along))]
            assert out.read_text() == fastq(expected), limits
            assert (summary.reads, summary.written) == (len(reads), len(expected))

        kept(lambda hits, _: hits >= 1)
        kept(lambda hits, _: hits == 0, max_kmers=0)
        kept(lambda hits, all: all > 0 and hits >= 0.5 * all, min_kmers=0.5)
        kept(lambda hits, _: 5 <= hits <= 50, min_kmers=5, max_kmers=50)
        kept(lambda hits, all: hits <= 0.25 * all, max_kmers=0.25)

        # Cut short, or masked.
        trimmed = []
        for (name, sequence), along in zip(reads, alongs):
            first_absent = next((i for i, count in enumerate(along) if count == 0), None)
            if along and first_absent is None:
                trimmed.append((name, sequence))
            elif first_absent:
                trimmed.append((name, sequence[: first_absent + k - 1]))
        merkat.filter_reads(db, inputs, tmp_path / "trimmed.fq", trim=True)
        assert (tmp_path / "trimmed.fq").read_text() == fastq(trimmed)
        masked = []
        for (name, sequence), along in zip(reads, alongs):
            bases = list(sequence)
            for i, count in enumerate(along):
                if count == 0:
                    bases[i : i + k] = "N" * k
            masked.append((name, "".join(bases)))
        summary = merkat.filter_reads(db, inputs, tmp_path / "masked.fq.gz", mask=True)
        assert gzip.decompress((tmp_path / "masked.fq.gz").read_bytes()).decode() == fastq(masked)
        assert summary.written == len(reads)
        covered = [{i + j for i, count in enumerate(along) if count == 0 for j in range(k)} for along in alongs]
        assert summary.masked == sum(map(len, covered))

        # Pairs, kept together, given as pairs or two by two.
        mates = tmp_path / "mates.fq"
        mates.write_text(fastq((reads[100:] + reads[:100])[:200]))
        outs = (tmp_path / "out1.fq", tmp_path / "out2.fq")
        paired = merkat.filter_reads(db, [(first, mates)], outs, max_kmers=0, min_kmers=0)
        hits = [sum(count > 0 for count in along) for along in alongs]
        pairs = [i for i in range(200) if hits[i] + hits[(i + 100) % 300] == 0]
        assert outs[0].read_text() == fastq([reads[i] for i in pairs])
        assert outs[1].read_text() == fastq([reads[(i + 100) % 300] for i in pairs])
        assert paired.reads == 400 and paired.written == 2 * len(pairs)
        with pytest.raises(OSError, match="second.fq.gz: has fewer reads than"):
            merkat.filter_reads(db, [first, second, mates, first], outs)

        # Mistakes.
        with pytest.raises(ValueError, match="pair of them"):
            merkat.filter_reads(db, inputs, [])
        with pytest.raises(ValueError, match="share"):
            merkat.filter_reads(db, inputs, out, min_kmers=1.5)
        with pytest.raises(TypeError):
            merkat.filter_reads(db, inputs, out, min_kmers="1")  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="not both"):
            merkat.filter_reads(db, inputs, out, trim=True, mask=True)
        with pytest.raises(ValueError, match="min_kmers"):
            merkat.filter_reads(db, inputs, out, trim=True, max_kmers=0)
        with pytest.raises(ValueError, match="min_count"):
            merkat.filter_reads(db, inputs, out, min_count=0)
        with pytest.raises(ValueError, match="even"):
            merkat.filter_reads(db, [first], outs)
        with pytest.raises(ValueError, match="'.gz'"):
            merkat.filter_reads(db, [(first, mates)], (outs[0], tmp_path / "x.fq.gz"))
        with pytest.raises(ValueError, match="input"):
            merkat.profile(db, inputs, first)
        with pytest.raises(OSError, match="line 1"):
            (tmp_path / "bad.fq").write_text("ACGT\n")
            merkat.profile(db, tmp_path / "bad.fq", out)
        with pytest.raises(FileNotFoundError):
            merkat.profile(db, tmp_path / "missing.fq", out)
