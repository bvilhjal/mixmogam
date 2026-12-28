"""Regression checks for mean-imputed LD, packed decoding and stream ownership."""

from contextlib import contextmanager
import os
import threading

import numpy as np
import pytest

from mixmogam import _fast, _packed, _standardize as sd, _stream, _thin, _vb
from mixmogam.genotypes import Genotypes, PackedCalls


@pytest.mark.parametrize("storage", ["dense", "packed", "numpy"])
@pytest.mark.parametrize("chunk", [1, 8])
def test_mean_imputed_ld_matches_pearson_thresholds(monkeypatch, storage, chunk):
    if storage == "numpy":
        monkeypatch.setattr(_thin, "HAS_NUMBA", False)
    for seed in (None, 42):
        samples = _thin._ld_sample_set(17, 10, seed)
        rows = np.arange(10) if samples is None else samples
        g = np.full((17, 5), -1, np.int8)
        g[rows[:2], 0] = [0, 2]
        g[rows[:4], 1] = [0, 2, 0, 2]
        g[rows[:2], 2] = [2, 0]
        g[rows, 3] = 1  # constant and all-missing rows have zero norm
        gt = Genotypes(g, packed=storage != "dense")
        # Imputed deviations (-1,1,0,0), (-1,1,-1,1), (1,-1,0,0)
        # give r² = 1/2 and 1 against the first marker, including ties.
        for cutoff, expected in [(0.5, [0, 3, 4]), (0.51, [0, 1, 3, 4]), (1., [0, 1, 3, 4])]:
            keep = _thin.thin_variants(gt, np.full(5, 0.3), max_r2=cutoff, ld_samples=10,
                                       ld_seed=seed, chunk=chunk)
            np.testing.assert_array_equal(keep, expected)


def test_duplicate_markers_at_unit_cutoff():
    # Different BLAS reductions can round a cross-chunk dot below the diagonal.
    g = np.random.default_rng(1287).integers(-1, 3, (5000, 7), dtype=np.int8)
    gt = Genotypes(np.tile(g, 2), packed=True)
    for chunk in (1, 7, 14):
        np.testing.assert_array_equal(_thin.thin_variants(gt, max_r2=1., chunk=chunk), np.arange(7))


@pytest.mark.parametrize("packed", [False, True])
def test_half_ld_tie_survives_rounding(packed):
    # Dot 2 and squared norms 2 and 4 after mean imputation.
    g = np.array([[-1, -1, -1, 0, 1, 1, -1, 2, -1],
                  [1, 0, 0, 0, 1, 0, 0, 2, -1]], dtype=np.int8).T
    gt = Genotypes(g, packed=packed)
    for chunk in (1, 2):
        np.testing.assert_array_equal(_thin.thin_variants(gt, chunk=chunk), [0])
        np.testing.assert_array_equal(_thin.thin_variants(gt, chunk=chunk, max_r2=np.nextafter(.5, 1.)), [0, 1])


def test_maf_filter_precedes_ld_decode(monkeypatch):
    gt = Genotypes(np.tile([[0], [2]], (5, 6)), position=[9, 2, 1, 2, 5, 6])
    seen, original = [], _thin._ld_rows

    def trace(gt, idx, *args, **kwargs):
        seen.extend(idx)
        return original(gt, idx, *args, **kwargs)

    monkeypatch.setattr(_thin, "_ld_rows", trace)
    keep = _thin.thin_variants(gt, [0.2, 0.2, 0.01, 0.2, np.nan, 0.], window_bp=0)
    np.testing.assert_array_equal(keep, [0, 1])
    assert seen == [1, 3, 0]


@pytest.mark.parametrize("n", [np.uint8(255), np.uint16(65535)])
def test_packed_row_width_uses_python_integers(n):
    data = np.zeros((1, (int(n) + 3) // 4), np.uint8)
    with pytest.raises(ValueError, match="packed calls"):
        PackedCalls(data[:, :0], n)
    assert PackedCalls(data, n).shape == (int(n), 1)


def _forbid_unpack(*args):
    pytest.fail("unpacked the whole int8 block")


@pytest.mark.parametrize("fallback", [False, True])
def test_direct_blocks_match_int8_bitwise(monkeypatch, fallback):
    if fallback:
        monkeypatch.setattr(_packed, "HAS_NUMBA", False)
        monkeypatch.setattr(sd, "HAS_NUMBA", False)
        monkeypatch.setattr(sd, "_NUMPY_DECODE_CELLS", 19)
    monkeypatch.setattr(PackedCalls, "_decode_columns", _forbid_unpack)
    for n in (0, 7, 4101):
        g = np.random.default_rng(42).integers(-1, 3, (n, 6), dtype=np.int8)
        g[:, 2] = -1
        gt = Genotypes(g, packed=True)
        if n:
            gt.G.data[:, -1] |= 0xc0
        for sel in ([-1, 0, 2, -1], np.arange(6) % 2 == 0):
            for dtype in (np.float32, np.float64):
                for impute in ("mean", "none", "zero"):
                    got = np.vstack(list(gt.iter_snp_blocks(3, dtype, impute, sel)))
                    expected = _fast._convert_numpy(g[:, sel], dtype, impute)
                    assert got.dtype == dtype and got.tobytes() == expected.tobytes()
    for bad in ([6], [-7], [[0]], [1.5], [True]):
        with pytest.raises((IndexError, ValueError)):
            next(gt.iter_snp_blocks(variant_indices=bad))


def test_byte_unpack_and_tiled_sample_selection(monkeypatch):
    for n in range(8, 12):
        data = np.repeat(np.arange(256, dtype=np.uint8)[:, None], (n + 3) // 4, axis=1)
        data.flags.writeable = False
        calls = PackedCalls(data, n)
        codes = (data[:, 0] >> (2 * (np.arange(n)[:, None] % 4))) & 3
        expected = np.array([2, -1, 1, 0], np.int8)[codes]
        np.testing.assert_array_equal(np.asarray(calls), expected)
        np.testing.assert_array_equal(calls[expected > 0], expected[expected > 0])
    monkeypatch.setattr(_packed, "_CHUNK_CALLS", 6)
    monkeypatch.setattr(PackedCalls, "_decode_columns", _forbid_unpack)
    for rows in (0, -1, slice(None, None, -2), [4, -1, 4, 0], np.arange(n) % 2 == 0, []):
        for cols in (-1, [1, -3, 1, 0], slice(1, 253, 4)):
            np.testing.assert_array_equal(calls[rows, cols], expected[:, cols][rows])
    with pytest.raises(IndexError):
        calls[[n], 0]


def test_wide_aligned_span_uses_byte_offset(monkeypatch):
    if not sd.HAS_NUMBA:
        pytest.skip("compiled dispatch")
    g = np.random.default_rng(81).integers(-1, 3, (2061, 4), dtype=np.int8)
    calls, idx = PackedCalls.pack(g), np.arange(4)
    lut = np.tile(np.array([0, 1, 2, -1], np.float32), (4, 1))
    out = np.empty((4, 2051), np.float32)
    sd.decode_table(calls, idx, lut, out, start=3)
    np.testing.assert_array_equal(out, g[3:2054].T)
    monkeypatch.setattr(sd, "_decode_packed_span_all", lambda *a: pytest.fail("slow span"))
    sd.decode_table(calls, idx, lut, out, start=4)
    np.testing.assert_array_equal(out, g[4:2055].T)


def test_parallel_launches_enter_shared_guard(monkeypatch):
    numba = pytest.importorskip("numba")
    workers = numba.config.NUMBA_NUM_THREADS
    if workers < 2:
        pytest.skip("requires a parallel pool")
    entered, original = [], _vb._numba_thread_limit

    @contextmanager
    def guard(n):
        with original(n):
            entered.append(n)
            yield

    monkeypatch.setattr(_vb, "_numba_thread_limit", guard)
    g = np.zeros((8, workers), np.int8)
    p = PackedCalls.pack(g)
    _fast.standardize_block(g, n_threads=workers)
    _fast.convert_block(g, np.float32, "mean", n_threads=workers)
    p.take_samples([1, 2], n_threads=workers)
    next(Genotypes(p).iter_snp_blocks(n_threads=workers))
    sd.decode_table(np.asfortranarray(g), np.arange(workers), np.zeros((workers, 4)),
                    np.empty((workers, 8)), n_threads=workers)
    assert entered == [workers] * 5


@pytest.mark.parametrize("owned", [True, False])
def test_prefetch_descriptor_survives_finalization(tmp_path, monkeypatch, owned):
    path = tmp_path / "source"
    path.write_bytes(b"test")
    started, release = threading.Event(), threading.Event()

    def paused_read(fd, buffers, pos):
        started.set()
        release.wait(5)
        return 0

    monkeypatch.setattr(os, "preadv", paused_read, raising=False)
    fd = os.open(path, os.O_RDONLY)
    reader = _stream.Prefetcher(fd, close=owned)
    worker_fd = reader._st.fd
    try:
        reader.request(0, 1, 4)
        assert started.wait(5)
        if not owned:
            os.close(fd)
        reader._finalizer()
        assert os.fstat(worker_fd).st_ino == path.stat().st_ino
    finally:
        release.set()
        reader.close()
    with pytest.raises(OSError):
        os.fstat(worker_fd)


def test_unavailable_preadv_uses_advice(tmp_path, monkeypatch):
    data = np.memmap(tmp_path / "data", dtype="u1", mode="w+", shape=(2, 4))
    monkeypatch.delattr(os, "preadv", raising=False)
    source = _stream.Readahead.for_array(data, 4096, prefetch="thread")
    assert source is None or source.prefetcher is None


def test_non_object_sidecar_is_a_miss(tmp_path):
    path = tmp_path / "cache"
    path.write_bytes(b"")
    (tmp_path / "cache.json").write_text("[]")
    assert not _stream._cached(str(path), {"version": 2}, 0, False)[0]


def test_unsigned_scalar_overflow_does_not_wrap_sample_index():
    gt = Genotypes(np.array([[0, 1], [1, 2], [2, 0]], dtype="i1"), packed=True)
    for bad in (np.uint64(2**64 - 1), np.uint64(2**64 - 2), np.uint64(3)):
        with pytest.raises((IndexError, OverflowError)):
            _ = gt.G[bad, :]


@pytest.mark.parametrize("packed", [False, True])
def test_thin_exact_half_tie_at_large_n(packed):
    from mixmogam._thin import thin_variants
    base = np.array([[0, 2, 1, -1, -1], [0, 2, 1, 2, 0]], dtype="i1").T
    big = np.tile(base, (180_001, 1))
    gt = Genotypes(big, chromosome=[1, 1], position=[10, 20], packed=packed)
    kept = thin_variants(gt, maf=np.array([0.5, 0.5]), ld_samples=None, max_r2=0.5)
    assert list(kept) == [0]


def test_allele_freqs_exact_flip_symmetry():
    col = np.array([1] + [0] * 49 + [-1, -1], dtype="i1")
    rev = np.where(col >= 0, 2 - col, -1).astype("i1")
    maf = Genotypes(np.column_stack([col, rev]), chromosome=[1, 1]).allele_freqs(minor=True)
    assert maf[0] == maf[1] == 0.01
