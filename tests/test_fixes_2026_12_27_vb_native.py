"""Fixes of 2026-12-27 to the VB kernels and the Rust backend: closed-form
posterior means, parallel launches from several Python threads, ARM64 lanes,
array validation, thread pools and RegMap row checks."""

from contextlib import nullcontext
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import threading
import types

import numpy as np
import pytest
from scipy.special import erfcx

from mixmogam import Genotypes, _rust, _vb
from mixmogam._loco import LocoGenotypes
from mixmogam.io.regmap import read_regmap
from mixmogam.twostep import BOLT_GRID, HRATT_GRID

ROOT = Path(__file__).resolve().parents[1]
ENET, MIXTURE = _vb.PRIOR_ENET, _vb.PRIOR_MIXTURE
needs_rust = pytest.mark.skipif(not _rust.available(), reason="needs the mixmogam_rust extension")
backends = pytest.mark.parametrize("backend", ["compiled", "interpreted", pytest.param("rust", marks=needs_rust)])
priors = pytest.mark.parametrize("kind", [ENET, MIXTURE], ids=["enet", "mixture"])


# Posterior means


def _interpreted(f):
    return getattr(f, "py_func", f)


def _means(backend, kind, u, gjj, s2e, prior):
    if backend == "rust":
        return _rust.require().posterior_batch(kind, u, gjj, s2e, prior)
    f = _vb._pm_enet if kind == ENET else _vb._pm_mixture
    if backend == "interpreted":
        f = _interpreted(f)
    return np.array([f(*map(float, row)) for row in zip(u, gjj, s2e, *prior.T)])


NODES, WEIGHTS = np.polynomial.legendre.leggauss(20)


def _integrate(log_density, edges):
    """log int exp(log_density) and the mean under it, by Gauss-Legendre panels."""
    half = np.diff(edges)[:, None] / 2
    x = (edges[:-1, None] + half * (1 + NODES)).ravel()
    logs = log_density(x)
    mass = (half * WEIGHTS).ravel() * np.exp(logs - logs.max())
    return logs.max() + np.log(mass.sum()), mass @ x / mass.sum()


def _oracle(kind, z, prior):
    """Posterior mean in standard errors: each component of the prior times
    the likelihood exp(z x - x^2 / 2), integrated numerically."""
    if kind == ENET:
        p, rate, v = prior
        laplace, normals = p, [(1 - p, v)]
    else:
        p, v1, v2 = prior
        laplace, normals = 0.0, [(p, v1), (1 - p, v2)]
    parts = []
    if laplace > 0:
        for sign in (1, -1):
            tilt = sign * z - rate  # exp(tilt x - x^2 / 2) on this half-line
            steps = np.arange(-12, 41) / max(1.0, -tilt)
            logs, mean = _integrate(lambda x: tilt * x - x * x / 2, np.unique(np.maximum(max(tilt, 0.0) + steps, 0.0)))
            parts.append((np.log(laplace * rate / 2) + logs, sign * mean))
    for weight, v in normals:
        if weight > 0:
            shrink = v / (1 + v)
            logs, mean = _integrate(lambda x: z * x - x * x / (2 * shrink) - np.log(2 * np.pi * v) / 2,
                                    z * shrink + np.sqrt(shrink) * np.arange(-12, 13))
            parts.append((np.log(weight) + logs, mean))
    logs, means = np.array(parts).T
    w = np.exp(logs - logs.max())
    return w @ means / w.sum()


@backends
@priors
def test_posterior_means_match_quadrature(backend, kind):
    """Within 1e-12 standard errors for every prior of the default grids and
    a pure Laplace one, prior SDs of 0.001 to 100 standard errors and signals
    up to 45 of them."""
    rng = np.random.default_rng(3)
    n = 400
    z = rng.normal(0, 3, n)
    z[:6] = 0, 1e-9, -1e-4, 45, -45, 20
    sd = 10 ** rng.uniform(-3, 2, n)
    if kind == ENET:
        grid = [*HRATT_GRID, (1.0, 0.0)]
        rows = [(p, np.sqrt(2 * p / (1 - F)) / s if p > 0 else 0.0, F / (1 - p) * s * s if p < 1 else 0.0)
                for (p, F), s in zip((grid[i] for i in rng.integers(len(grid), size=n)), sd)]
    else:
        rows = [(p, (1 - f) / p * s * s, f / (1 - p) * s * s)
                for (f, p), s in zip((BOLT_GRID[i] for i in rng.integers(len(BOLT_GRID), size=n)), sd)]
    prior = np.array(rows)
    se, s2e = 10 ** rng.uniform(-3, 0, n), rng.uniform(0.3, 2, n)
    scaled = prior * (np.column_stack([np.ones(n), 1 / se, se**2]) if kind == ENET
                      else np.column_stack([np.ones(n), se**2, se**2]))
    got = _means(backend, kind, z / se * s2e, s2e / se**2, s2e, scaled) / se
    np.testing.assert_allclose(got, [_oracle(kind, *row) for row in zip(z, prior)], rtol=0, atol=1e-12)


@backends
@pytest.mark.parametrize("prior", [(0.5, 25.0, 3e-4), (1.0, 25.0, 0.0)])
def test_a_marker_without_variance_gets_no_effect(backend, prior):
    """One genotype among a fold's training samples leaves a Gram diagonal of
    rounding noise (8e-31 where this was found). With no data the mean is
    u / s2e times the prior variance, but it was the rounding of 1 - y R(y)
    at a huge y (3e11 here), once u was large enough to move rate +- u / s2e."""
    gjj = 10.0 ** np.arange(-31, -9)
    u = np.where(np.arange(gjj.size) % 2, 4e-15, -4e-15)
    got = _means(backend, ENET, u, gjj, np.full(gjj.size, 0.8), np.tile(prior, (gjj.size, 1)))
    assert np.abs(got).max() < 1e-14


@backends
def test_posterior_means_at_extreme_inputs(backend):
    one = np.ones(2)
    signal = np.array([1e6, -1e6])  # Phi / phi overflows from 38 standard errors
    np.testing.assert_allclose(_means(backend, ENET, signal, one, one, np.tile([0.5, 2.0, 1e-4], (2, 1))),
                               signal - [2, -2], rtol=1e-15)
    # The wide component's weight is 1e-153 exp(1800); the lanes' log1p(1e306)
    # overflowed and dropped it.
    np.testing.assert_allclose(_means(backend, MIXTURE, 60 * one, one, one, np.tile([0.5, 1e306, 0.01], (2, 1))),
                               60 * one, rtol=1e-15)
    for kind, prior in ((ENET, [0.5, 2.0, 0.1]), (MIXTURE, [0.5, 0.1, 0.01])):
        got = _means(backend, kind, np.array([np.nan, 1.0]), one, one, np.tile(prior, (2, 1)))
        assert np.isnan(got[0]) and np.isfinite(got[1])


def test_default_grids_need_no_logarithm(monkeypatch):
    """The slow log form is for degenerate priors only: not even for weak
    signals, whose Laplace rate exceeds 36 standard errors."""
    def refuse(x):
        raise AssertionError(f"logarithm of {x}")

    slow = {"log": refuse, "log1p": refuse, "erfc": refuse}
    monkeypatch.setattr(_vb, "math", types.SimpleNamespace(**{**vars(math), **slow}))
    enet, mixture = _interpreted(_vb._pm_enet), _interpreted(_vb._pm_mixture)
    for sd in (1e-3, 0.03, 1.0, 30.0):
        for z in (-45.0, -1.0, 0.0, 1e-3, 5.0):
            for p, F in HRATT_GRID:
                enet(z, 1.0, 1.0, p, np.sqrt(2 * p / (1 - F)) / sd if p > 0 else 0.0, F / (1 - p) * sd**2)
            for f, p in BOLT_GRID:
                mixture(z, 1.0, 1.0, p, (1 - f) / p * sd**2, f / (1 - p) * sd**2)


@pytest.mark.parametrize("dtype, out_dtype", [(np.float32, np.float32), (np.float64, np.float32), (np.float64, np.float64)])
def test_packed_triangles_match_numpy(dtype, out_dtype):
    rng = np.random.default_rng(4)
    for k in (0, 1, 2, 33):
        A, B = rng.standard_normal((2, k, k)).astype(dtype)
        upper = np.triu_indices(k)
        out = np.empty(upper[0].size, dtype=out_dtype)
        _vb._pack_upper(A, out)
        np.testing.assert_array_equal(out, A[upper].astype(out_dtype))
        _vb._pack_difference(A, B, out)
        np.testing.assert_array_equal(out, (A - B)[upper].astype(out_dtype))


# Parallel launches from several Python threads


@pytest.mark.parametrize("layer", ["omp", "tbb", "workqueue", None])
def test_launches_take_turns_unless_the_layer_allows_concurrent_ones(monkeypatch, layer):
    pytest.importorskip("numba")

    def threading_layer():
        if layer is None:
            raise ValueError("Threading layer is not initialized.")
        return layer

    monkeypatch.setattr(_vb, "threading_layer", threading_layer)
    entered = threading.Event()

    def launch():
        with _vb._numba_thread_limit(1):
            entered.set()

    other = threading.Thread(target=launch)
    with _vb._numba_thread_limit(1), _vb._numba_thread_limit(1):  # re-entrant
        other.start()
        concurrent = layer in ("omp", "tbb")
        assert entered.wait(30 if concurrent else 0.3) == concurrent
    other.join(30)
    assert entered.is_set() and not other.is_alive()


CONCURRENT_LAUNCHES = """
import threading
import numba
import numpy as np
from mixmogam import Genotypes, _fast, _standardize, _vb
from mixmogam._loco import LocoGenotypes
from mixmogam._packed import PackedCalls

n, m = 2048, 256
rng = np.random.default_rng(0)
G = np.asfortranarray(rng.integers(0, 3, (n, m), dtype=np.int8))
packed, reverse = PackedCalls.pack(G), np.arange(n)[::-1].copy()
table, Y = np.tile(np.float32([0, 1, 2, 0]), (m, 1)), rng.standard_normal((n, 2))

def fit():
    engine = _vb.VBEngine(LocoGenotypes(Genotypes(G), np.arange(m) % 2, None), n_threads=2)
    return engine.fit(Y, np.array([-1, -1]), np.array([0, 1]), _vb.PRIOR_ENET, np.tile([0.5, 30.0, 1e-3], (2, 1)),
                      np.ones(2), snp_scale=np.ones(m), max_iter=8, tol=1e-12)["beta"]

launches = [
    lambda: _fast.standardize_block(G, n_threads=2),
    lambda: packed.take_samples(reverse, n_threads=2).data,
    lambda: _standardize.decode_table(G, np.arange(m), table, np.empty((m, n), np.float32), n_threads=2),
    lambda: np.concatenate([np.array(b[-1]) for b in Genotypes(G).iter_snp_blocks(n_threads=2)]),
    fit,
]
expected = [f() for f in launches]
assert numba.threading_layer() == "workqueue"
together, errors = threading.Barrier(2, timeout=60), []

def caller(order):
    try:
        for _ in range(10):
            for k in order:
                together.wait()
                np.testing.assert_array_equal(launches[k](), expected[k])
    except BaseException as exc:
        errors.append(exc)
        together.abort()

callers = [threading.Thread(target=caller, args=(order,)) for order in ([0, 1, 2, 3, 4], [0, 2, 4, 3, 1])]
for t in callers: t.start()
for t in callers: t.join()
if errors: raise errors[0]
print("agreed")
"""


def _python(code, **env):
    return subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={**os.environ, **env},
                          capture_output=True, text=True, timeout=300)


def test_python_threads_can_launch_together_on_the_workqueue_layer():
    """The layer aborts the process (SIGABRT) when two regions overlap. The
    timeout would catch a deadlock."""
    pytest.importorskip("numba")
    ran = _python(CONCURRENT_LAUNCHES, NUMBA_THREADING_LAYER="workqueue", NUMBA_NUM_THREADS="2")
    assert (ran.returncode, ran.stdout) == (0, "agreed\n"), ran.stderr


# The Rust backend


def _sweep_inputs(kind, P, nb=7):
    rng = np.random.default_rng(6)
    Z = rng.standard_normal((nb, 40))
    tri = (Z @ Z.T)[np.triu_indices(nb)][None].copy()
    prior = np.tile([0.3, 0.5, 0.02] if kind == MIXTURE else [0.3, 4.0, 0.02], (P, 1))
    if kind == ENET:
        prior[::3] = 0.0, 0.0, 0.02  # ridge
    U = np.asfortranarray(rng.standard_normal((nb, P)) * 6)
    return U, rng.standard_normal((nb, P)) / 50, tri, np.zeros(P, np.int64), np.zeros(P, bool), kind, prior, \
        np.linspace(0.5, 1.5, nb), np.linspace(0.5, 1.5, P), np.full((nb, P), np.nan, order="F")


@needs_rust
@priors
@pytest.mark.parametrize("active", [[], [0], [40], [3, 4, 21, 38], range(0, 41, 3), range(1, 41, 2), range(41)], ids=len)
def test_rust_sweeps_only_the_active_columns(kind, active):
    """To the same values whichever columns share their lanes: ridge columns
    alone take a shortcut."""
    a, b, full = (_sweep_inputs(kind, 41) for _ in range(3))
    skip = ~np.isin(np.arange(41), list(active))
    a[4][:] = b[4][:] = skip
    before = [a[i].copy() for i in (0, 1)]
    _rust.sweep_block(_rust.require(), *a, n_threads=2)
    _rust.sweep_block(_rust.require(), *full)
    _vb._sweep_block(*b)
    for i in (0, 1, 9):  # U, beta, D
        np.testing.assert_allclose(a[i], b[i], rtol=0, atol=1e-12)
        np.testing.assert_array_equal(a[i][:, ~skip], full[i][:, ~skip])
    for i, old in zip((0, 1), before):
        np.testing.assert_array_equal(a[i][:, skip], old[:, skip])
    assert np.all(a[9][:, skip] == 0)


@needs_rust
@pytest.mark.parametrize("which", [0, 9], ids=["U", "D"])
@pytest.mark.parametrize("offset, stride", [(0, 57), (0, 63), (1, 56)])
def test_rust_checks_byte_strides_and_alignment(which, offset, stride):
    """rust-numpy rounds strides down to whole elements: at 57 bytes the
    second column was read and written one byte off."""
    a, b = list(_sweep_inputs(ENET, 2)), _sweep_inputs(ENET, 2)
    raw = np.ndarray((7, 2), np.float64, bytearray(offset + stride + 56), offset, (8, stride))
    raw[:] = a[which]
    a[which] = raw
    with pytest.raises(ValueError, match="aligned"):
        _rust.require().sweep_block(*a, 1)
    _rust.sweep_block(_rust.require(), *a)  # copies them
    _vb._sweep_block(*b)
    for i in (0, 1, 9):
        np.testing.assert_allclose(a[i], b[i], rtol=0, atol=1e-12)


@needs_rust
def test_rust_lane_math_over_the_whole_range():
    native = _rust.require()
    x = np.concatenate([10.0 ** np.arange(-300, 309), [1e306, np.finfo(float).max]])
    np.testing.assert_allclose(native.math_batch("ln1p", x), np.log1p(x), rtol=1e-15)
    y = np.concatenate([np.linspace(0, 40, 4001), 10.0 ** np.arange(2, 300)])
    np.testing.assert_allclose(native.math_batch("mills", y), np.sqrt(np.pi / 2) * erfcx(y / np.sqrt(2)), rtol=1e-14)
    assert np.array_equal(native.math_batch("mills", np.array([np.inf, np.nan])), [0, np.nan], equal_nan=True)


@needs_rust
def test_rust_fits_keep_numba_workers_spinning(monkeypatch):
    """Each sub-block's parallel decode wakes them otherwise, which made a
    four-thread fit 1.2 to 1.6 times slower on Apple silicon."""
    pytest.importorskip("numba")
    entered = []
    monkeypatch.setattr(_vb, "_spinning_workers", lambda: nullcontext(entered.append(1)))
    rng = np.random.default_rng(8)
    G = np.asfortranarray(rng.integers(0, 3, (60, 30), dtype=np.int8))
    engine = _vb.VBEngine(LocoGenotypes(Genotypes(G), np.arange(30) % 2, None), n_threads=2, rust=True)
    engine.fit(rng.standard_normal((60, 2)), np.array([-1, -1]), np.array([0, 1]), ENET,
               np.tile([0.5, 9.0, 0.01], (2, 1)), np.ones(2), snp_scale=np.ones(30), max_iter=3, tol=1e-9)
    assert entered == [1]


THREAD_POOLS = """
import os, subprocess, sys, time
import mixmogam_rust as native
import numpy as np

def threads():
    if sys.platform == "linux":
        return len(os.listdir("/proc/self/task"))
    return len(subprocess.check_output(["ps", "-M", "-p", str(os.getpid())]).splitlines()) - 1

start = threads()
data, lut = np.zeros((40, 500), np.uint8), np.ones((40, 4), np.float32)
for method in ("dense", "class"):
    native.packed_forward(data, 2000, lut, np.ones((2000, 2), np.float32), method, 1)
    native.packed_backward(data, 2000, lut, np.ones((40, 2), np.float32), method, 1)
serial = threads() - start
P = 6 * 16  # tasks of 16 columns
for workers in range(1, 7):
    native.sweep_block(np.ones((1, P), order="F"), np.zeros((1, P)), np.ones((1, 1)), np.zeros(P, np.int64),
                       np.zeros(P, bool), 0, np.tile([0.5, 1.0, 0.1], (P, 1)), np.ones(1), np.ones(P),
                       np.zeros((1, P), order="F"), workers)
deadline = time.monotonic() + 10  # a dropped pool's threads end on their own
while threads() - start > 5 + 6 and time.monotonic() < deadline:
    time.sleep(0.01)
print(serial, threads() - start)
"""


@needs_rust
@pytest.mark.skipif(sys.platform == "win32", reason="counts threads with ps or /proc")
def test_rust_keeps_the_threads_of_two_pools_at_most():
    """And starts none for one worker. Requests for 1 to 6 once left 21."""
    ran = _python(THREAD_POOLS)
    assert (ran.returncode, ran.stdout) == (0, "0 11\n"), ran.stderr


@pytest.mark.parametrize("rust", [False, pytest.param(True, marks=needs_rust)], ids=["python", "rust"])
@pytest.mark.parametrize("row", ["1,2,0,1", "1,2,0,1,2,0", "1,2,0,1,2,", "1 2 0 1", "1 2 0 1 2 0"])
def test_regmap_rows_must_be_as_wide_as_the_header(tmp_path, rust, row):
    """Also beyond the requested columns."""
    path = tmp_path / "calls.txt"
    rows = "Chromosome,Position,a,b,c\n1,1,0,1,2\n"
    path.write_text((rows if "," in row else rows.replace(",", " ")) + row + "\n")
    with pytest.raises(ValueError, match=r"row 3 has \d \w+, expected 5"):
        read_regmap([path], sample_ids=["a"], rust=rust)


@needs_rust
@pytest.mark.parametrize("comma", [True, False])
@pytest.mark.parametrize("stride", [1, 2])
def test_rust_regmap_reads_utf8_only(tmp_path, comma, stride):
    """As Python's text reader: also in cells not requested and rows skipped."""
    path = tmp_path / "calls.txt"
    text = b"Chromosome Position a b\n1 1 0 1\n1 2 0 \xff\n1 3 0 1\n"
    path.write_bytes(text.replace(b" ", b",") if comma else text)
    with pytest.raises(UnicodeDecodeError):
        _rust.require().read_regmap_numeric(str(path), comma, [0], stride, None)


def test_missing_backend_names_the_supported_cpus(monkeypatch):
    monkeypatch.setitem(sys.modules, "mixmogam_rust", None)
    with pytest.raises(ImportError, match="x86-64 CPU with AVX2 and FMA, or an ARM64 one"):
        _rust.require()


def test_native_scripts_and_guide_name_no_personal_path():
    files = [*(ROOT / "native" / "explore").glob("*.py"), *(ROOT / "native").glob("README.md")]
    if not files:
        pytest.skip("native/ is not part of this copy")
    for path in files:
        assert not re.search(r"\b[A-Z]:\\|/Users/|/home/", path.read_text(encoding="utf-8")), path
