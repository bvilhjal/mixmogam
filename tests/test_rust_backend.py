"""The optional Rust backend (rust=True, --rust): agreement and invariants."""

import sys
import types

import numpy as np
import pytest

from mixmogam import _rust, _vb, gwas
from mixmogam._loco import LocoGenotypes
from mixmogam.genotypes import MISSING, Genotypes
from mixmogam.io.regmap import read_regmap
from mixmogam.simulate import simulate_genotypes, simulate_traits

needs_rust = pytest.mark.skipif(not _rust.available(),
                                reason="needs the mixmogam_rust extension on an AVX2/FMA CPU")


def _block(prior_type, p=37, b=19, seed=737, gram_dtype=np.float64):
    """Sweep inputs with skipped columns, nonpositive Gram diagonals, zero
    SNP scales and more columns than one 16-lane chunk."""
    rng = np.random.default_rng(seed)
    Z = rng.standard_normal((3, b, 31))
    grams = (Z @ Z.transpose(0, 2, 1)).astype(gram_dtype)
    grams[:, 5, :] = 0
    grams[:, :, 5] = 0
    gidx = rng.integers(0, 3, p)
    skip = rng.random(p) < 0.2
    prior = np.column_stack([np.linspace(0, 1, p),
                             np.full(p, 0.04 if prior_type == _vb.PRIOR_MIXTURE else 7.0),
                             np.linspace(0, 0.015, p)])
    if prior_type == _vb.PRIOR_ENET:
        prior[3, 1] = np.inf  # a disabled Laplace component
    scale = np.linspace(0, 1.5, b)
    scale[11] = 0
    s2e = np.linspace(0.4, 1.2, p)
    U = rng.standard_normal((b, p)) * 3
    beta = rng.standard_normal((b, p)) * 0.01
    # Gram matrices are stored as packed upper triangles (row a: columns a..b-1)
    packed = np.empty((grams.shape[0], b * (b + 1) // 2), dtype=gram_dtype)
    for s_ in range(grams.shape[0]):
        _vb._pack_upper(grams[s_], packed[s_])
    return U, beta, packed, gidx, skip, prior, scale, s2e


def _workspace(source, layout, extra=5):
    buffer = np.empty((source.shape[0] + (extra if layout == "partial_F" else 0), source.shape[1]),
                      order="C" if layout == "C" else "F")
    view = buffer[: source.shape[0]]
    view[:] = source
    return view


def _run(native, inputs, prior_type, layout="F", n_threads=1):
    U, beta, grams, gidx, skip, prior, scale, s2e = (np.array(a, copy=True) for a in inputs)
    U = _workspace(U, layout)
    D = _workspace(np.full(U.shape, np.nan), layout)
    if native is None:
        _vb._sweep_block(U, beta, grams, gidx, skip, prior_type, prior, scale, s2e, D)
    else:
        _rust.sweep_block(native, U, beta, grams, gidx, skip, prior_type, prior, scale, s2e, D, n_threads)
    return np.array(U), beta, np.array(D)


@needs_rust
@pytest.mark.parametrize("gram_dtype", [np.float32, np.float64])
@pytest.mark.parametrize("layout", ["C", "F", "partial_F"])
@pytest.mark.parametrize("prior_type", [_vb.PRIOR_MIXTURE, _vb.PRIOR_ENET])
def test_sweep_matches_default_to_rounding(prior_type, layout, gram_dtype):
    native = _rust.require()
    inputs = _block(prior_type, gram_dtype=gram_dtype)
    U, beta, D = _run(native, inputs, prior_type, layout)
    U0, beta0, D0 = _run(None, inputs, prior_type, layout)
    for got, want in ((U, U0), (beta, beta0), (D, D0)):
        np.testing.assert_allclose(got, want, rtol=1e-10, atol=1e-12)
    skip = inputs[4]
    assert np.all(D[:, skip] == 0) and np.array_equal(beta[:, skip], inputs[1][:, skip])
    assert np.all(beta[[0, 11]][:, ~skip] == 0)  # zero scale: a point mass at zero
    assert np.array_equal(beta[5], inputs[1][5]) and np.all(D[5] == 0)  # zero Gram diagonal


@needs_rust
@pytest.mark.parametrize("prior_type", [_vb.PRIOR_MIXTURE, _vb.PRIOR_ENET])
def test_sweep_is_identical_at_every_thread_count_and_chunking(prior_type):
    native = _rust.require()
    inputs = _block(prior_type, p=53)
    one = _run(native, inputs, prior_type, n_threads=1)
    for threads in (2, 3, 8):
        for got, want in zip(_run(native, inputs, prior_type, n_threads=threads), one):
            np.testing.assert_array_equal(got, want)
    # Columns 5..40 swept alone sit in different lanes and chunks.
    cols = np.arange(5, 41)
    U, beta, grams, gidx, skip, prior, scale, s2e = inputs
    part = _run(native, (U[:, cols], beta[:, cols], grams, gidx[cols], skip[cols], prior[cols],
                         scale, s2e[cols]), prior_type)
    for got, want in zip(part, one):
        np.testing.assert_array_equal(got, want[:, cols])


@needs_rust
@pytest.mark.parametrize("prior_type", [_vb.PRIOR_MIXTURE, _vb.PRIOR_ENET])
def test_posterior_means_match_the_scalar_functions(prior_type):
    native = _rust.require()
    rng = np.random.default_rng(5)
    n = 20_000
    u = rng.normal(0, 1, n) * np.exp(rng.uniform(-3, 6, n))
    gjj = np.exp(rng.uniform(0, np.log(1e5), n))
    s2e = np.exp(rng.uniform(-3, 1, n))
    prior = np.column_stack([rng.uniform(0, 1, n), np.exp(rng.uniform(-4, 6, n)),
                             np.exp(rng.uniform(-12, 0, n))])
    prior[::17, 0], prior[::19, 0] = 0.0, 1.0
    prior[::31, 2] = 0.0
    if prior_type == _vb.PRIOR_ENET:
        prior[::23, 1], prior[::29, 1] = np.inf, 0.0
    else:
        prior[::23, 1] = 0.0
    scalar = _vb._pm_enet if prior_type == _vb.PRIOR_ENET else _vb._pm_mixture
    want = np.array([scalar(u[i], gjj[i], s2e[i], *prior[i]) for i in range(n)])
    got = native.posterior_batch(prior_type, u, gjj, s2e, np.ascontiguousarray(prior))
    # Posterior means can be small differences of terms of size
    # (|u| + lam s2e) / gjj; the error is measured against those terms.
    lam = np.where(np.isfinite(prior[:, 1]), prior[:, 1], 0.0) if prior_type == _vb.PRIOR_ENET else 0.0
    terms = (np.abs(u) + lam * s2e) / gjj
    assert np.all(np.abs(got - want) <= 1e-12 * terms + 1e-12 * np.abs(want))


@pytest.mark.parametrize("backend", ["scalar", pytest.param("rust", marks=needs_rust)])
@pytest.mark.parametrize("offset", [-1, 0, 1])
def test_weak_laplace_update_at_tail_cutoff(backend, offset):
    from math import exp, expm1
    from scipy.integrate import quad

    u = 2.0**-20
    rate = 20.0 + offset * u

    # Integrate the two halves of the Laplace posterior together to retain
    # the small positive mean even when their individual moments nearly cancel.
    def density(b):
        return exp((u - rate) * b - 0.5 * b * b)

    moment = quad(lambda b: b * density(b) * -expm1(-2 * u * b), 0, np.inf, epsabs=1e-20)[0]
    mass = quad(lambda b: density(b) * (1 + exp(-2 * u * b)), 0, np.inf)[0]
    scores = np.array([u, -u])
    if backend == "rust":
        got = _rust.require().posterior_batch(
            _vb.PRIOR_ENET, scores, np.ones(2), np.ones(2), np.tile([1.0, rate, 0.0], (2, 1)))
    else:
        got = [_vb._pm_enet(score, 1.0, 1.0, 1.0, rate, 0.0) for score in scores]
    np.testing.assert_allclose(got, [moment / mass, -moment / mass], rtol=0, atol=1e-12)


@needs_rust
def test_lane_math_is_accurate():
    from scipy.special import erfc

    native = _rust.require()
    rng = np.random.default_rng(9)
    x = rng.uniform(-700, 700, 100_000)
    ulp = np.abs(native.math_batch("exp", x) - np.exp(x)) / np.spacing(np.exp(x))
    assert ulp.max() <= 1
    x = np.exp(rng.uniform(-700, 700, 100_000))
    assert (np.abs(native.math_batch("ln", x) - np.log(x)) / np.spacing(np.abs(np.log(x)))).max() <= 1
    x = rng.uniform(-6, 26, 100_000)
    assert np.max(np.abs(native.math_batch("erfc", x) / erfc(x) - 1)) < 2e-13
    specials = native.math_batch("ln", np.array([0.0, -1.0, np.inf]))
    assert specials[0] == -np.inf and np.isnan(specials[1]) and specials[2] == np.inf


@pytest.fixture(scope="module")
def panel():
    rng = np.random.default_rng(741)
    n, m = 81, 397
    labels = np.arange(n) % 3
    freq = np.clip(rng.uniform(0.1, 0.5, m) + rng.normal(0, 0.06, (3, m)), 0.02, 0.98)
    G = rng.binomial(2, freq[labels]).astype(np.int8)
    Z = (G - G.mean(0)) / np.maximum(G.std(0), 1e-8)
    Y = np.empty((n, 4))
    for c in range(4):
        g = Z[:, rng.choice(m, 20, replace=False)] @ rng.standard_normal(20)
        Y[:, c] = 0.3 ** 0.5 * g / g.std() + 0.7 ** 0.5 * rng.standard_normal(n)
    Q = np.linalg.qr(np.column_stack([np.ones(n), labels == 1, labels == 2]))[0]
    Y -= Q @ (Q.T @ Y)
    G[::7, ::13] = -1
    groups = np.arange(m) % 3
    return Genotypes(G, chromosome=groups), groups, Q, np.arange(n) % 3, Y


def _fit(panel, prior_type, dtype, covariates=True, **engine):
    gt, groups, Q, folds, Y = panel
    lg = LocoGenotypes(gt, groups, Q if covariates else None, block=173, dtype=dtype)
    eng = _vb.VBEngine(lg, folds=folds, **engine)
    p = Y.shape[1]
    prior = np.tile([0.3, 0.003 if prior_type == _vb.PRIOR_MIXTURE else 25.0, 0.0003], (p, 1))
    prior[:, 0] = np.linspace(0.1, 0.9, p)
    return eng.fit(Y, np.array([2, 0, -1, 2]), np.array([-1, 1, 2, 0]), prior_type, prior,
                   np.linspace(0.7, 1.0, p), snp_scale=np.linspace(0, 1.3, lg.m),
                   max_iter=40, tol=1e-9)


@needs_rust
@pytest.mark.parametrize("covariates", [True, False])
@pytest.mark.parametrize("cache_bytes", [0, 10**9])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("prior_type", [_vb.PRIOR_MIXTURE, _vb.PRIOR_ENET])
def test_engine_fits_agree_and_rust_is_thread_invariant(panel, prior_type, dtype, cache_bytes, covariates):
    opts = {"covariates": covariates, "gram_cache_bytes": cache_bytes}
    default = _fit(panel, prior_type, dtype, **opts)
    rust = _fit(panel, prior_type, dtype, rust=True, **opts)
    assert rust["iterations"] == default["iterations"]
    for key in ("beta", "resid", "prediction"):
        scale = np.abs(default[key]).max()
        # float32 rows agree to float32 rounding, which depends on the runner's
        # vector width: CI has seen 1.6e-8 of the scale.
        atol = (1e-9 if dtype == np.float64 else 1e-6) * scale
        np.testing.assert_allclose(rust[key], default[key], rtol=0, atol=atol)
    numba = pytest.importorskip("numba")
    if numba.config.NUMBA_NUM_THREADS >= 3:
        threaded = _fit(panel, prior_type, dtype, rust=True, n_threads=3, **opts)
        for key in ("beta", "resid", "prediction", "rel_change"):
            np.testing.assert_array_equal(threaded[key], rust[key])


@needs_rust
def test_engine_rust_with_the_threaded_gemm_workspace(panel, monkeypatch):
    pytest.importorskip("threadpoolctl")
    numba = pytest.importorskip("numba")
    if numba.config.NUMBA_NUM_THREADS < 4:
        pytest.skip("requires NUMBA_NUM_THREADS >= 4 before Python starts")
    default = _fit(panel, _vb.PRIOR_ENET, np.float32)
    monkeypatch.setattr(_vb, "_GEMM_MIN_SAMPLES", 1)  # large-n products on small data
    rust = _fit(panel, _vb.PRIOR_ENET, np.float32, rust=True, n_threads=4)
    assert rust["iterations"] == default["iterations"]
    for key in ("beta", "resid", "prediction"):
        np.testing.assert_allclose(rust[key], default[key], rtol=0, atol=1e-6 * np.abs(default[key]).max())


@pytest.fixture(scope="module")
def small_gwas():
    G = simulate_genotypes(240, 600, n_pop=2, pop_fst=0.1, seed=3)
    y = simulate_traits(G, h2=0.4, n_causal=8, seed=4)["y"]
    gt = Genotypes(G.T, chromosome=np.repeat([1, 2, 3], 200), position=np.tile(np.arange(200) * 1000 + 1, 3))
    return y, gt


@needs_rust
@pytest.mark.parametrize("method", ["hratt", "bolt"])
def test_gwas_rust_agrees_with_default(small_gwas, method):
    y, gt = small_gwas
    default = gwas(y, gt, method=method)
    rust = gwas(y, gt, method=method, rust=True)
    assert rust.extra["sweep_backend"] == "rust"
    assert default.extra["sweep_backend"] in ("numba", "numpy")
    assert np.max(np.abs(np.log10(rust.p) - np.log10(default.p))) < 1e-6
    np.testing.assert_allclose(rust.beta, default.beta, rtol=0, atol=1e-7 * np.abs(default.beta).max())


def test_rust_is_refused_where_there_is_no_sweep(small_gwas):
    y, gt = small_gwas
    for method in ("exact", "bolt-inf", "auto"):
        with pytest.raises(ValueError, match="variational sweeps"):
            gwas(y, gt, method=method, rust=True)
    with pytest.raises(TypeError, match="rust must be True or False"):
        gwas(y, gt, method="hratt", rust="yes")


def test_missing_backend_is_actionable(monkeypatch):
    monkeypatch.setitem(sys.modules, "mixmogam_rust", None)
    with pytest.raises(ImportError, match=r"pip install \./native"):
        _rust.require()
    assert not _rust.available()
    stale = types.SimpleNamespace(API_VERSION=0, cpu_supported=lambda: True)
    monkeypatch.setitem(sys.modules, "mixmogam_rust", stale)
    with pytest.raises(ImportError, match="rebuild"):
        _rust.require()
    old = types.SimpleNamespace(API_VERSION=_rust.API_VERSION, cpu_supported=lambda: False)
    monkeypatch.setitem(sys.modules, "mixmogam_rust", old)
    with pytest.raises(ImportError, match="AVX2"):
        _rust.require()


def _regmap_files(tmp_path):
    rng = np.random.default_rng(11)
    files, calls = [], []
    for chrom, (rows, padded) in enumerate(((23, True), (17, False)), start=1):
        G = rng.integers(-1, 3, (rows, 6))
        path = tmp_path / f"chr{chrom}.csv"
        sep = ", " if padded else ","
        with open(path, "w") as fh:
            fh.write(sep.join(["Chromosome", "Positions", *"abcdef"]) + "\n")
            for i, row in enumerate(G):
                cells = ["NA" if v == MISSING else (f"{v}.0" if i % 5 == 0 else str(v)) for v in row]
                fh.write(sep.join([str(chrom), str(100 * i + 1), *cells]) + "\n")
        files.append(str(path))
        calls.append(G)
    return files, calls


@needs_rust
@pytest.mark.parametrize("options", [{}, {"stride": 3}, {"max_variants": 30}, {"stride": 2, "max_variants": 9},
                                     {"sample_ids": ["e", "b", "a"]}])
def test_regmap_rust_reader_is_identical(tmp_path, options):
    files, _ = _regmap_files(tmp_path)
    want = read_regmap(files, data_format="float", **options)
    got = read_regmap(files, data_format="float", rust=True, **options)
    np.testing.assert_array_equal(got.G, want.G)
    assert got.G.dtype == np.int8
    np.testing.assert_array_equal(got.chromosome, want.chromosome)
    np.testing.assert_array_equal(got.position, want.position)
    assert list(got.sample_ids) == list(want.sample_ids)
    assert list(got.variant_ids) == list(want.variant_ids)


@needs_rust
def test_regmap_rust_reader_whitespace_and_refusals(tmp_path):
    path = tmp_path / "ws.txt"
    path.write_text("Chromosome Positions a b\n1 10 0 2\n1 20 NA 1\n")
    np.testing.assert_array_equal(read_regmap([str(path)], rust=True).G, read_regmap([str(path)]).G)
    for cell in ("0.5", "3", "-2", "inf"):
        bad = tmp_path / f"bad{cell}.csv"
        bad.write_text(f"Chromosome,Position,a,b\n1,1,0,1\n1,2,{cell},1\n")
        with pytest.raises(ValueError, match="hard calls"):
            read_regmap([str(bad)], data_format="float", rust=True)
    short = tmp_path / "short.csv"
    short.write_text("Chromosome,Position,a,b\n1,1,0\n")
    with pytest.raises(ValueError, match="cells"):
        read_regmap([str(short)], rust=True)
    with pytest.raises(ValueError, match="nucleotides"):
        read_regmap([str(path)], data_format="nucleotides", reference="a", rust=True)
