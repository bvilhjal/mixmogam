"""Fixes of the 2026-12-27 review in the exact LMM, its auxiliary scans and
their linear algebra (M2, M5, M13, m1, m29, m32, n2)."""

import numpy as np
import pytest
from scipy import linalg, stats

import mixmogam._chol as chol
from mixmogam import LMM, gwas
from mixmogam._cg import batched_pcg
from mixmogam._chol import BandREML, CholeskyREML
from mixmogam._loco import LocoGenotypes, loco_groups
from mixmogam.genotypes import Genotypes
from mixmogam.kinship import ibs_kinship, realized_relationship
from mixmogam.ldscore import ld_scores
from mixmogam.pca import principal_components
from mixmogam.scan import fit_two_kinships, scan_genotypic


# M2: REML search on one reduction to a band


def _kernel(kind, n, rng):
    if kind == "full rank":
        Z = rng.normal(size=(n, 2 * n))
    elif kind == "low rank":
        Z = rng.normal(size=(n, 12))
    elif kind == "strong structure":
        Z = rng.normal(size=(n, 2 * n)) + 6 * rng.integers(0, 2, n)[:, None]
    else:  # twins: every sample twice
        Z = np.repeat(rng.normal(size=((n + 1) // 2, 2 * n)), 2, axis=0)[:n]
    return Z @ Z.T / Z.shape[1]


@pytest.mark.parametrize("n,order", [(2, "C"), (66, "F"), (129, "C"), (230, "F")])
def test_band_reduction_is_an_orthogonal_similarity(n, order):
    rng = np.random.default_rng(n)
    K = np.array(_kernel("full rank", n, rng), order=order)
    before, b = K.copy(), min(64, n - 1)
    ab, rot = BandREML(K, rng.normal(size=n))._band
    np.testing.assert_array_equal(K, before)
    assert ab.shape == (b + 1, n)
    B = sum(np.diag(ab[i, :n - i], -i) for i in range(b + 1))
    B += np.tril(B, -1).T
    np.testing.assert_allclose(np.linalg.eigvalsh(B), np.linalg.eigvalsh(K), atol=1e-12 * np.trace(K))
    np.testing.assert_allclose(np.linalg.norm(rot[:, 0]), 1.0, rtol=1e-13)  # Q is one column


@pytest.mark.parametrize("method", ["reml", "ml"])
@pytest.mark.parametrize("kind", ["full rank", "low rank", "strong structure", "twins"])
@pytest.mark.parametrize("n", [45, 200])
def test_band_search_matches_cholesky(kind, method, n):
    rng = np.random.default_rng([n, len(kind)])
    K = _kernel(kind, n, rng)
    X = rng.normal(size=(n, 3))
    y = linalg.sqrtm(K + 1e-9 * np.eye(n)).real @ rng.normal(size=n) + X[:, 0] + .7 * rng.normal(size=n)
    dense, band = CholeskyREML(K, y, X, method), BandREML(K, y, X, method)
    for x in np.linspace(-10, 10, 9):
        assert band.loglik(x) == pytest.approx(dense.loglik(x), abs=1e-8)
    ref, fit = dense.fit(), band.fit()
    assert fit["ll"] == pytest.approx(ref["ll"], abs=1e-9)
    assert fit["pseudo_heritability"] == pytest.approx(ref["pseudo_heritability"], abs=1e-6)
    L = np.tril(band.factor())
    np.testing.assert_allclose(L @ L.T, K + fit["delta"] * np.eye(n), atol=1e-12 * np.abs(K).max() * n)


@pytest.mark.parametrize("failing", ["dgeqrf", "dpbtrf", "dtbtrs"])
def test_band_failure_falls_back_to_dense(monkeypatch, failing):
    rng = np.random.default_rng(8)
    K, y = _kernel("full rank", 80, rng), rng.normal(size=80)
    original = getattr(chol, failing)
    monkeypatch.setattr(chol, failing, lambda *a, **k: (*original(*a, **k)[:-1], 1))
    assert BandREML(K, y).fit() == CholeskyREML(K, y).fit()


def test_exact_gwas_on_the_band_search_matches_cholesky():
    rng = np.random.default_rng(1941)
    G = rng.binomial(2, rng.uniform(.05, .45, 600), (150, 600)).astype(np.int8)
    y = G[:, :20] @ rng.normal(0, .35, 20) + rng.normal(size=150)
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], 200))
    ref = gwas(y, gt, method="exact", dtype=np.float64)
    got = gwas(y, gt, method="exact", dtype=np.float64, variance_solver="band")
    assert got.extra["variance_solver"] == "band"
    np.testing.assert_allclose(got.extra["delta"], ref.extra["delta"], rtol=1e-6)
    np.testing.assert_allclose(np.log10(got.p), np.log10(ref.p), atol=1e-7)


# M5 and M13: scan_genotypic


def _genotypic_oracle(model, g):
    """GLS F test of the genotype indicators by two least-squares fits."""
    ok = g >= 0
    levels = np.unique(g[ok])[1:]
    D = np.column_stack([np.where(ok, g == v, np.mean(g[ok] == v)) for v in levels])
    V = (0 if model.K is None else model.K) + np.eye(model.n) * (
        1.0 if model.K is None else model.fit_result.delta)
    L = np.linalg.cholesky(V)

    def rss(design):
        W, yw = linalg.solve_triangular(L, design, lower=True), linalg.solve_triangular(L, model.y, lower=True)
        e = yw - W @ np.linalg.lstsq(W, yw, rcond=None)[0]
        return e @ e

    df1, df2 = levels.size, model.n - model.q - levels.size
    full = rss(np.column_stack([model.X, D]))
    f = (rss(model.X) - full) / df1 / (full / df2)
    return f, stats.f.sf(f, df1, df2), df1


@pytest.mark.parametrize("kinship", [False, True])
def test_genotypic_scan_matches_direct_gls(kinship):
    rng = np.random.default_rng(51)
    n, m = 90, 40
    G = rng.binomial(2, .4, (n, m)).astype(np.int8)
    G[:, 10:20] = np.minimum(G[:, 10:20], 1)       # levels 0 and 1
    G[:, 20:25] = 2 * np.minimum(G[:, 20:25], 1)   # levels 0 and 2
    G[:, 25:30] = np.maximum(G[:, 25:30], 1)       # levels 1 and 2
    G[rng.random((n, m)) < .04] = -1
    G[:, 30], G[:, 31] = 1, -1                     # monomorphic; never called
    K = realized_relationship(rng.binomial(2, .3, (n, 300)).astype(np.int8)) if kinship else None
    model = LMM(rng.normal(size=n) + G[:, 0], X=rng.normal(size=(n, 2)), K=K)
    model.fit()
    got = scan_genotypic(model, Genotypes(G), block=7, dtype=np.float64)
    for j in range(m):
        if j in (30, 31):
            assert np.isnan(got["ps"][j]) and np.isnan(got["f_stats"][j]) and got["df1"][j] == 0
            continue
        f, p, df1 = _genotypic_oracle(model, G[:, j])
        assert got["df1"][j] == df1
        assert got["f_stats"][j] == pytest.approx(f, rel=1e-9)
        assert got["ps"][j] == pytest.approx(p, rel=1e-9)


@pytest.mark.parametrize("kinship", [False, True])
def test_genotypic_scan_survives_perfect_fits(kinship):
    """Dominant traits fully determined by the SNP: 19 of 32 raised before."""
    exact = 0
    for seed in range(32):
        rng = np.random.default_rng(seed)
        G = rng.binomial(2, .4, (60, 5)).astype(np.int8)
        K = realized_relationship(rng.binomial(2, .3, (60, 200)).astype(np.int8)) if kinship else None
        model = LMM((G[:, 2] > 0).astype(float), K=K)
        model.fit()
        got = scan_genotypic(model, Genotypes(G), dtype=np.float64)
        assert got["ps"][2] < 1e-300 and got["df1"][2] == 2
        assert np.all(got["ps"][[0, 1, 3, 4]] > 1e-12)
        exact += bool(np.isinf(got["f_stats"][2]) and got["ps"][2] == 0.0)
    assert exact  # a residual clamped to zero gives F = inf and p = 0


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_genotypic_contrasts_collinear_after_projection_are_untestable(dtype):
    """Conditioning on a SNP's dosage leaves its two contrasts collinear."""
    rng = np.random.default_rng(272)
    for _ in range(20):
        G = rng.binomial(2, .4, (100, 3)).astype(np.int8)
        model = LMM(rng.normal(size=100), X=G[:, 1])
        got = scan_genotypic(model, Genotypes(G), dtype=dtype)
        assert np.isnan(got["ps"][1]) and list(got["df1"]) == [2, 0, 2]


def test_genotypic_scan_of_no_variants_is_empty():
    model = LMM(np.random.default_rng(0).normal(size=20))
    got = scan_genotypic(model, Genotypes(np.empty((20, 0), dtype=np.int8)))
    assert [got[k].shape for k in ("ps", "f_stats", "df1")] == [(0,)] * 3


# M5: fit_two_kinships


@pytest.mark.parametrize("method", ["reml", "ml"])
def test_two_kinship_profile_fits_each_weight_once(monkeypatch, method):
    rng = np.random.default_rng(12)
    n = 70
    A, B = rng.normal(size=(n, 40)), rng.normal(size=(n, 40))
    K1, K2 = A @ A.T / 40, B @ B.T / 40
    y = A[:, :9].sum(axis=1) * .4 + B[:, :9].sum(axis=1) * .2 + rng.normal(size=n)
    seen, eigens = [], []

    class Counted(BandREML):
        def __init__(self, K, *args):
            seen.append(K.copy())
            super().__init__(K, *args)

    eigen = LMM.eigen
    monkeypatch.setattr(chol, "BandREML", Counted)
    monkeypatch.setattr(LMM, "eigen", lambda self: eigens.append(self) or eigen(self))
    got = fit_two_kinships(y, K1, K2, method=method)
    assert len(seen) < 63 and len({id(model) for model in eigens}) == 1
    assert min(np.abs(a - b).max() for i, a in enumerate(seen) for b in seen[:i]) > 1e-9
    # The profile's optimum is the best eigendecomposition fit over the same kernels.
    X = np.ones((n, 1))
    lls = [LMM(y, X=X, K=K, add_intercept=False).fit(method=method).ll for K in seen]
    assert got["ll"] == pytest.approx(max(lls), abs=1e-9)
    np.testing.assert_allclose(got["fit"].model.K, seen[int(np.argmax(lls))], atol=1e-14)


# M5: exact PCs


@pytest.mark.parametrize("n,m", [(60, 200), (200, 60)])
def test_exact_pcs_match_the_svd_of_wide_and_tall_panels(n, m):
    rng = np.random.default_rng(n)
    labels = rng.integers(0, 3, n)
    G = rng.binomial(2, .2 + .15 * labels[:, None] * rng.random(m)).astype(np.int8)
    pcs, info = principal_components(G, k=5, min_maf=0.01, n_markers=None, return_info=True)
    Z = G[:, info["variants"]].astype(float)
    Z = (Z - Z.mean(axis=0)) / Z.std(axis=0)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    U = U[:, :5] * np.sign(np.sum(U[:, :5] * pcs, axis=0))
    np.testing.assert_allclose(pcs, U, atol=1e-12)
    np.testing.assert_allclose(info["singular_values"], s[:5], rtol=1e-13)
    np.testing.assert_allclose(info["explained_variance_ratio"], s[:5]**2 / (s @ s), rtol=1e-13)


def test_exact_pcs_beyond_the_rank_stay_orthonormal():
    """Null components have no left vector Z v / s; the SVD completes the basis."""
    rng = np.random.default_rng(5)
    base = rng.binomial(2, .4, (50, 4)).astype(np.int8)
    for G in (np.repeat(base, 3, axis=1), base[:10]):  # rank 4 of 12; k = n, centred
        k = min(G.shape)
        pcs = principal_components(G, k=k, min_maf=0.0, n_markers=None)
        np.testing.assert_allclose(pcs.T @ pcs, np.eye(k), atol=1e-12)


# n2: IBS counts, likelihood grid, LD score block


def test_ibs_counts_are_exact_integers():
    rng = np.random.default_rng(6)
    G = rng.integers(-1, 3, (40, 9000)).astype(np.int8)
    same = sum((G == a).astype(np.int64) @ (G == a).astype(np.int64).T for a in (0, 1, 2))
    both = (G >= 0).astype(np.int64) @ (G >= 0).astype(np.int64).T
    for block in (370, 8192, 2**24):
        np.testing.assert_array_equal(ibs_kinship(G, block=block, scale=False), same / both)


@pytest.mark.parametrize("method", ["reml", "ml"])
def test_exact_grid_matches_one_delta_at_a_time_and_the_dense_likelihood(method):
    rng = np.random.default_rng(7)
    n = 60
    K, X, y = _kernel("full rank", n, rng), rng.normal(size=(n, 3)), rng.normal(size=n)
    model = LMM(y, X=X, K=K)
    deltas = np.exp(np.linspace(-10, 10, 101))
    evaluators = model._exact_pack(method)
    for at in evaluators:
        np.testing.assert_allclose(at(deltas), [at(d) for d in deltas], rtol=1e-12, atol=1e-11)
    dense = CholeskyREML(K, y, X, method)
    np.testing.assert_allclose(evaluators[0](deltas), [dense.loglik(x) for x in np.log(deltas)], atol=1e-9)
    # A grid longer than one evaluation chunk finds the same optimum.
    coarse, fine = model.fit(method=method), model.fit(method=method, ngrids=300)
    assert fine.ll == pytest.approx(coarse.ll, abs=1e-9) and type(fine.vg) is float


def test_default_ld_score_block_matches_brute_force():
    rng = np.random.default_rng(9)
    n, m = 120, 700
    G = rng.binomial(2, .3, (n, m)).astype(np.int8)
    G[:, 1::2] = np.where(rng.random((n, m // 2)) < .7, G[:, ::2], G[:, 1::2])
    chrom, pos = np.repeat([1, 2], m // 2), np.arange(m) * 40_000
    gt = Genotypes(G, chromosome=chrom, position=pos)
    lg = LocoGenotypes(gt, loco_groups(chrom)[0], np.ones((n, 1)) / np.sqrt(n))
    r2 = np.corrcoef(G.T.astype(float))**2
    near = (np.abs(pos[:, None] - pos) <= 1_000_000) & (chrom[:, None] == chrom)
    expected = np.where(near, r2 - (1 - r2) / (n - 2), 0.0).sum(axis=1)
    np.testing.assert_allclose(ld_scores(lg), expected, atol=1.1e-5)


# m1 and m32


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_cg_does_not_report_a_nonfinite_system_as_converged(bad):
    B = np.ones((6, 2))
    B[0, 1] = bad
    with np.errstate(invalid="ignore"):
        X, info = batched_pcg(lambda P, cols: 2 * P, B)
    assert info["converged"] is False
    np.testing.assert_allclose(X[:, 0], .5)
    assert batched_pcg(lambda P, cols: 2 * P, np.zeros((6, 2)))[1]["converged"] is True


@pytest.mark.parametrize("kinship", [False, True])
def test_predict_takes_the_covariates_the_model_was_given(kinship):
    rng = np.random.default_rng(10)
    n = 50
    cov, y = rng.normal(size=(n, 2)), rng.normal(size=n)
    K = _kernel("full rank", n, rng) if kinship else None
    fit = LMM(y, X=cov, K=K).fit()
    np.testing.assert_allclose(fit.predict(cov), fit.predict(), rtol=1e-12)
    np.testing.assert_allclose(fit.predict(fit.model.X), fit.predict(), rtol=1e-12)
    np.testing.assert_allclose(fit.predict(cov + 1), fit.predict() + fit.beta[1:].sum(), atol=1e-12)
    with pytest.raises(ValueError, match="4 columns; the design has 3"):
        fit.predict(rng.normal(size=(n, 4)))
    one = LMM(y, X=cov[:, 0], K=K).fit()
    np.testing.assert_allclose(one.predict(cov[:, 0]), one.predict(), rtol=1e-12)
    # Without an intercept the covariates are the whole design.
    none = LMM(y, X=cov, K=K, add_intercept=False).fit()
    np.testing.assert_allclose(none.predict(cov) - none.blup(), cov @ none.beta, atol=1e-12)
    with pytest.raises(ValueError, match="1 columns; the design has 2"):
        none.predict(cov[:, 0])


def test_whitening_defaults_to_float64():
    rng = np.random.default_rng(11)
    K = _kernel("full rank", 30, rng)
    W = LMM(rng.normal(size=30), K=K)._apply_inv_sqrt(np.eye(30), .5)
    assert W.dtype == np.float64
    np.testing.assert_allclose(W.T @ W, np.linalg.inv(K + .5 * np.eye(30)), atol=1e-12)
