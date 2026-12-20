"""BOLT calibration, nuisance fitting and option contracts."""

import numpy as np
import pytest

from mixmogam import Genotypes, gwas, twostep
from mixmogam._loco import LocoGenotypes
from mixmogam.ldscore import ld_scores


def _panel(G, packed=False):
    m = G.shape[1]
    return Genotypes(G, chromosome=np.repeat([1, 2], m // 2),
                     position=np.arange(m), packed=packed)


def _dense_ld(G, Q, groups):
    z = G.astype(float)
    z -= z.mean(axis=0)
    z /= z.std(axis=0)
    z -= Q @ (Q.T @ z)
    z /= np.linalg.norm(z, axis=0)
    d = len(z) - Q.shape[1]
    r2 = (z.T @ z)**2
    return np.sum(np.where(groups[:, None] == groups, (d * r2 - 1) / (d - 1), 0), axis=1)


def test_ld_residual_dimension():
    rng = np.random.default_rng(71)
    G = rng.binomial(2, 0.3, (128, 320)).astype(np.int8)
    gt = _panel(G)
    st = twostep._setup(rng.normal(size=128), gt, rng.normal(size=(128, 63)), 25, 128)
    np.testing.assert_allclose(ld_scores(st.lg), _dense_ld(G, st.lg.Q, st.lg.groups), atol=1e-5)


def test_ld_needs_two_residual_dimensions():
    G = np.eye(4, dtype=np.int8)
    Q = np.linalg.qr(np.column_stack([np.ones(4), G[:, :2]]))[0]
    with pytest.raises(ValueError, match="residual"):
        ld_scores(LocoGenotypes(_panel(G), [0, 0, 1, 1], Q))


@pytest.mark.parametrize("denominator", ["constant", "spectral"])
@pytest.mark.parametrize("packed", [False, True])
def test_nearly_absorbed_calibration_marker(denominator, packed):
    rng = np.random.default_rng(11)
    n, m = 128, 48
    G = rng.binomial(2, 0.31, (n, m)).astype(np.int8)
    groups = np.repeat(np.arange(3), m // 3)
    gt = Genotypes(G, chromosome=groups, packed=packed)
    y = G[:, 22] + rng.normal(size=n)
    x = G[:, 0] + 1e-10 * rng.normal(size=n)
    fit = gwas(y, gt, x, method="bolt-inf", n_calibration=m, random_state=11,
               denominator=denominator, n_spectral=n)
    # Condition on the fitted variance components. Compute all LOCO solves
    # directly, including the weak-marker screen and calibration denominator.
    Q = np.linalg.qr(np.column_stack([np.ones(n), x]))[0]
    Z = (G - G.mean(axis=0)) / G.std(axis=0)
    Z -= Q @ (Q.T @ Z)
    y0 = y - Q @ (Q.T @ y)
    score, quad, den = np.empty((3, m))
    for group in range(3):
        test = groups == group
        K = Z[:, ~test] @ Z[:, ~test].T / (~test).sum()
        sol = np.linalg.solve(K + fit.extra["delta"] * np.eye(n), np.column_stack([y0, Z[:, test]]))
        score[test] = Z[:, test].T @ sol[:, 0]
        quad[test] = (Z[:, test] * sol[:, 1:]).sum(axis=0) * fit.extra["vg"]
        den[test] = (Z[:, test]**2).sum(axis=0) * (sol[:, 0] @ sol[:, 0]) / (n - 2)
    if denominator == "constant":
        selected = score**2 / den < 5
        quad = den * np.mean(quad[selected] / den[selected])
    np.testing.assert_allclose(fit.f_stat[[0, 22]], (score**2 / quad)[[0, 22]], rtol=2e-5)
    assert fit.p[22] < 1e-8


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("packed", [False, True])
def test_ld_nearly_absorbed_pairs(dtype, packed):
    rng = np.random.default_rng(81)
    G = rng.binomial(2, 0.31, (180, 32)).astype(np.int8)
    X = G[:, [0, 13]] + rng.normal(size=(180, 2)) * [1e-4, 1e-9]
    Q = np.linalg.qr(np.column_stack([np.ones(len(G)), X]))[0]
    gt = _panel(G, packed)
    lg = LocoGenotypes(gt, gt.chromosome - 1, Q, dtype=dtype)
    expected = _dense_ld(G, Q, lg.groups)
    for budget in (1e-5, 1):
        np.testing.assert_allclose(ld_scores(lg, block=5, max_memory_gib=budget), expected, atol=1e-5)


@pytest.mark.parametrize("tol", [np.nan, np.inf, 1, 0, -0.5, True])
def test_cg_tolerance(tol):
    from mixmogam._cg import batched_pcg

    with pytest.raises(ValueError, match="tol"):
        batched_pcg(lambda P, cols: P, np.ones(3), tol=tol)


@pytest.mark.parametrize("method", ["bolt", "bolt-inf"])
@pytest.mark.parametrize("tol", [np.nan, 1.0, 0])
def test_bolt_cg_tolerance(method, tol):
    rng = np.random.default_rng(16)
    gt = _panel(rng.binomial(2, 0.3, (40, 16)).astype(np.int8))
    with pytest.raises(ValueError, match="cg_tol"):
        gwas(rng.normal(size=40), gt, method=method, cg_tol=tol)


@pytest.mark.parametrize("key,value", [
    ("n_folds", 1), ("n_folds", 41), ("n_folds", 2.5), ("n_folds", True),
    ("grid", []), ("grid", [(0.2,)]), ("grid", [(0.3, 0)]), ("grid", [(0.2, 1)]),
    ("grid", [(1.2, 0.5)]), ("grid", [(np.nan, 0.1)]), ("grid", [(0.1, np.inf)]),
    ("vb_tol", np.nan), ("vb_max_iter", -1), ("ld_window_bp", -1),
    ("min_cv_gain", np.nan), ("min_cv_gain", np.inf), ("n_calibration", True),
])
def test_invalid_bolt_options(key, value):
    rng = np.random.default_rng(5)
    gt = _panel(rng.binomial(2, 0.3, (40, 16)).astype(np.int8))
    with pytest.raises(ValueError, match=key):
        gwas(rng.normal(size=40), gt, method="bolt", **{key: value})


def test_bolt_grid_evaluates_reference():
    rng = np.random.default_rng(43)
    G = rng.binomial(2, 0.31, (144, 48)).astype(np.int8)
    gt = _panel(G)
    y = G[:, 1] + G[:, 28] + rng.normal(size=len(G))
    custom = [(0.1, 0.01)]
    reference = [(0.5, 0.5)] + custom
    a = gwas(y, gt, method="bolt", grid=custom)
    b = gwas(y, gt, method="bolt", grid=reference)
    assert custom == [(0.1, 0.01)]
    assert a.extra["cv_grid"] == reference
    np.testing.assert_array_equal(a.extra["cv_r2"], b.extra["cv_r2"])
    np.testing.assert_array_equal(a.p, b.p)


@pytest.mark.parametrize("covariate,cache", [(True, 1e9), (True, 0), (False, 1e9)])
def test_bolt_train_only_nuisance(monkeypatch, covariate, cache):
    from types import SimpleNamespace

    rng = np.random.default_rng(60)
    n, m = 100, 8
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    gt = _panel(G)
    # Keep the prior and the split fixed. Only the held-out outcomes change.
    monkeypatch.setattr(twostep, "_calibration_draw", lambda *args: np.arange(m))
    monkeypatch.setattr(twostep, "fit_variance_components", lambda *args, **kw:
                        SimpleNamespace(vg=1.2, ve=1., delta=1/1.2, pseudo_heritability=1.2/2.2))
    folds = np.random.default_rng(60).permutation(n) % 5
    x = rng.normal(size=n)
    x[folds == 0] *= 3
    y = 0.28 * G[:, 0] + 0.7 * x + rng.normal(size=n)
    design = np.column_stack([np.ones(n), x]) if covariate else np.ones((n, 1))
    Z = (G - G.mean(axis=0)) / G.std(axis=0)
    seen = []
    fit = twostep.VBEngine.fit

    def capture(self, *args, **kw):
        result = fit(self, *args, **kw)
        seen.append((result["beta"], result["prediction"]))
        return result

    monkeypatch.setattr(twostep.VBEngine, "fit", capture)
    for target in (y, y + (folds == 0) * (4 * x + 3)):
        result = gwas(target, gt, x if covariate else None, method="bolt", random_state=60,
                      grid=[(0.5, 0.5)], n_folds=5, vb_max_iter=500, vb_tol=1e-13,
                      gram_cache_bytes=cache)
        beta, prediction = seen[-1]
        null_ss = fit_ss = 0.0
        for f in range(5):
            train = folds != f
            all_data = np.column_stack([target, Z])
            adjust = np.linalg.lstsq(design[train], all_data[train], rcond=None)[0]
            residual = all_data - design @ adjust
            Y, X = residual[:, 0], residual[:, 1:]
            ref = np.linalg.solve(X[train].T @ X[train] + np.eye(m) / 0.15, X[train].T @ Y[train])
            np.testing.assert_allclose(beta[:, f], ref, atol=2e-6)
            pred = X[~train] @ ref
            np.testing.assert_allclose(prediction[~train, f], pred, atol=1e-5)
            null_ss += Y[~train] @ Y[~train]
            fit_ss += np.sum((Y[~train] - pred)**2)
        assert result.extra["cv_r2"][0] == pytest.approx(1 - fit_ss/null_ss, abs=1e-6)
    np.testing.assert_array_equal(seen[0][0][:, 0], seen[1][0][:, 0])
    np.testing.assert_array_equal(seen[0][1][:, 0], seen[1][1][:, 0])


def test_bolt_fold_rank_loss():
    rng = np.random.default_rng(9)
    G = rng.binomial(2, 0.3, (60, 16)).astype(np.int8)
    # A singleton batch vanishes from one training set.
    with pytest.raises(ValueError, match="training fold"):
        gwas(rng.normal(size=60), _panel(G), np.arange(60) == 0, method="bolt", n_folds=3)
