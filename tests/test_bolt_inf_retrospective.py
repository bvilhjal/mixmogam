"""Independent LOCO score checks at the fitted variance ratio."""

import numpy as np
import pytest
from scipy import sparse, special

from mixmogam import Genotypes, gwas


@pytest.fixture(scope="module")
def panel():
    rng = np.random.default_rng(815)
    G = rng.binomial(2, 0.3, (64, 144)).astype(np.int8)
    G[:, 1] = 1
    X = np.column_stack([G[:, 0], rng.normal(size=len(G))])
    rng = np.random.default_rng(816)
    Y = rng.normal(size=(len(G), 2)) + 0.3 * G[:, 2:22] @ rng.normal(size=(20, 2)) + X
    gt = Genotypes(G, chromosome=1 + np.arange(G.shape[1]) % 3)
    return gt, X, Y


@pytest.mark.parametrize("siblings", [False, True])
def test_projected_score_and_effect_sizes(panel, siblings):
    gt, X, Y = panel
    n = gt.n_samples
    phi = np.eye(n)
    if siblings:
        i = np.arange(0, n // 2, 2)
        phi[i, i + 1] = phi[i + 1, i] = 0.5
    opts = dict(method="bolt-inf", cg_tol=1e-10)
    y = Y[:, 0]
    original = gwas(y, gt, X, **opts)
    fit = gwas(y, gt, X, **opts, denominator="retrospective",
               relatedness=sparse.csr_matrix(phi) if siblings else None)
    assert original.extra["denominator"] == "constant"
    assert fit.extra["denominator"] == "retrospective"
    assert "expected_null_scale" not in fit.extra
    np.testing.assert_array_equal(fit.beta, original.beta)
    for arr in (fit.beta, fit.se, fit.f_stat, fit.p):
        assert np.isnan(arr[:2]).all() and np.isfinite(arr[2:]).all()
    np.testing.assert_allclose(fit.f_stat, (fit.beta / fit.se) ** 2, rtol=1e-12)
    np.testing.assert_allclose(fit.p, special.erfc(np.sqrt(fit.f_stat / 2)), atol=1e-14)

    # Under covariance phi, projected genotype sum of squares estimates
    # variance times tr(P phi). Use full matrices for this tiny panel.
    Q, _ = np.linalg.qr(np.column_stack([np.ones(n), X]))
    P = np.eye(n) - Q @ Q.T
    G = gt.G.astype(float)
    sd = G.std(axis=0)
    Z = P @ ((G - G.mean(axis=0)) / np.where(sd > 0, sd, 1))
    for g, labels in enumerate(fit.extra["loco_groups"]):
        hold = np.isin(gt.chromosome, labels)
        background = Z[:, ~hold]
        K = background @ background.T / background.shape[1]
        w = np.linalg.solve(K + fit.extra["delta"] * np.eye(n), P @ y)
        test = hold & (np.arange(gt.n_variants) >= 2)
        z = Z[:, test]
        variance = (z * z).sum(axis=0) * (w @ phi @ w) / np.trace(P @ phi)
        expected = (z.T @ w) ** 2 / variance
        np.testing.assert_allclose(fit.f_stat[test], expected, rtol=2e-5, atol=2e-7)
        scale = (w @ phi @ w) / (w @ w) * (n - Q.shape[1]) / np.trace(P @ phi)
        assert fit.extra["calibration_by_group"][g] == pytest.approx(scale, rel=2e-6)
        ratio = np.sqrt(scale / original.extra["calibration_constant"])
        np.testing.assert_allclose(fit.se[test], original.se[test] * ratio, rtol=2e-6)


def test_default_remains_constant(panel):
    gt, X, Y = panel
    default = gwas(Y[:, 0], gt, X, method="bolt-inf")
    explicit = gwas(Y[:, 0], gt, X, method="bolt-inf", denominator="constant")
    for field in ("beta", "se", "f_stat", "p"):
        np.testing.assert_array_equal(getattr(default, field), getattr(explicit, field))


def test_retrospective_batch_uses_each_traits_residuals(panel):
    gt, X, Y = panel
    opts = dict(method="bolt-inf", denominator="retrospective", relatedness=([0], [1], [0.5]),
                cg_tol=1e-10)
    batch = gwas(Y, gt, X, **opts)
    assert len(batch) == Y.shape[1]
    for y, result in zip(Y.T, batch):
        single = gwas(y, gt, X, **opts)
        for field in ("beta", "se", "f_stat", "p"):
            np.testing.assert_allclose(getattr(result, field), getattr(single, field),
                                       rtol=2e-5, atol=3e-8)
        np.testing.assert_allclose(result.extra["calibration_by_group"],
                                   single.extra["calibration_by_group"], rtol=2e-6)


@pytest.mark.parametrize("method", ["auto", "exact", "bolt", "hratt"])
def test_retrospective_requires_bolt_inf(panel, method):
    gt, X, Y = panel
    with pytest.raises(ValueError, match="bolt-inf"):
        gwas(Y[:, 0], gt, X, method=method, denominator="retrospective")


@pytest.mark.parametrize("kwargs,message", [
    (dict(relatedness="auto"), "external"),
    (dict(relatedness=([0], [1], [0.5]), relatedness_threshold=0.1), "file"),
    (dict(relatedness="pairs.kin0", relatedness_threshold=np.nan), "kinship"),
    (dict(relatedness=([0], [1], [1.01])), "twice kinship"),
    (dict(relatedness=([0], [1], [-0.1])), "twice kinship"),
    (dict(n_spectral=3), "n_spectral"),
])
def test_retrospective_rejects_bad_options(panel, kwargs, message):
    gt, X, Y = panel
    with pytest.raises(ValueError, match=message):
        gwas(Y[:, 0], gt, X, method="bolt-inf", denominator="retrospective", **kwargs)


def test_no_projected_variance_or_implicit_opt_in(panel):
    gt, _, Y = panel
    # Identical samples leave zero variance after removing the intercept.
    rel = sparse.csr_matrix(np.ones((gt.n_samples, gt.n_samples)))
    with pytest.raises(ValueError, match="no positive genotype variance"):
        gwas(Y[:, 0], gt, method="bolt-inf", denominator="retrospective", relatedness=rel)
    with pytest.raises(TypeError, match="retrospective"):
        gwas(Y[:, 0], gt, method="bolt-inf", relatedness=rel)


def test_external_pairs_with_no_retained_ids_warn(panel, tmp_path):
    gt, X, Y = panel
    path = tmp_path / "other.kin0"
    path.write_text("#IID1 IID2 KINSHIP\nunmatched1 unmatched2 0.25\n")
    with pytest.warns(RuntimeWarning, match="No relatedness pairs retained"):
        fit = gwas(Y[:, 0], gt, X, method="bolt-inf", denominator="retrospective", relatedness=path)
    assert fit.extra["relatedness"]["dropped_pairs"] == 1
    assert fit.extra["relatedness"]["n_pairs"] == 0
    np.testing.assert_array_equal(fit.extra["calibration_by_group"], np.ones(3))


def test_unrelated_scan_skips_pair_module(panel, monkeypatch):
    import builtins
    original = builtins.__import__

    def checked_import(name, *args, **kwargs):
        if name == "mixmogam._relatedness":
            pytest.fail("unrelated LOCO test imported the pair machinery")
        return original(name, *args, **kwargs)

    gt, X, Y = panel
    with monkeypatch.context() as patch:
        patch.setattr(builtins, "__import__", checked_import)
        result = gwas(Y[:, 0], gt, X, method="bolt-inf", denominator="retrospective")
    assert "relatedness" not in result.extra
