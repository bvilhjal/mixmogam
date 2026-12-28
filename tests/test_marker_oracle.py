"""Dense, raw-dosage reference for the marker-specific LOCO statistic."""

import numpy as np
import pytest
from scipy.special import erfc

from mixmogam import Genotypes
from mixmogam.steps import hratt_step1, hratt_step2
from mixmogam.twostep import bolt_inf, hratt


def _panel(mode):
    rng = np.random.default_rng(8827)
    n, m = 192, 72
    order = rng.permutation(n)
    q = np.linspace(0., 1., n)
    # Ties straddle both tercile boundaries. Their middle ranks put both
    # sets in the middle stratum, but the mean model uses q itself.
    q[63:67], q[125:129] = q[64], q[126]
    q = q[order]
    if mode == "axis":
        codes = np.repeat([0, 1, 2], [63, 66, 63])[order]
        adjustment = q
        option = dict(variance_axis=q)
    else:
        codes = np.repeat([0, 1, 2], [50, 76, 66])[order]
        adjustment = np.eye(3)[codes, 1:]
        option = dict(variance_groups=np.array([-5, 12, 91])[codes])

    # The first six pairs in each stratum share a label. The next six
    # cross to the following stratum, including high to low.
    rows = np.array([np.flatnonzero(codes == k)[:24] for k in range(3)])
    i = np.c_[rows[:, :6], rows[:, 12:18]].ravel()
    j = np.c_[rows[:, 6:12], np.roll(rows[:, 18:], -1, axis=0)].ravel()
    p = (1-q[:, None])*rng.uniform(.13, .32, m) + q[:, None]*rng.uniform(.4, .69, m)
    G = rng.binomial(2, p).astype(np.int8)
    # Two independent gametes per parent, one for each full sibling.
    parents = rng.binomial(1, (p[i]+p[j])/2, size=(2, 2, len(i), m))
    for child in (i, j):
        G[child] = np.where(rng.random(parents[0].shape) < .5, parents[0], parents[1]).sum(0)
    x = rng.normal(size=n)
    X = np.column_stack((x, adjustment, G[:, 0]))
    y = .4*x + .7*q + .32*G[:, 1:25] @ rng.normal(size=24) + rng.normal(size=n)
    G[:, 1:][rng.random((n, m-1)) < .03 + .12*q[:, None]] = -1
    gt = Genotypes(G, chromosome=1 + np.arange(m) % 3)
    return gt, X, y, codes, (i, j, np.full(len(i), .5)), option


def _covariance(dosage, codes, pairs):
    """The working covariance of a marker's dosages, one n x n matrix each."""
    phi = np.eye(len(codes))
    i, j, r = pairs
    phi[i, j] = phi[j, i] = r
    sd = np.empty_like(dosage)
    for k in np.unique(codes):
        ix = np.flatnonzero(codes == k)
        C = np.eye(len(ix)) - 1/len(ix)
        df = np.trace(C @ phi[np.ix_(ix, ix)])
        sd[ix] = np.linalg.norm(C @ dosage[ix], axis=0) / np.sqrt(df)
    return lambda t: phi * np.outer(sd[:, t], sd[:, t])


def _dense(gt, X, y, codes, pairs, delta, vg):
    """Solve directly, estimating both calibration factors at the fitted delta."""
    n, m = gt.G.shape
    design = np.column_stack((np.ones(n), X))
    P = np.eye(n) - design @ np.linalg.pinv(design)
    called = np.where(gt.G == -1, np.nan, gt.G)
    dosage = np.where(np.isnan(called), np.nanmean(called, axis=0), called)
    raw = P @ dosage
    Z = raw / np.nanstd(called, axis=0)
    covariance = _covariance(dosage, codes, pairs)

    # Marker zero lies in the design. Keep it in the LOCO background,
    # whose normalization counts every supplied variant.
    score, retro, prospect, marker = np.full((4, m), np.nan)
    for g in np.unique(gt.chromosome):
        background = Z[:, gt.chromosome != g]
        H = background @ background.T / background.shape[1] + delta*np.eye(n)
        test = np.flatnonzero((gt.chromosome == g) & (np.arange(m) > 0))
        w = P @ np.linalg.solve(H, P @ y)
        score[test] = dosage[:, test].T @ w
        retro[test] = np.sum(raw[:, test]**2, axis=0) * (w @ w) / (n-design.shape[1])
        prospect[test] = vg * np.diag(raw[:, test].T @ np.linalg.solve(H, raw[:, test]))
        for t in test:
            marker[t] = w @ covariance(t) @ w

    # Request every eligible calibration marker to remove the random draw.
    eligible = score**2 / retro < 5
    c = np.mean(prospect[eligible] / retro[eligible])
    beta = vg * score / (c * retro)
    se = vg * np.sqrt(marker) / (c * retro)
    return c, marker / retro, score**2 / marker, beta, se


@pytest.mark.parametrize("mode", ["groups", "axis"])
def test_marker_score_against_dense_covariance(mode):
    gt, X, y, codes, pairs, option = _panel(mode)
    opts = dict(cg_tol=1e-10, block=11, n_calibration=gt.n_variants)
    # This small three-chromosome panel triggers the constant-fit warnings.
    with pytest.warns(RuntimeWarning, match="bolt-inf:"):
        reference = bolt_inf(y, gt, X, **opts)
    result = bolt_inf(y, gt, X, denominator="marker", relatedness=pairs, **option, **opts)
    extra = result.extra
    np.testing.assert_array_equal(extra["cg_iterations"], reference.extra["cg_iterations"])
    np.testing.assert_array_equal(result.beta, reference.beta)
    np.testing.assert_array_equal(extra["variance_stratum_sizes"], np.bincount(codes))
    c, scale, chi2, beta, se = _dense(gt, X, y, codes, pairs, extra["delta"], extra["vg"])
    assert extra["calibration_constant"] == pytest.approx(c, rel=2e-6)
    for actual, expected in ((extra["calibration_by_variant"], scale),
                             (result.f_stat, chi2), (result.p, erfc(np.sqrt(chi2/2))),
                             (result.beta, beta), (result.se, se)):
        assert np.isnan(actual[0]) and np.isfinite(actual[1:]).all()
        np.testing.assert_allclose(actual, expected, rtol=2e-5, atol=2e-7)
    np.testing.assert_allclose((result.beta / result.se)**2, result.f_stat, rtol=1e-12)


@pytest.mark.parametrize("mode", ["groups", "axis"])
def test_hratt_marker_score_against_dense_covariance(mode):
    gt, X, y, codes, pairs, option = _panel(mode)
    step1 = hratt_step1(y, gt, X, denominator="marker", relatedness=pairs, **option)
    result = hratt_step2(step1, gt)
    np.testing.assert_array_equal(result.beta, hratt(y, gt, X, relatedness=pairs).beta)

    n, m = gt.G.shape
    called = np.where(gt.G == -1, np.nan, gt.G)
    dosage = np.where(np.isnan(called), np.nanmean(called, axis=0), called)
    design = np.column_stack((np.ones(n), X))
    P = np.eye(n) - design @ np.linalg.pinv(design)
    W, scale = P @ step1._state["resid"], step1._state["sy"]
    covariance = _covariance(dosage, codes, pairs)
    groups = np.unique(gt.chromosome, return_inverse=True)[1]
    for t in range(1, m):
        w, length = W[:, groups[t]], np.sum((P @ dosage[:, t])**2)
        score, variance = dosage[:, t] @ w, w @ covariance(t) @ w
        assert result.f_stat[t] == pytest.approx(score**2 / variance, rel=2e-5, abs=1e-9)
        assert result.beta[t] == pytest.approx(scale * score / length, rel=2e-5, abs=1e-9)
        assert result.se[t] == pytest.approx(scale * np.sqrt(variance) / length, rel=2e-5)
    assert np.isnan(result.p[0])
