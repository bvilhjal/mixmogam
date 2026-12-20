"""LOCO variance diagnostics against explicit small covariance matrices."""
import numpy as np
import pytest

from mixmogam import Genotypes, gwas


def test_omitted_variance_sensitivity():
    rng = np.random.default_rng(42)
    n, m = 96, 80
    group = np.repeat([1, 2, 3], [40, 24, 16])
    G = rng.binomial(2, .3, (n, m)).astype("i1")
    gt = Genotypes(G, chromosome=group)
    y = G[:, ::7].sum(1) + rng.normal(size=n)
    with pytest.warns(RuntimeWarning, match="omitted"):
        fit = gwas(y, gt, method="bolt-inf", n_calibration=m)
    e = fit.extra
    np.testing.assert_array_equal(e["loco_omitted_fraction"], [.5, .3, .2])
    z = (G - G.mean(0)) / G.std(0)
    original, alternative = [], []
    for label in np.unique(group):
        held = group == label
        f = held.mean()
        K = z[:, ~held] @ z[:, ~held].T / (~held).sum()
        H = K + e["delta"] * np.eye(n)
        w = np.linalg.solve(H, y - y.mean())
        cov = e["vg"] * (1-f) * K + (e["ve"] + f * e["vg"]) * np.eye(n)
        for marker in z[:, held].T:
            retro = (marker @ marker) * (w @ w) / (n - 1)
            if (marker @ w)**2 < 5 * retro:
                v = np.linalg.solve(H, marker)
                original.append(e["vg"] * (marker @ v) / retro)
                alternative.append(v @ cov @ v / retro)
    assert e["calibration"] == pytest.approx(np.mean(original), rel=1e-5)
    assert e["calibration_omitted"] == pytest.approx(np.mean(alternative), rel=1e-5)
