"""Binary HRATT regression checks for the December 20 review."""

import math

import numpy as np
import pytest
from scipy import stats

from mixmogam import Genotypes, twostep
from mixmogam._spa import spa_pvalue
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2


def panel(G, packed=False):
    return Genotypes(np.asarray(G, dtype=np.int8), packed=packed,
                     chromosome=1 + np.arange(G.shape[1]) % 2)


def fit(y, seed, X=None, **options):
    G = np.random.default_rng(seed).binomial(2, .25, (y.size, 128))
    return hratt_step1(y, panel(G), X, trait="binary", heritability_method="he",
                       random_state=0, **options)


def test_b1_fitted_outcome_survives_buffer_reuse(tmp_path):
    y = (np.arange(5000) < 50).astype(float)
    original = fit(y, 0)
    calls = np.zeros((y.size, 2))
    calls[100:125, 0] = calls[300:325, 1] = 1
    target = panel(calls)
    before = hratt_step2(original, target)
    y[:] = np.roll(y, 100)
    fresh = fit(y, 0)
    path = tmp_path / "after.npz"
    original.save(path)
    joint, second = hratt_step2([original, fresh], target)
    for result in (joint, hratt_step2(original, target), hratt_step2(HrattStep1.load(path), target)):
        for field in ("p", "beta", "se", "f_stat"):
            np.testing.assert_array_equal(getattr(result, field), getattr(before, field))
    assert second.p[0] < 1e-10 < before.p[0]
    assert not np.shares_memory(y, original._setup.y_raw)


@pytest.mark.parametrize("cases,seed,carriers", [(50, 2, 25), (5, 1, 15)])
def test_m5_conditional_rejection_set(cases, seed, carriers):
    n = 5000
    y = (np.arange(n) < cases).astype(float)
    fitted = fit(y, seed)
    assert fitted.extra["h2"] == 0 and fitted.extra["lambda"] == 1
    k = np.arange(min(cases, carriers) + 1)
    G = np.zeros((n, k.size))
    for j in k:
        G[:j, j] = G[cases:cases + carriers - j, j] = 1
    r = hratt_step2(fitted, panel(G, packed=True))
    mass = stats.hypergeom.pmf(k, n, carriers, cases)
    distance = np.abs(k * n - cases * carriers)
    oracle = [mass[distance >= d].sum() for d in distance]
    assert mass[r.p < 5e-8].sum() <= 5e-8
    np.testing.assert_allclose(r.p, oracle, atol=0, rtol=2e-11)
    assert r.extra["n_exact"] == k.size and r.extra["n_spa"] == 0


@pytest.mark.parametrize("side", ["distance", "doubled"])
def test_m5_conditions_on_all_three_genotype_counts(side):
    n, cases, het, hom = 5000, 5, 8, 2
    y = (np.arange(n) < cases).astype(float)
    G = np.zeros((n, 2))
    G[:2, 0] = 2, 1
    G[5, 0] = 2
    G[6:13, 0] = 1
    G[:, 1] = 2 - G[:, 0]
    r = hratt_step2(fit(y, 1, spa_two_sided=side), panel(G))
    # Count assignments of all case labels, retaining the observed lattice atom.
    tail = 0
    for i in range(hom + 1):
        for j in range(cases - i + 1):
            if 2*i + j >= 3:
                tail += math.comb(hom, i) * math.comb(het, j) * math.comb(n-het-hom, cases-i-j)
    p = tail / math.comb(n, cases)
    np.testing.assert_allclose(r.p, p * (2 if side == "doubled" else 1), atol=0, rtol=1e-11)
    np.testing.assert_allclose(r.beta[0], -r.beta[1], rtol=1e-6)


def test_m5_warns_when_exchangeability_is_unavailable():
    n = 5000
    y = (np.arange(n) < 5).astype(float)
    G = np.zeros((n, 2))
    G[:3, :] = G[5:17, :] = 1
    fitted = fit(y, 1, X=np.arange(n) % 2)
    with pytest.warns(RuntimeWarning, match="sparse"):
        r = hratt_step2(fitted, panel(G))
    assert r.extra["n_exact"] == 0 and r.extra["n_sparse_approx"] == 2


def block(n, p):
    hom, total = round(n*p*p), round(2*n*p)
    return np.repeat([0, 1, 2], [n-total+hom, total-2*hom, hom])


def scan(y, G, X, threshold, weights=None, packed=False):
    gt = panel(G, packed=packed)
    st = twostep._setup(y, gt, X, 25, 32, trait="binary", sample_weights=weights)
    return twostep._hratt_binary_step2(st, gt, np.zeros((y.size, 2)), 1., 1., threshold, 1, {})


@pytest.mark.parametrize("weighted", [False, True])
def test_m6_mask_uses_called_null_for_score_information_variance_and_tail(weighted):
    X = np.repeat([0., 1.], 10000)
    y = np.tile((np.arange(10000) < 1000).astype(float), 2)
    w = np.where(X == 0, .8, 1.) if weighted else None
    G = np.column_stack([np.r_[np.full(200, -1), block(800, .8), block(9000, .8),
                               block(1000, p), block(9000, .1)] for p in (.17, .18, .11, .1)])
    obs = G[:, 0] >= 0
    # Called-only scans provide a separate path with the same fixed LOCO predictor.
    for threshold in (0., 2., np.inf):
        r = scan(y, G, X, threshold, w, packed=True)
        reference = scan(y[obs], G[obs], X[obs], threshold, w[obs] if weighted else None)
        assert r.p[0] < 5e-8 and r.beta[0] > .2
        for field in ("beta", "se", "f_stat", "p"):
            np.testing.assert_allclose(getattr(r, field), getattr(reference, field),
                                       rtol=2e-5, atol=1e-7 if field == "beta" else 1e-13)
        assert r.p[-1] > .99999


def test_m7_forced_center_has_a_valid_probability():
    X = np.repeat([0., 1.], 10000)
    y = np.tile((np.arange(10000) < 1000).astype(float), 2)
    G = np.column_stack([np.r_[block(1000, a), block(9000, a), block(1000, b), block(9000, b)]
                         for a in (.05, .25, .6, .9) for b in (.05, .1, .5, .95)])
    r = scan(y, G, X, 0.)
    assert np.all((r.p > .999999) & (r.p <= 1))
    assert np.all(np.isfinite(r.f_stat) & (r.f_stat < 1e-10))
    assert not any(r.extra["spa_unavailable"].values())


def test_m7_center_is_stable_and_invalid_finite_tails_are_rejected():
    x = np.array([1e-13, -1e-13])
    p, log_p = spa_pvalue(x, np.ones(10), np.tile([0., 1.], (2, 1)), np.tile([.5, .5], (2, 1)))
    np.testing.assert_allclose(p, 1., atol=1e-12, rtol=0.)
    assert np.all(log_p <= 0.)
    p, stat, count = twostep._saddlepoint_tails(
        np.full(3, 5.), 2., lambda idx: (np.array([2., -.2, .5]), np.array([0., -1., .01])))
    assert np.isnan(p).all() and np.isnan(stat).all() and count == 0


def test_m6_mask_tied_with_heterozygotes_and_no_called_cases():
    y = (np.arange(200) < 60).astype(float)
    G = np.tile(np.r_[np.full(60, -1), np.tile([0, 1, 1, 2], 35)][:, None], (1, 2))
    G[:60, 1] = 1  # Same mean, complete calls.
    with pytest.warns(RuntimeWarning, match="called subset"):
        r = scan(y, G, None, 2.)
    assert np.isnan([r.p[0], r.beta[0], r.se[0], r.f_stat[0]]).all()
    assert r.p[1] > .999999 and not r.extra["null_converged"]


def test_m6_mask_accounts_for_rank_loss():
    rng = np.random.default_rng(42)
    y = rng.binomial(1, .2, 400).astype(float)
    X = np.repeat([0., 1.], 200)
    G = rng.binomial(2, .4, (400, 6))
    G[:200] = -1
    r = scan(y, G, X, 0.)
    ref = scan(y[200:], G[200:], None, 0.)
    for field in ("p", "beta", "se", "f_stat"):
        np.testing.assert_allclose(getattr(r, field), getattr(ref, field), rtol=2e-5, atol=1e-8)


def test_m5_allocation_oracle_with_masks_and_label_flips():
    from itertools import combinations

    y = (np.arange(12) < 7).astype(float)
    G = np.array([[0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2],
                  [2, 1, 1, 1, 2, 0, 2, 0, 1, 1, 1, 1],
                  [2, 1, 1, 2, -1, 1, 0, -1, 1, 0, 0, 0]], dtype=np.int8).T
    want = []
    for g in G.T:
        keep = g >= 0
        n, nc = int(keep.sum()), int(y[keep].sum())
        observed = abs(n * (g[keep] @ y[keep]) - nc * g[keep].sum())
        assignments = combinations(g[keep].tolist(), nc)
        want.append(np.mean([abs(n * sum(s) - nc * g[keep].sum()) >= observed for s in assignments]))
    for labels in (y, 1 - y):
        r = scan(labels, G, None, 2.)
        np.testing.assert_allclose(r.p, want, atol=1e-14)
        assert r.extra["n_exact"] == len(want)


def test_m5_explicit_normal_scan_and_ordinary_common_variant():
    y = (np.arange(200) < 40).astype(float)
    G = np.zeros((200, 2), dtype=np.int8)
    G[:3, 0] = 1
    G[::2, 1] = 1
    with pytest.warns(RuntimeWarning, match="sparse"):
        normal = scan(y, G, None, np.inf)
    np.testing.assert_allclose(normal.p, stats.chi2.sf(normal.f_stat, 1))
    r = scan(y, G, None, 2.)
    assert r.p[0] == pytest.approx(math.comb(40, 3) / math.comb(200, 3))
    assert r.p[1] == normal.p[1] and r.extra["n_exact"] == 1


def test_m7_local_center_is_stable_across_small_nonzero_scores():
    a = np.r_[np.full(200, .9), np.full(1800, -.1)]
    z = np.geomspace(1e-8, .1, 18)[:-1]
    p, log_p = spa_pvalue(z * np.sqrt((a @ a) * .25), a,
                          np.tile([0., 1.], (z.size, 1)), np.tile([.5, .5], (z.size, 1)))
    np.testing.assert_allclose(p, 2 * stats.norm.sf(z), atol=1e-10)
    assert np.all(np.diff(log_p) < 0)


def test_m6_saturated_masks_reuse_closed_form_null(monkeypatch):
    from mixmogam import _binary

    rng = np.random.default_rng(42)
    X = np.repeat([0., 1.], 500)
    y = rng.binomial(1, .2 + .1*X)
    weights = rng.uniform(.5, 2., y.size)
    G = rng.binomial(2, .4, (y.size, 8))
    G[rng.random(G.shape) < .02] = -1
    original = _binary.null_logistic
    sizes = []

    def record(y, *args, **kwargs):
        sizes.append(y.size)
        return original(y, *args, **kwargs)

    monkeypatch.setattr(_binary, "null_logistic", record)
    r = scan(y, G, X, 2., weights)
    assert sizes and min(sizes) == y.size
    for j in range(G.shape[1]):
        keep = G[:, j] >= 0
        ref = scan(y[keep], np.tile(G[keep, j, None], (1, 2)), X[keep], 2., weights[keep])
        for field in ("p", "beta", "se", "f_stat"):
            np.testing.assert_allclose(getattr(r, field)[j], getattr(ref, field)[0], rtol=2e-5, atol=1e-8)
