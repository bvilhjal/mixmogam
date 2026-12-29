"""gwas(): exact LOCO EMMAX path and method dispatch."""

import inspect
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import stats

from mixmogam import LMM, gwas
from mixmogam.genotypes import Genotypes
from mixmogam.kinship import realized_relationship
from mixmogam.simulate import simulate_genotypes, simulate_traits


@pytest.fixture(scope="module")
def data():
    G = simulate_genotypes(n=400, m=1500, n_pop=3, pop_fst=0.2, seed=91)
    gt = Genotypes(G.T, chromosome=np.repeat([1, 2, 3], 500),
                   position=np.tile(np.arange(500) * 100, 3))
    sim = simulate_traits(G, h2=0.5, n_causal=10, seed=92)
    return gt, sim["y"]


class Picked(Exception):
    """Raised in place of the scan that the dispatch chose."""


@pytest.mark.parametrize("n, traits, numba, options, expected", [
    (5000, 1, True, {}, "exact"),
    (5001, 1, True, {}, "hratt"),
    (5001, 1, True, {"n_threads": 4}, "hratt"),
    (5001, 2, True, {}, "bolt-inf"),  # HRATT fits one trait at a time
    (5001, 1, True, {"trait_batch_size": 4}, "bolt-inf"),
    (5001, 1, True, {"denominator": "spectral"}, "bolt-inf"),  # HRATT would ignore it without strong structure
    (5001, 1, False, {}, "bolt-inf"),  # its fallback sweeps take too long
    (5001, 1, False, {"rust": True}, "hratt"),
])
def test_automatic_method(n, traits, numba, options, expected, monkeypatch):
    from mixmogam import association, gwas_by_group, twostep

    def picked(name):
        def stop(*args, **kwargs):
            raise Picked(name)
        return stop

    monkeypatch.setattr(association, "HAS_NUMBA", numba)
    monkeypatch.setattr(association, "_gwas_exact", picked("exact"))
    monkeypatch.setattr(twostep, "bolt_inf", picked("bolt-inf"))
    monkeypatch.setattr(twostep, "hratt", picked("hratt"))
    gt = SimpleNamespace(n_samples=n, n_variants=1)
    gt.variant_major = lambda: gt
    with pytest.raises(Picked, match=f"^{expected}$"):
        gwas(np.zeros((n, traits)), gt, **options)
    if traits == 1:  # two groups share the larger group's method
        both = SimpleNamespace(n_samples=n + 10, n_variants=1, filter_samples=lambda idx: SimpleNamespace(
            n_samples=idx.size, n_variants=1, variant_major=lambda: None))
        with pytest.raises(Picked, match=f"^{expected}$"):
            gwas_by_group(np.zeros(n + 10), both, np.arange(n + 10) < n, **options)


def test_hratt_and_its_first_step_share_their_defaults():
    from mixmogam import twostep
    fit, step1 = (inspect.signature(f).parameters for f in (twostep.hratt, twostep._hratt_stage1))
    assert {k: v.default for k, v in fit.items()} == {k: step1[k].default for k in fit}
    assert (fit["loco_folds"].default, fit["gram_cache_bytes"].default) == (10, 2e9)


def test_exact_loco_matches_manual_per_chromosome(data):
    gt, y = data
    res = gwas(y, gt, method="exact", dtype=np.float64)
    assert res.extra["n_loco_groups"] == 3
    for c in (1, 2, 3):
        on = gt.chromosome == c
        K = realized_relationship(gt.variant_mask(np.nonzero(~on)[0]), dtype=np.float64)
        ref = LMM(y, K=K).fit().scan(gt.variant_mask(np.nonzero(on)[0]), dtype=np.float64)
        np.testing.assert_allclose(res.p[on], ref["ps"], rtol=1e-4)


def test_exact_without_loco_is_classic_emmax(data):
    gt, y = data
    res = gwas(y, gt, method="exact", loco=False, dtype=np.float64)
    ref = LMM(y, K=realized_relationship(gt, dtype=np.float64)).fit().scan(gt, dtype=np.float64)
    np.testing.assert_allclose(res.p, ref["ps"], rtol=1e-4)


def test_covariates_and_dispatch(data):
    gt, y = data
    X = np.random.default_rng(3).standard_normal((gt.n_samples, 2))
    res = gwas(y, gt, X=X)  # auto -> exact at this n
    assert res.extra["method"] == "exact"
    assert np.isfinite(res.p).all()
    with pytest.raises(ValueError):
        gwas(y, gt, method="bolt-inf", loco=False)
    with pytest.raises(ValueError):
        gwas(y, gt, method="nope")
    with pytest.raises(ValueError):
        gwas(np.r_[y[:-1], np.nan], gt)


@pytest.fixture(scope="module")
def two_groups(data):
    """Group labels and a trait with an amplified SNP (0), a sign-flipped
    SNP (1) and an equal-effect SNP (2) on top of the polygenic trait."""
    gt, y = data
    rng = np.random.default_rng(93)
    E = rng.random(gt.n_samples) < 0.5
    g = gt.G[:, :3].astype(float)
    g = (g - g.mean(axis=0)) / g.std(axis=0)
    b0, b1 = np.array([0.2, 0.4, 0.4]), np.array([0.9, -0.4, 0.4])
    y = y + np.where(E[:, None], g * b1, g * b0).sum(axis=1)
    return gt, y, np.where(E, "treated", "control")


def test_by_group_is_two_separate_scans(two_groups):
    from mixmogam import gwas_by_group
    gt, y, groups = two_groups
    c = np.random.default_rng(94).standard_normal(gt.n_samples)
    E = (groups == "treated").astype(float)
    out = gwas_by_group(y, gt, groups, X=np.column_stack([E, c]), method="exact", dtype=np.float64)
    assert out["groups"] == ("control", "treated")
    for label, res in zip(out["groups"], out["results"]):
        idx = np.flatnonzero(groups == label)  # E is constant within a group and dropped
        ref = gwas(y[idx], gt.filter_samples(idx), X=c[idx], method="exact", dtype=np.float64)
        np.testing.assert_array_equal(res.p, ref.p)
        np.testing.assert_array_equal(res.beta, ref.beta)
    r0, r1 = out["results"]
    diff = out["difference"]
    np.testing.assert_allclose(diff.beta, r1.beta - r0.beta)
    np.testing.assert_allclose(diff.se, np.sqrt(r0.se ** 2 + r1.se ** 2))
    np.testing.assert_allclose(diff.p, 2 * stats.norm.sf(np.abs(diff.beta / diff.se)))
    assert diff.n == gt.n_samples


def test_by_group_shows_how_the_difference_arises(two_groups):
    from mixmogam import gwas_by_group
    gt, y, groups = two_groups
    out = gwas_by_group(y, gt, groups)
    r0, r1 = out["results"]
    p = out["difference"].p
    assert p[0] < 1e-4 and p[1] < 1e-4 and p[2] > 1e-3
    assert r0.beta[0] > 0 and r1.beta[0] > r0.beta[0]  # amplified, same sign
    assert r0.beta[1] > 0 > r1.beta[1]  # opposite signs
    ok = np.isfinite(p)
    ok[:3] = False
    assert stats.kstest(p[ok], "uniform").pvalue > 1e-4


def test_by_group_agrees_with_pooled_interaction(data):
    """Without GxE the stratified difference tracks scan_gxe's interaction
    estimate; they differ in variance components, not in what they estimate."""
    from mixmogam import gwas_by_group
    from mixmogam.scan import scan_gxe
    gt, y = data
    E = (np.random.default_rng(95).random(gt.n_samples) < 0.5).astype(float)
    diff = gwas_by_group(y, gt, E, method="exact", loco=False, dtype=np.float64)["difference"]
    gxe = scan_gxe(LMM(y, X=E, K=realized_relationship(gt, dtype=np.float64)).fit(), gt, E)
    ok = np.isfinite(diff.beta) & np.isfinite(gxe["betas"])
    assert ok.mean() > 0.95
    assert np.corrcoef(diff.beta[ok], gxe["betas"][ok])[0, 1] > 0.85


def test_by_group_options(two_groups, monkeypatch):
    import mixmogam.association as association
    gt, y, groups = two_groups
    seen = []

    def fake(y, gt, X=None, method="auto", **kwargs):
        seen.append((y.size, None if X is None else X.shape[1], method, kwargs.get("sample_weights")))
        return gwas(y, gt, X=X, method="exact")

    monkeypatch.setattr(association, "gwas", fake)
    w = np.arange(gt.n_samples, dtype=float)
    X = (groups == "treated").astype(float)  # only the group indicator
    association.gwas_by_group(y, gt, groups, X=X, sample_weights=w)
    for (n, k, method, weights), label in zip(seen, ("control", "treated")):
        assert n == (groups == label).sum() and k is None and method == "exact"
        np.testing.assert_array_equal(weights, w[groups == label])
    with pytest.raises(ValueError, match="exactly two levels"):
        association.gwas_by_group(y, gt, np.arange(gt.n_samples) % 3)
    with pytest.raises(ValueError, match="sample count"):
        association.gwas_by_group(y, gt, groups[1:])


@pytest.mark.numba
def test_by_group_relatedness_is_reindexed_per_group(two_groups):
    """Full-panel relatedness pairs apply to the group that owns them; they
    are never reinterpreted as another group's samples (review F1)."""
    from mixmogam import gwas_by_group
    from mixmogam._relatedness import Relatedness
    gt, y, groups = two_groups
    ctrl = np.flatnonzero(groups == "control")
    trt = np.flatnonzero(groups == "treated")
    pairs = (np.array([ctrl[0], trt[0], ctrl[1]]),
             np.array([ctrl[1], trt[1], trt[2]]),
             np.array([0.5, 0.5, 0.5]))
    out = gwas_by_group(y, gt, groups, method="hratt", loco_folds=2,
                        relatedness=pairs, random_state=1)
    for label, res in zip(out["groups"], out["results"]):
        idx = np.flatnonzero(groups == label)
        pos = np.full(gt.n_samples, -1, dtype=np.int64)
        pos[idx] = np.arange(idx.size)
        i, j, r = pairs
        a, b = pos[i], pos[j]
        keep = (a >= 0) & (b >= 0)
        assert keep.sum() == 1  # the within-group pair; the cross pair drops
        ref = gwas(y[idx], gt.filter_samples(idx), method="hratt", loco_folds=2,
                   relatedness=(a[keep], b[keep], r[keep]), random_state=1)
        np.testing.assert_array_equal(res.p, ref.p)
        assert res.extra["relatedness"]["n_pairs"] == 1
    rel = Relatedness(gt.n_samples, *pairs, source="test")
    out2 = gwas_by_group(y, gt, groups, method="hratt", loco_folds=2,
                         relatedness=rel, random_state=1)
    for r1, r2 in zip(out["results"], out2["results"]):
        np.testing.assert_array_equal(r1.p, r2.p)
    with pytest.raises(ValueError, match="outside 0..n-1"):
        gwas_by_group(y, gt, groups, method="hratt",
                      relatedness=([0], [gt.n_samples], [0.5]))
