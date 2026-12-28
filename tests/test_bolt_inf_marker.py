"""Public contracts. See test_marker_oracle for the dense GLS reference."""

import threading
from types import SimpleNamespace

import numpy as np
import pytest

from mixmogam import Genotypes, gwas, gwas_by_group, _marker
from mixmogam.steps import hratt_step1, hratt_step2
from mixmogam.twostep import bolt_inf, hratt


@pytest.fixture
def panel():
    rng = np.random.default_rng(4131)
    n, m = 128, 112
    axis = np.arange(n) / n
    G = rng.binomial(2, .22 + axis[:, None]*.26, size=(n, m)).astype(np.int8)
    G[rng.random(G.shape) < .02] = -1
    Y = rng.normal(size=(n, 2)) + .3*G[:, 3:15] @ rng.normal(size=(12, 2))
    return Genotypes(G, chromosome=1 + np.arange(m) % 4), axis, Y


def test_packed_fallback_and_shared_moments(panel, monkeypatch):
    gt, q, Y = panel
    labels = np.where(q < .5, "a", "b")
    X = np.column_stack((q, q < .5))
    opts = dict(denominator="marker", variance_groups=labels, method="bolt-inf", block=7)
    packed = Genotypes(gt.G, chromosome=gt.chromosome, packed=True)
    calls = []
    sd = _marker._marker_sd

    def counted(*args):
        calls.append(True)
        return sd(*args)

    monkeypatch.setattr(_marker, "_marker_sd", counted)
    multi = gwas(Y, packed, X, **opts)
    assert len(calls) == 1
    alone = [gwas(y, packed, X, **opts) for y in Y.T]
    monkeypatch.setattr(_marker, "HAS_NUMBA", False)
    for y, result, single in zip(Y.T, multi, alone):
        dense = gwas(y, gt, X, **opts)
        assert result.extra["variance_mode"] == "groups"
        np.testing.assert_array_equal(result.extra["variance_stratum_sizes"], [64, 64])
        assert "relatedness" not in result.extra
        assert "expected_null_scale" not in result.extra
        assert "calibration_by_group" not in result.extra
        for key in ("beta", "se", "f_stat", "p"):
            np.testing.assert_allclose(getattr(single, key), getattr(dense, key), atol=1e-10, rtol=1e-7)
            # Solving two traits together rounds the single-precision products differently on x86.
            np.testing.assert_allclose(getattr(result, key), getattr(dense, key), atol=3e-8, rtol=2e-5)


@pytest.mark.parametrize("method", [bolt_inf, hratt])
def test_no_variation_within_bins(panel, method):
    gt, q, Y = panel
    gt.G[:, 0] = q >= .5
    gt.G[:, 1] = 1
    with pytest.warns(RuntimeWarning, match="zero score variance"):
        result = method(Y[:, 0], gt, q, denominator="marker", variance_axis=q)
    assert np.isfinite(result.beta[0])
    for values in (result.extra["calibration_by_variant"], result.p, result.se, result.f_stat):
        assert np.isnan(values[:2]).all() and np.isfinite(values[2:]).all()


def test_contract(panel):
    gt, q, Y = panel
    y = Y[:, 0]
    group = q < .5
    opts = dict(denominator="marker", variance_axis=q)
    for method in ("auto", "exact", "bolt"):
        with pytest.raises(ValueError, match="explicit"):
            gwas(y, gt, q, method=method, **opts)
    for bad, message in ((dict(trait="binary"), "without sampling weights"),
                         (dict(sample_weights=1 + q), "without sampling weights"),
                         (dict(relatedness=([0], [1], [.5]), relatedness_correction="gls"), "relatedness_correction"),
                         (dict(denominator="constant"), "require denominator")):
        with pytest.raises(ValueError, match=message):
            hratt((y > 0)*1. if "trait" in bad else y, gt, q, **{**opts, **bad})
    with pytest.raises(ValueError, match="explicit"):
        gwas_by_group(y, gt, group, q, **opts)
    with pytest.raises(ValueError, match="require denominator"):
        gwas(y, gt, q, method="bolt-inf", variance_axis=q)
    with pytest.raises(ValueError, match="require denominator"):
        bolt_inf(y, gt, q, denominator="retrospective", variance_groups=group)
    with pytest.raises(ValueError, match="n_spectral"):
        bolt_inf(y, gt, q, n_spectral=2, **opts)
    with pytest.raises(ValueError, match="external"):
        bolt_inf(y, gt, q, relatedness="auto", **opts)
    with pytest.raises(ValueError, match="one value per sample"):
        gwas_by_group(y, gt, group, q, method="bolt-inf", denominator="marker", variance_axis=q[:-1])


@pytest.mark.parametrize("given,message", [
    ({}, "exactly one"),
    (dict(variance_groups=[0]*64 + [1]*64, variance_axis=np.arange(128)), "exactly one"),
    (dict(variance_axis=np.arange(127)), "per sample"),
    (dict(variance_axis=np.zeros(128)), "include variance_axis"),
    (dict(variance_axis=np.full(128, np.nan)), "finite numeric"),
    (dict(variance_groups=[0]*128), "2 to 32"),
    (dict(variance_groups=np.arange(128)), "2 to 32"),
    (dict(variance_groups=np.full(128, np.inf)), "finite"),
    (dict(variance_groups=[""]*128), "nonempty"),
    (dict(variance_groups=[None]*128), "nonempty"),
    (dict(variance_groups=np.repeat([0, 1], 64)), "include variance_groups"),
    (dict(variance_axis=np.arange(128)**2), "include variance_axis"),
])
def test_bad_partition(panel, given, message):
    gt, q, Y = panel
    with pytest.raises(ValueError, match=message):
        bolt_inf(Y[:, 0], gt, q, denominator="marker", **given)


def test_invalid_variance_degrees_of_freedom(panel):
    gt, q, Y = panel
    with pytest.raises(ValueError, match="two samples"):
        bolt_inf(Y[:, 0], gt, q == 0, denominator="marker", variance_groups=q == 0)
    twins = q < 2/len(q)
    with pytest.raises(ValueError, match="within a stratum"):
        bolt_inf(Y[:, 0], gt, twins, denominator="marker", variance_groups=twins,
                 relatedness=([0], [1], [1.]))


def test_by_group_subsets_axis_and_pairs(panel):
    gt, q, Y = panel
    select = np.arange(len(q)) % 2
    i = np.arange(0, len(q), 4)
    pairs = (i, i+2, np.full(len(i), .5))
    opts = dict(method="bolt-inf", denominator="marker")
    with pytest.warns(RuntimeWarning, match="No relatedness"):
        split = gwas_by_group(Y[:, 0], gt, select, q, variance_axis=q, relatedness=pairs, **opts)
    for k, result in enumerate(split["results"]):
        idx = np.flatnonzero(select == k)
        subset = (i//2, i//2+1, pairs[2]) if k == 0 else None
        fit = gwas(Y[idx, 0], gt.filter_samples(idx), q[idx], variance_axis=q[idx],
                   relatedness=subset, **opts)
        np.testing.assert_allclose(result.p, fit.p)


def test_hratt_traits_share_one_pass_over_the_calls(panel, monkeypatch):
    gt, q, Y = panel
    X = np.column_stack([q, q >= .25])
    strata = [dict(variance_axis=q), dict(variance_axis=q), dict(variance_groups=q >= .25)]
    traits = [*Y.T, Y[:, 0]]
    fits = [hratt_step1(y, gt, X, denominator="marker", **s) for y, s in zip(traits, strata)]
    calls = []
    counts = _marker._counts
    monkeypatch.setattr(_marker, "_counts", lambda *args: calls.append(True) or counts(*args))
    results = hratt_step2(fits, gt.filter_samples(np.arange(len(q))[::-1]))
    assert len(calls) == 2  # one pass per definition of the strata
    for y, s, got in zip(traits, strata, results):
        ref = gwas(y, gt, X, method="hratt", denominator="marker", **s)
        np.testing.assert_allclose(got.p, ref.p, rtol=1e-9)


def test_threads_work_on_different_blocks(monkeypatch):
    rng = np.random.default_rng(6)
    n, m = 64, 4096  # two blocks
    gt, codes = Genotypes(rng.integers(-1, 3, size=(n, m), dtype=np.int8)), np.arange(n) % 3
    size, mean = np.bincount(codes), rng.random(m)

    def run(threads):
        lg = SimpleNamespace(gt=gt, n=n, m=m, mean=mean, n_threads=threads, _check_source=lambda: None)
        return _marker._marker_sd(lg, codes, size, size - 1.)

    expected, counts, both = run(1), _marker._counts, threading.Barrier(2, timeout=30)
    monkeypatch.setattr(_marker, "_counts", lambda *args: (both.wait(), counts(*args))[1])
    np.testing.assert_array_equal(run(2), expected)  # one thread alone would wait and fail


def test_hratt_warns_about_ancestry_the_covariates_miss():
    rng = np.random.default_rng(5)
    n, m = 240, 120
    source = np.repeat([0, 1], n // 2)
    p = np.clip(.5 + rng.normal(scale=.25, size=(2, m)), .05, .95)
    gt = Genotypes(rng.binomial(2, p[source]).astype(np.int8), chromosome=1 + np.arange(m) % 4)
    x, y = rng.normal(size=(2, n))
    y += gt.G @ rng.normal(scale=.1, size=m)
    with pytest.warns(RuntimeWarning, match="variance of each score, not its mean"):
        fit = hratt(y, gt, x, denominator="marker", variance_axis=x)
    assert fit.extra["h2"] > 0 and fit.extra["lambda"] == 1
