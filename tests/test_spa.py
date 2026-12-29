"""Saddlepoint p-values of retrospective score statistics against exact
distributions."""

import itertools
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from tests._helpers import require_numba_threads as _require_numba_threads

from scipy import stats

from mixmogam._spa import _cgf, spa_pvalue

CALLS = np.array([0.0, 1.0, 2.0, 0.0])


def hwe(maf):
    return np.array([(1 - maf) ** 2, 2 * maf * (1 - maf), maf**2, 0.0])


def test_cgf_value_slope_and_curvature():
    rng = np.random.default_rng(31)
    a = rng.normal(size=50)
    freqs = np.array([0.81, 0.18, 0.01, 0.0])
    values = CALLS - CALLS @ freqs
    k0, k1, k2 = _cgf(0.0, a, values, freqs)
    assert k0 == pytest.approx(0.0, abs=1e-13) and k1 == pytest.approx(0.0, abs=1e-12)
    assert k2 == pytest.approx((freqs @ values**2) * np.sum(a * a), rel=1e-12)
    h = 1e-5
    for t in (-0.7, 0.3, 1.2):
        _, k1, k2 = _cgf(t, a, values, freqs)
        assert (_cgf(t + h, a, values, freqs)[0] - _cgf(t - h, a, values, freqs)[0]) / (2 * h) == pytest.approx(k1, rel=1e-7)
        assert (_cgf(t + h, a, values, freqs)[1] - _cgf(t - h, a, values, freqs)[1]) / (2 * h) == pytest.approx(k2, rel=1e-7)


def lattice(a, freqs):
    """Exact distribution of sum a_i g_i for integer a_i (any sign) and
    genotypes g_i in {0, 1, 2} with frequencies ``freqs``: the lowest
    attainable value and the probabilities from there on."""
    low = int(np.sum(np.minimum(2 * a, 0)))
    dist = np.zeros(int(np.sum(np.abs(2 * a))) + 1)
    dist[0] = 1.0
    span = 0
    for ai in a.astype(np.int64):
        new = np.zeros_like(dist)
        for g, pg in enumerate(freqs[:3]):
            shift = ai * g - min(2 * ai, 0)
            new[shift : shift + span + 1] += pg * dist[: span + 1]
        dist, span = new, span + abs(2 * ai)
    return low, dist


def lattice_errors(a, freqs):
    """log10 errors of SPA and normal two-sided tails at continuity-corrected
    lattice points with exact tails in [1e-7, 1e-2]."""
    low, dist = lattice(a, freqs)
    upper, lower = np.cumsum(dist[::-1])[::-1], np.cumsum(dist)
    mean = (CALLS @ freqs) * a.sum()
    sd = np.sqrt(np.sum(a * a) * (freqs @ (CALLS - CALLS @ freqs) ** 2))
    spa, normal = [], []
    for k in range(dist.size):
        x = low + k - 0.5 - mean  # continuity-corrected point below lattice value low + k
        if x <= 0.5 * sd:
            continue
        below = int(np.floor(mean - x)) - low
        exact = upper[k] + (lower[below] if below >= 0 else 0.0)
        if not 1e-7 <= exact <= 1e-2:
            continue
        approx = spa_pvalue(np.array([x]), a, CALLS[None, :], freqs[None, :])[0][0]
        spa.append(abs(np.log10(approx / exact)))
        normal.append(abs(np.log10(2 * stats.norm.sf(x / sd) / exact)))
    return np.array(spa), np.array(normal)


def heavy_tailed(n=400, seed=37):
    """Weighted residuals of outcome-dependent selection: a few samples carry
    the score."""
    rng = np.random.default_rng(seed)
    return np.round(np.exp(rng.normal(0.0, 1.0, n)) * rng.choice([-1, 1], n))


def case_control(n, cases):
    """Residuals y - mu of a case-control sample: cases (n - cases) / cases,
    controls -1."""
    return np.r_[np.full(cases, (n - cases) / cases), -np.ones(n - cases)]


# Fewer expected case alleles make the distribution clumpy and every smooth
# approximation coarse; the normal one is off by orders of magnitude.
@pytest.mark.parametrize("a, maf, spa_bound, normal_floor", [
    (heavy_tailed(), 0.02, 0.1, 1.0),
    (case_control(2000, 100), 0.02, 0.02, 3.0),  # 5% cases, 4 expected case alleles
    (case_control(1000, 20), 0.05, 0.2, 3.0),  # 2% cases, 2 expected case alleles
], ids=["heavy-tailed", "cases-5pct", "cases-2pct"])
def test_lattice_tails_match_the_exact_distribution(a, maf, spa_bound, normal_floor):
    spa, normal = lattice_errors(a, hwe(maf))
    assert spa.size >= 10 and spa.max() < spa_bound
    assert normal.max() > normal_floor


@pytest.mark.parametrize("a, maf", [(case_control(2000, 100), 0.02), (heavy_tailed(), 0.02)],
                         ids=["cases-5pct", "heavy-tailed"])
def test_doubled_tails_are_twice_the_exact_one_sided_tail(a, maf):
    freqs = hwe(maf)
    low, dist = lattice(a, freqs)
    upper, lower = np.cumsum(dist[::-1])[::-1], np.cumsum(dist)
    mean = (CALLS @ freqs) * a.sum()
    errors = {"up": [], "down": []}
    for k in range(dist.size):
        x = low + k - 0.5 - mean  # continuity-corrected point below lattice value low + k
        for side, exact, point in (("up", upper[k], x), ("down", lower[k - 1] if k else 0.0, x)):
            if not 1e-7 <= exact <= 1e-2 or (side == "up") != (point > 0):
                continue
            doubled = spa_pvalue(np.array([point]), a, CALLS[None, :], freqs[None, :],
                                 two_sided="doubled")[0][0]
            errors[side].append(abs(np.log10(doubled / 2 / exact)))
    assert len(errors["up"]) >= 10
    assert max(max(e) for e in errors.values() if e) < 0.1


def test_doubled_tails_equal_distance_tails_for_a_symmetric_score():
    rng = np.random.default_rng(39)
    half = rng.normal(size=100)
    a = np.r_[half, -half]
    values = np.array([[-1.0, 0.0, 1.0, 0.0]])
    freqs = np.array([[0.25, 0.5, 0.25, 0.0]])
    u = np.array([2.5, -3.5]) * np.sqrt(0.5 * np.sum(a * a))
    distance = spa_pvalue(u, a, np.tile(values, (2, 1)), np.tile(freqs, (2, 1)))
    doubled = spa_pvalue(u, a, np.tile(values, (2, 1)), np.tile(freqs, (2, 1)), two_sided="doubled")
    np.testing.assert_allclose(doubled[0], distance[0], rtol=1e-9)
    with pytest.raises(ValueError, match="two_sided"):
        spa_pvalue(u, a, values, freqs, two_sided="equal")


def test_two_sided_tails_match_enumeration_with_real_coefficients_and_no_calls():
    rng = np.random.default_rng(38)
    n = 10
    a = rng.normal(size=n) * np.exp(rng.normal(0.0, 0.7, n))
    raw = np.array([0.0, 1.0, 2.0, 0.6])  # three calls and the no-call value
    freqs = np.array([0.7, 0.2, 0.05, 0.05])
    mean = raw @ freqs
    G = np.array(list(itertools.product(range(4), repeat=n)))
    prob = np.prod(freqs[G], axis=1)
    S = (raw[G] - mean) @ a
    sd = np.sqrt(np.sum(a * a) * (freqs @ (raw - mean) ** 2))
    errors = []
    for z in np.linspace(1.5, 4.5, 31):
        exact = prob[S >= z * sd].sum() + prob[S <= -z * sd].sum()
        if not 1e-6 <= exact <= 1e-1:
            continue
        approx = spa_pvalue(np.array([z * sd]), a, raw[None, :], freqs[None, :])[0][0]
        errors.append(abs(np.log10(approx / exact)))
    assert len(errors) >= 15
    assert max(errors) < 0.25 and np.median(errors) < 0.1


def test_symmetry_and_score_scaling():
    rng = np.random.default_rng(33)
    k, n = 6, 200
    a = rng.normal(size=n)
    values = np.tile(CALLS, (k, 1))
    freqs = np.tile(hwe(0.05), (k, 1))
    sd = np.sqrt(np.sum(a * a) * (freqs[0] @ (values[0] - values[0] @ freqs[0]) ** 2))
    u = sd * np.array([2.5, -3.0, 4.0, -5.0, 6.0, 7.5])
    p, log_p = spa_pvalue(u, a, values, freqs)
    assert np.all((p > 0) & (p < 1)) and np.all(np.isfinite(log_p))
    np.testing.assert_allclose(np.exp(log_p), p, rtol=1e-14)
    # Two-sided: negating the score, the coefficients or the genotype
    # values leaves the p-value unchanged.
    np.testing.assert_allclose(spa_pvalue(-u, a, values, freqs)[0], p, rtol=1e-12)
    np.testing.assert_allclose(spa_pvalue(u, -a, values, freqs)[0], p, rtol=1e-9)
    np.testing.assert_allclose(spa_pvalue(u, a, -values, freqs)[0], p, rtol=1e-9)
    # Frequencies are normalized, and var_ratio scales the scores first.
    np.testing.assert_allclose(spa_pvalue(u, a, values, 3 * freqs, var_ratio=0.8)[0],
                               spa_pvalue(u * np.sqrt(0.8), a, values, freqs)[0], rtol=1e-12)
    # The low-frequency allele skews the score: heavier tail on one side.
    assert not np.allclose(p, 2 * stats.norm.sf(np.abs(u) / sd), rtol=0.05)


def test_extreme_scores_and_scores_beyond_the_support():
    rng = np.random.default_rng(35)
    a = rng.uniform(0.5, 1.5, 400) * rng.choice([-1, 1], 400)
    freqs = np.array([0.99, 0.01, 0.0, 0.0])
    sd = np.sqrt(np.sum(a * a) * 0.0099)
    p, log_p = spa_pvalue(np.array([3.0, 8.0]) * sd, a, np.tile(CALLS, (2, 1)), np.tile(freqs, (2, 1)))
    assert np.all(np.isfinite(log_p)) and np.all((p > 0) & (p < 1))
    # A score beyond every attainable value has no tail: NaN, not zero.
    with pytest.warns(RuntimeWarning, match="beyond_support=1"):
        p, log_p = spa_pvalue(np.array([2.0 * np.sum(np.abs(a))]), a, CALLS[None, :], freqs[None, :])
    assert np.isnan(p[0]) and np.isnan(log_p[0])


def test_input_shapes_are_checked():
    with pytest.raises(ValueError, match="freqs"):
        spa_pvalue(np.ones(1), np.ones(5), np.zeros((1, 4)), np.ones((1, 3)))
    with pytest.raises(ValueError, match="frequencies"):
        spa_pvalue(np.ones(1), np.ones(5), np.zeros((1, 2)), np.array([[0.5, -0.5]]))


@pytest.mark.parametrize("two_sided", ["distance", "doubled"])
def test_spa_retries_after_newton_fails(two_sided):
    # The normal starting point is about 5e79, but the saddlepoint is near 184.
    args = ([0.5], [1.0], [[0.0, 1.0]], [[1.0, 1e-80]])
    expected = spa_pvalue(*args, two_sided=two_sided, _newton=False)
    assert np.isfinite(expected[1]).all()
    np.testing.assert_array_equal(spa_pvalue(*args, two_sided=two_sided), expected)


def test_spa_reports_unresolved_tail():
    # Rescaling pushes the root beyond the bracket search's range, too.
    with pytest.warns(RuntimeWarning, match="saddlepoint approximation failed for 1 score"):
        p, log_p = spa_pvalue([0.5e-12], [1e-12], [[0.0, 1.0]], [[1.0, 1e-80]])
    assert np.isnan(p).all() and np.isnan(log_p).all()


@pytest.mark.parametrize("two_sided", ["distance", "doubled"])
def test_zero_centered_score_has_unit_pvalue(two_sided):
    # Pooled scores are already centered. Include a point mass as well as a
    # nondegenerate null so zero does not depend on the root-search path.
    p, log_p = spa_pvalue([0., 0.], [1.], [[0., 1.], [0., 1.]],
                         [[.5, .5], [1., 0.]], two_sided=two_sided)
    np.testing.assert_array_equal(p, [1., 1.])
    np.testing.assert_array_equal(log_p, [0., 0.])


@pytest.mark.parametrize("two_sided", ["distance", "doubled"])
def test_conditional_binomial_fallback_centers_raw_score_once(two_sided):
    from mixmogam._spa import _binomial_spa

    # The raw score is 8 + G, G ~ Binomial(2, 1/2), so its mean is 9
    # and its support runs from 8 to 10. Both scores use the fallback; at
    # the edge both conventions give P(G = 0) + P(G = 2) = 2 P(G = 2).
    p, log_p = _binomial_spa([9., 10.], [1., 8.], [[.5, .5]] * 2,
                            [[True, False]] * 2, [1., 1.], two_sided=two_sided)
    np.testing.assert_allclose(p, [1., .5], rtol=1e-15)
    np.testing.assert_allclose(log_p, [0., np.log(.5)], rtol=1e-15)


def test_individual_genotype_cgf_matches_independent_binomial_formula():
    a = np.array([3., -2., 1., -4.])
    af = np.array([.02, .1, .4, .8])
    freqs = np.column_stack([(1 - af)**2, 2 * af * (1 - af), af**2])
    for t in (-.4, 0., .3):
        tilt = af * np.exp(t * a) / (1 - af + af * np.exp(t * a))
        expected = (np.sum(2 * (np.log1p(af * np.expm1(t * a)) - t * a * af)),
                    np.sum(2 * a * (tilt - af)), np.sum(2 * a * a * tilt * (1 - tilt)))
        np.testing.assert_allclose(_cgf(t, a, np.arange(3.), freqs), expected, atol=1e-12)


def test_ancestry_specific_tails_against_exact_null_convolution():
    from scipy import optimize, signal
    from mixmogam._spa import _binomial_spa
    sizes = np.array([10, 990, 800, 3200])
    coeff = np.array([99, -1, 4, -1])
    af = np.array([.02, .02, .4, .4])
    a, probabilities = np.repeat(coeff, sizes).astype(float), np.repeat(af, sizes)
    frequencies = np.stack([(1 - probabilities)**2, 2 * probabilities * (1 - probabilities),
                            probabilities**2], axis=-1)[None]
    exact, low = np.ones(1), 0
    for size, c, p in zip(sizes, coeff, af):
        mass = stats.binom.pmf(np.arange(2 * size + 1), 2 * size, p)
        if c < 0:
            mass = mass[::-1]
            low += 2 * size * c
        expanded = np.zeros(2 * size * abs(c) + 1)
        expanded[::abs(c)] = mass
        exact = signal.fftconvolve(exact, expanded)
    support = np.arange(exact.size) + low
    sd = np.sqrt(np.sum(2 * sizes * coeff**2 * af * (1 - af)))
    for level in (1e-3, 1e-4, 1e-5):
        cutoff = optimize.brentq(lambda u: spa_pvalue([u], a, [[0., 1., 2.]], frequencies)[0][0] - level,
                                  2 * sd, 15 * sd)
        # The specialized binomial path must represent the same score and
        # retain the independently calculated exact-null tail behavior.
        expected = np.sum(2 * probabilities * a)
        p = _binomial_spa([cutoff + expected], a, probabilities[None, :],
                          np.ones((1, a.size), dtype=bool), [0.], two_sided="distance")[0][0]
        assert p == pytest.approx(level, rel=1e-9)
        observed = exact[np.abs(support) >= cutoff].sum()
        # Integer scores make the cutoff discrete. The old pooled CGF
        # over-rejected 4.7-fold at 1e-4 despite an exact variance correction.
        assert .8 < observed / level < 1.2


def test_individual_probabilities_are_parallel_invariant_and_condition_on_missing_calls():
    _require_numba_threads(2)
    rng = np.random.default_rng(49)
    a = rng.normal(size=80)
    af = np.tile(np.linspace(.05, .5, 80), (3, 1))
    f = np.stack([(1 - af)**2, 2 * af * (1 - af), af**2], axis=-1)
    # Fixed genotype for one individual: neither its mean nor variance
    # should remain in the centred score distribution.
    f[:, 0] = [0., 1., 0.]
    u = np.array([6., -7., 8.])
    first = spa_pvalue(u, a, np.tile(np.arange(3.), (3, 1)), f)
    without = spa_pvalue(u - a[0], a[1:], np.tile(np.arange(3.), (3, 1)), f[:, 1:])
    np.testing.assert_allclose(first, without, rtol=1e-11)
    np.testing.assert_array_equal(first, spa_pvalue(u, a, np.tile(np.arange(3.), (3, 1)), f, n_threads=2))


@pytest.mark.parametrize("two_sided", ["distance", "doubled"])
@pytest.mark.parametrize("n_threads", [1, 2])
def test_conditional_binomial_spa_matches_four_point_oracle(two_sided, n_threads):
    if n_threads > 1:
        _require_numba_threads(n_threads)
    from mixmogam._spa import _binomial_spa
    rng = np.random.default_rng(1309)
    n, k = 120, 24
    a = np.exp(rng.normal(0, .7, n)) * rng.choice([-1., 1.], n)
    a[0] = 0
    af = rng.uniform(.5 / n, 1 - .5 / n, (k, n))
    af[:, :2] = [0.5 / n, 1 - 0.5 / n]
    called = rng.random((k, n)) > .1
    called[0] = False
    missing = rng.uniform(0., 2., k)
    freqs = np.stack([(1 - af)**2 * called, 2 * af * (1 - af) * called,
                      af**2 * called, ~called], axis=-1)
    values = np.column_stack([np.zeros(k), np.ones(k), np.full(k, 2.), missing])
    expected = np.einsum("rns,rs,n->r", freqs, values, a)
    variance = (2 * af * (1 - af) * called) @ (a * a)
    ratio = np.linspace(.5, 1.5, k)
    for z in (-12., -8., -2., 2., 8., 12.):
        score = expected + z * np.sqrt(variance)
        oracle = spa_pvalue(score, a, values, freqs, var_ratio=ratio, two_sided=two_sided)
        actual = _binomial_spa(score, a, af, called, missing, var_ratio=ratio,
                               two_sided=two_sided, n_threads=n_threads)
        np.testing.assert_allclose(actual, oracle, rtol=2e-10, atol=2e-10, equal_nan=True)


def test_binomial_cgf_agrees_with_closed_form():
    from scipy.special import expit
    from mixmogam._spa import _binomial_cgf
    a = np.array([-2., -.1, .2, 3., 0.])
    af = np.array([.001, .1, .5, .999, .3])
    called = np.array([True, False, True, True, True])
    for t in (-100., -1., -1e-6, 0., 1e-6, 1., 100.):
        x = t * a[called]
        p = af[called]
        aa = a[called]
        tilted = expit(np.log(p) - np.log1p(-p) + x)
        # logaddexp is a separate stable expression for the same CGF.
        k0 = np.sum(2 * (np.logaddexp(np.log1p(-p), np.log(p) + x) - p * x))
        expected = (k0, np.sum(2 * aa * (tilted - p)),
                    np.sum(2 * aa * aa * tilted * (1 - tilted)))
        np.testing.assert_allclose(_binomial_cgf(t, a, af, called), expected, atol=2e-13, rtol=1e-10)

    # Computing p_t * (1 - p_t) loses all curvature once p_t rounds to
    # one; expm1(-50) similarly rounds to -1 for the opposite tilt.
    for t in (-50., 50.):
        e = np.exp(-abs(t))
        curvature = 2 * e / (1 + e)**2
        actual = _binomial_cgf(t, np.ones(1), np.full(1, .5), np.ones(1, dtype=bool))
        assert actual[2] == pytest.approx(curvature, rel=1e-14)


@pytest.mark.parametrize("two_sided", ["distance", "doubled"])
def test_conditional_binomial_uses_four_point_oracle_at_support_boundary(two_sided):
    from mixmogam._spa import _binomial_spa, _support
    rng = np.random.default_rng(71)
    for _ in range(5):
        n = 40
        a = rng.normal(size=n)
        af = rng.uniform(.001, .999, (1, n))
        called = rng.random((1, n)) > .2
        missing = np.array([.7])
        values = np.array([[0., 1., 2., missing[0]]])
        freqs = np.stack([(1 - af)**2 * called, 2 * af * (1 - af) * called,
                          af**2 * called, ~called], axis=-1)
        normalized = freqs / freqs.sum(axis=-1, keepdims=True)
        center = np.einsum("ris,rs,i->r", normalized, values, a)[0]
        lower, upper = _support(a, values[0], normalized[0])
        for i, boundary in enumerate((lower, upper, -lower, -upper)):
            for offset in (-1e-12, 0., 1e-12):
                score = [center + boundary + offset]
                with np.errstate(invalid="ignore"):
                    # Boundary rows keep the bracket search of the saddlepoint.
                    expected = spa_pvalue(score, a, values, freqs, two_sided=two_sided,
                                          _newton=False)
                    actual = _binomial_spa(score, a, af, called, missing, two_sided=two_sided)
                if two_sided == "distance" or i < 2:
                    np.testing.assert_array_equal(actual, expected)
                else:
                    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-10, equal_nan=True)


def test_conditional_binomial_fallback_without_numba(numpy_fallback):
    from mixmogam import _spa
    fallback = numpy_fallback(_spa)
    rng = np.random.default_rng(508)
    n, k = 40, 4
    a = rng.normal(size=n)
    af = rng.uniform(.01, .99, (k, n))
    called = rng.random((k, n)) > .1
    missing = rng.uniform(0., 2., k)
    freqs = np.stack([(1 - af)**2 * called, 2 * af * (1 - af) * called,
                      af**2 * called, ~called], axis=-1)
    values = np.column_stack([np.zeros(k), np.ones(k), np.full(k, 2.), missing])
    expected = np.einsum("rns,rs,n->r", freqs, values, a)
    sd = np.sqrt((2 * af * (1 - af) * called) @ (a * a))
    score = expected + np.array([0., 2., -4., 8.]) * sd
    with np.errstate(invalid="ignore"):
        oracle = fallback.spa_pvalue(score, a, values, freqs)
        actual = fallback._binomial_spa(score, a, af, called, missing, n_threads=2)
    np.testing.assert_allclose(actual, oracle, rtol=1e-10, atol=1e-10, equal_nan=True)


@pytest.mark.numba
def test_parallel_rows_are_exact_on_the_requested_workers(monkeypatch):
    numba = pytest.importorskip("numba")
    if numba.config.NUMBA_NUM_THREADS < 2:
        pytest.skip("requires NUMBA_NUM_THREADS >= 2 before Python starts")
    from mixmogam import _vb
    rng = np.random.default_rng(36)
    a = rng.normal(size=300)
    values = np.tile(CALLS, (40, 1))
    freqs = np.column_stack([rng.dirichlet([20, 4, 1], 40), np.zeros(40)])
    u = rng.normal(0.0, 4.0, 40) * np.sqrt(np.sum(a * a) * 0.2)
    serial = spa_pvalue(u, a, values, freqs)
    requested, limit = [], _vb._numba_thread_limit

    def record(n_threads):
        requested.append(n_threads)
        return limit(n_threads)

    monkeypatch.setattr(_vb, "_numba_thread_limit", record)
    before = numba.get_num_threads()
    parallel = spa_pvalue(u, a, values, freqs, n_threads=2)
    assert requested == [2] and numba.get_num_threads() == before
    np.testing.assert_array_equal(parallel[0], serial[0])
    np.testing.assert_array_equal(parallel[1], serial[1])


@pytest.mark.numba
def test_cached_kernels_take_no_compiled_functions():
    """Numba recognizes a compiled function in a cached signature in no other
    process, so every run would compile the kernel again and grow the cache."""
    numba = pytest.importorskip("numba")
    from mixmogam import _spa
    a, u = np.linspace(-1.0, 1.0, 40), np.array([2.0])
    freqs = np.array([[0.5, 0.3, 0.1, 0.1]])
    for n_threads in (1, 2):
        spa_pvalue(u, a, CALLS[None], freqs, n_threads=n_threads)
        spa_pvalue(u, a, CALLS[None, :3], freqs[:, :3] / 0.9, n_threads=n_threads)
        _spa._binomial_spa(u, a, np.full((1, 40), 0.3), np.ones((1, 40), dtype=bool), np.zeros(1), n_threads=n_threads)
    cached = {name: f for name, f in vars(_spa).items() if isinstance(f, numba.core.dispatcher.Dispatcher)
              and isinstance(f._cache, numba.core.caching.FunctionCache)}
    assert {"_rows_general", "_rows_empirical4", "_rows_binomial"} <= set(cached)
    for name, f in cached.items():
        assert not any(isinstance(t, numba.types.Dispatcher) for signature in f.signatures for t in signature), name


@pytest.mark.numba
@pytest.mark.slow
def test_a_second_process_adds_nothing_to_the_compile_cache(tmp_path):
    pytest.importorskip("numba")
    script = """
import numpy as np
from mixmogam import gwas
from tests._helpers import ld_panel
G, gt = ld_panel(240, 80)
rng = np.random.default_rng(1)
y, X = rng.normal(size=240), rng.normal(size=(240, 1))
gwas(y, gt, X, method="hratt", sample_weights=rng.uniform(0.5, 2.0, 240))
gwas((y > 0.5).astype(float), gt, X, method="hratt", trait="binary")
"""
    files = []
    for _ in range(2):
        subprocess.run([sys.executable, "-c", script], check=True, cwd=Path(__file__).resolve().parents[1],
                       env=dict(os.environ, NUMBA_CACHE_DIR=str(tmp_path)))
        files.append(sorted(f.name for f in tmp_path.rglob("*.nbc")))
    assert files[0] and files[1] == files[0]


def test_empirical_four_point_cgf_matches_exact_enumeration_and_generic_oracle(monkeypatch, numpy_fallback):
    from mixmogam import _spa

    # Exact 64-state enumeration for three independent four-point draws.
    a = np.array([0.5, -1.25, 0.875])
    v = np.array([2.0, -1.0, 0.0, 0.5])
    p = np.array([0.125, 0.5, 0.125, 0.25])
    v = v - v @ p
    idx = np.array(list(itertools.product(range(4), repeat=len(a))))
    vals = v[idx] @ a
    mass = p[idx].prod(axis=1)
    for t in (-1.6, -0.125, 0.0, 0.55, 2.4):
        weighted = np.exp(t * vals) * mass
        norm = weighted.sum()
        mean = weighted @ vals / norm
        exact = np.array([np.log(norm), mean, weighted @ ((vals - mean) ** 2) / norm])
        observed = np.array(_spa._cgf_empirical4(t, a, v, p))
        np.testing.assert_allclose(observed, exact, atol=1e-13, rtol=1e-13)
        np.testing.assert_array_equal(observed[1:], _spa._cgf12_empirical4(t, a, v, p))

    # Direct bit-identity with generic _cgf/_cgf12 across zero slots, ties and zero weights.
    rng = np.random.default_rng(116)
    for k in range(100):
        pk = rng.dirichlet(np.ones(4))
        if k % 3:
            pk[k % 4] = 0.0
        pk /= pk.sum()
        vk = rng.normal(size=4)
        if k % 4 == 0:
            vk[0] = vk[1]
        vk -= pk @ vk
        ak = rng.standard_normal(53)
        ak[1] = 0.0
        tk = float(rng.uniform(-20.0, 20.0))
        assert np.array_equal(_spa._cgf_empirical4(tk, ak, vk, pk), _spa._cgf(tk, ak, vk, pk))
        assert np.array_equal(_spa._cgf12_empirical4(tk, ak, vk, pk), _spa._cgf12(tk, ak, vk, pk))

    # End-to-end spa_pvalue bit-identity across modes, solvers, threads and NumPy fallback.
    a_big = rng.normal(size=83)
    v_big = rng.normal(size=(32, 4))
    f_big = rng.dirichlet([0.25, 0.25, 0.25, 0.25], size=32)
    f_big[::2, 2] = 0.0
    v_big[2::3, 2] = v_big[2::3, 0]
    f_big /= f_big.sum(axis=1)[:, None]
    u = rng.normal(0.0, 2.0 * np.sqrt(a_big.size), 32)
    u[:4] = [0.0, 1e10, -1e10, 1e-4]
    for mode in ("distance", "doubled"):
        for newton in (False, True):
            got = spa_pvalue(u, a_big, v_big, f_big, two_sided=mode, _newton=newton)
            with monkeypatch.context() as patch:
                patch.setattr(_spa, "_rows_empirical4", _spa._rows_general)
                want = spa_pvalue(u, a_big, v_big, f_big, two_sided=mode, _newton=newton)
            assert got[0].tobytes() == want[0].tobytes() and got[1].tobytes() == want[1].tobytes()
    fallback = numpy_fallback(_spa)
    fb = fallback.spa_pvalue(u[:8], a_big, v_big[:8], f_big[:8])
    ref = spa_pvalue(u[:8], a_big, v_big[:8], f_big[:8])
    np.testing.assert_allclose(fb[0], ref[0], rtol=1e-13, atol=1e-13, equal_nan=True)
    np.testing.assert_allclose(fb[1], ref[1], rtol=1e-13, atol=1e-13, equal_nan=True)
