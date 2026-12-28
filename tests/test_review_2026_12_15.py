"""Regression tests for the 15 December 2026 methods and efficiency review
(outputs/reviews/mixmogam/2026-12-15-methods-efficiency)."""

from __future__ import annotations

import itertools
import sys
import tracemalloc
import types
import warnings
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import integrate, linalg, optimize

import mixmogam._chol as chol
import mixmogam.association as association
import mixmogam.scan as scan
import mixmogam.stepwise as stepwise
import mixmogam.twostep as twostep
from mixmogam import LMM, Genotypes, _packed, gwas, kinship
from mixmogam._binary import group_null_fits
from mixmogam._cg import ConvergenceError, SpectralPreconditioner
from mixmogam._chol import CholeskyREML
from mixmogam._loco import LocoGenotypes
from mixmogam._packed import PackedCalls
from mixmogam._relatedness import Relatedness, gls_stats
from mixmogam._spa import _binomial_spa, spa_pvalue
from mixmogam._thin import resolve_include
from mixmogam.io.phenofile import read_phenotypes
from mixmogam.io.plink import read_plink, write_plink
from mixmogam.kinship import GenotypeKinship
from mixmogam.ldscore import ld_scores, ldsc_calibration_ratio
from mixmogam.results import GwasResult
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2
from mixmogam.stepwise import mlmm
from mixmogam.simulate import simulate_genotypes
from mixmogam.twostep import _KOp, _loco_solve, _setup, hratt, structure_test

from .conftest import require_numba_threads


# ----------------------------------------------------------------------
# C1 sample-ID ownership and E4 spent GLS inverses
# ----------------------------------------------------------------------


FIELDS = ("p", "f_stat", "beta", "se", "af")
N, M = 200, 240


@pytest.fixture(scope="module")
def stream_panel():
    rng = np.random.default_rng(515)
    ids = np.array([f"id{i}" for i in range(N)])
    G = rng.binomial(2, 0.3, (N, M)).astype(np.int8)
    Gq = rng.binomial(2, 0.25, (N, 30)).astype(np.int8)
    y = rng.normal(size=N) + Gq[:, 0]
    return ids, G, Gq, y


def _genotypes(G, ids):
    return Genotypes(G, sample_ids=ids, chromosome=1 + np.arange(G.shape[1]) % 3)


def _assert_same(a, b):
    for f in FIELDS:
        np.testing.assert_array_equal(getattr(a, f), getattr(b, f), err_msg=f)


def _blocks(Gq, ids, reuse):
    """The query variants, then the same variants with rows and IDs reversed."""
    buf = ids.copy()
    yield _genotypes(Gq, buf)
    if reuse:
        buf[:] = buf[::-1].copy()      # the caller refills one ID buffer
    else:
        buf = buf[::-1].copy()
    yield _genotypes(Gq[::-1].copy(), buf)


@pytest.mark.parametrize("stored", [False, True], ids=["memory", "loaded"])
def test_c1_reused_id_buffer_reordered_block(stream_panel, stored, tmp_path):
    ids, G, Gq, y = stream_panel
    fit = hratt_step1(y, _genotypes(G, ids.copy()), heritability_method="he", random_state=0)
    if stored:
        fit.save(tmp_path / "s1.npz")
        fit = HrattStep1.load(tmp_path / "s1.npz")
    fresh = hratt_step2(fit, _blocks(Gq, ids, reuse=False))
    # Both blocks are the same variants with correctly labelled rows.
    for f in FIELDS:
        first, second = np.split(getattr(fresh, f), 2)
        np.testing.assert_array_equal(first, second, err_msg=f)
    _assert_same(hratt_step2(fit, _blocks(Gq, ids, reuse=True)), fresh)


@pytest.mark.parametrize("stored", [False, True], ids=["memory", "loaded"])
def test_c1_fit_owns_read_only_sample_ids(stream_panel, stored, tmp_path):
    ids, G, Gq, y = stream_panel
    fit = hratt_step1(y, _genotypes(G, ids.copy()), heritability_method="he", random_state=0)
    if stored:
        fit.save(tmp_path / "s1.npz")
        fit = HrattStep1.load(tmp_path / "s1.npz")
    out = fit.sample_ids
    with pytest.raises(ValueError):
        out[0] = "x"
    with pytest.raises(ValueError):
        out.flags.writeable = True
    np.testing.assert_array_equal(fit.sample_ids, ids)


def test_c1_training_id_mutation_does_not_relabel_fit(stream_panel):
    ids, G, Gq, y = stream_panel
    train_ids = ids.copy()
    gt = _genotypes(G, train_ids)
    fit = hratt_step1(y, gt, heritability_method="he", random_state=0)
    query = _genotypes(Gq, ids.copy())
    before = hratt_step2(fit, query)
    train_ids[:] = train_ids[::-1].copy()     # also gt.sample_ids
    _assert_same(hratt_step2(fit, query), before)
    np.testing.assert_array_equal(fit.sample_ids, ids)
    # The training object now labels its rows in reverse: step 2 must map
    # them like any other source, not take the fitting stream_panel's cached pass.
    _assert_same(hratt_step2(fit, gt), hratt_step2(fit, _genotypes(G[::-1].copy(), ids.copy())))


# ----------------------------------------------------------------------
# E4: fixed-gamma GLS needs only P w; the inverses are released.
def _gls_fixture(n=60, k=3, m=90):
    rng = np.random.default_rng(21)
    gt = Genotypes(rng.binomial(2, 0.3, (n, m)).astype(np.int8), chromosome=1 + np.arange(m) % k)
    st = _setup(rng.normal(size=n), gt, rng.normal(size=(n, 2)), 25, 4096)
    Wp = st.lg.project(rng.normal(size=(n, k)))
    i = np.r_[np.arange(0, n - 1, 3), np.arange(0, n - 2, 3), np.arange(30, 40)]
    j = np.r_[np.arange(1, n, 3), np.arange(2, n, 3), np.arange(31, 41)]
    keep = i < j
    rel = Relatedness(n, i[keep], j[keep], np.full(keep.sum(), 0.4))
    return st, Wp, rel


def test_e4_fixed_gamma_matches_dense_gls_and_keeps_no_inverses():
    st, Wp, rel = _gls_fixture()
    k = Wp.shape[1]
    sf, se, gamma = np.linspace(0.2, 0.3, k), np.linspace(0.8, 0.7, k), np.linspace(0.9, 1.1, k)
    cache = {}
    kw = dict(denominator="gamma", gamma=gamma, s_f=sf, s_e=se, cache=cache)
    first, again = gls_stats(st.lg, Wp, rel, **kw), gls_stats(st.lg, Wp, rel, **kw)
    assert cache["gls"][0] is None
    # Dense oracle: P = V^-1 - V^-1 Q (Q'V^-1 Q)^-1 Q'V^-1, V = s_e I + s_f R.
    I = np.eye(st.lg.n)
    Q, R = st.lg.Q, I + rel.Koff.toarray()
    Z = np.empty((st.lg.m, st.lg.n))
    for idx, _, Z64 in st.lg.wide_slices(st.lg.m):
        Z[idx] = Z64
    for g in range(k):
        Vi = linalg.inv(se[g] * I + sf[g] * R)
        P = Vi - Vi @ Q @ linalg.inv(Q.T @ Vi @ Q) @ Q.T @ Vi
        cols = st.lg.groups == g
        np.testing.assert_allclose(first["num"][cols], Z[cols] @ P @ Wp[:, g], rtol=1e-10, atol=0)
    np.testing.assert_array_equal(first["den"], gamma[st.lg.groups] * st.lg.zz)
    for key in ("chi2", "num", "den", "bphib"):
        np.testing.assert_array_equal(again[key], first[key])


def test_e4_step1_fit_releases_gls_inverses(stream_panel):
    ids, G, Gq, y = stream_panel
    gt = _genotypes(G, ids.copy())
    fam = np.arange(0, N - 2, 3)
    kw = dict(relatedness=(np.r_[fam, fam, fam + 1], np.r_[fam + 1, fam + 2, fam + 2],
                           np.full(3 * fam.size, 0.5)),
              relatedness_correction="gls", relatedness_options={"denominator": "gamma"},
              heritability_method="he", random_state=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = hratt_step1(y, gt, **kw)
        ref = hratt(y, gt, **kw)
        fitted = hratt_step2(fit, gt)
        streamed = hratt_step2(fit, _genotypes(G[::-1].copy(), ids[::-1].copy()))
    assert fit._cache["test"]["gls"][0] is None
    for f in ("p", "f_stat", "beta", "se"):
        np.testing.assert_array_equal(getattr(fitted, f), getattr(ref, f), err_msg=f)
        np.testing.assert_allclose(getattr(streamed, f), getattr(ref, f), rtol=3e-12, err_msg=f)


@pytest.mark.parametrize("denominator", ["exact", "gamma"])
def test_e4_oversized_cluster_message_names_max_cluster(denominator):
    st, Wp, rel = _gls_fixture()
    chain = Relatedness(st.lg.n, np.arange(st.lg.n - 1), np.arange(1, st.lg.n), np.full(st.lg.n - 1, 0.2))
    with pytest.raises(ValueError, match="max_cluster") as info:
        gls_stats(st.lg, Wp, chain, denominator=denominator, gamma=np.ones(Wp.shape[1]),
                  max_cluster=st.lg.n - 1)
    assert "denominator='gamma'" not in str(info.value)


# ----------------------------------------------------------------------
# M1 saddlepoint tails at and beyond the support edge
# ----------------------------------------------------------------------


SIDES = ["distance", "doubled"]


def enumerate_law(a, values, freqs):
    """Atoms and probabilities of S = sum_i a_i (x_i - E x_i) for independent
    x_i on ``values`` with probabilities ``freqs`` (shared (s,) or (n, s))."""
    f = np.broadcast_to(freqs, (a.size, values.size))
    idx = np.array(list(itertools.product(range(values.size), repeat=a.size)))
    S = ((values[idx] - f @ values) * a).sum(axis=1)
    prob = np.prod(f[np.arange(a.size), idx], axis=1)
    return S[prob > 0], prob[prob > 0]


def exact_p(S, prob, x, two_sided):
    tie = 1e-9 * (S.max() - S.min())  # atoms here are far apart; this absorbs rounding
    if two_sided == "distance":
        return prob[S >= abs(x) - tie].sum() + prob[S <= -abs(x) + tie].sum()
    return min(1.0, 2 * (prob[S >= x - tie].sum() if x > 0 else prob[S <= x + tie].sum()))


def run(call):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p, log_p = call()
    return p[0], log_p[0], [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)]


def check_edges(S, prob, two_sided, call):
    """At the far edge (the near one for doubled tails, whose opposite tail
    is not added): exact to rounding; just inside: a saddlepoint result;
    beyond: NaN with one warning."""
    width = S.max() - S.min()
    edges = [S.max(), S.min()]
    if two_sided == "distance":  # the far edge: the opposite tail at -x is empty
        edges = [max(edges, key=abs)]
    for edge in edges:
        out = np.sign(edge)
        exact = exact_p(S, prob, edge, two_sided)
        for x in (edge, edge * (1 + 2.0**-50), edge * (1 - 2.0**-50)):
            p, log_p, caught = run(lambda: call(x))
            assert p == pytest.approx(exact, rel=1e-12) and log_p == pytest.approx(np.log(exact), rel=1e-12)
            assert caught == []
        p, log_p, caught = run(lambda: call(edge - out * 1e-6 * width))
        # The exact tail there is still the edge atom; the smooth
        # approximation of a lattice law is coarse this close to it.
        assert np.isfinite(log_p) and caught == [] and abs(np.log10(p / exact)) < 1
        p, log_p, caught = run(lambda: call(edge + out * 1e-6 * width))
        assert np.isnan(p) and np.isnan(log_p)
        assert len(caught) == 1 and "beyond_support=1" in caught[0]


# Six samples, one with a_i = 0; a tied support value split over two slots.
A = np.array([1.3, -0.7, 0.0, 2.1, -1.9, 0.4])
VALUES = np.array([0.0, 1.0, 2.0, 2.0])
FREQS = np.array([0.5, 0.3, 0.1, 0.1])
# Per-sample laws on 0/1/2; the fourth sample is a point mass.
COND = np.array([[0.6, 0.3, 0.1], [0.2, 0.5, 0.3], [0.8, 0.15, 0.05], [0.0, 1.0, 0.0],
                 [0.3, 0.4, 0.3], [0.5, 0.25, 0.25]])


@pytest.mark.parametrize("newton", [False, True])
@pytest.mark.parametrize("two_sided", SIDES)
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_m1_pooled_edges_match_enumeration(sign, two_sided, newton):
    a = sign * A
    S, prob = enumerate_law(a, VALUES, FREQS)
    check_edges(S, prob, two_sided, lambda x: spa_pvalue([x], a, [VALUES], [FREQS],
                                                         two_sided=two_sided, _newton=newton))


@pytest.mark.parametrize("newton", [False, True])
@pytest.mark.parametrize("two_sided", SIDES)
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_m1_conditional_edges_match_enumeration(sign, two_sided, newton):
    a = sign * A
    values = np.arange(3.0)
    S, prob = enumerate_law(a, values, COND)
    center = a @ (COND @ values)  # spa_pvalue centers the raw score
    check_edges(S, prob, two_sided, lambda x: spa_pvalue([x + center], a, [values], COND[None],
                                                         two_sided=two_sided, _newton=newton))


@pytest.mark.parametrize("two_sided", SIDES)
def test_m1_numpy_fallback_edges_match_enumeration(numpy_fallback, two_sided):
    from mixmogam import _spa

    fallback = numpy_fallback(_spa)
    S, prob = enumerate_law(A, VALUES, FREQS)
    check_edges(S, prob, two_sided, lambda x: fallback.spa_pvalue([x], A, [VALUES], [FREQS],
                                                                  two_sided=two_sided))


@pytest.mark.parametrize("two_sided", SIDES)
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_m1_binomial_edges_with_a_missing_call_match_enumeration(sign, two_sided):
    a = sign * np.array([1.1, -2.3, 0.0, 0.6, 1.7, -0.9, 3.0])
    af = np.array([0.1, 0.35, 0.5, 0.2, 0.05, 0.6, 0.3])
    called = np.array([True, True, True, True, True, True, False])
    missing = 0.8  # the uncalled sample's fixed mean-imputed value
    law = np.column_stack([(1 - af)**2, 2 * af * (1 - af), af**2, np.zeros(7)])
    law[~called] = [0.0, 0.0, 0.0, 1.0]
    values = np.array([0.0, 1.0, 2.0, missing])
    S, prob = enumerate_law(a, values, law)
    center = a @ (law @ values)
    check_edges(S, prob, two_sided, lambda x: _binomial_spa([x + center], a, af[None], called[None],
                                                            [missing], two_sided=two_sided))


@pytest.mark.parametrize("newton", [False, True])
@pytest.mark.parametrize("both", [True, False])
def test_m1_tail_kernels_return_the_exact_log_edge_mass(both, newton):
    # The binomial kernel's edges are otherwise routed to the four-point law.
    from mixmogam import _spa

    a = np.array([1.3, -0.7, 0.0, 2.1, -1.9, 0.4])
    af = np.array([0.1, 0.35, 0.5, 0.2, 0.05, 0.6])
    called = np.array([True, True, True, False, True, True])
    law = np.column_stack([(1 - af)**2, 2 * af * (1 - af), af**2, ~called])
    law[:, :3] *= called[:, None]
    values = np.array([0.0, 1.0, 2.0, 1.0])  # a missing call imputed to 1 ties with a call of 1
    S, prob = enumerate_law(a, values, law)
    pooled = VALUES - VALUES @ FREQS
    S_pooled, prob_pooled = enumerate_law(a, VALUES, FREQS)
    kernels = [((_spa._binomial_cgf, _spa._binomial_cgf12, _spa._binomial_support, _spa._binomial_endpoint),
                af[None], called[None], S, prob),
               ((_spa._cgf, _spa._cgf12, _spa._support, _spa._endpoint), values[None], law[None],
                S, prob),
               ((_spa._cgf_empirical4, _spa._cgf12_empirical4, _spa._support, _spa._endpoint),
                pooled[None], FREQS[None], S_pooled, prob_pooled)]
    for functions, v, f, S_k, prob_k in kernels:
        width = S_k.max() - S_k.min()
        for edge in (S_k.max(), S_k.min()):
            mass = prob_k[np.abs(S_k - edge) <= 1e-9 * width].sum()
            out = np.sign(edge)
            for x, want in ((edge, np.log(mass)), (edge + out * 1e-6 * width, -np.inf),
                            (edge - out * 1e-6 * width, np.nan)):
                rstar, rlo, exact, elo = (np.full(1, 7.0) for _ in range(4))
                _spa._rows(*functions, a, v, f, np.array([x]), np.array([prob_k @ S_k**2]),
                           rstar, rlo, exact, elo, both, newton)
                if both and x < 0:  # the requested score's own tail is the lower one
                    rstar, exact = rlo, elo
                if np.isnan(want):
                    assert np.isnan(exact[0]) and np.isfinite(rstar[0])
                else:
                    assert np.isnan(rstar[0]) and exact[0] == pytest.approx(want, rel=1e-12)


@pytest.mark.parametrize("newton", [False, True])
@pytest.mark.parametrize("two_sided", SIDES)
def test_m1_atoms_within_the_edge_tolerance_are_not_the_edge(two_sided, newton):
    # Coefficients of -1e-14 put atoms 1e-14 apart below the upper edge,
    # inside its rounding tolerance (3.5e-14). The tail at such an atom
    # includes the atoms above it: the edge mass alone was 37-93x too small.
    from fractions import Fraction

    a = np.r_[1.0, 1.0, -0.5, -0.5, np.full(8, -1e-14)]
    atoms = {}
    for c in itertools.product((Fraction(-1, 2), Fraction(1, 2)), repeat=a.size):
        s = sum(Fraction(ai) * ci for ai, ci in zip(a, c))
        atoms[s] = atoms.get(s, 0) + Fraction(1, 2**a.size)
    top = max(atoms)
    for j in (0, 2, 3):  # j of the tiny coefficients' samples off their extreme
        atom = top - j * Fraction(1e-14)
        x = float(atom)
        upper = float(sum(m for s, m in atoms.items() if s >= atom))  # a symmetric law
        exact = 2 * upper
        p, log_p, caught = run(lambda: spa_pvalue([x], a, [[0.0, 1.0]], [[0.5, 0.5]],
                                                  two_sided=two_sided, _newton=newton))
        if j == 0:
            assert p == pytest.approx(exact, rel=1e-12) and caught == []
        elif np.isnan(p):  # the bracket search cannot resolve a root this close
            assert len(caught) == 1 and "unresolved_root=1" in caught[0]
        else:
            assert caught == [] and abs(np.log10(p / exact)) < 1


@pytest.mark.parametrize("newton", [False, True])
@pytest.mark.parametrize("two_sided", SIDES)
def test_m1_one_case_edges_in_closed_form(two_sided, newton):
    # The review's case: one case among n and a two-point empirical law. At
    # the upper edge the case carries the allele and no control does.
    for n in (128, 400):
        a = np.r_[1.0, np.zeros(n - 1)] - 1 / n
        upper = -np.log(n) + (n - 1) * np.log1p(-1 / n)
        lower = np.log1p(-1 / n) - (n - 1) * np.log(n)  # p underflows at n = 400
        for x, own in ((1 - 1 / n, upper), (-(1 - 1 / n), lower)):
            want = np.logaddexp(upper, lower) if two_sided == "distance" else np.log(2) + own
            p, log_p, caught = run(lambda: spa_pvalue([x], a, [[0, 1, 0, 0]], [[n - 1, 1, 0, 0]],
                                                      two_sided=two_sided, _newton=newton))
            assert log_p == pytest.approx(want, rel=1e-12) and caught == []
            assert p == pytest.approx(np.exp(want), rel=1e-12, abs=0)


def test_m1_invalid_rescaling_and_unresolved_roots_are_unavailable():
    a = np.array([1.3, -0.7, 2.1, -1.9, 0.4])
    ratio = np.array([np.nan, np.inf, 0.0, -1.0, 1.0])
    with pytest.warns(RuntimeWarning) as caught:
        p, log_p = spa_pvalue(np.full(5, 2.5), a, np.tile(VALUES, (5, 1)), np.tile(FREQS, (5, 1)),
                              var_ratio=ratio)
    assert np.isnan(p[:4]).all() and np.isnan(log_p[:4]).all() and np.isfinite(log_p[4])
    assert [str(w.message) for w in caught] == [
        "saddlepoint approximation failed for 4 score(s) (invalid_rescaling=4); their p-values are NaN"]
    status = np.full(5, -1, dtype=np.int8)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # a caller that takes the codes gets no warning
        spa_pvalue(np.full(5, 2.5), a, np.tile(VALUES, (5, 1)), np.tile(FREQS, (5, 1)),
                   var_ratio=ratio, _status=status)
        np.testing.assert_array_equal(status, [1, 1, 1, 1, 0])
        spa_pvalue([0.5e-12], [1e-12], [[0.0, 1.0]], [[1.0, 1e-80]], _status=status[:1])
    assert status[0] == 2  # the root lies beyond the bracket search


def test_m1_saddlepoint_tails_never_keep_the_normal_tail():
    from mixmogam.twostep import _saddlepoint_tails

    chi2 = np.array([1.0, 30.0, 40.0, 50.0])
    log_p = np.array([-800.0, np.nan, -9.0])  # an underflowed but exact tail is a result

    p, out, n_spa = _saddlepoint_tails(chi2, 2.0, lambda idx: (np.exp(log_p), log_p))
    assert p[1] == 0.0 and np.isfinite(out[1]) and out[1] > 1000
    assert np.isnan(p[2]) and np.isnan(out[2])
    assert p[3] == pytest.approx(np.exp(-9.0), rel=1e-14) and n_spa == 2
    assert p[0] == pytest.approx(0.3173105, rel=1e-6)  # below the threshold: normal tail


def test_m1_concatenated_results_sum_unavailable_tails():
    from mixmogam.results import GwasResult

    def part(k, beyond):
        return GwasResult(chromosome=np.ones(k), position=np.arange(k), p=np.full(k, 0.5),
                          variant_ids=np.arange(k).astype(str), n=10,
                          extra={"n_spa": 1, "spa_unavailable": {"invalid_rescaling": 0, "unresolved_root": 1,
                                                                 "beyond_support": beyond}})
    whole = GwasResult.concat([part(2, 1), part(3, 2)])
    assert whole.extra["spa_unavailable"] == {"invalid_rescaling": 0, "unresolved_root": 2,
                                              "beyond_support": 3}


def test_m1_public_beyond_support_is_nan_counted_and_warned():
    # One case among 128 in a sibling trio; the test marker is the outcome,
    # so its score sits at the support's edge. Relatedness rescales it past
    # the edge, where the normal tail gave 6.8e-30 with n_spa = 0 and no warning.
    from mixmogam import Genotypes
    from mixmogam.steps import hratt_step1, hratt_step2

    n = 128
    y = (np.arange(n) < 1).astype(float)
    # Seed 44 stays below the z <= 3 structure gate for the exact-test control (seed 42 randomly hit z = 3.55).
    g = np.random.default_rng(44).binomial(2, 0.5, (n, 384)).astype("i1")
    g[0] = 1
    gt = Genotypes(g, chromosome=1 + np.arange(384) % 3)
    marker = Genotypes(y[:, None].astype("i1"), chromosome=[1])
    for relatives in (([0, 0, 1], [1, 2, 2], [0.5, 0.5, 0.5]), None):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fit = hratt_step1(y, gt, trait="binary", heritability_method="he", relatedness=relatives,
                              random_state=0)
            res = hratt_step2(fit, marker)
        failed = [str(w.message) for w in caught if "saddlepoint approximation failed" in str(w.message)]
        unavailable = res.extra.get("spa_unavailable")
        if relatives is None:  # One case among 128 exchangeable carriers and noncarriers.
            assert res.p[0] == pytest.approx(1 / 128)
            assert res.extra["n_exact"] == 1 and res.extra["n_spa"] == 0 and failed == []
            assert unavailable == {"invalid_rescaling": 0, "unresolved_root": 0, "beyond_support": 0}
        else:
            assert np.isnan(res.p[0]) and np.isnan(res.f_stat[0]) and res.extra["n_spa"] == 0
            assert unavailable == {"invalid_rescaling": 0, "unresolved_root": 0, "beyond_support": 1}
            assert len(failed) == 1 and "beyond_support=1" in failed[0]


@pytest.mark.parametrize("to_file", [False, True])
def test_m1_streamed_step2_warns_once_with_the_total(tmp_path, to_file):
    # Two cases among 128 with a covariate: variance rescaling puts two
    # scores past the support. In 40-variant blocks they fall in different
    # blocks, whose per-block warnings had read "1 score(s)" once.
    n = 128
    rng = np.random.default_rng(550)
    y = (np.arange(n) < 2).astype(float)
    G = rng.binomial(2, .3, (n, 384)).astype(np.int8)
    G[:, 0] = y
    X = rng.normal(size=(n, 1))
    chrom = 1 + np.arange(384) % 3
    gt = Genotypes(G, chromosome=chrom)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = hratt_step1(y, gt, X=X, trait="binary", random_state=0)
    source = Genotypes(G.copy(), sample_ids=gt.sample_ids.copy(), chromosome=chrom)
    out = tmp_path / "s2.csv" if to_file else None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = hratt_step2(fit, source, chunk_bytes=32 * 40, out=out)
    failed = [str(w.message) for w in caught if "saddlepoint approximation failed" in str(w.message)]
    if to_file:
        p = np.genfromtxt(out, delimiter=",", names=True)["p"]
    else:
        p = res.p
        assert res.extra["spa_unavailable"]["beyond_support"] == 2
    nan = np.flatnonzero(np.isnan(p))
    assert nan.size == 2 and nan[0] // 40 != nan[1] // 40
    assert failed == ["saddlepoint approximation failed for 2 score(s) (beyond_support=2); "
                      "their p-values are NaN"]


@pytest.mark.parametrize("route", ["streamed", "exact", "hratt"])
def test_m1_unavailable_tail_warning_points_at_the_caller(route):
    # The warning pointed into mixmogam on the step-1 panel's exact pass and
    # in hratt(), where the default filter registers it per library line.
    n = 128
    rng = np.random.default_rng(550)
    y = (np.arange(n) < 2).astype(float)
    G = rng.binomial(2, .3, (n, 384)).astype(np.int8)
    G[:, 0] = y
    X = rng.normal(size=(n, 1))
    chrom = 1 + np.arange(384) % 3
    gt = Genotypes(G, chromosome=chrom)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = None if route == "hratt" else hratt_step1(y, gt, X=X, trait="binary", random_state=0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if route == "hratt":
            hratt(y, gt, X=X, trait="binary", random_state=0)
        elif route == "exact":
            hratt_step2(fit, gt)
        else:
            hratt_step2(fit, Genotypes(G.copy(), sample_ids=gt.sample_ids.copy(), chromosome=chrom),
                        chunk_bytes=32 * 40)
    failed = [w for w in caught if "saddlepoint approximation failed" in str(w.message)]
    assert failed and {w.filename for w in failed} == {__file__}


# ----------------------------------------------------------------------
# M2 undefined LD pairs and M3 jackknife ties
# ----------------------------------------------------------------------


def _m2_panel(packed):
    # Two chromosomes of 40 sorted positions. Zero-variance variants sit on
    # both sides of the 8-variant target tiles and inside every window:
    # monomorphic (0, 2, all missing but one call) and one equal to a covariate.
    rng = np.random.default_rng(15)
    n, M = 160, 80
    G = rng.binomial(2, rng.uniform(0.1, 0.5, M), size=(n, M)).astype(np.int8)
    absorbed = rng.binomial(2, 0.3, n).astype(np.int8)
    zero = np.array([7, 8, 15, 16, 23, 47, 48, 63])
    G[:, [7, 47]] = 0
    G[:, [8, 63]] = 2
    G[:, 16] = -1
    G[0, 16] = 1
    G[:, [15, 23, 48]] = absorbed[:, None]
    X = np.column_stack([np.ones(n), absorbed, rng.normal(size=n)])
    Q = np.linalg.qr(X)[0]
    chrom = np.repeat([1, 2], M // 2)
    pos = np.tile(np.arange(M // 2) * 1000, 2)
    valid = np.setdiff1d(np.arange(M), zero)

    def lg(cols):
        gt = Genotypes(G[:, cols], chromosome=chrom[cols], position=pos[cols], packed=packed)
        return LocoGenotypes(gt, chrom[cols] - 1, Q, block=16, dtype=np.float64)

    return n, G, Q, chrom, pos, zero, valid, lg


@pytest.mark.parametrize("packed", [False, True])
def test_m2_zero_variance_neighbours_leave_ld_scores_unchanged(packed):
    n, G, Q, chrom, pos, zero, valid, lg = _m2_panel(packed)
    full = lg(np.arange(G.shape[1]))
    assert np.all(full.zz[zero] == 0) and np.all(full.zz[valid] > 0)
    ell = ld_scores(full, window_bp=5000, block=8)
    # Oracle: bias-adjusted r^2 summed over the informative variants only,
    # from covariate-projected genotypes formed here.
    Z = G[:, valid].astype(np.float64)
    Z -= Q @ (Q.T @ Z)
    R2 = (Z.T @ Z) ** 2 / np.outer(np.sum(Z * Z, 0), np.sum(Z * Z, 0))
    c, p = chrom[valid], pos[valid]
    near = (c[:, None] == c[None, :]) & (np.abs(p[:, None] - p[None, :]) <= 5000)
    oracle = np.sum(np.where(near, R2 - (1.0 - R2) / (n - Q.shape[1] - 1), 0.0), axis=1)
    np.testing.assert_allclose(ell[valid], oracle, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(ell[valid], ld_scores(lg(valid), window_bp=5000, block=8),
                               rtol=1e-12, atol=1e-12)
    # A zero-variance variant has no correlation with anything, itself included.
    assert np.all(np.isnan(ell[zero]))


def test_m2_bolt_calibration_route_ignores_constant_markers():
    # The review's panel: 300 constant markers on chromosome 1 had pushed
    # the LD-score CV from 0.045 to 0.35, past the 0.2 switch to LDSC.
    rng = np.random.default_rng(42)
    n, m = 512, 768
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    y = G[:, [0, 265, 580]] @ np.array([0.65, 0.55, -0.5]) + rng.normal(size=n)
    fits = []
    for extra in (0, 300):
        gt = Genotypes(np.column_stack([G, np.zeros((n, extra), np.int8)]), packed=True,
                       chromosome=np.r_[np.repeat([1, 2, 3], 256), np.ones(extra, int)],
                       position=1 + np.arange(m + extra))
        fits.append(gwas(y, gt, method="bolt", random_state=0))
    clean, augmented = fits
    assert clean.extra["use_mixture"] and augmented.extra["use_mixture"]
    # float32 LD sums: the wider panel changes the BLAS reduction order (7e-8 on Linux CI)
    assert augmented.extra["ld_score_cv"] == pytest.approx(clean.extra["ld_score_cv"], rel=1e-6)
    assert augmented.extra["calibration_method"] == clean.extra["calibration_method"]


@pytest.mark.parametrize("tiled", [False, True])
@pytest.mark.parametrize("subset", [False, True])
def test_m2_sibling_structure_test_ignores_snps_without_variance(monkeypatch, tiled, subset):
    # The structure test had scored every pair of a SNP without variance
    # as r^2 = 0. With every SNP selected, adding such SNPs (a third of the
    # panel) must leave the statistic of the informative ones unchanged.
    rng = np.random.default_rng(21)
    n, m = 300, 160
    G = np.ascontiguousarray(simulate_genotypes(n=n, m=m, n_pop=2, pop_fst=0.1, seed=21).T)
    chrom = np.repeat([1, 2, 3, 4], m // 4)
    absorbed = rng.binomial(2, 0.4, n).astype(np.int8)
    inside = np.sort(rng.choice(n, 200, replace=False))
    if subset:  # SNPs constant within the subset, variable outside it
        X, samples = None, inside
        extra = np.ones((n, 80), np.int8)
        extra[np.setdiff1d(np.arange(n), inside)] = rng.binomial(2, 0.5, (n - inside.size, 80))
    else:  # monomorphic SNPs and SNPs equal to a covariate
        X, samples = np.column_stack([absorbed, rng.normal(size=n)]), None
        extra = np.column_stack([np.zeros((n, 30), np.int8), np.full((n, 30), 2, np.int8),
                                 np.repeat(absorbed[:, None], 20, axis=1)])
    where = np.sort(rng.choice(m + 80, 80, replace=False))
    order = np.argsort(np.r_[np.setdiff1d(np.arange(m + 80), where), where], kind="stable")
    G_all = np.column_stack([G, extra])[:, order]
    chrom_all = np.r_[chrom, rng.integers(1, 5, 80)][order]
    y = rng.normal(size=n)
    if tiled:
        monkeypatch.setattr(twostep, "_STRUCTURE_WORK_BYTES", 8 * (m + 80) * 70)
    out = {}
    for name, g, c in (("clean", G, chrom), ("with", G_all, chrom_all)):
        gt = Genotypes(g, chromosome=c, position=1 + np.arange(c.size))
        st = _setup(y, gt, X, 25, 64)
        out[name] = structure_test(st, c.size, np.random.default_rng(5), samples=samples)
    assert out["clean"]["strong"] and out["with"]["strong"]
    assert out["with"]["excess"] == pytest.approx(out["clean"]["excess"], rel=1e-9)
    assert out["with"]["z"] == pytest.approx(out["clean"]["z"], rel=1e-9)


@pytest.mark.parametrize("tiled", [False, True])
@pytest.mark.parametrize("model", ["intercept", "covariates", "constant_in_subset", "weighted"])
def test_m2_sibling_structure_test_on_a_subset_is_the_subset_alone(monkeypatch, tiled, model):
    # The covariates were projected on every sample only: within the subset
    # each SNP kept part of its covariate fit, and SNPs constant in the
    # subset kept nothing else, so on an unstructured panel with one noise
    # covariate they correlated perfectly and the test called structure
    # strong. Restricted to samples, the test must equal the subset alone,
    # to the float32 rounding of the rows each setup standardizes.
    rng = np.random.default_rng(31)
    n, m = 400, 600
    maf = np.where(rng.random(m) < 0.5, rng.uniform(0.001, 0.004, m), rng.uniform(0.05, 0.5, m))
    G = rng.binomial(2, maf, (n, m)).astype(np.int8)
    G = G[:, G.std(axis=0) > 0]
    m = G.shape[1]
    chrom = np.sort(rng.integers(1, 6, m))
    inside = np.sort(rng.choice(n, 250, replace=False))
    assert np.sum(G[inside].std(axis=0) == 0) > 20  # rare variants carried only outside
    y = rng.normal(size=n)
    X, X_alone, w = None, None, None
    if model in ("covariates", "constant_in_subset"):
        X = rng.normal(size=(n, 2))
        X_alone = X[inside]
        if model == "constant_in_subset":
            X[inside, 1] = 0.0
            X_alone = X[inside][:, :1]
    elif model == "weighted":
        w = rng.uniform(0.5, 2.0, n)
    if tiled:
        monkeypatch.setattr(twostep, "_STRUCTURE_WORK_BYTES", 8 * m * 90)
    st = _setup(y, Genotypes(G, chromosome=chrom, position=1 + np.arange(m)), X, 25, 64,
                sample_weights=w)
    full = structure_test(st, m, np.random.default_rng(5), samples=inside)
    alone = _setup(y[inside], Genotypes(G[inside], chromosome=chrom, position=1 + np.arange(m)),
                   X_alone, 25, 64, sample_weights=None if w is None else w[inside])
    alone = structure_test(alone, m, np.random.default_rng(5))
    assert not full["strong"]
    assert full["n_snps"] == alone["n_snps"]
    assert full["excess"] == pytest.approx(alone["excess"], abs=1e-6)
    assert full["z"] == pytest.approx(alone["z"], rel=1e-5)


def _subset_constant_panel(model):
    """An unstructured panel plus 40 SNPs carried only outside a subset, with
    small working weights outside it; their positions in the merged panel."""
    rng = np.random.default_rng(41)
    n, m = 600, 400
    inside = np.sort(rng.choice(n, 500, replace=False))
    outside = np.setdiff1d(np.arange(n), inside)
    G = rng.binomial(2, rng.uniform(0.1, 0.5, m), (n, m)).astype(np.int8)
    extra = np.zeros((n, 40), np.int8)
    for j in range(40):  # carried by five samples outside the subset only
        extra[rng.choice(outside, 5, replace=False), j] = 1
    chrom = np.repeat([1, 2, 3, 4], m // 4)
    chrom_all = np.r_[chrom, 1 + np.arange(40) % 4]
    order = np.argsort(chrom_all, kind="stable")
    G_all, chrom_all = np.column_stack([G, extra])[:, order], chrom_all[order]
    if model in ("weights", "tiny_weights"):
        w = rng.uniform(0.5, 2.0, n)
        w[outside] *= 0.05 if model == "weights" else 1e-5
        y, X, options = rng.normal(size=n), None, {"sample_weights": w}
    else:  # a covariate that leaves almost no working weight outside the subset
        x = rng.normal(0.0, 0.3, n)
        x[outside] -= 6.0
        y = (rng.random(n) < 1.0 / (1.0 + np.exp(1.0 - x))).astype(float)
        X, options = x[:, None], {"trait": "binary"}
    panels = {"clean": (G, chrom), "with": (G_all, chrom_all)}
    return inside, panels, y, X, options, np.flatnonzero(order >= m)


@pytest.mark.parametrize("model", ["weights", "binary", "tiny_weights"])
@pytest.mark.parametrize("tiled", [False, True])
def test_m2_sibling_subset_constant_snps_are_left_out_under_unequal_weights(monkeypatch, tiled, model):
    # Validity within the subset was judged on the stored rows, row-scaled
    # and rounded to float32 before the covariates were removed. With small
    # working weights outside the subset, SNPs constant on it kept that
    # rounding as "variance", correlated through the shared weights, and an
    # unstructured panel read strong. Adding them must change nothing.
    inside, panels, y, X, options, _ = _subset_constant_panel(model)
    if tiled:
        monkeypatch.setattr(twostep, "_STRUCTURE_WORK_BYTES", 8 * panels["with"][1].size * 90)
    out = {}
    for name, (g, c) in panels.items():
        st = _setup(y, Genotypes(g, chromosome=c, position=1 + np.arange(c.size)), X, 25, 64, **options)
        out[name] = structure_test(st, c.size, np.random.default_rng(5), samples=inside)
    assert not out["with"]["strong"]
    assert out["with"]["excess"] == pytest.approx(out["clean"]["excess"], rel=1e-9)
    assert out["with"]["z"] == pytest.approx(out["clean"]["z"], rel=1e-9)


@pytest.mark.parametrize("model", ["weights", "binary", "tiny_weights"])
@pytest.mark.parametrize("tiled", [False, True])
def test_m2_sibling_only_near_constant_snps_decode_their_calls(monkeypatch, tiled, model):
    # Judging every SNP on its exact calls decoded the panel a second time
    # (+53% on the structure test). A residue more than 1e3 times the stored
    # rows' rounding proves variation; only the rest are decoded again.
    inside, panels, y, X, options, extras = _subset_constant_panel(model)
    if tiled:
        monkeypatch.setattr(twostep, "_STRUCTURE_WORK_BYTES", 8 * panels["with"][1].size * 90)
    judged, exact = [], twostep._varies_within
    monkeypatch.setattr(twostep, "_varies_within", lambda lg, sel, *a: judged.append(sel.copy()) or exact(lg, sel, *a))
    for name, (g, c) in panels.items():
        judged.clear()
        st = _setup(y, Genotypes(g, chromosome=c, position=1 + np.arange(c.size)), X, 25, 64, **options)
        structure_test(st, c.size, np.random.default_rng(5), samples=inside)
        sent = np.concatenate(judged) if judged else np.zeros(0, np.int64)
        if name == "clean":
            assert sent.size == 0
        else:
            assert sent.size >= 30 and np.isin(sent, extras).all()


@pytest.mark.parametrize("tiled", [False, True])
def test_m2_sibling_snps_equal_to_a_covariate_on_the_subset_are_left_out(monkeypatch, tiled):
    # Equal to a covariate on the subset and, outside it, off only by one
    # no-call imputed within 5e-4 of the call: the full-sample projection
    # removes almost all of the row, so its float32 rounding there was large
    # next to what is left and passed the screen as variance.
    r = np.random.default_rng(9)
    n, inside = 2000, np.arange(1500)
    g = r.binomial(2, 0.5, n).astype(np.int8)
    while g.sum() != n + 1 or g[-1] != 1:
        g = r.binomial(2, 0.5, n).astype(np.int8)
    snp = g.copy()
    snp[-1] = -1
    G = r.binomial(2, 0.3, (n, 200)).astype(np.int8)
    X, y = np.column_stack([g.astype(float), r.normal(size=n)]), r.normal(size=n)
    if tiled:
        monkeypatch.setattr(twostep, "_STRUCTURE_WORK_BYTES", 8 * 202 * 300)
    out = {}
    for copies in (0, 2):  # two copies on chromosomes of their own
        chrom = np.r_[np.repeat([1, 2, 3, 4], 50), [5, 6][:copies]]
        gt = Genotypes(np.column_stack([G] + [snp] * copies), chromosome=chrom, position=1 + np.arange(chrom.size))
        out[copies] = structure_test(_setup(y, gt, X, 25, 64), chrom.size, np.random.default_rng(5), samples=inside)
    assert out[2]["excess"] == pytest.approx(out[0]["excess"], rel=1e-9)
    assert out[2]["z"] == pytest.approx(out[0]["z"], rel=1e-9)


def _gaussian_inverse_mean_r2(A):
    """1 / E r^2 between independent N(0, A) vectors: E r^2 = tr(M^2) with
    M = E[x x' / x'x], diagonal in the eigenbasis of A with entries
    m_i = int_0^inf lam_i / (1 + 2 t lam_i) prod_j (1 + 2 t lam_j)^-1/2 dt."""
    lam = np.linalg.eigvalsh(A)
    lam = lam[lam > 1e-10 * lam.max()]

    def entry(i):
        def f(u):
            t = u / (1 - u)
            return lam[i] / (1 + 2 * t * lam[i]) * np.exp(-0.5 * np.log1p(2 * t * lam).sum()) / (1 - u) ** 2
        return integrate.quad(f, 0, 1, limit=200, epsabs=0, epsrel=1e-10)[0]

    m = np.array([entry(i) for i in range(lam.size)])
    assert m.sum() == pytest.approx(1.0, rel=1e-8)  # tr M = E[x'x / x'x]
    return 1.0 / np.sum(m * m)


@pytest.mark.parametrize("subset", [False, True])
def test_m2_sibling_reference_size_tracks_dispersed_weights(monkeypatch, subset):
    # n_eff was the Kish size of the weights less q, which ignores how the
    # covariates share the weights: with 20 covariates and lognormal weights
    # it sat 30-42% below 1 / E r^2 (an unstructured panel read an excess of
    # -0.23 to -0.29) and could turn negative. tr(PV)^2 / tr(PVPV) is the
    # first-order approximation: exact unweighted, a few samples low here.
    r = np.random.default_rng(100)
    n = 600 if subset else 150
    G = r.binomial(2, r.uniform(0.1, 0.5, 400), (n, 400)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3, 4], 100), position=1 + np.arange(400))
    st = _setup(r.normal(size=n), gt, r.normal(size=(n, 20)), 25, 64,
                sample_weights=np.exp(r.normal(0.0, 1.0, n)))
    samples = np.sort(r.choice(n, 120, replace=False)) if subset else None
    seen, size = [], twostep._reference_size
    monkeypatch.setattr(twostep, "_reference_size", lambda v, B: seen.append((v, B)) or size(v, B))
    out = structure_test(st, 400, np.random.default_rng(5), samples=samples)
    v, B = seen[0]
    A = np.sqrt(v)[:, None] * (np.eye(B.shape[0]) - B @ B.T) * np.sqrt(v)[None, :]
    exact = _gaussian_inverse_mean_r2(A)
    assert 0.93 * exact < size(v, B) <= exact  # 0.947-0.983 over seeds 100-109; Kish less q 0.58-0.70
    assert not out["strong"]


def test_m2_sibling_structure_test_requires_row_indices():
    # Fractional indices were truncated, numeric strings (sample IDs) read as
    # rows and negative indices wrapped around, all silently.
    rng = np.random.default_rng(42)
    n, m = 200, 120
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], m // 3), position=1 + np.arange(m))
    st = _setup(rng.normal(size=n), gt, rng.normal(size=(n, 3)), 25, 64)
    for bad in (np.arange(100) + 0.5, np.arange(100).astype(str), np.arange(100).reshape(10, 10)):
        with pytest.raises(TypeError, match="integer row indices"):
            structure_test(st, m, samples=bad)
    for bad in (np.arange(-100, 0), np.arange(150, 250)):
        with pytest.raises(IndexError, match="outside"):
            structure_test(st, m, samples=bad)
    assert structure_test(st, m, samples=list(range(100))) == structure_test(st, m, samples=np.arange(100))


def test_m2_sibling_structure_test_rejects_masks_and_reports_untestable_subsets():
    rng = np.random.default_rng(42)
    n, m = 200, 120
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], m // 3), position=1 + np.arange(m))
    st = _setup(rng.normal(size=n), gt, rng.normal(size=(n, 3)), 25, 64)
    mask = np.zeros(n, dtype=bool)
    mask[50:150] = True
    with pytest.raises(TypeError, match="row indices"):
        structure_test(st, m, samples=mask)
    with pytest.raises(ValueError, match="empty"):
        structure_test(st, m, samples=[])
    # Four samples cannot vary beyond an intercept and three covariates.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = structure_test(st, m, samples=np.arange(4))
    assert np.isnan(out["excess"]) and np.isnan(out["z"]) and not out["strong"]


def test_m3_tied_loci_do_not_make_jackknife_blocks():
    # Two loci (100 and 200 rows at one position each) with two LD levels.
    # Deleting either locus removes an LD level, so no stable ratio exists.
    g = np.repeat([1, 2], [100, 200])
    ell = 100.0 * g
    fit = ldsc_calibration_ratio(np.ones(300), 0.2 + 0.008 * ell, ell, 600,
                                 groups=g, position=np.ones(300))
    assert not fit["usable"]
    assert "blocks" in fit["reason"]
    assert np.isnan(fit["calibration"])


def _m3_panel(seed):
    rng = np.random.default_rng(seed)
    m = 600
    chrom = np.repeat([1, 2], m // 2)
    # Runs of six tied rows every 30 rows straddle the marker-count cuts.
    pos = np.tile(np.arange(m // 2) * 100, 2)
    for start in range(27, m, 30):
        pos[start:start + 6] = pos[start]
    ell = rng.gamma(3.0, 10.0, m) + 1.0
    mean = 1.05 + 0.02 * ell
    a = mean * rng.gamma(20.0, 1 / 20.0, m)
    b = 1.3 * mean * rng.gamma(20.0, 1 / 20.0, m)
    return chrom, pos, ell, a, b


def test_m3_jackknife_ignores_row_order_within_a_locus():
    chrom, pos, ell, a, b = _m3_panel(4)
    ref = ldsc_calibration_ratio(a, b, ell, 2000, groups=chrom, position=pos)
    assert ref["usable"] and ref["n_blocks"] >= 10
    rng = np.random.default_rng(5)
    for _ in range(3):
        perm = np.arange(chrom.size)
        for start in range(27, chrom.size, 30):
            perm[start:start + 6] = rng.permutation(perm[start:start + 6])
        fit = ldsc_calibration_ratio(a[perm], b[perm], ell[perm], 2000,
                                     groups=chrom[perm], position=pos[perm])
        assert fit["n_blocks"] == ref["n_blocks"]
        for k in ("calibration", "calibration_se", "intercept_inf_se", "intercept_mix_se"):
            assert fit[k] == pytest.approx(ref[k], rel=1e-9), k


def test_m3_distinct_positions_keep_the_marker_count_blocks():
    chrom, _, ell, a, b = _m3_panel(6)
    pos = np.tile(np.arange(chrom.size // 2) * 100, 2)
    with_coords = ldsc_calibration_ratio(a, b, ell, 2000, groups=chrom, position=pos)
    in_order = ldsc_calibration_ratio(a, b, ell, 2000)
    assert with_coords["usable"] and with_coords["n_blocks"] == 30
    np.testing.assert_equal(with_coords, in_order)


# ----------------------------------------------------------------------
# N1 exact LOCO complements and T1 tridiagonal REML search
# ----------------------------------------------------------------------


def _stress(extra_chromosomes):
    """The review's stress case: 4,091 copies of one marker on chromosome 1,
    then one marker (with two no-calls) per extra chromosome."""
    m = 4091
    other = np.array([[0, 0, 0, 1, 1, 2, -1, -1], [2, 1, 0, 0, 1, 2, 2, -1]][:extra_chromosomes]).T
    G = np.column_stack([np.tile([0, 0, 0, 0, 2, 2, 2, 2], (m, 1)).T, other]).astype(np.int8)
    chrom = np.r_[np.ones(m, int), np.arange(extra_chromosomes) + 2]
    return G, chrom


def _oracle(G, cols):
    """Scaled kinship of the markers ``cols``, standardized over called
    samples in float64 NumPy."""
    g = G[:, cols].astype(np.float64)
    ok = g != -1
    count = ok.sum(0)
    c = np.where(ok, g - np.where(ok, g, 0).sum(0) / count, 0.0)
    z = c / np.sqrt((c * c).sum(0) / count)
    K = z @ z.T / len(cols)
    n = K.shape[0]
    K -= (K.sum() - np.trace(K)) / (n * (n - 1))
    return K / (np.trace(K) / n)


def _recorded_kinships(monkeypatch, y, gt, **kwargs):
    seen = []

    class Recording(CholeskyREML):
        def __init__(self, K, *args, **kw):
            seen.append(K.copy())
            super().__init__(K, *args, **kw)

    monkeypatch.setattr(association, "CholeskyREML", Recording)
    gwas(y, gt, method="exact", **kwargs)
    return seen


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_n1_two_group_complements_are_psd_and_match_float64(monkeypatch, dtype):
    G, chrom = _stress(1)
    y = np.arange(8.0)
    seen = _recorded_kinships(monkeypatch, y, Genotypes(G, chromosome=chrom), dtype=dtype)
    m = G.shape[1]
    for K, cols in zip(seen, [np.arange(m - 1, m), np.arange(m - 1)]):
        ref = _oracle(G, cols)
        assert np.linalg.eigvalsh(K).min() >= -1e-10
        got = CholeskyREML(K, y).loglik(-10)
        assert np.isfinite(got)
        assert got == pytest.approx(CholeskyREML(ref, y).loglik(-10), abs=1e-9)


def test_n1_complement_of_a_majority_group_is_formed_directly(monkeypatch):
    G, chrom = _stress(2)
    y = np.arange(8.0)
    seen = _recorded_kinships(monkeypatch, y, Genotypes(G, chromosome=chrom))
    m = G.shape[1]
    ref = _oracle(G, [m - 2, m - 1])  # chromosome 1 left out
    assert np.linalg.eigvalsh(seen[0]).min() >= -1e-10
    assert CholeskyREML(seen[0], y).loglik(-10) == pytest.approx(CholeskyREML(ref, y).loglik(-10), abs=1e-9)
    assert all(np.isfinite(CholeskyREML(K, y).loglik(-10)) for K in seen)


def _kinship(n, rank, seed, order="C"):
    g = np.random.default_rng(seed).normal(size=(n, rank))
    return np.array(g @ g.T / rank, order=order)


@pytest.mark.parametrize("method", ["ml", "reml"])
@pytest.mark.parametrize("n,rank,order", [(30, 10, "C"), (85, 85, "F"), (180, 360, "C")])
def test_t1_tridiagonal_likelihood_matches_cholesky(method, n, rank, order):
    K = _kinship(n, rank, n + rank, order)
    rng = np.random.default_rng(n)
    y, X = rng.normal(size=n), rng.normal(size=(n, 3))
    dense, tri = CholeskyREML(K, y, X, method), chol.TridiagonalREML(K, y, X, method)
    assert tri._tri is not None
    for x in (-10.0, -6.0, -1.5, 0.0, 2.5, 6.0, 10.0):
        assert tri.loglik(x) == pytest.approx(dense.loglik(x), abs=1e-7)
    fit = tri.fit()
    assert fit["ll"] == pytest.approx(dense.fit()["ll"], abs=1e-7)
    L = np.tril(tri.factor())  # rebuilt densely for the scan
    np.testing.assert_allclose(L @ L.T, K + fit["delta"] * np.eye(n), rtol=1e-12, atol=1e-11)


@pytest.mark.parametrize("code", [-1, 1])
@pytest.mark.parametrize("failing", ["dsytrd", "dormqr", "dpbtrf", "dtbtrs"])
def test_t1_lapack_failure_falls_back_to_dense(monkeypatch, failing, code):
    K = _kinship(40, 15, 7)
    rng = np.random.default_rng(8)
    y, X = rng.normal(size=40), rng.normal(size=(40, 2))
    dense = CholeskyREML(K, y, X)
    original = getattr(chol, failing)

    def broken(*args, **kwargs):
        out = original(*args, **kwargs)
        return (*out[:-1], code)

    monkeypatch.setattr(chol, failing, broken)
    tri = chol.TridiagonalREML(K, y, X)
    for x in (-10.0, 0.0, 3.0):
        assert tri.loglik(x) == dense.loglik(x)
    assert tri.fit() == dense.fit()


@pytest.fixture(scope="module")
def exact_panel():
    rng = np.random.default_rng(1940)
    n, m = 160, 900
    G = rng.binomial(2, rng.uniform(.05, .45, m), (n, m)).astype(np.int8)
    y = G[:, :20] @ rng.normal(0, .35, 20) + rng.normal(size=n)
    G[rng.random((n, m)) < .01] = -1
    G[:, 5] = 1  # monomorphic: NaN in every output
    X = rng.normal(size=(n, 2))
    return y, Genotypes(G, chromosome=np.repeat([1, 2, 3], m // 3)), X


@pytest.mark.parametrize("dtype,tol", [(np.float64, 1e-8), (np.float32, 1e-5)])
def test_t1_gwas_tridiagonal_matches_default(exact_panel, dtype, tol):
    y, gt, X = exact_panel
    ref = gwas(y, gt, X, method="exact", dtype=dtype)
    got = gwas(y, gt, X, method="exact", dtype=dtype, variance_solver="tridiagonal")
    assert ref.extra["variance_solver"] == "cholesky"
    assert got.extra["variance_solver"] == "tridiagonal"
    np.testing.assert_allclose(got.extra["delta"], ref.extra["delta"], rtol=1e-6)
    for key in ("p", "beta", "se"):
        a, b = getattr(ref, key), getattr(got, key)
        np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
        assert np.isnan(a).any()
    ok = ~np.isnan(ref.p)
    np.testing.assert_allclose(np.log10(got.p[ok]), np.log10(ref.p[ok]), atol=tol)
    np.testing.assert_allclose(got.beta[ok], ref.beta[ok], atol=tol * np.nanmin(ref.se))
    np.testing.assert_allclose(got.se[ok], ref.se[ok], rtol=tol)


def test_t1_variance_solver_is_validated(exact_panel):
    y, gt, X = exact_panel
    with pytest.raises(ValueError, match="variance_solver"):
        gwas(y, gt, X, method="exact", variance_solver="eigen")
    with pytest.raises(TypeError, match="variance_solver"):
        gwas(y, gt, X, method="bolt-inf", variance_solver="tridiagonal")


# ----------------------------------------------------------------------
# N2 conjugate-gradient convergence and N3 residual eigenbasis
# ----------------------------------------------------------------------


def _four_people():
    """Two markers on two chromosomes and a small ridge: float32 directions
    drop the chromosome-2 part of the right-hand side."""
    v = np.array([1.0, -1, 1, -1])
    z = np.array([1.0, 1, -1, -1])
    lg = LocoGenotypes(Genotypes(1 + np.column_stack([v, z]), chromosome=[1, 2]), [0, 1],
                       dtype=np.float32)
    pre = SpectralPreconditioner.from_eigenpairs(np.array([2.0, 2.0]), np.column_stack([v, z]) / 2, 4, 4.0)
    return lg, pre, v, z


def test_n2_float32_loco_solve_meets_tolerance():
    lg, pre, v, z = _four_people()
    delta, b = 3 * 2.0**-15, v + 3 * 2.0**-27 * z
    # Leaving chromosome 1 out, the kinship is the outer product of the
    # standardized chromosome-2 marker.
    A = np.outer(z, z) + delta * np.eye(4)
    x, _ = _loco_solve(SimpleNamespace(lg=lg), delta, b[:, None], np.array([0]), pre=pre)
    relres = np.linalg.norm(A @ x[:, 0] - b) / np.linalg.norm(b)
    assert relres <= 1e-6
    np.testing.assert_allclose(x[:, 0], np.linalg.solve(A, b), rtol=1e-3)


def test_n2_loco_solve_raises_when_fresh_residual_keeps_failing(monkeypatch):
    lg, pre, v, z = _four_people()
    exact = lg.matmul_loco

    def skewed(P, col_group, weights=None, dtype=None):
        # The storage-precision product is wrong; the widened one is right.
        if dtype is None:
            return 3.0 * exact(P, col_group, weights)
        return exact(P, col_group, weights, dtype=dtype)

    monkeypatch.setattr(lg, "matmul_loco", skewed)
    with pytest.raises(ConvergenceError):
        _loco_solve(SimpleNamespace(lg=lg), 1.0, (v + z)[:, None], np.array([0]), pre=pre)


def test_n2_float32_kinship_operator_solve_meets_tolerance():
    # Calls 0/2 in equal numbers standardize to exactly -1/+1, so the float32
    # operator stores the kinship Z Z' / m without rounding: the dense float64
    # matrix is the exact operator.
    rng = np.random.default_rng(1)
    n, m = 96, 400
    G = np.zeros((n, m), dtype=np.int8)
    for j in range(m):
        G[rng.permutation(n)[: n // 2], j] = 2
    Z = G - 1.0
    K = Z @ Z.T / m
    y = Z @ rng.normal(0, 1 / np.sqrt(m), m) + rng.normal(0, 1, n)
    lmm = LMM(y, K=GenotypeKinship(Genotypes(G), normalize=False))
    fit = lmm.fit()
    r = y - lmm.X @ fit.beta
    w = lmm._v_inv_vec(r, fit.delta)
    relres = np.linalg.norm(K @ w + fit.delta * w - r) / np.linalg.norm(r)
    assert relres <= 1e-8


def _loco_setup(seed=1, n=200, m=400, h2=0.8):
    rng = np.random.default_rng(seed)
    G = rng.binomial(2, rng.uniform(.05, .5, m), (n, m)).astype(np.int8)
    Z = (G - G.mean(0)) / G.std(0)
    X = rng.normal(size=(n, 1))
    y = Z @ rng.normal(0, np.sqrt(h2 / m), m) + rng.normal(0, np.sqrt(1 - h2), n) + X[:, 0]
    return _setup(y, Genotypes(G, chromosome=np.repeat([1, 2], m // 2)), X, 25, 4096)


def _stored_rows(lg):
    """The storage-precision unprojected rows, widened (float64, m x n)."""
    z = np.empty((lg.m, lg.n))
    for idx, _, rows in lg.raw_slices():
        z[idx] = rows
    return z


@pytest.mark.parametrize("operator", ["_KOp", "LocoGenotypes"])
def test_n2_lmm_on_float32_loco_operator_meets_tolerance(operator):
    st = _loco_setup()
    z = _stored_rows(st.lg)
    S = st.lg.project(np.eye(st.lg.n))
    K = S @ (z.T @ z) @ S / st.lg.m  # the operator's exact matrix
    op = _KOp(st.lg) if operator == "_KOp" else st.lg
    lmm = LMM(st.y, X=st.X, K=op, add_intercept=False, random_state=1)
    fit = lmm.fit(solver="slq", ngrids=12, slq_probes=4, slq_steps=24, slq_deflate=4)
    V = K + fit.delta * np.eye(st.lg.n)
    beta = np.linalg.solve(lmm.X.T @ np.linalg.solve(V, lmm.X), lmm.X.T @ np.linalg.solve(V, st.y))
    np.testing.assert_allclose(fit.beta, beta, rtol=1e-8)
    r = st.y - lmm.X @ fit.beta
    w = lmm._v_inv_vec(r, fit.delta)
    assert np.linalg.norm(V @ w - r) / np.linalg.norm(r) <= 1e-8


def _user_operators(inner):
    """Float32-product user operators that cannot widen their products."""
    class Matmul:  # reports float32, matmul(X) only
        n, dtype = inner.n, inner.dtype

        def matmul(self, X):
            return inner.matmul(X)

    class NoDtype:  # the documented protocol: .n and .matmul(X)
        n = inner.n

        def matmul(self, X):
            return inner.matmul(X)

    def plain(f):  # a decorator without functools.wraps
        def wrapper(*args, **kwargs):
            return f(*args, **kwargs)
        return wrapper

    class Decorated(Matmul):
        matmul = plain(Matmul.matmul)

    class Foreign(NoDtype):  # a dtype NumPy cannot read (e.g. torch.float32)
        dtype = type("TorchDtype", (), {"__repr__": lambda self: "torch.float32"})()

    class Kwargs(Matmul):  # takes keywords, ignores them
        def matmul(self, X, **kwargs):
            return inner.matmul(X)

    class Positional(Matmul):  # a dtype parameter that cannot be passed by keyword
        def matmul(self, X, dtype=None, /):
            return inner.matmul(X)

    return {"matmul": Matmul, "no_dtype": NoDtype, "decorated": Decorated,
            "foreign_dtype": Foreign, "kwargs": Kwargs, "positional_only": Positional}


@pytest.mark.parametrize("kind", ["matmul", "no_dtype", "decorated", "foreign_dtype", "kwargs", "positional_only"])
def test_n2_float32_operator_that_cannot_widen_keeps_the_recurrence_check(kind):
    # Only an operator that declares a narrower NumPy dtype and names a
    # dtype parameter in matmul is asked for float64 products. The others
    # (all fitted at 2.3.0.dev11) keep the recurrence residual instead of
    # raising TypeError or failing the float64 check they cannot meet.
    rng = np.random.default_rng(3)
    n, m = 300, 800
    G = rng.binomial(2, rng.uniform(0.05, 0.5, m), (n, m)).astype(np.int8)
    y = rng.normal(size=n) + (G[:, 3] - G[:, 3].mean())
    inner = GenotypeKinship(Genotypes(G))
    assert inner.dtype == np.float32
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wrapped = LMM(y, K=_user_operators(inner)[kind](), n_eig=50).fit()
        direct = LMM(y, K=inner, n_eig=50).fit()
        b_wrapped, b_direct = wrapped.blup(), direct.blup()
    assert wrapped.pseudo_heritability == pytest.approx(direct.pseudo_heritability, rel=1e-4)
    np.testing.assert_allclose(b_wrapped, b_direct, rtol=1e-3, atol=1e-6)


def test_n2_float32_operator_that_ignores_dtype_names_the_cause():
    # An operator that names a dtype parameter but returns float32 products
    # cannot meet the float64 check; the error says what it must do.
    rng = np.random.default_rng(3)
    n, m = 300, 800
    G = rng.binomial(2, rng.uniform(0.05, 0.5, m), (n, m)).astype(np.int8)
    y = rng.normal(size=n) + (G[:, 3] - G[:, 3].mean())
    inner = GenotypeKinship(Genotypes(G))

    class Ignores:
        n, dtype = inner.n, inner.dtype

        def matmul(self, X, dtype=None):
            return inner.matmul(X)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ConvergenceError, match=r"matmul\(X, dtype=np.float64\)"):
            LMM(y, K=Ignores(), n_eig=50).fit().blup()


def test_n2_unconverged_recurrence_does_not_blame_the_operator():
    # The hint about matmul(X, dtype=np.float64) was added whenever a recheck
    # was possible, also when the recurrence itself ran out of iterations and
    # the float64 product was never called.
    rng = np.random.default_rng(0)
    n = 1200
    U = np.linalg.qr(rng.normal(size=(n, n)))[0]
    K64 = (U * np.logspace(4, -6, n)) @ U.T
    K32 = K64.astype(np.float32)

    class Honours:
        dtype = np.float32

        def __init__(self):
            self.n, self.wide = n, 0

        def matmul(self, X, dtype=None):
            if dtype == np.float64:
                self.wide += 1
                return K64 @ X
            return (K32 @ np.asarray(X, np.float32)).astype(np.float64)

    op = Honours()
    lmm = LMM(rng.normal(size=n), K=op, n_eig=20)
    with pytest.raises(ConvergenceError) as err:
        lmm._gls_beta_cg(4.54e-5)
    assert op.wide == 0 and "dtype" not in str(err.value)


def test_n2_float64_operator_is_not_checked_twice(monkeypatch):
    # Float64 products do not drift from the recurrence: a float64 operator
    # gets no float64 recheck, so declaring float64 and a dtype parameter
    # adds no operator pass and moves no bit; a float32 one is rechecked.
    import mixmogam._cg as cg

    solve, checked = cg.batched_pcg, []

    def spy(*args, **kwargs):
        checked.append(kwargs.get("apply_exact") is not None)
        return solve(*args, **kwargs)

    monkeypatch.setattr(cg, "batched_pcg", spy)
    rng = np.random.default_rng(5)
    n, m = 300, 800
    G = rng.binomial(2, rng.uniform(0.05, 0.5, m), (n, m)).astype(np.int8)
    y = rng.normal(size=n) + (G[:, 3] - G[:, 3].mean())
    inner = GenotypeKinship(Genotypes(G), dtype=np.float64)
    calls = {"declared": 0, "swapped": 0, "plain": 0}

    class Declared:
        n, dtype = inner.n, np.float64

        def matmul(self, X, dtype=None):
            calls["declared"] += 1
            return inner.matmul(X)

    class Swapped:  # float64 in the other byte order
        n, dtype = inner.n, np.dtype(">f8")

        def matmul(self, X, dtype=None):
            calls["swapped"] += 1
            return inner.matmul(X)

    class Plain:
        n = inner.n

        def matmul(self, X):
            calls["plain"] += 1
            return inner.matmul(X)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = LMM(y, K=Declared(), n_eig=50, random_state=0).fit()
        b = LMM(y, K=Plain(), n_eig=50, random_state=0).fit()
        blup_a, blup_b = a.blup(), b.blup()
        LMM(y, K=Swapped(), n_eig=50, random_state=0).fit().blup()
    assert checked and not any(checked)
    assert calls["declared"] == calls["swapped"] == calls["plain"]
    np.testing.assert_array_equal(blup_a, blup_b)
    checked.clear()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        LMM(y, K=GenotypeKinship(Genotypes(G)), n_eig=50, random_state=0).fit().blup()
    assert checked and all(checked)


def test_n2_widened_loco_products_match_dense_float64():
    rng = np.random.default_rng(4)
    n, m = 40, 90
    G = rng.binomial(2, rng.uniform(.1, .5, m), (n, m)).astype(np.int8)
    X = np.column_stack([np.ones(n), rng.normal(size=n)])
    Q = np.linalg.qr(X)[0]
    groups = np.repeat([0, 1, 2], m // 3)
    lg = LocoGenotypes(Genotypes(G, packed=True), groups, Q=Q, block=7, dtype=np.float32,
                       row_scale=rng.uniform(.5, 1.5, n))
    weights = rng.uniform(.2, 1.5, m)
    z = _stored_rows(lg) * weights[:, None] ** 0.5
    S = np.eye(n) - Q @ Q.T
    P, col_group = rng.normal(size=(n, 3)), np.array([2, 0, 1])
    for r, g in enumerate(col_group):
        keep = groups != g
        K = S @ z[keep].T @ z[keep] @ S / weights[keep].sum()
        np.testing.assert_allclose(lg.matmul_loco(P, col_group, weights, dtype=np.float64)[:, r],
                                   K @ P[:, r], rtol=1e-12, atol=1e-13)
    K = S @ z.T @ z @ S / weights.sum()
    np.testing.assert_allclose(lg.matmul(P, weights, dtype=np.float64), K @ P, rtol=1e-12, atol=1e-13)
    # The storage-precision products round the operands to float32.
    assert np.abs(lg.matmul(P, weights) - K @ P).max() > 1e-9


def test_n2_widened_loco_products_take_full_slices(monkeypatch):
    # Float64 products of float32 storage took _SLICE_BYTES / (8 n) rows per
    # slice without the 256-row floor of the float32 products: 41 rows at
    # n = 50,000 and 10 at n = 200,000, which made each recheck pass 1.4-2.6
    # times a float32 one.
    import mixmogam._loco as loco

    rng = np.random.default_rng(4)
    n, m = 40, 600
    G = rng.binomial(2, rng.uniform(.1, .5, m), (n, m)).astype(np.int8)
    lg = LocoGenotypes(Genotypes(G), np.repeat([0, 1, 2], m // 3), Q=np.full((n, 1), n ** -0.5),
                       block=m, dtype=np.float32)
    monkeypatch.setattr(loco, "_SLICE_BYTES", 8 * n * 10)
    seen, wide = [], lg.wide_slices
    monkeypatch.setattr(lg, "wide_slices", lambda rows: seen.append(rows) or wide(rows))
    P = rng.normal(size=(n, 2))
    lg.matmul(P, dtype=np.float64)
    assert seen == [lg._slice_rows(8)] and seen[0] >= loco._MIN_SLICE_ROWS


def _complement_oracle(X, K):
    """Eigenvalues of the kinship in an orthonormal complement of X (numpy QR)."""
    Qc = np.linalg.qr(X, mode="complete")[0][:, X.shape[1]:]
    return np.linalg.eigvalsh(Qc.T @ K @ Qc)


@pytest.mark.parametrize("kinship", ["none", "zero", "rank one"])
def test_n3_residual_basis_spans_complement_of_fixed_effects(kinship):
    n = 6
    a = np.arange(float(n))
    K = {"none": None, "zero": np.zeros((n, n)), "rank one": np.outer(a, a)}[kinship]
    model = LMM(a, K=K)
    values, U = model.eig_R()
    X = model.X
    assert U.shape == (n, n - 1)
    assert np.linalg.norm(X.T @ U) <= 1e-10
    np.testing.assert_allclose(U.T @ U, np.eye(n - 1), atol=1e-12)
    # No kinship keeps eigen()'s identity convention: eigenvalues 1.
    expected = np.ones(n - 1) if K is None else _complement_oracle(X, K)
    np.testing.assert_allclose(values, expected, atol=1e-12)
    S = np.eye(n) - X @ np.linalg.pinv(X)
    np.testing.assert_allclose(U @ np.diag(values) @ U.T, S if K is None else S @ K @ S, atol=1e-12)


def test_n3_residual_eigenvalues_unchanged_on_full_rank_kinship():
    rng = np.random.default_rng(3)
    n = 40
    X = np.column_stack([rng.standard_normal(n), rng.integers(0, 2, n)])
    A = rng.standard_normal((n, 3 * n))
    K = A @ A.T / (3 * n)
    model = LMM(rng.standard_normal(n), X=X, K=K)
    values, U = model.eig_R()
    q = model.X.shape[1]
    assert U.shape == (n, n - q)
    assert np.linalg.norm(model.X.T @ U) <= 1e-10
    np.testing.assert_allclose(values, _complement_oracle(model.X, K), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(U.T @ K @ U, np.diag(values), atol=1e-10)
    # The former construction (eigh of S K S + I, q smallest dropped) is
    # sound when the kinship is positive definite on the complement.
    S = np.eye(n) - model.X @ np.linalg.pinv(model.X)
    np.testing.assert_allclose(values, np.linalg.eigvalsh(S @ K @ S + np.eye(n))[q:] - 1.0,
                               rtol=1e-10, atol=1e-12)


# ----------------------------------------------------------------------
# N4 reverse separation, N5 blank identifiers and presentation fixes
# ----------------------------------------------------------------------


def _bounded_slope(y, o, w):
    """Independent oracle: argmax over b in [0, 1] of the intercept-profiled
    weighted log-likelihood sum w [y eta - log(1 + e^eta)], eta = a + b o."""
    def neg_profile(b):
        def nll(a):
            eta = a + b * o
            return -np.sum(w * (y * eta - np.logaddexp(0.0, eta)))
        return optimize.minimize_scalar(nll).fun
    return optimize.minimize_scalar(neg_profile, bounds=(0.0, 1.0), method="bounded",
                                    options={"xatol": 1e-9}).x


@pytest.mark.parametrize("weighted", [False, True])
def test_n4_reverse_separation_slope_at_zero(weighted):
    n = 128
    y = np.r_[1.0, np.zeros(n - 1)]
    w = np.random.default_rng(5).uniform(0.5, 2.0, n) if weighted else np.ones(n)
    o = -y  # the score anti-predicts and separates: the free fit diverges downward
    fit = group_null_fits(y, np.ones((n, 1)), o[:, None], weights=w if weighted else None,
                          free_offset=True)[0]
    b = _bounded_slope(y, o, w)
    assert b < 1e-6
    assert abs(fit["slope"] - b) < 1e-6 and fit["dropped"]
    # Intercept-only weighted logistic fit: mu is the weighted prevalence.
    np.testing.assert_allclose(fit["mu"], np.sum(w * y) / np.sum(w), rtol=1e-8)


def test_n4_positive_separation_keeps_score_as_offset():
    n = 128
    y = np.r_[1.0, np.zeros(n - 1)]
    fit = group_null_fits(y, np.ones((n, 1)), y[:, None], free_offset=True)[0]
    assert abs(_bounded_slope(y, y, np.ones(n)) - 1.0) < 1e-6
    assert fit["slope"] == 1.0 and not fit["dropped"]


@pytest.mark.parametrize("text", [
    "phenotype_id,sample_id,value\na,s1,1\nb,,2\n",
    "phenotype_id,sample_id,value\na,s1,1\n,s2,7\n",
    "sample_id,trait\ns1,1\n,2\n",
])
def test_n5_blank_identifiers_rejected_with_row(tmp_path, text):
    path = tmp_path / "pheno.csv"
    path.write_text(text)
    with pytest.raises(ValueError, match=r"row 3: .*non-empty"):
        read_phenotypes(str(path))


def test_n5_wide_blank_trait_name_rejected_with_header_row(tmp_path):
    path = tmp_path / "pheno.csv"
    path.write_text("# note\nsample_id,,t2\ns1,1,2\n")
    with pytest.raises(ValueError, match=r"row 1: phenotype names"):
        read_phenotypes(str(path))


def test_n5_two_blank_samples_do_not_merge(tmp_path):
    path = tmp_path / "pheno.csv"
    path.write_text("phenotype_id,sample_id,value\na,,1\nb,,2\n")
    with pytest.raises(ValueError, match="row 2"):
        read_phenotypes(str(path), format="long")


def test_p1_qq_censors_zero_p_at_the_manhattan_floor():
    pytest.importorskip("matplotlib")
    from mixmogam.plotting import plot_manhattan, plot_qq, qq_quantiles

    p = np.array([0.0, 1e-10, 0.5, np.nan, -1.0, 2.0])
    exp, obs = qq_quantiles(p)
    np.testing.assert_allclose(exp, -np.log10((np.arange(1, 4) - 0.5) / 3))
    np.testing.assert_allclose(obs, [300.0, 10.0, -np.log10(0.5)])
    res = GwasResult(chromosome=np.ones(3, int), position=np.arange(1, 4), p=np.array([0.0, 1e-10, 0.5]))
    man = plot_manhattan(res, label_top=0)
    assert max(c.get_offsets()[:, 1].max() for c in man.collections) == obs[0]
    ax = plot_qq(p, show_lambda=False)
    assert [t.get_text() for t in ax.texts] == ["1 with p < 1e-300, drawn at 1e-300"]


@pytest.mark.parametrize("mode", ["auto", True])
def test_p2_fallback_warning_names_the_block_exact_exception(monkeypatch, mode):
    from mixmogam import twostep
    from mixmogam.twostep import hratt
    from tests._families import family_panel

    monkeypatch.setattr(twostep, "_ldpred3_block_exact_loco", lambda stage1: True)
    G, gt, y, pairs, causal = family_panel(seed=6, n_fam=60, kids=2, m=1200, n_causal=60)
    i, j, r = pairs
    k = np.arange(59)  # cousins chain every family into one component
    linked = (np.r_[i, 4 * k + 2], np.r_[j, 4 * (k + 1) + 2], np.r_[r, np.full(59, 0.125)])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = hratt(y, gt, relatedness=linked, random_state=1, model_snps_h2_check=False,
                    relatedness_options={"crossfit_folds": "family", "loco_refit": mode})
    msg = next(str(w.message) for w in caught if "cannot balance" in str(w.message))
    assert res.extra["crossfit_folds"] == "random"
    # Block-exact cancels only the relatives refit; a forced one still runs.
    assert (res.extra["loco_refit"], res.extra["loco_refit_reason"]) == (
        (False, "n/a (block-exact LOCO)") if mode == "auto" else (True, "forced"))
    assert "(with the LOCO refit)" not in msg and "ldpred3-inf" in msg
    assert "loco_refit is not True" in msg


def test_p2_unrelated_set_warning_makes_no_refit_promise():
    from mixmogam.twostep import hratt
    from tests._families import family_panel

    G, gt, y, pairs, causal = family_panel(seed=3, n_fam=30, kids=4, m=2000, n_causal=100)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = hratt(y, gt, relatedness=pairs, random_state=1, model_snps_h2_check=False,
                    relatedness_options={"loco_refit": False})
    msg = next(str(w.message) for w in caught if "unrelated set" in str(w.message))
    assert res.extra["loco_refit"] is False
    assert "LOCO refit is on" not in msg


def test_p3_posterior_records_its_effect_source():
    p = np.array([1e-6, 0.3])
    kw = dict(chromosome=np.ones(2, int), position=np.arange(1, 3), p=p,
              beta=np.array([0.2, 0.01]), se=np.array([0.04, 0.05]))
    mix = GwasResult(**kw, extra={"method": "bolt", "effect_method": "bolt-inf", "use_mixture": True})
    assert mix.posterior_probabilities(0.01, prior_variance=0.04).extra.get("posterior_effect_method") == "bolt-inf"
    exact = GwasResult(**kw, extra={"method": "exact"})
    assert exact.posterior_probabilities(0.01, prior_variance=0.04).extra.get("posterior_effect_method") == "exact"


# ----------------------------------------------------------------------
# E1 stepwise kinship reuse and E2 bounded permutation scratch
# ----------------------------------------------------------------------


@pytest.fixture(scope="module")
def stepwise_problem():
    rng = np.random.default_rng(1215)
    n, m = 120, 300
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    Z = (G - G.mean(0)) / (G.std(0) + 1e-12)
    K = Z @ Z.T / m + 1e-3 * np.eye(n)
    K += 1e-12 * rng.standard_normal((n, n))  # asymmetric within LMM's tolerance
    X = rng.normal(size=(n, 1))
    y = Z[:, [3, 40, 170]] @ np.array([0.7, 0.6, 0.5]) + rng.normal(size=n)
    return Genotypes(G), K, X, y


def test_e1_visited_models_share_one_validated_kinship(stepwise_problem, monkeypatch):
    gt, K, X, y = stepwise_problem
    models, tested = [], []
    init, cof = stepwise._Model.__init__, stepwise._Model.cofactor_pvalues

    def track_init(self, *args):
        init(self, *args)
        models.append(self)

    def track_cof(self, n_cof):
        tested.append(self)
        return cof(self, n_cof)

    monkeypatch.setattr(stepwise._Model, "__init__", track_init)
    monkeypatch.setattr(stepwise._Model, "cofactor_pvalues", track_cof)
    res = mlmm(y, gt, K=K, X=X, max_steps=4, dtype=np.float64)
    assert len(models) == len(res["steps"]) and res["steps"][-1]["action"] == "-"
    # One symmetrized private copy of K serves every visited model.
    assert len({id(model.lmm.K) for model in models}) == 1
    shared = models[0].lmm.K
    assert shared is not K and np.array_equal(shared, 0.5 * (K + K.T))
    # Each model after the start is tested once; backward steps reuse its record's tests.
    assert [id(t) for t in tested] == [id(model) for model in models[1:]]


def test_e1_visited_models_match_fresh_fits(stepwise_problem):
    gt, K, X, y = stepwise_problem
    res = mlmm(y, gt, K=K, X=X, max_steps=4, dtype=np.float64)
    G = np.asarray(gt.G, dtype=np.float64)
    assert {s["action"] for s in res["steps"]} == {"start", "+", "-"}
    for rec in res["steps"]:
        design = np.column_stack([np.ones(y.size), X] + [G[:, j] for j in rec["cofactors"]])
        fresh = LMM(y, X=design, K=K, add_intercept=False)
        assert fresh.fit(method="ml").ll == rec["ll"]
        assert fresh.fit(method="reml", recompute=True).pseudo_heritability == rec["pseudo_heritability"]


def test_e1_sibling_gxe_covariate_model_shares_the_kinship(stepwise_problem):
    # scan_gxe adds a missing E to the covariates. That model now shares the
    # validated K, as mlmm's visited models do, and fits as a fresh one does.
    gt, K, X, y = stepwise_problem
    lmm = LMM(y, X=X, K=K)
    lmm.fit()
    E = np.random.default_rng(7).normal(size=y.size)
    with pytest.warns(UserWarning, match="not among the covariates"):
        aug = scan._with_covariate(lmm, E)
    assert aug.K is lmm.K
    ref = LMM(y, X=np.column_stack([lmm.X, E]), K=K, add_intercept=False).fit()
    assert aug.fit_result.ll == pytest.approx(ref.ll, rel=1e-12)
    assert aug.fit_result.pseudo_heritability == pytest.approx(ref.pseudo_heritability, rel=1e-10)


def test_e1_sibling_design_copy_casts_its_own_spectrum():
    # A copy made before the spectrum is computed shared the cast-basis
    # cache: with an unseeded randomized spectrum, each model then paired
    # its own eigenvalues with the other's eigenvectors.
    rng = np.random.default_rng(8)
    n, m = 300, 700
    G = rng.binomial(2, rng.uniform(0.05, 0.5, m), (n, m)).astype(np.int8)
    gt = Genotypes(G)
    y = rng.normal(size=n)
    lmm = LMM(y, K=GenotypeKinship(gt, dtype=np.float64), n_eig=40, random_state=None)
    lmm.fit()
    assert lmm._eig is None
    E = rng.normal(size=n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scan.scan_gxe(lmm, gt, E)  # the covariate model scans first
        lmm.scan(gt)
    vectors = lmm.eigen()["vectors"]
    assert lmm._basis_cache
    for key, U in lmm._basis_cache.items():
        np.testing.assert_array_equal(U, vectors.astype(key))


def test_e1_sibling_assigned_fit_replaces_the_fit_options(stepwise_problem):
    # Assigning a fit kept the options of the model's last fit(): fit() with
    # those options returned the assigned ML fit, and scan_gxe refitted its
    # covariate model by REML, not by the assigned fit's ML.
    gt, K, X, y = stepwise_problem
    ml = LMM(y, X=X, K=K).fit(method="ml")
    lmm = LMM(y, X=X, K=K)
    lmm.fit()
    lmm.fit_result = ml
    with pytest.warns(UserWarning, match="not among the covariates"):
        aug = scan._with_covariate(lmm, np.random.default_rng(7).normal(size=y.size))
    assert aug.fit_result.method == "ml"
    assert lmm.fit().method == "reml"


def test_e1_sibling_gxe_covariate_model_is_unit_free_and_fitted_like_the_null(stepwise_problem):
    # Whether E was among the covariates depended on its units (an absolute
    # floor of 1 on its norm), and the covariate model was refitted with the
    # null model's method but the default grid, solver and tolerances.
    gt, K, X, y = stepwise_problem
    lmm = LMM(y, X=X, K=K)
    lmm.fit(method="ml", ngrids=64)
    E = np.random.default_rng(7).normal(size=y.size)
    fits = []
    for scale in (1.0, 1e-10):
        with pytest.warns(UserWarning, match="not among the covariates"):
            fits.append(scan._with_covariate(lmm, scale * E))
    unit, tiny = fits
    assert tiny.q == lmm.q + 1
    assert tiny.fit_result.ll == pytest.approx(unit.fit_result.ll, rel=1e-10)
    assert unit._fit_options == lmm._fit_options


def _untiled_permuted_residuals(Q, r, n_perm, rng):
    """The 2.3.0.dev11 body: every permutation sorted and rotated at once."""
    (raw, tau), _ = linalg.qr(np.asarray(Q, dtype=np.float64), mode="raw")
    n, q = Q.shape

    def rotate(A, transpose):
        A = np.array(A, dtype=np.float64, copy=True)
        for i in (range(q) if transpose else range(q - 1, -1, -1)):
            v = np.r_[1.0, raw[i + 1:, i]]
            A[i:] -= tau[i] * np.outer(v, v @ A[i:])
        return A

    xi = rotate(np.asarray(r)[:, None], True)[q:, 0]
    perms = np.argsort(rng.random((n - q, n_perm)), axis=0)
    coords = np.zeros((n, n_perm))
    coords[q:] = xi[perms]
    return rotate(coords, False)


def _residual_problem(n, q, seed):
    rng = np.random.default_rng(seed)
    Q = linalg.qr(np.column_stack([np.ones(n), rng.normal(size=(n, q - 1))]), mode="economic")[0]
    r = rng.normal(size=n)
    return Q, r - Q @ (Q.T @ r)


@pytest.mark.parametrize("n_perm", [1, 63, 64, 65, 129, 257])
def test_e2_permuted_residuals_match_untiled_reference(n_perm):
    Q, r = _residual_problem(150, 3, n_perm)
    got = scan._permuted_residuals(Q, r, n_perm, np.random.default_rng(n_perm))
    want = _untiled_permuted_residuals(Q, r, n_perm, np.random.default_rng(n_perm))
    assert got.dtype == np.float64 and got.tobytes() == want.tobytes()


def test_e2_permutation_scratch_is_bounded():
    Q, r = _residual_problem(2000, 2, 3)
    n_perm = 512
    tracemalloc.start()
    try:
        out = scan._permuted_residuals(Q, r, n_perm, np.random.default_rng(3))
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    # One float64 buffer of keys, then responses; the rest is 64-column tiles.
    assert out.nbytes == 2000 * n_perm * 8 and peak < 2 * out.nbytes


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_e2_permutation_min_p_matches_untiled_reference(stepwise_problem, monkeypatch, dtype):
    gt, K, X, y = stepwise_problem
    model = LMM(y, X=X, K=K)
    model.fit()
    got = scan.permutation_min_p(model, gt, n_perm=129, dtype=dtype, seed=4, block=64)
    monkeypatch.setattr(scan, "_permuted_residuals",
                        lambda Q, r, n_perm, rng, dtype=np.float64:
                        _untiled_permuted_residuals(Q, r, n_perm, rng).astype(dtype))
    want = scan.permutation_min_p(model, gt, n_perm=129, dtype=dtype, seed=4, block=64)
    assert got["max_fs"].tobytes() == want["max_fs"].tobytes()
    assert got["min_ps"].tobytes() == want["min_ps"].tobytes()
    assert got["threshold_05"] == want["threshold_05"]


# ----------------------------------------------------------------------
# E3 uncached decoder workers, E5 single repack pass and E6 lazy contig names
# ----------------------------------------------------------------------


def _calls(seed, n, m, missing=0.05):
    rng = np.random.default_rng(seed)
    G = rng.binomial(2, rng.uniform(0.05, 0.6, m), size=(n, m)).astype(np.int8)
    G[rng.random((n, m)) < missing] = -1
    return G


@pytest.mark.parametrize("storage, n", [("packed", 37), ("packed", 2050), ("sample-major", 37),
                                        ("variant-major", 37)])
def test_e3_uncached_decode_workers_match_serial(monkeypatch, storage, n):
    threads = require_numba_threads(2)
    G = _calls(31, n, 70)
    if storage == "variant-major":
        G = np.asfortranarray(G)
    gt = Genotypes(G, packed=storage == "packed")
    weights = np.random.default_rng(32).uniform(0.5, 2.0, gt.n_variants)
    X = np.random.default_rng(33).standard_normal((n, 3))
    seen = []
    decode = kinship.decode_table

    def spy(*args, **kwargs):
        seen.append(kwargs.get("n_threads", args[4] if len(args) > 4 else 1))
        return decode(*args, **kwargs)

    monkeypatch.setattr(kinship, "decode_table", spy)
    results = []
    for workers in (1, threads):
        # cache_bytes=0: every product decodes again, as above the cache budget
        op = GenotypeKinship(gt, weights=weights, block=16, cache_bytes=0, n_threads=workers)
        results.append((op @ X, op @ X[:, 0], op.diagonal()))
    blocks = -(-gt.n_variants // 16)
    assert seen == [1] * (2 * blocks) + [threads] * (2 * blocks)
    for serial, parallel in zip(*results):
        np.testing.assert_array_equal(parallel, serial)
    for bad in (0, 1.0, True):
        with pytest.raises(ValueError, match="n_threads"):
            GenotypeKinship(gt, n_threads=bad)


@pytest.fixture
def mapped(tmp_path):
    calls = _calls(51, 13, 40)
    write_plink(Genotypes(calls), tmp_path / "panel")
    return calls, read_plink(tmp_path / "panel", mmap=True)


@pytest.mark.parametrize("compiled", [True, False])
def test_e5_mapped_alignment_masks_absent_samples_in_one_write(mapped, monkeypatch, compiled):
    if compiled and not _packed.HAS_NUMBA:
        pytest.skip("requires Numba")
    monkeypatch.setattr(_packed, "HAS_NUMBA", compiled)
    monkeypatch.setattr(_packed, "_SPILL_BYTES", 64)  # several chunks per temporary file
    calls, gt = mapped
    ids = list(gt.sample_ids)
    writes = []
    for name in ("_take_samples_to_file", "_copy_variants_to_file"):
        original = getattr(PackedCalls, name)

        def spy(*args, _original=original, _name=name, **kwargs):
            writes.append(_name)
            return _original(*args, **kwargs)

        monkeypatch.setattr(PackedCalls, name, spy)
    reversed_one_absent = ids[::-1]
    reversed_one_absent[4] = "absent"
    absent_first = ["absent"] + ids[1:]  # placeholder row 0: row indices unchanged
    for wanted, producer in ((reversed_one_absent, "_take_samples_to_file"),
                             (absent_first, "_copy_variants_to_file"),
                             (ids[::-1], "_take_samples_to_file")):
        writes.clear()
        aligned, found = gt.align_samples(wanted, strict=False)
        assert writes == [producer]  # one temporary file, written once
        assert isinstance(aligned.G.data, np.memmap) and not aligned.G.data.flags.writeable
        expected = np.full((len(wanted), calls.shape[1]), -1, dtype=np.int8)
        for i, name in enumerate(wanted):
            if name != "absent":
                expected[i] = calls[ids.index(name)]
        np.testing.assert_array_equal(found, [name != "absent" for name in wanted])
        np.testing.assert_array_equal(np.asarray(aligned.G), expected)
        for other in (Genotypes(calls, sample_ids=gt.sample_ids),
                      Genotypes(calls, sample_ids=gt.sample_ids, packed=True)):
            got, other_found = other.align_samples(wanted, strict=False)
            np.testing.assert_array_equal(np.asarray(got.G), np.asarray(aligned.G))
            np.testing.assert_array_equal(other_found, found)
            if other.packed:
                np.testing.assert_array_equal(got.G.data, aligned.G.data)
    np.testing.assert_array_equal(np.asarray(gt.G), calls)
    with pytest.raises(ValueError, match="one boolean per selected sample"):
        gt.G.take_samples([0, 1], missing=[True])


def _upper_calls(fn):
    count = [0]

    def profile(frame, event, arg):
        if event == "c_call" and getattr(arg, "__name__", "") == "upper":
            count[0] += 1

    sys.setprofile(profile)
    try:
        out = fn()
    finally:
        sys.setprofile(None)
    return out, count[0]


def test_e6_unrecognized_contig_names_built_only_when_needed():
    m = 600
    chrom = (1 + np.arange(m) % 3).astype(object)
    chrom[45], chrom[46], chrom[47] = "chrGL220.1", "GL220.2", "gl220.1"
    panel = types.SimpleNamespace(n_variants=m, variant_ids=np.array([f"rs{i}" for i in range(m)], object),
                                  chromosome=chrom, position=np.arange(m))
    labels = np.array([str(c).upper().removeprefix("CHR") for c in chrom])
    codes = np.array([int(c) if c.isdigit() else -1 for c in labels])

    def oracle(items):
        sel = np.zeros(m, bool)
        for item in items:
            if item in panel.variant_ids:
                sel |= panel.variant_ids == item
                continue
            contig, span = item.split(":")
            lo, hi = (int(x) for x in span.split("-"))
            name = contig.upper().removeprefix("CHR")
            on = codes == int(name) if name.isdigit() else labels == name
            sel |= on & (panel.position >= lo) & (panel.position <= hi)
        return np.flatnonzero(sel)

    for items, scaffold in ((["rs11", "rs590", "chr1:1-100", "2:200-260"], False),
                            (["GL220.1:1-100"], True),
                            (["rs11", "chrgl220.2:1-100", "GL220.1:40-46"], True)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            (idx, record), upper = _upper_calls(lambda: resolve_include(panel, items))
        np.testing.assert_array_equal(idx, oracle(items))
        assert record["unmatched"] == []
        # Raw contig names cost two upper() calls per variant; recognized
        # chromosomes need none.
        assert (upper >= m) == scaffold
    assert resolve_include(panel, ["GL220.1:1-100"])[0].tolist() == [45, 47]
