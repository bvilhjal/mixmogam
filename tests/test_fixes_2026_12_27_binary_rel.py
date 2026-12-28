"""Fixes of the 2026-12-27 review in the called-sample refits and sparse exact
tests of binary traits, relatedness input, GLS inverses and result subsets
(M1, M6, M8, m8, m9)."""

import functools
from types import SimpleNamespace
import warnings

import numpy as np
import pytest
from scipy import sparse, stats

from mixmogam import Genotypes, _binary, twostep
from mixmogam._loco import LocoGenotypes
from mixmogam._relatedness import Relatedness, as_relatedness, gls_prepare
from mixmogam.results import GwasResult
from mixmogam.steps import hratt_step1, hratt_step2

FIELDS = ("f_stat", "beta", "se")


def scan(y, G, X, scores, *, weights=None, crossfit=True, rel=None, threshold=2.0, floor=0.2, dtype=np.float32):
    """Binary step 2 given the logit-scale LOCO scores of its two chromosomes."""
    gt = Genotypes(np.asarray(G, dtype=np.int8), chromosome=1 + np.arange(G.shape[1]) * 2 // G.shape[1])
    st = twostep._setup(y, gt, X, 25, 32, trait="binary", sample_weights=weights)
    extra = {"h2": 0.1} if rel is None else {"h2": 0.1, "relatedness": {}}
    st.lg = LocoGenotypes(gt, st.lg.groups, st.lg.Q, block=32, row_scale=st.s, dtype=dtype)
    if st.s is not None:
        scores = scores * st.s[:, None]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return twostep._hratt_binary_step2(st, gt, scores, 1.0, 1.0, threshold, 1, extra,
                                           crossfit=crossfit, rel=rel, kappa_floor=floor)


def called_only(j, y, G, X, scores, *, weights=None, rel=None, **options):
    """Variant ``j`` tested on its called samples alone, where nothing is masked."""
    on, side = G[:, j] >= 0, j * 2 // G.shape[1]
    if rel is not None:
        u, new = rel.upper.tocoo(), np.cumsum(on) - 1
        both = on[u.row] & on[u.col]
        rel = Relatedness(int(on.sum()), new[u.row[both]], new[u.col[both]], u.data[both])
    r = scan(y[on], np.repeat(G[on, j, None], 2, axis=1), None if X is None else X[on], scores[on],
             weights=None if weights is None else weights[on], rel=rel, **options)
    return {**{name: getattr(r, name)[side] for name in FIELDS + ("p",)}, "slope": r.extra["offset_slope"][side],
            "kappa": None if rel is None else r.extra["relatedness"]["kappa"][side]}


def cohort(seed, *, n=1500, q=4, m=24, prevalence=0.15, scale=1.0, uncalled=0.03, trios=False, risk=0.15):
    """Covariates, a polygenic signal, scores that follow it (``scale`` sets
    the fitted slope) and variants, every fourth more frequent in cases. The
    last two are rare."""
    rng = np.random.default_rng(seed)
    X = rng.standard_normal((n, q - 1)) if q > 1 else None
    signal = 0.7 * (np.repeat(rng.standard_normal(n // 3), 3) if trios else rng.standard_normal(n))
    eta = np.log(prevalence / (1 - prevalence)) + signal + (0.0 if X is None else 0.2 * X.sum(axis=1))
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    scores = scale * (signal[:, None] + rng.standard_normal((n, 2)) * [0.3, 0.5])
    G = rng.binomial(2, np.r_[rng.uniform(0.1, 0.5, m - 2), 0.008, 0.008], (n, m))
    G = np.minimum(G + ((y[:, None] == 1) & (rng.random((n, m)) < risk) & (np.arange(m) % 4 == 0)), 2)
    G[rng.random(G.shape) < uncalled] = -1
    rel = None
    if trios:
        s = np.arange(n).reshape(-1, 3)
        rel = Relatedness(n, s[:, [0, 0, 1]].ravel(), s[:, [1, 2, 2]].ravel(), np.full(n, 0.5))
    return y, G, X, scores, rel


# M1: exact refits


def _cold(monkeypatch):
    """The reviewed refit: every call mask fitted from scratch by _group_null."""
    monkeypatch.setattr(_binary._Refits, "fit",
                        lambda self, gone, one_step=False: (None, None, np.zeros(len(gone), dtype=bool)))


@pytest.mark.parametrize("scale,crossfit,slope", [(1.0, True, None), (0.2, True, 1.0), (-1.0, True, 0.0),
                                                  (0.0, True, 0.0), (0.7, False, None)])
@pytest.mark.parametrize("q", [1, 4])
@pytest.mark.parametrize("weighted,trios", [(False, False), (True, True)])
def test_refits_from_the_full_sample_null_equal_cold_fits(scale, crossfit, slope, q, weighted, trios, monkeypatch):
    y, G, X, scores, rel = cohort(1, q=q, scale=scale, trios=trios)
    weights = np.random.default_rng(2).lognormal(0, 0.7, y.size) if weighted else None
    run = functools.partial(scan, y, G, X, scores, weights=weights, crossfit=crossfit, rel=rel)
    r = run()
    if slope is not None:
        assert set(r.extra["offset_slope"]) == {slope}
    elif crossfit:
        assert np.all((r.extra["offset_slope"] > 0) & (r.extra["offset_slope"] < 1))
    _cold(monkeypatch)
    ref = run()
    assert 0 < ref.extra["n_spa"] < G.shape[1] and ref.extra["n_sparse_approx"] == 2
    for key in ("n_spa", "n_sparse_approx", "null_converged"):
        assert r.extra[key] == ref.extra[key]
    for name in FIELDS + ("p",):
        np.testing.assert_allclose(getattr(r, name), getattr(ref, name), rtol=1e-9)


@pytest.mark.parametrize("bound", [0.0, 1.0])
def test_slope_form_is_decided_on_the_called_samples(bound):
    """The full-sample slope lies just inside a bound on one chromosome and
    just outside on the other. Uncalled samples move it to either side."""
    y, G, X, scores, _ = cohort(15, m=32, risk=0.0)
    side = 1e-6 * np.array([1.0, -1.0])
    if bound:
        scores = scores * scan(y, G, X, scores).extra["offset_slope"] * (1 + side)
    else:
        a = y - _binary.null_logistic(y, np.c_[np.ones(y.size), X])["mu"]
        scores = scores - a[:, None] * ((a @ scores) / (a @ a) - side)  # score a'o of slope 0: 1e-6 or -1e-6 a'a
    r = scan(y, G, X, scores, dtype=np.float64)
    ref = [called_only(j, y, G, X, scores, dtype=np.float64) for j in range(G.shape[1])]
    slope = np.array([v["slope"] for v in ref]).reshape(2, -1)
    inside = (0 < slope) & (slope < 1)
    assert np.all((r.extra["offset_slope"] == bound) == [False, True])
    assert np.all(slope[~inside] == bound) and np.all(inside.any(axis=1)) and not np.any(inside.all(axis=1))
    for name in FIELDS + ("p",):
        np.testing.assert_allclose(getattr(r, name), [v[name] for v in ref], rtol=1e-9)


@pytest.fixture
def subset_fits(monkeypatch):
    """Sizes of the samples null_logistic is called on."""
    sizes, original = [], _binary.null_logistic
    monkeypatch.setattr(_binary, "null_logistic",
                        lambda y, *args, **kwargs: sizes.append(y.size) or original(y, *args, **kwargs))
    return sizes


def test_ordinary_call_masks_need_no_fit_from_scratch(subset_fits):
    y, G, X, scores, _ = cohort(3)
    r = scan(y, G, X, scores)
    assert np.isfinite(r.p).all() and set(subset_fits) == {y.size}


def test_stratum_with_one_class_is_refused_without_a_fit(subset_fits):
    y, G, _, scores, _ = cohort(4)
    X = np.zeros(y.size)
    X[np.r_[np.flatnonzero(y == 1)[:2], np.flatnonzero(y == 0)[:60]]] = 1.0
    G[X == 1] = np.abs(G[X == 1])
    G[(X == 1) & (y == 1), 5] = -1  # no called case is left in the small stratum
    r = scan(y, G, X, scores)
    assert np.isnan(r.p[5]) and not r.extra["null_converged"]
    assert set(subset_fits) == {y.size}


def test_limit_on_fitted_logits_applies_to_the_called_samples():
    rng = np.random.default_rng(5)
    x = rng.standard_normal(800)
    y = (rng.random(800) < 1 / (1 + np.exp(1 - x))).astype(float)
    without = np.arange(800) != np.argmin(np.abs(x - 1.5) + 9 * y)  # a control: the slope rises a little
    slopes = [_binary.null_logistic(y[on], np.c_[np.ones(on.sum()), x[on]])["gamma"]
              for on in (without | True, without)]
    # One case so far out that its logit passes 30 only on the called samples.
    far = np.mean([(30 - a) / b for a, b in slopes])
    y, x, without = np.r_[y, 1.0], np.r_[x, far], np.r_[without, True]
    G = rng.binomial(2, 0.4, (801, 2))
    G[~without, 0] = -1
    r = scan(y, G, x, np.zeros((801, 2)))
    assert np.isnan(r.p[0]) and np.isfinite(r.p[1])


# M1: the optional one-step screen


@pytest.fixture
def screened(monkeypatch):
    """scan() with screen_missing=True; also returns which variants were refitted."""
    left, blocks, tests = [], _binary._mask_blocks, _binary.called_tests

    def run(*args, **kwargs):
        with monkeypatch.context() as patch:
            patch.setattr(_binary, "_mask_blocks", lambda lg, masked: left.append(masked) or blocks(lg, masked))
            patch.setattr(_binary, "called_tests", functools.partial(tests, screen_missing=True))
            return scan(*args, **kwargs), left[-1]
    return run


@pytest.mark.parametrize("lost", [200, 180])
def test_screen_refits_differential_missingness(lost, screened):
    """December 20 review: cases without the allele go uncalled in one stratum.
    With 180 of them, under 10% of all cases, only the z-score can tell."""
    N, X = 10000, np.repeat([0.0, 1.0], 10000)
    y = np.tile(np.arange(N) < 1000, 2).astype(float)

    def block(size, p):  # genotypes in Hardy-Weinberg proportions
        hom, alleles = round(size * p * p), round(2 * size * p)
        return np.repeat([0, 1, 2], [size - alleles + hom, alleles - 2 * hom, hom])
    g = np.r_[np.full(lost, -1), block(1000 - lost, 0.8), block(9000, 0.8), block(1000, 0.17), block(9000, 0.1)]
    null = np.random.default_rng(6).binomial(2, 0.4, 2 * N)
    null[::100] = -1
    G = np.c_[g, null]
    r, refitted = screened(y, G, X, np.zeros((2 * N, 2)))
    exact = scan(y, G, X, np.zeros((2 * N, 2)))
    np.testing.assert_array_equal(refitted, [True, False])
    assert r.p[0] == exact.p[0] and r.beta[0] == exact.beta[0]
    if lost == 200:
        np.testing.assert_allclose([np.sqrt(r.f_stat[0]), r.p[0]], [6.24, 4.5e-10], rtol=0.03)
    np.testing.assert_allclose(r.f_stat[1], exact.f_stat[1], atol=1e-3)


def test_masks_that_shrink_a_small_stratum(screened):
    y, G, _, scores, _ = cohort(16, m=8, risk=0.0)
    X = np.zeros(y.size)
    X[np.r_[np.flatnonzero(y == 1)[:20], np.flatnonzero(y == 0)[:40]]] = 1.0
    G[X == 1] = np.abs(G[X == 1])
    G[X == 1, 1] = -1  # the covariate is constant among the called samples
    G[np.flatnonzero(X == 1)[np.arange(60) % 10 < 7], 2] = -1  # most of its information
    G[np.flatnonzero((X == 1) & (y == 1))[:12], 3] = -1  # most of its cases
    G[:, 4] = np.where(np.arange(y.size) % 50, X, -1)  # the covariate itself: nothing to test
    r = scan(y, G, X, scores, dtype=np.float64)
    one_step, refitted = screened(y, G, X, scores, dtype=np.float64)
    assert refitted[1:5].all() and np.isnan(r.p[4]) and np.isnan(one_step.p[4])
    for j in (1, 2, 3):
        ref = called_only(j, y, G, None if j == 1 else X, scores, dtype=np.float64)
        for name in FIELDS + ("p",):
            np.testing.assert_allclose([getattr(r, name)[j], getattr(one_step, name)[j]], ref[name], rtol=1e-9)


@pytest.mark.parametrize("case", ["plain", "weighted", "trios", "3% cases", "85% cases"])
@pytest.mark.parametrize("threshold", [2.0, 1.0])
def test_screen_keeps_only_clearly_central_tests(case, threshold, screened):
    y, G, X, scores, rel = cohort(7, n=3000, m=80, trios=case == "trios",
                                  prevalence={"3% cases": 0.03, "85% cases": 0.85}.get(case, 0.15))
    weights = np.random.default_rng(8).lognormal(0, 1, y.size) if case == "weighted" else None
    rng = np.random.default_rng(9)
    for j in (1, 2):  # an eighth of the cases, or of the controls
        G[np.flatnonzero(y == j % 2)[::8], j] = -1
    G[:, 3] = np.where(rng.random(y.size) < 0.01, 1, 0)  # sparse: about 30 carriers
    G[0, 3] = -1
    options = dict(weights=weights, rel=rel, threshold=threshold)
    r, refitted = screened(y, G, X, scores, **options)
    exact = scan(y, G, X, scores, **options)
    z = np.sqrt(exact.f_stat)
    assert refitted[1:4].all() and refitted[z > threshold - 0.24].all()
    kept = ~refitted
    assert kept.sum() >= 15
    np.testing.assert_allclose(np.sqrt(r.f_stat[kept]), z[kept], atol=0.01)
    np.testing.assert_allclose(r.beta[kept] / exact.se[kept], (exact.beta / exact.se)[kept], atol=0.02)
    np.testing.assert_allclose(r.se[kept], exact.se[kept], rtol=0.02)
    for name in FIELDS + ("p",):
        np.testing.assert_allclose(getattr(r, name)[refitted], getattr(exact, name)[refitted], rtol=1e-9)


# m8: relatives among the called samples


@pytest.mark.parametrize("weighted,floor", [(False, 0.2), (True, 0.2), (False, None)])
def test_masked_variants_with_relatives_match_a_scan_of_the_called_samples(weighted, floor):
    y, G, X, scores, rel = cohort(10, n=2100, uncalled=0.1, trios=True, risk=0.0)
    options = dict(weights=np.where(y == 1, 1.0, 3.0) if weighted else None, rel=rel, threshold=1.0,
                   dtype=np.float64)  # rounded rows of the reference scans alone would move log10 p by 1e-7
    if floor is None:  # one that some of the called-sample kappas miss
        options["floor"] = np.median([called_only(j, y, G, X, scores, **options)["kappa"] for j in range(9)])
    r = scan(y, G, X, scores, **options)
    assert 4 <= r.extra["n_spa"] <= G.shape[1] - 4  # tails and central tests take different code
    ref = [called_only(j, y, G, X, scores, **options) for j in range(G.shape[1])]
    np.testing.assert_allclose(np.log10(r.p), [np.log10(v["p"]) for v in ref], rtol=0, atol=1e-10)
    for name in FIELDS:
        np.testing.assert_allclose(getattr(r, name), [v[name] for v in ref], rtol=1e-9)


# M6: when case labels may be permuted


def _sparse_panel(n, carriers, rng):
    G = np.zeros((n, 2 * len(carriers)), dtype=np.int8)
    for j, k in enumerate(np.repeat(carriers, 2)):
        G[rng.choice(n, k, replace=False), j] = 1
    return G


def test_sparse_exact_test_is_reached_after_the_default_reml_fit():
    rng = np.random.default_rng(11)
    n, cases = 2000, 100
    y = rng.permutation(np.arange(n) < cases).astype(float)
    panel = Genotypes(rng.binomial(2, 0.3, (n, 1000)).astype(np.int8), chromosome=1 + np.arange(1000) // 100)
    fit = hratt_step1(y, panel, trait="binary", random_state=0)
    structure = fit.extra["structure"]
    assert fit.extra["h2"] > 0 and structure["z"] <= 3
    G = _sparse_panel(n, [4, 12, 30], rng)
    G[::50, 1::2] = -1
    r = hratt_step2(fit, Genotypes(G, chromosome=1 + np.arange(6)))
    assert r.extra["offset_sd"] > 0 and r.extra["n_exact"] == 6 and r.extra["n_sparse_approx"] == 0
    for g, p in zip(G.T, r.p):
        on = g >= 0
        N, k, d = on.sum(), g[on].sum(), int(y[on].sum())
        table = np.arange(min(k, d) + 1)
        far = np.abs(table - k * d / N) >= abs(g[on] @ y[on] - k * d / N) - 1e-9
        np.testing.assert_allclose(p, stats.hypergeom.pmf(table, N, k, d)[far].sum(), rtol=1e-9)


@pytest.mark.parametrize("method", ["reml", "he"])
def test_structure_below_the_strong_flag_blocks_sparse_exact_tests(method):
    """A tenth of the sample from a second population: z is 10 with an excess
    of 0.04, under the flag's 0.1. HE estimates zero heritability here."""
    rng = np.random.default_rng(12)
    n, m, Fst = 2000, 1000, 0.01
    p = rng.uniform(0.05, 0.5, m)
    f = rng.beta(p * (1 - Fst) / Fst, (1 - p) * (1 - Fst) / Fst, (2, m))
    G = rng.binomial(2, f[(np.arange(n) < n // 10).astype(int)]).astype(np.int8)
    y = rng.permutation(np.arange(n) < 100).astype(float)
    fit = hratt_step1(y, Genotypes(G, chromosome=1 + np.arange(m) // 100), trait="binary",
                      heritability_method=method, random_state=0)
    structure = fit.extra["structure"]
    assert structure["z"] > 3 and structure["excess"] < 0.1 and not structure["strong"]
    assert method == "reml" or fit.extra["h2"] == 0
    with pytest.warns(RuntimeWarning, match="without exact conditional tests"):
        r = hratt_step2(fit, Genotypes(_sparse_panel(n, [5, 20], rng), chromosome=1 + np.arange(4)))
    assert r.extra["n_exact"] == 0 and r.extra["n_sparse_approx"] == 4


@pytest.mark.parametrize("change,exact", [
    ({}, True),
    ({"z": 3.1}, False),
    ({"z": 3.1, "h2": 0.0, "offset_sd": 0.0}, False),
    ({"strong": True}, False),
    # Without a usable structure test: no polygenic signal at all.
    ({"z": None}, False),
    ({"z": np.nan}, False),
    ({"z": np.inf}, False),
    ({"z": None, "h2": 1e-5}, False),
    ({"z": None, "h2": 1e-5, "offset_sd": 0.0}, True),
    ({"z": np.nan, "h2": 1e-3, "offset_sd": 0.0}, False),
    # Kept conditions.
    ({"threshold": np.inf}, False),
    ({"lam": 1.01}, False),
    ({"relatedness": {}}, False),
    ({"rel": Relatedness(4, [0], [1], [0.5])}, False),
    ({"q": 2}, False),
    ({"w": np.array([1.0, 1.0, 2.0, 0.0])}, False),
    ({"w": np.ones(4)}, True),
])
def test_sparse_exact_test_conditions(change, exact):
    v = {"z": 2.9, "strong": False, "h2": 0.3, "offset_sd": 0.5, "threshold": 2.0, "lam": 1.0,
         "rel": None, "q": 1, "w": None, **change}
    extra = {"h2": v["h2"]}
    if v["z"] is not None:
        extra["structure"] = {"excess": 0.05, "z": v["z"], "strong": v["strong"]}
    if "relatedness" in v:
        extra["relatedness"] = v["relatedness"]
    st = SimpleNamespace(X_raw=np.ones((4, v["q"])), w=v["w"])
    tails = _binary.SparseTails(st, SimpleNamespace(offset_sd=v["offset_sd"]), v["lam"], v["rel"],
                                extra, v["threshold"], "distance")
    assert bool(tails.exact) is exact


# M8: relatedness input


def test_every_layout_of_the_pairs_gives_the_same_relatedness():
    n = 40
    i, j = np.arange(0, n, 2), np.arange(1, n, 2)
    r = np.linspace(0.1, 1.47, i.size)  # above one after inbreeding
    r[3] = -0.2
    want = Relatedness(n, i, j, r).Koff.toarray()
    lower = np.arange(i.size) % 3 > 0  # some pairs below the diagonal, some above
    a, b = np.where(lower, j, i), np.where(lower, i, j)
    stray = np.where(np.arange(i.size) == 0, i, j), np.where(np.arange(i.size) == 0, j, i)
    both = np.r_[r, r], (np.r_[i, j], np.r_[j, i])
    uneven = np.r_[r, r - 0.05], (np.r_[i, j], np.r_[j, i])  # the larger entry counts
    split = np.r_[r / 2, r / 2], (np.r_[j, j], np.r_[i, i])  # one cell given in two parts
    for name, (v, (row, col)) in {"upper": (r, (i, j)), "lower": (r, (j, i)), "mixed": (r, (a, b)),
                                  "stray": (r, stray), "both": both, "uneven": uneven, "split": split}.items():
        for make in (sparse.coo_matrix, sparse.csr_matrix, sparse.csc_array):
            given = make(sparse.coo_matrix((v, (row, col)), shape=(n, n)))
            before = given.copy()
            got = as_relatedness(given, n)
            np.testing.assert_allclose(got.Koff.toarray(), want, rtol=1e-15, err_msg=name)
            assert got.n_pairs == i.size and given.nnz == before.nnz
        if name != "split":
            np.testing.assert_array_equal(as_relatedness((row, col, v), n).Koff.toarray(), want)


# m8: GLS inverses


def _families(copies, matrix):
    """``copies`` families with the relatedness ``matrix``, then two unrelated samples."""
    k = len(matrix)
    a, b = np.nonzero(np.triu(matrix, 1))
    first = k * np.arange(copies)[:, None]
    return Relatedness(copies * k + 2, (first + a).ravel(), (first + b).ravel(), np.tile(matrix[a, b], copies))


def _pedigree(children):
    """Parents, their children, one child's partner and two grandchildren."""
    k = children + 5
    A = np.eye(k)
    parents = {**{c: (0, 1) for c in range(2, children + 2)},
               **{c: (2, children + 2) for c in (children + 3, children + 4)}}
    for c, (father, mother) in sorted(parents.items()):
        A[c, :c] = A[:c, c] = (A[father, :c] + A[mother, :c]) / 2
    return A


def test_gls_decomposes_each_family_once_for_all_groups(monkeypatch):
    full = _pedigree(3)
    trio = np.array([[1, 0, 0.5], [0, 1, 0.5], [0.5, 0.5, 1]])
    n1, n2 = 3 * 8 + 2, 4 * 3 + 2
    one, two = _families(3, full).upper.tocoo(), _families(4, trio).upper.tocoo()
    n = n1 + n2 + 2
    rel = Relatedness(n, np.r_[one.row, n1 + two.row, n - 2], np.r_[one.col, n1 + two.col, n - 1],
                      np.r_[one.data, two.data, 0.25])
    rng = np.random.default_rng(13)
    Q = np.linalg.qr(np.c_[np.ones(n), rng.standard_normal((n, 2))])[0]
    W = rng.standard_normal((n, 4))
    W -= Q @ (Q.T @ W)
    sf, se = np.array([0.4, 0.9, -0.5, 0.0]), np.array([0.6, 0.1, 1.5, 1.0])
    sizes, eigh = [], np.linalg.eigh
    monkeypatch.setattr(np.linalg, "eigh", lambda K: sizes.append(K.shape) or eigh(K))
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the pair lists are complete
        inverses, Pw = gls_prepare(Q, W, rel, sf, se)
    assert sizes == [(4, 3, 3), (3, 8, 8)]
    R = np.eye(n) + rel.Koff.toarray()
    for g in range(4):
        V = se[g] * np.eye(n) + sf[g] * R
        for k in range(rel.n_clusters):  # eigenvalues are kept above 0.1% of the variance
            mem = np.ix_(rel.labels == k, rel.labels == k)
            V[mem] += max(0.0, 1e-3 * (sf[g] + se[g]) - np.linalg.eigvalsh(V[mem])[0]) * np.eye(len(V[mem]))
        Vi = np.linalg.inv(V)
        P = Vi - Vi @ Q @ np.linalg.inv(Q.T @ Vi @ Q) @ Q.T @ Vi
        np.testing.assert_allclose(inverses[g][0].toarray(), Vi, atol=1e-9 * np.abs(Vi).max())
        np.testing.assert_allclose(Pw[:, g], P @ W[:, g], atol=1e-9 * np.abs(P).max())


def test_gls_warns_when_pairs_are_missing_from_families():
    A = _pedigree(4)
    first_degree = np.where(A >= 0.4, A, 0.0)
    assert np.linalg.eigvalsh(A)[0] > 0.1 > 1e-8 > np.linalg.eigvalsh(first_degree)[0]
    Q = np.ones((5 * len(A) + 2, 1)) / np.sqrt(5 * len(A) + 2)
    W = np.random.default_rng(14).standard_normal((len(Q), 2))
    with pytest.warns(RuntimeWarning, match=r"matrix R of 5 cluster\(s\).*missing from the list"):
        gls_prepare(Q, W, _families(5, first_degree), [0.5, 0.5], [0.5, 0.5])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        gls_prepare(Q, W, _families(5, A), [0.5, 0.5], [0.5, 0.5])


# m9: counts of a whole scan


def test_joining_subsets_does_not_multiply_whole_scan_counts():
    m = 6
    counts = {"n_spa": 4, "n_exact": 1, "n_sparse_approx": 2, "n_few_carrier_families": 1,
              "spa_unavailable": {"no root": 3}}
    scan_ = GwasResult(chromosome=np.ones(m, dtype=int), position=np.arange(m), p=np.linspace(0.1, 0.9, m),
                       extra={**counts, "h2": 0.3, "carrier_families": np.arange(m) + 1.0})
    parts = [scan_.take(np.arange(0, 3)), scan_.take(np.arange(3, 6))]
    joined = GwasResult.concat(parts)
    for result in (*parts, joined, scan_.top_snps(2)):
        assert not set(counts) & set(result.extra) and result.extra["h2"] == 0.3
    np.testing.assert_array_equal(joined.extra["carrier_families"], scan_.extra["carrier_families"])
    assert counts.items() <= scan_.extra.items()
    assert counts.items() <= scan_.take(np.arange(m)[::-1]).extra.items()  # reordered, still the whole scan
    assert not set(counts) & set(scan_.take(np.r_[np.arange(m), 0]).extra)
    whole = GwasResult.concat([scan_, scan_])  # blocks that carry their own counts still add up
    assert whole.extra["n_spa"] == 8 and whole.extra["spa_unavailable"] == {"no root": 6}
