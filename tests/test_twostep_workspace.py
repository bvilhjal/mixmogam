"""Small-workspace retrospective and HE paths versus their original formulas."""

import sys
from types import SimpleNamespace

import numpy as np
import pytest

from mixmogam import twostep
from mixmogam.genotypes import Genotypes
from mixmogam.twostep import _he_alpha, _retro_stats


def _retro_oracle(st, W):
    num = np.zeros(st.lg.m)
    zz = np.zeros(st.lg.m)
    wn = np.einsum("ij,ij->j", W, W)
    for idx, g, Z in st.lg.blocks():
        Z = np.asarray(Z)
        num[idx] = Z.astype(np.float64) @ W[:, g]
        zz[idx] = np.einsum("ij,ij->i", Z, Z, dtype=np.float64)
    wg = wn[st.lg.groups]
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = st.n_eff * num * num / (zz * wg)
    chi2[~(zz > 0)] = np.nan
    return {"chi2": chi2, "num": num, "zz": zz, "wnorm2": wg}


def _he_oracle(st, f, alphas, n_probes, rng):
    lg = st.lg
    n, A = lg.n, len(alphas)
    Wt = np.column_stack([(f * (1.0 - f)) ** (1.0 + a) for a in alphas])
    ys = st.y_p / np.sqrt(np.sum(st.y_p**2) / st.n_eff)
    P = np.column_stack([ys, rng.choice(np.array([-1.0, 1.0]), size=(n, n_probes))])
    P32 = P.astype(lg.dtype)
    KP = np.zeros((A, n, P.shape[1]))
    diag = np.zeros((n, A))
    for idx, _, Z in lg.blocks():
        Z = np.asarray(Z)
        T = Z @ P32
        wb = Wt[idx].astype(lg.dtype)
        for a in range(A):
            KP[a] += (Z.T @ (T * wb[:, a, None])).astype(np.float64)
        diag += ((Z * Z).T @ wb).astype(np.float64)
    tot = Wt.sum(axis=0)
    KP /= tot[:, None, None]
    diag /= tot
    scores, h2 = np.empty(A), np.empty(A)
    for a in range(A):
        yky = float(ys @ KP[a][:, 0] - np.sum(ys * ys * diag[:, a]))
        k2 = float(np.mean(np.sum(KP[a][:, 1:] ** 2, axis=0)) - np.sum(diag[:, a] ** 2))
        scores[a] = yky * yky / k2
        h2[a] = yky / k2
    best = int(np.argmax(scores))
    return {"alpha": alphas[best], "weights": Wt[:, best], "scores": scores, "h2_he": h2}


class _TrackedRows(np.ndarray):
    """Record explicit row widening and same-shape squares, without RSS noise."""
    def __new__(cls, values, log):
        obj = np.asarray(values).view(cls)
        obj.log = log
        return obj

    def __array_finalize__(self, parent):
        self.log = getattr(parent, "log", None)

    def astype(self, dtype, *args, **kwargs):
        if np.dtype(dtype) == np.float64:
            self.log["widen"].append(self.size * 8)
        return np.asarray(self).astype(dtype, *args, **kwargs)

    def __mul__(self, other):
        if self.shape == np.shape(other):
            self.log["square"].append(self.nbytes)
        return np.asarray(self) * np.asarray(other)

    def __array_ufunc__(self, ufunc, method, *inputs, out=None, **kwargs):
        # Squares written into preallocated buffers bypass __mul__.
        if (ufunc is np.multiply and method == "__call__" and len(inputs) == 2
                and np.shape(inputs[0]) == np.shape(inputs[1])):
            self.log["square"].append(np.asarray(inputs[0]).nbytes)
        inputs = tuple(np.asarray(x) if isinstance(x, _TrackedRows) else x for x in inputs)
        if out is not None:
            kwargs["out"] = tuple(np.asarray(o) if isinstance(o, _TrackedRows) else o for o in out)
        return getattr(ufunc, method)(*inputs, **kwargs)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("large_block", [False, True])
def test_two_step_workspace_matches_original(dtype, large_block):
    # The larger fixture is only ~17 MiB in float32, just enough to cross the
    # fixed square-workspace budget. It exercises actual default tile splits.
    m, n = (8243, 517) if large_block else (71, 47)
    rng = np.random.default_rng(830)
    log = {"widen": [], "square": []}
    latent = rng.normal(size=n)
    Z = (rng.normal(size=(m, n)) + 0.2 * latent).astype(dtype)
    Z -= Z.mean(axis=1, keepdims=True)
    Z[0] = 0  # an untestable variant must still produce NaN chi2
    Z = _TrackedRows(Z, log)
    Z.flags.writeable = False
    groups = np.zeros(m, dtype=np.int64)
    if not large_block:
        groups = np.arange(m) % 3
    blocks = [(idx, g, Z if large_block else Z[idx]) for g in np.unique(groups)
              for idx in [np.flatnonzero(groups == g)]]

    def raw_slices(rows=None):
        # The interface of LocoGenotypes.raw_slices with no covariates (rank-0
        # projection): bounded row slices within each block.
        rows = max(1, (64 * 1024**2) // (n * Z.itemsize)) if rows is None else rows
        for idx, g, block in blocks:
            for start in range(0, idx.size, rows):
                yield idx[start : start + rows], g, block[start : start + rows]

    def wide_slices(rows):
        # LocoGenotypes.wide_slices: the same slices decoded to float64 (the
        # tracked widening records each slice's float64 size).
        for idx, g, block in raw_slices(rows):
            yield idx, g, block.astype(np.float64)

    zz = np.einsum("ij,ij->i", np.asarray(Z), np.asarray(Z), dtype=np.float64)
    lg = SimpleNamespace(n=n, m=m, dtype=np.dtype(dtype), groups=groups,
                         blocks=lambda reuse=False: iter(blocks), raw_slices=raw_slices,
                         wide_slices=wide_slices,
                         zz=zz, Q=np.empty((n, 0)), _projection=np.empty((m, 0)),
                         project=lambda v: np.asarray(v, dtype=np.float64))
    y = rng.normal(size=n) + latent
    st = SimpleNamespace(lg=lg, n_eff=n - 2, y_p=y - y.mean())
    W = rng.normal(size=(n, 2 * len(blocks)))[:, ::2]  # noncontiguous columns
    want = _retro_oracle(st, W)
    got = _retro_stats(st, W)
    for key in want:
        np.testing.assert_allclose(got[key], want[key], rtol=3e-13, atol=3e-13)
    assert log["widen"]
    assert max(log["widen"]) <= 16 * 1024**2
    if large_block:
        assert len(log["widen"]) > 1

    f = rng.uniform(0.02, 0.5, size=2 * m)[::2]
    alphas = (-1.0, -0.25, 0.5)
    want = _he_oracle(st, f, alphas, 3, np.random.default_rng(832))
    got = _he_alpha(st, f, alphas, 3, np.random.default_rng(832))
    assert got["alpha"] == want["alpha"]
    np.testing.assert_array_equal(got["weights"], want["weights"])
    # Tiling preserves the reduction axis; only BLAS kernel selection can
    # alter its rounding. HE retains storage-precision Gram arithmetic, and
    # BLAS builds differ by a few float32 ulps there (4.7e-7 on numpy 1.26).
    rtol = 1e-6 if dtype == np.float32 else 3e-13
    for key in ("scores", "h2_he"):
        np.testing.assert_allclose(got[key], want[key], rtol=rtol, atol=3e-13)
    assert log["square"]
    assert max(log["square"]) <= 16 * 1024**2
    if large_block:
        assert len(log["square"]) > 1


def _per_alpha_products(lg, P32, Wt):
    # The backward products before the alphas were stacked: one n x (c + q)
    # GEMM per alpha and slice.
    n, A = lg.n, Wt.shape[1]
    q, c = lg.Q.shape[1], P32.shape[1]
    KP, cross = np.zeros((A, n, c)), np.zeros((A, n, q))
    for idx, _, Z in lg.raw_slices():
        T = np.empty((idx.size, c + q), dtype=lg.dtype)
        np.matmul(Z, P32, out=T[:, :c])
        T[:, c:] = lg._projection[idx]
        wb = Wt[idx].astype(lg.dtype)
        for a in range(A):
            prod = Z.T @ (T * wb[:, a, None])
            KP[a] += prod[:, :c]
            cross[a] += prod[:, c:]
    return KP, cross


def _assert_same(got, want):
    # Accelerate (macOS) computes each column of the stacked GEMM as the
    # per-alpha GEMM does; other BLAS builds may round float32 sums apart.
    if sys.platform == "darwin":
        np.testing.assert_array_equal(got, want)
    else:
        np.testing.assert_allclose(got, want, rtol=1e-5, atol=1e-5 * np.max(np.abs(want), initial=0.0))


# n = 96 and 21 leave n % 5 == 1: n // 5 sample tiles would end in a one-row
# product (GEMV), and so would ceil(21 / 5) = 5 without the guard. GEMV
# rounds apart from GEMM only for deep slices and wide products: 128
# variants and 33 columns (HRATT's default probes) here.
@pytest.mark.parametrize("n, packed, weighted, trait", [
    (96, False, False, "quantitative"), (96, True, True, "quantitative"),
    (96, False, False, "binary"), (98, False, True, "quantitative"),
    (21, False, False, "quantitative")])
def test_he_products_stack_alphas_like_per_alpha_products(n, packed, weighted, trait, monkeypatch):
    rng = np.random.default_rng(1207 + n)
    m = 600
    G = rng.binomial(2, rng.uniform(0.05, 0.5, m), size=(n, m)).astype(np.int8)
    G[rng.random(G.shape) < 0.03] = -1  # missing calls
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], m // 3), packed=packed)
    X = rng.normal(size=(n, 2))
    y = G[:, :12].clip(0).sum(axis=1) + rng.normal(size=n)
    if trait == "binary":
        y = (y > np.median(y)).astype(float)
    w = np.exp(rng.normal(0.0, 0.5, n)) if weighted else None
    st = twostep._setup(y, gt, X, 25, 128, trait=trait, sample_weights=w)
    f = np.clip(st.lg.mean / 2.0, 1e-6, 1 - 1e-6)
    alphas = list(twostep.HRATT_ALPHAS)
    Wt = np.column_stack([(f * (1.0 - f)) ** (1.0 + a) for a in alphas])
    P32 = st.lg.project(rng.normal(size=(n, 33))).astype(st.lg.dtype)
    KP, cross, _, _ = twostep._he_products(st.lg, P32, Wt)
    want_KP, want_cross = _per_alpha_products(st.lg, P32, Wt)
    _assert_same(KP, want_KP)
    _assert_same(cross, want_cross)

    # KP and X are strided views of one accumulator; _he_alpha must give
    # the same answer from them as from contiguous per-alpha arrays.
    stacked = twostep._he_products

    def per_alpha(lg, P32, Wt):
        return _per_alpha_products(lg, P32, Wt) + stacked(lg, P32, Wt)[2:]

    def run():
        return twostep._he_alpha(st, f, alphas, 32, np.random.default_rng(1208), fit_h2=True,
                                 design_weights=st.w)

    got = run()
    monkeypatch.setattr(twostep, "_he_products", per_alpha)
    want = run()
    assert got["alpha"] == want["alpha"]
    for key in ("scores", "h2_he"):
        _assert_same(got[key], want[key])
    for key, value in want["variance_fit"].items():
        if isinstance(value, str):
            assert got["variance_fit"][key] == value
        else:
            _assert_same(np.asarray(got["variance_fit"][key], dtype=float),
                         np.asarray(value, dtype=float))


def test_step2_wide_slices_reuse_writable_scratch_and_guard_readonly(monkeypatch):
    """Binary score_pass and weighted _retro_stats reuse writable wide_slices
    buffers in place and fall back cleanly on read-only tiles."""
    from mixmogam._binary import group_null_fits, score_pass

    rng = np.random.default_rng(1214)
    n, m = 96, 80
    G = rng.binomial(2, rng.uniform(0.08, 0.5, m), size=(n, m)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2], m // 2), packed=True)
    X = rng.normal(size=(n, 2))
    y_q = G[:, :5].sum(axis=1) * 0.2 + rng.normal(size=n)
    w = np.exp(rng.normal(0.0, 0.4, n))
    st_w = twostep._setup(y_q, gt, X, 16, 64, trait="quantitative", sample_weights=w)
    W = rng.normal(size=(n, st_w.lg.n_groups))

    # Weighted _retro_stats: verify writable tile is overwritten in place and matches read-only tile.
    seen_writable = []
    orig_wide = st_w.lg.wide_slices

    def spy_writable(rows):
        for idx, g, z in orig_wide(rows):
            before = z.copy()
            seen_writable.append((z, before))
            yield idx, g, z

    def spy_readonly(rows):
        for idx, g, z in orig_wide(rows):
            ro = z.copy()
            ro.flags.writeable = False
            yield idx, g, ro

    with monkeypatch.context() as patch:
        patch.setattr(st_w.lg, "wide_slices", spy_writable)
        got_w = _retro_stats(st_w, W, retrospective=True)
    assert seen_writable and any(not np.array_equal(z, b) for z, b in seen_writable)
    with monkeypatch.context() as patch:
        patch.setattr(st_w.lg, "wide_slices", spy_readonly)
        ref_w = _retro_stats(st_w, W, retrospective=True)
    for key in ("chi2", "num", "V", "chi2_retro", "rho"):
        np.testing.assert_array_equal(got_w[key], ref_w[key])

    # Binary score_pass: verify writable tile is squared in place and matches read-only tile.
    y_b = (y_q > np.median(y_q)).astype(float)
    st_b = twostep._setup(y_b, gt, X, 16, 64, trait="binary")
    fits = group_null_fits(y_b, st_b.X_raw, np.zeros((n, st_b.lg.n_groups)))
    seen_bin = []
    orig_bin_wide = st_b.lg.wide_slices

    def spy_bin_writable(rows):
        for idx, g, z in orig_bin_wide(rows):
            seen_bin.append((z, z.copy()))
            yield idx, g, z

    def spy_bin_readonly(rows):
        for idx, g, z in orig_bin_wide(rows):
            ro = z.copy()
            ro.flags.writeable = False
            yield idx, g, ro

    with monkeypatch.context() as patch:
        patch.setattr(st_b.lg, "wide_slices", spy_bin_writable)
        got_b = score_pass(st_b.lg, y_b, st_b.X_raw, fits, Q=st_b.Q_raw)
    assert seen_bin and any(np.allclose(z, b * b) for z, b in seen_bin)
    with monkeypatch.context() as patch:
        patch.setattr(st_b.lg, "wide_slices", spy_bin_readonly)
        ref_b = score_pass(st_b.lg, y_b, st_b.X_raw, fits, Q=st_b.Q_raw)
    for key in ("U", "J", "zvar", "rho"):
        np.testing.assert_array_equal(got_b[key], ref_b[key])
