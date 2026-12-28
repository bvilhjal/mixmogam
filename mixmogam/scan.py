"""Extended association scans: genotypic 2-df tests, GxE, permutations,
two-kinship mixtures.

All follow the batched philosophy of :mod:`mixmogam.lmm`: per SNP block a
few GEMMs and batched small solves, never per-SNP least squares loops for
the hot paths.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy import linalg, stats

from mixmogam.lmm import LMM, LMFit

__all__ = [
    "scan_genotypic",
    "scan_gxe",
    "permutation_min_p",
    "fit_two_kinships",
]


def _model(lmm) -> LMM:
    """Accept either an LMM or its LMFit."""
    return lmm._current_model() if isinstance(lmm, LMFit) else lmm


def scan_genotypic(
    lmm: LMM,
    gt,
    block: int = 1024,
    dtype=np.float32,
) -> dict:
    """Multi-df genotypic tests (v1 anova_f_test successor).

    Each SNP is coded by its distinct genotype values; SNPs with three
    levels get a 2-df F test (two indicator contrasts), two-level SNPs
    reduce to the additive 1-df test. A no-call takes the called frequency
    of each contrast. Requires a fitted LMM. The contrasts of a block are
    whitened in one product, in float64; ``dtype`` is that of the null fit.
    """
    lmm = _model(lmm)
    fac = lmm._scan_factors(dtype)
    Q, r = fac["Q"].astype(np.float64), fac["r"].astype(np.float64)
    rss0, df0 = fac["rss0"], lmm.n - lmm.q
    # A residual contrast consisting only of projection round-off is not a
    # new degree of freedom, however well-conditioned it looks relative to
    # its own tiny norm.
    tol = (32 * np.finfo(dtype).eps) ** 2
    ps, fs, dfs = [np.empty(0)], [np.empty(0)], [np.empty(0, dtype=int)]
    for S in gt.iter_snp_blocks(block=block, dtype=np.float32, impute="none"):
        S = np.asarray(S)
        k = S.shape[0]
        counts = np.stack([np.count_nonzero(S == level, axis=1) for level in (0, 1, 2)])
        called = counts.sum(axis=0)
        df1 = np.count_nonzero(counts, axis=0) - 1  # the lowest level is the reference
        two = np.flatnonzero(df1 == 2)
        # One contrast per SNP, then the second ones of three-level SNPs.
        level = np.where((df1 == 2) | (counts[2] == 0), 1, 2)
        level = np.r_[level, np.full(two.size, 2)]
        snp = np.r_[np.arange(k), two]
        D = (S[snp] == level[:, None]).astype(np.float64)
        no_call = np.isnan(S)
        if no_call.any():
            frequency = counts[level, snp] / np.maximum(called[snp], 1)
            np.copyto(D, frequency[:, None], where=no_call[snp])
        Dt = lmm._apply_inv_sqrt(D.T, fac["delta"], np.float64)
        norms = np.einsum("ij,ij->j", Dt, Dt)
        norm0 = norms[:k]
        norm0[two] += norms[k:]
        Dt -= Q @ (Q.T @ Dt)
        # Gram-Schmidt on the pairs gives R of their QR factorization. The
        # normal equations would lose a collinear pair (a SNP whose dosage is
        # a covariate) in the rounding of their determinant.
        A, B = Dt[:, :k], Dt[:, k:]
        with np.errstate(divide="ignore", invalid="ignore"):
            aa = np.einsum("ij,ij->j", A, A)
            smallest = aa.copy()  # squared singular value
            reduction = (r @ A) ** 2 / aa
            if two.size:
                ab = np.einsum("ij,ij->j", A[:, two], B)
                B -= A[:, two] * (ab / aa[two])
                bb = np.einsum("ij,ij->j", B, B)
                half = 0.5 * (aa[two] + ab**2 / aa[two] + bb)
                det = aa[two] * bb
                smallest[two] = det / (half + np.sqrt(np.maximum(half**2 - det, 0.0)))
                reduction[two] += (r @ B) ** 2 / bb
            ok = (df1 > 0) & (smallest > tol * norm0)
            df1 = np.where(ok, df1, 0)
            df2 = df0 - df1
            if np.any(df2[ok] <= 0):
                raise ValueError("genotypic tests require positive residual degrees of freedom")
            f = np.where(ok, reduction / df1 / (np.maximum(rss0 - reduction, 0.0) / df2), np.nan)
        ps.append(stats.f.sf(f, df1, df2))
        fs.append(f)
        dfs.append(df1)
    return {"ps": np.concatenate(ps), "f_stats": np.concatenate(fs), "df1": np.concatenate(dfs)}


def _with_covariate(lmm: LMM, E: np.ndarray, tol: float = 1e-8) -> LMM:
    """``lmm`` itself if E lies in its covariate span, else a copy with E
    appended (the same kinship and, once computed, spectrum), fitted with
    the null model's options."""
    Q = lmm.resid_projector
    resid = E - Q @ (Q.T @ E)
    if np.linalg.norm(resid) <= tol * np.linalg.norm(E):  # relative: E's units do not matter
        return lmm
    warnings.warn(
        "scan_gxe: E is not among the covariates; adding it and refitting "
        "the null model (an interaction test without the environment main "
        "effect confounds GxE with E)",
        stacklevel=3,
    )
    # The spectrum of K does not depend on X: share K, its validation and spectrum.
    aug = lmm._with_design(lmm.y, np.column_stack([lmm.X, E]))
    # Fitted as the null model was (its options, or a fit assigned to it).
    options = lmm._fit_options or ({} if lmm.fit_result is None else {"method": lmm.fit_result.method})
    aug.fit(**options)
    return aug


def scan_gxe(
    lmm: LMM,
    gt,
    E: np.ndarray,
    block: int = 2048,
    joint: bool = False,
    polygenic_gxe: bool = False,
) -> dict:
    """Gene-environment interaction scan (v1 emmax_GxT successor).

    Per SNP the model is y = X b + g_j a_j + (g_j * E) c_j + u + e. The
    default 1-df test is for c_j = 0 *with* the SNP main effect a_j in the
    model; ``joint=True`` tests (a_j, c_j) = 0 with 2 df. E must be among
    the covariates (it is added, with a warning, when it is not), because
    a GxE test without both main effects attributes them to the
    interaction. The interaction column is formed in raw space (g * E) and
    then transformed and residualized, since V^{-1/2}(g E) is not the
    product of the separate transforms.

    ``polygenic_gxe=True`` adds a polygenic interaction variance component
    with kinship K * (E E') (Sul et al. 2016, PLoS Genet), fitted as a
    two-kinship mixture: without it, population structure in the
    environment response inflates GxE statistics. Needs a dense K. The
    kernel uses E as supplied, not centred: E + c gives the different
    kernel K * ((E + c)(E + c)'), so its variance components (and the
    tests conditioned on them) depend on the origin of E. Code E the same
    way, for example centred, before comparing them across analyses.
    Without the kernel, and with an intercept, the tests do not.

    Algebra is float64 throughout: the interaction reduction is a
    difference of nearly equal quantities when g and g * E are strongly
    correlated.
    """
    lmm = _model(lmm)
    E = np.asarray(E, dtype=np.float64).ravel()
    if E.size != lmm.n:
        raise ValueError("environment vector length mismatch")
    lmm = _with_covariate(lmm, E)
    if polygenic_gxe:
        if lmm.K is None:
            raise ValueError("polygenic_gxe needs a dense kinship matrix")
        method = lmm.fit_result.method if lmm.fit_result is not None else "reml"
        mix = fit_two_kinships(lmm.y, lmm.K, lmm.K * np.outer(E, E),
                               X=lmm.X[:, 1:] if _has_intercept(lmm.X) else lmm.X,
                               method=method)
        lmm = mix["fit"].model
    elif lmm.fit_result is None and lmm.K is not None:
        lmm.fit()
    fac = lmm._scan_factors(np.float64)
    Q, r, rss0, df0 = fac["Q"], fac["r"], fac["rss0"], lmm.n - lmm.q
    r64 = r.astype(np.float64)
    tiny = np.finfo(float).tiny
    tol = (32 * np.finfo(float).eps) ** 2
    # Subtracting mean(E) * g changes only the main-effect coefficient.
    # Keep the original E for the null and the polygenic interaction kernel.
    mean_E = E.mean()
    centered_E = E - mean_E
    ps, fs, betas, ses = [], [], [], []
    for S in gt.iter_snp_blocks(block=block, dtype=np.float64, impute="mean"):
        C = lmm._apply_inv_sqrt((S * centered_E).T, fac["delta"], np.float64)
        c_norm0 = np.einsum("ij,ij->j", C, C)
        C -= Q @ (Q.T @ C)
        C = C.T  # (k, n) transformed, residualized interaction columns
        G = lmm._apply_inv_sqrt(S.T, fac["delta"], np.float64)
        g_norm0 = np.einsum("ij,ij->j", G, G)
        G -= Q @ (Q.T @ G)
        G = G.T  # (k, n) transformed, residualized main-effect columns
        b0 = G @ r64
        b1 = C @ r64
        c00 = np.einsum("ij,ij->i", G, G)
        c11 = np.einsum("ij,ij->i", C, C)
        c01 = np.einsum("ij,ij->i", G, C)
        det = c00 * c11 - c01 * c01
        # det / c00 is the interaction norm squared after adding g.
        # Account for the removed mean(E) * g in the roundoff floor, since
        # the null design can still contain E with its original offset.
        # Test near-collinearity on the projected two-variable system.
        ok_g = c00 > np.maximum(tiny, tol * g_norm0)
        floor = tol * (c_norm0 + mean_E**2 * g_norm0)
        ok = ok_g & (det > np.maximum(tiny, c00 * np.maximum(floor, 1e-10 * c11)))
        det = np.where(ok, det, np.nan)
        beta1 = (b1 * c00 - b0 * c01) / det
        main_red = np.where(c00 > tiny, b0 * b0 / np.maximum(c00, tiny), 0.0)
        # interaction sum of squares after the main effect
        int_red = (b1 - c01 * b0 / np.maximum(c00, tiny)) ** 2 / (det / np.maximum(c00, tiny))
        rss_full = np.maximum(rss0 - main_red - int_red, tiny)
        df2 = df0 - 2
        with np.errstate(invalid="ignore"):
            if not joint:
                f = int_red / (rss_full / df2)
                ps.append(stats.f.sf(f, 1, df2))
            else:
                f = ((main_red + int_red) / 2.0) / (rss_full / df2)
                ps.append(stats.f.sf(f, 2, df2))
            ses.append(np.sqrt(rss_full / df2 * c00 / det))
        betas.append(beta1)
        fs.append(f)
    return {
        "ps": np.concatenate(ps),
        "f_stats": np.concatenate(fs),
        "betas": np.concatenate(betas),
        "ses": np.concatenate(ses),
        "df": 2 if joint else 1,
        "model": lmm,
    }


def _has_intercept(X: np.ndarray) -> bool:
    return X.shape[1] > 0 and np.allclose(X[:, 0], 1.0)


def _permuted_residuals(Q, r, n_perm, rng, dtype=np.float64):
    """Permute independent residual coordinates without forming an n x n basis.

    QR Householder reflectors represent an orthogonal matrix [Q0, U],
    where U spans the residual space. Return U P U' r (Abney 2015) as an
    (n, n_perm) ``dtype`` array. Storage for the basis is O(n q). One
    float64 (n, n_perm) buffer holds the keys and then the responses;
    other scratch covers 64 permutations at a time.
    """
    (raw, tau), _ = linalg.qr(np.asarray(Q, dtype=np.float64), mode="raw")
    n, q = Q.shape

    def rotate(A, transpose):
        """Apply the reflectors to A in place."""
        order = range(q) if transpose else range(q - 1, -1, -1)
        for i in order:
            v = np.r_[1.0, raw[i + 1:, i]]
            w = v @ A[i:]  # all columns in one product: a narrower one can round differently
            for start in range(0, A.shape[1], 64):
                A[i:, start:start + 64] -= tau[i] * np.outer(v, w[start:start + 64])
        return A

    xi = rotate(np.array(np.asarray(r)[:, None], dtype=np.float64), True)[q:, 0]
    # Draw every key at once so a seed keeps its permutations, then replace
    # the keys by the coordinates they permute, 64 permutations at a time.
    coords = np.empty((n, n_perm))
    coords[:q] = 0.0
    rng.random(out=coords[q:])
    for start in range(0, n_perm, 64):
        keys = coords[q:, start:start + 64]
        keys[...] = xi[np.argsort(keys, axis=0)]
    return rotate(coords, False).astype(dtype, copy=False)


def permutation_min_p(
    lmm: LMM,
    gt,
    n_perm: int = 1000,
    block: int = 2048,
    dtype=np.float32,
    seed: int = 0,
    scheme: str = "whitened",
) -> dict:
    """Genome-wide minimum p-value distribution under permutation.

    ``scheme="whitened"`` (default) rotates GLS-whitened null residuals
    into an orthonormal basis of the n-q dimensional residual space,
    permutes those coordinates, and rotates back (Abney 2015,
    MVNpermute). The coordinates are exchangeable for Gaussian errors
    with known covariance. Estimated variance components make this a
    plug-in procedure, not an exact finite-sample test.

    ``scheme="projected"`` reproduces the earlier approximation that
    permuted the n correlated residual entries and projected again;
    those entries are not generally exchangeable with covariates.
    ``scheme="raw"`` reproduces v1:
    permute the raw phenotype and then whiten. That breaks the covariance
    the kinship models, so with population structure or relatedness its
    threshold is anti-conservative; it is kept only to reproduce old
    results.

    All ``n_perm`` permutations flow through the same SNP-block GEMMs as a
    single (n, B) response matrix. Returns ``{"min_ps", "max_fs",
    "threshold_05"}``; the threshold is the 5th percentile of the minimum
    p-values (the genome-wide 5% significance threshold).
    """
    if scheme not in ("whitened", "projected", "raw"):
        raise ValueError(f"unknown scheme {scheme!r}; use 'whitened', 'projected' or 'raw'")
    if not isinstance(n_perm, (int, np.integer)) or n_perm <= 0:
        raise ValueError("n_perm must be a positive integer")
    lmm = _model(lmm)
    rng = np.random.default_rng(seed)
    # Residual entries are permuted in sample coordinates: whiten by the
    # symmetric root here, so given seeds keep their permutations.
    fac = lmm._scan_factors(dtype, sample_space=True)
    Q, df = fac["Q"], fac["df"]
    tiny = np.finfo(dtype).tiny

    if scheme == "whitened":
        Rp = _permuted_residuals(Q, fac["r"], n_perm, rng, dtype)
    else:
        perms = np.argsort(rng.random((lmm.n, n_perm)), axis=0)
        Rp = (np.asarray(fac["r"], dtype=dtype)[perms] if scheme == "projected"
              else lmm._apply_inv_sqrt(lmm.y[perms], fac["delta"], dtype, sample_space=True))
        Rp -= Q @ (Q.T @ Rp)
    rss0_p = np.einsum("ij,ij->j", Rp, Rp)  # (B,)
    tol = (32 * np.finfo(dtype).eps) ** 2
    tested = False
    max_fs = np.zeros(n_perm)
    for S in gt.iter_snp_blocks(block=block, dtype=dtype, impute="mean"):
        G = lmm._apply_inv_sqrt(S.T, fac["delta"], dtype, sample_space=True)
        norm0 = np.einsum("ij,ij->j", G, G)
        G -= Q @ (Q.T @ G)
        den = np.einsum("ij,ij->j", G, G)
        # Share the observed scan's covariate-span rank mask so untestable
        # variants never inject roundoff F-statistics into the permutation max.
        ok = den > np.maximum(tiny, tol * norm0)
        if not ok.any():
            continue
        tested = True
        if not ok.all():
            G = G[:, ok]
            den = den[ok]
        num = G.T @ Rp  # (k_ok, B): all permutations at once
        t2 = (num * num) / den[:, None]
        rss = np.maximum(rss0_p[None, :] - t2, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = t2 / rss * df
        max_fs = np.maximum(max_fs, np.nanmax(f, axis=0))
    if not tested:
        raise ValueError("no testable variants outside the covariate span")
    # Every SNP has the same degrees of freedom: the smallest tail
    # probability is the tail of the largest F statistic. Evaluate one
    # tail per permutation, rather than one per SNP and permutation.
    min_ps = stats.f.sf(max_fs, 1, df)
    return {
        "min_ps": min_ps,
        "max_fs": max_fs,
        "threshold_05": float(np.quantile(min_ps, 0.05)),
        "scheme": scheme,
    }


def fit_two_kinships(
    y,
    K1: np.ndarray,
    K2: np.ndarray,
    X=None,
    method: str = "reml",
    n_mixtures: int = 21,
    refine_rounds: int = 2,
) -> dict:
    """Fit vg1 K1 + vg2 K2 + ve I by mixture-weight profiling (v1
    get_estimates_3 successor).

    Profile the weight in [0, 1], including either component alone, after
    centering both kinships and scaling to mean diagonal one and mean
    off-diagonal zero. Inputs must be positive semidefinite (checked before
    centering). With the intercept always fitted here, centering preserves
    the covariate-projected covariance used by REML and prevents scaling
    from making a valid interaction kernel indefinite. ML uses the centered
    covariance too; its likelihood need not equal an uncentered ML fit.
    The best grid interval is refined. Covariance components that cannot
    be distinguished after covariate adjustment raise ValueError.
    ``weight`` is None when the ordinary linear model wins (zero genetic
    variance); ``var_share`` then contains two zeros.
    """
    from mixmogam._chol import BandREML
    from mixmogam.kinship import scale_k
    from mixmogam.lmm import _design_matrix

    y = np.asarray(y, dtype=np.float64).ravel()
    if (not isinstance(n_mixtures, (int, np.integer)) or n_mixtures < 3
            or not isinstance(refine_rounds, (int, np.integer)) or refine_rounds < 0):
        raise ValueError("n_mixtures must be >= 3 and refine_rounds >= 0")
    Xd = _design_matrix(X, y.size, True)
    kinships = []
    # Eigenvalues are sufficient for the PSD gate; do not build and retain
    # two eigenvector matrices merely to discard them before the profile.
    for K in (K1, K2):
        # Reuse LMM's shape, finiteness and symmetry checks. Its private copy
        # permits in-place centering without modifying caller-owned kernels.
        K = LMM(y, X=Xd, K=K, add_intercept=False, _validated_design=True).K
        values = linalg.eigvalsh(K, check_finite=False)
        if values[0] < -1e-7 * max(float(np.max(np.abs(values))), 1.0):
            raise ValueError("K must be positive semidefinite")
        # H K H in O(n^2), without constructing H or multiplying dense
        # matrices. For centered PSD K, scale_k adds a nonnegative multiple
        # of 11' and divides by a positive scalar, hence preserves PSD.
        row_mean = K.mean(axis=1)
        K -= row_mean[:, None]
        K -= row_mean[None, :]
        K += row_mean.mean()
        kinships.append(scale_k(K))
    K1, K2 = kinships
    del kinships, K, values, row_mean
    Q = linalg.qr(Xd, mode="economic")[0]
    raw_sq = [float(np.einsum("ij,ij->", K, K)) for K in (K1, K2)]
    projected = []
    for K in (K1, K2):
        P = K - Q @ (Q.T @ K)
        P -= (P @ Q) @ Q.T
        projected.append(P)
    A, B = projected
    gram = np.array([[np.sum(A * A), np.sum(A * B), np.trace(A)],
                     [np.sum(A * B), np.sum(B * B), np.trace(B)],
                     [np.trace(A), np.trace(B), y.size - Q.shape[1]]])
    norms = np.sqrt(np.diag(gram))
    tiny = np.finfo(float).tiny
    # Reject any component absorbed by fixed effects before normalizing gram,
    # otherwise floating-point residue is scaled to unit norm.
    if (norms[2] <= 0.0
            or gram[0, 0] <= 1e-10 * max(raw_sq[0], tiny)
            or gram[1, 1] <= 1e-10 * max(raw_sq[1], tiny)
            or np.linalg.eigvalsh(gram / np.outer(norms, norms))[0] < 1e-10):
        raise ValueError("two-kinship variance components are not identifiable after covariate adjustment")
    del projected, A, B, P
    lower, upper = 0.0, 1.0
    difference = K1 - K2

    def mixture(a, out):
        np.multiply(difference, a, out=out)
        out += K2
        return out

    # The profile needs likelihoods only: one band reduction per weight, not
    # an eigendecomposition with vectors. A refined grid repeats the best
    # weight and its neighbours, up to rounding.
    K_mix = np.empty_like(K2)
    profile = {}
    for _ in range(refine_rounds + 1):
        for a in np.linspace(lower, upper, n_mixtures):
            if round(a, 12) not in profile:
                profile[round(a, 12)] = BandREML(mixture(a, K_mix), y, X, method).fit()["ll"], a
        best = max(profile.values(), key=lambda fitted: fitted[0])[1]
        # shrink the bracket around the best weight
        span = (upper - lower) / (n_mixtures - 1)
        lower, upper = max(0.0, best - span), min(1.0, best + span)
    a = best
    fit = LMM(y, X=Xd, K=mixture(a, K_mix), add_intercept=False, _validated_design=True).fit(method=method)
    ll = fit.ll
    h2_split = fit.pseudo_heritability
    noise = LMM(y, X=Xd, add_intercept=False,
                _validated_design=True).fit(method=method)
    if noise.ll >= ll:
        ll, a, fit, h2_split = noise.ll, None, noise, 0.0
    return {
        "fit": fit,
        "weight": a,
        "var_share": (np.zeros(2) if a is None else
                      np.array([a * h2_split, (1.0 - a) * h2_split])),
        "pseudo_heritability": h2_split,
        "ll": ll,
    }
