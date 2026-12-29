"""Two-step mixed-model association: BOLT-LMM and HRATT.

Both methods first build, for every LOCO group (chromosome), a residual
phenotype from which the polygenic effects of the *other* chromosomes have
been conditioned out, and then test each SNP against the residual of its
own LOCO group with a retrospective score statistic,

    chi2_j = n_eff (z_j' w)^2 / (z_j' z_j * |w|^2),

usually calibrated by a single genome-wide constant. They differ in the residual
and in the calibration:

- BOLT-LMM-inf (Loh et al. 2015, Nat Genet): w = V_{-g}^{-1} y by
  conjugate gradients; the constant matches the exact prospective
  statistic (z' V^{-1} y)^2 / (z' V^{-1} z) at 30 random SNPs.
- BOLT-LMM: w = y minus the variational-Bayes posterior-mean prediction
  under a two-Gaussian mixture prior (hyperparameters by 5-fold CV over
  BOLT's 18-point grid); calibrated so its LD Score regression intercept
  matches BOLT-LMM-inf's. Falls back to BOLT-LMM-inf when the mixture
  does not predict better in CV.
- HRATT, the Heritability-weighted Residual Association Two-step Test:
  this package's method inspired by LDAK-KVIK (Hof & Speed 2025, Nat
  Genet) and following its design: w = y minus an elastic-net
  LOCO polygenic score with frequency weights [f(1 - f)]^(1 + alpha)
  (Speed et al. 2017; no LD weights, as in LDAK-KVIK), cross-fitted
  as in REGENIE with each fold's predictor trained on the other folds;
  lambda = 1 unless a test of inter-chromosome correlation finds strong
  structure, in which case lambda is matched to the GRAMMAR-Gamma-calibrated
  ridge statistic on weakly associated SNPs.

The single calibration constant rests on the assumption that the
prospective denominator z_j' V^{-1} z_j is proportional to z_j' z_j across
SNPs. BOLT-LMM's authors flag it as possibly invalid outside human data.
Every result here therefore reports the spread of the ratio over the
calibration SNPs (``calibration_cv``): with strong structure it is large,
and a single constant cannot calibrate every SNP.

HRATT also tests case-control outcomes and sampling-weighted samples: the
score z_j'a of a weighted residual a against its variance when genotypes
are drawn given the covariates, zvar_j |a|^2 rho_j, with saddlepoint tails
(see :func:`hratt`).

Deviations from the reference implementations are documented on each
function. BOLT-style inf and mixture fit variance components by this
package's stochastic Lanczos REML. HRATT uses projected single-component
randomized HE, distinct from LDAK-KVIK's partitioned HE and optional Monte
Carlo REML, and offers the same REML.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Optional
import warnings

import numpy as np
from scipy import linalg, stats

from mixmogam._binary import null_logistic
from mixmogam._cg import ConvergenceError, SpectralPreconditioner, _validate_cg_tol, batched_pcg
from mixmogam._fast import HAS_NUMBA
from mixmogam._loco import LocoGenotypes, _projected_norms, _residual_cutoff, loco_groups
from mixmogam._slq import randomized_eigh_op
from mixmogam._vb import (PRIOR_ENET, PRIOR_MIXTURE, VBEngine, _prepare_crossfit_grams,
                           _numba_workers, _validate_n_threads)
from mixmogam.ldscore import ld_scores, ldsc_calibration_ratio
from mixmogam.lmm import LMM, _as_1d_float, _design_matrix
from mixmogam.results import GwasResult
from mixmogam.stage1 import STAGE1_METHODS, ldpred3_stage1_scores, residualize_score

__all__ = ["bolt_inf", "bolt", "hratt", "structure_test", "BOLT_GRID", "HRATT_GRID",
           "HRATT_ALPHAS"]

# BOLT-LMM: f2 = spike share of the prior variance, p = slab probability
BOLT_GRID = [(f2, p) for f2 in (0.5, 0.3, 0.1) for p in (0.5, 0.2, 0.1, 0.05, 0.02, 0.01)]
# LDAK-KVIK's elastic-net grid: (p, F) = (lasso share, ridge variance share)
HRATT_GRID = [(0.5, 0.5), (0.5, 0.3), (0.5, 0.1), (0.1, 0.5), (0.1, 0.3), (0.1, 0.1),
             (0.01, 0.5), (0.01, 0.3), (0.01, 0.1), (0.0, 1.0)]
HRATT_ALPHAS = (-1.0, -0.75, -0.5, -0.25, 0.0)


# Shared machinery


@dataclass
class _Setup:
    y: np.ndarray  # phenotype (working response of the row-scaled model)
    y_p: np.ndarray  # covariate-projected phenotype
    X: np.ndarray  # design incl. intercept (row-scaled with the working weights)
    lg: LocoGenotypes
    labels: list
    n_eff: int  # n - q
    w: Optional[np.ndarray] = None  # sampling weights, mean 1 (None: unweighted)
    v: Optional[np.ndarray] = None  # working weights, mean 1 (None: constant)
    s: Optional[np.ndarray] = None  # row scale sqrt(v) (None: unscaled)
    y_raw: Optional[np.ndarray] = None  # the phenotype as given
    X_raw: Optional[np.ndarray] = None  # the unscaled design
    mu0_clipped: int = 0  # binary: working probabilities clipped in step 1
    Q_raw: Optional[np.ndarray] = None  # orthonormal basis of the unscaled design


def _normalize_weights(sample_weights, n: int) -> Optional[np.ndarray]:
    """Sampling weights scaled to mean one (None stays None)."""
    if sample_weights is None:
        return None
    w = np.asarray(sample_weights, dtype=np.float64)
    if w.shape != (n,) or not np.isfinite(w).all() or np.any(w <= 0):
        raise ValueError("sample_weights must hold one finite positive weight per sample; "
                         "drop samples with zero weight first")
    return w / w.mean()


def _require_rust(rust) -> None:
    """Validate ``rust=`` and fail before any work when the backend is missing."""
    if not isinstance(rust, (bool, np.bool_)):
        raise TypeError("rust must be True or False")
    if rust:
        from mixmogam._rust import require
        require()


def _setup(y, gt, X, max_loco_groups, block, n_threads=1, *, sample_weights=None,
           trait: str = "quantitative", mu_clip: float = 1e-4,
           readahead: Optional[int] = None, prefetch: str = "advise") -> _Setup:
    """The (row-scaled) working model shared by the two-step steps.

    Without weights and for quantitative traits this is the phenotype, the
    design and the genotypes as given. Sampling weights w and, for binary
    traits, the logistic working weights mu0 (1 - mu0) of the covariate-only
    null fit define working weights v (mean one); the model is then fitted
    in row-scaled form, y~ = s y, X~ = s X and z~ = s z with s = sqrt(v), so
    every solver keeps its K + delta I form. The binary working response is
    (y - mu0) / (mu0 (1 - mu0)), whose scaled form is the Pearson residual.
    """
    # A reusable fit must survive the caller refilling its phenotype buffer.
    y = _as_1d_float(y, "y").copy()
    if not np.isfinite(y).all():
        raise ValueError("y contains NaN or infinite values")
    if y.size != gt.n_samples:
        raise ValueError("y and genotypes disagree on the sample count")
    if not HAS_NUMBA:
        warnings.warn("two-step methods without Numba use slow Python/NumPy fallbacks; "
                      "install mixmogam[fast] for production HRATT/BOLT fits",
                      RuntimeWarning, stacklevel=3)
    Xd = _design_matrix(X, y.size, add_intercept=True)
    w = _normalize_weights(sample_weights, y.size)
    clipped = 0
    if trait == "quantitative":
        v, y_work = w, y
    elif trait == "binary":
        if not np.all((y == 0.0) | (y == 1.0)):
            raise ValueError("a binary trait needs outcomes coded 0 (control) and 1 (case)")
        null = null_logistic(y, Xd, weights=w)
        mu = np.clip(null["mu"], mu_clip, 1.0 - mu_clip)
        clipped = int(np.count_nonzero(mu != null["mu"]))
        if clipped:
            warnings.warn(f"{clipped} working probabilities of the null logistic fit were clipped to "
                          f"[{mu_clip:g}, {1 - mu_clip:g}] for step 1", RuntimeWarning, stacklevel=3)
        variance = mu * (1.0 - mu)
        v = variance if w is None else w * variance
        y_work = (y - mu) / variance
    else:
        raise ValueError("trait must be 'quantitative' or 'binary'")
    s = None
    if v is not None:
        v = v / v.mean()
        if np.ptp(v) > 0:
            s = np.sqrt(v)
        else:  # constant working weights: the unscaled model, exactly
            v = None
    Xs = Xd if s is None else Xd * s[:, None]
    Q = linalg.qr(Xs, mode="economic")[0]
    groups, labels = loco_groups(gt.chromosome, max_loco_groups)
    if len(labels) < 2:
        raise ValueError("LOCO needs variants on at least two chromosomes/groups")
    lg = LocoGenotypes(gt, groups, Q, block=block, n_threads=n_threads, row_scale=s,
                       readahead=readahead, prefetch=prefetch)
    ys = y_work if s is None else s * y_work
    y_p = ys - Q @ (Q.T @ ys)
    q = Xd.shape[1]
    return _Setup(y=ys, y_p=y_p, X=Xs, lg=lg, labels=labels, n_eff=y.size - q,
                  w=w, v=v, s=s, y_raw=y, X_raw=Xd,
                  mu0_clipped=clipped,
                  Q_raw=Q if s is None else linalg.qr(Xd, mode="economic")[0])


class _KOp:
    """Kinship operator adapter for :class:`LMM` (K = Z' W Z / sum W)."""

    def __init__(self, lg: LocoGenotypes, weights=None):
        self.lg = lg
        self.n = lg.n
        self.dtype = lg.dtype  # LMM checks CG residuals with matmul(P, dtype=np.float64)
        self.weights = weights
        self._trace = None

    @property
    def trace(self):
        # The variants' projected squared norms are prepared: no genotype pass.
        if self._trace is None and self.weights is None:
            self._trace = self.lg.trace
        elif self._trace is None:
            self._trace = float(self.weights @ self.lg.zz) / float(np.sum(self.weights))
        return self._trace

    def matmul(self, P, dtype=None):
        return self.lg.matmul(P, self.weights, dtype)


def fit_variance_components(st: _Setup, weights=None, random_state=0, basis=None,
                            **slq) -> object:
    """REML variance components with the stochastic Lanczos solver.

    The kinship is Z' W Z / sum(W) over the covariate-projected
    standardized genotypes, applied as a streaming operator. BOLT-LMM uses
    Monte Carlo REML; LDAK-KVIK starts with partitioned randomized HE and
    optionally refines its heritability by Monte Carlo REML. ``basis``
    (:func:`_spectral_basis`, same weights) supplies the eigenpairs the
    solver deflates, which a later CG preconditioner then reuses.
    """
    op = _KOp(st.lg, weights) if basis is None else basis["op"]
    lmm = LMM(st.y, X=st.X, K=op, add_intercept=False, random_state=random_state)
    # Two-step methods use variance components, never the null-model GLS
    # coefficients or prediction methods of a complete LMFit.
    deflation = None if basis is None else (basis["values"], basis["vectors"])
    return lmm._fit_variance_components(solver="slq", deflation_basis=deflation, **slq)


SPECTRAL_BASIS_K = 128  # the REML deflation width; preconditioners use the top 64


def _spectral_basis(st: _Setup, weights=None, random_state=0) -> dict:
    """Top eigenpairs of the (weighted) kinship, computed once.

    The genotype blocks are covariate-projected, so the kinship already
    equals the REML operator S K S: the Lanczos REML deflation and the
    conjugate-gradient preconditioner can share one randomized subspace
    iteration (the deflation's own: width 128, seed ``random_state``)
    instead of each running its own passes over the genotypes.
    """
    op = _KOp(st.lg, weights)
    values, vectors = randomized_eigh_op(op.matmul, st.lg.n,
                                         min(SPECTRAL_BASIS_K, st.lg.n - 1),
                                         random_state=random_state)
    return {"op": op, "values": values, "vectors": vectors}


def _preconditioner(st: _Setup, basis: dict) -> SpectralPreconditioner:
    return SpectralPreconditioner.from_eigenpairs(basis["values"], basis["vectors"], st.lg.n,
                                                  basis["op"].trace, k=min(64, st.lg.n - 2))


def _loco_solve(st: _Setup, delta: float, rhs: np.ndarray, col_group: np.ndarray,
                weights=None, tol: float = 1e-6, pre=None) -> tuple[np.ndarray, dict]:
    """(K_{-g} + delta I)^{-1} rhs[:, r] for g = col_group[r], batched."""
    if pre is None:
        op = _KOp(st.lg, weights)
        pre = SpectralPreconditioner(op.matmul, st.lg.n, op.trace, k=min(64, st.lg.n - 2))

    def apply(P, cols, dtype=None):
        return st.lg.matmul_loco(P, col_group[cols], weights, dtype=dtype) + delta * P

    wide = None if st.lg.dtype == np.float64 else (lambda P, cols: apply(P, cols, np.float64))
    solution, info = batched_pcg(apply, rhs, lambda R: pre(R, delta), tol=tol, max_iter=2000,
                                 apply_exact=wide)
    if not info["converged"]:
        raise ConvergenceError("LOCO conjugate-gradient solve did not converge; association statistics unavailable")
    return solution, info


def _allele_probabilities(cu, zz, Q, mean, sd):
    """F-shrunk covariate predictions of allele frequencies, in (0, 1)."""
    n, q = Q.shape
    fit2 = np.einsum("ij,ij->i", cu, cu)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = fit2 * (n - q) / ((q - 1) * np.maximum(zz - fit2, 0.0))
        shrink = np.where(np.isfinite(F), np.clip(1.0 - 1.0 / F, 0.0, 1.0), 1.0)
    shrink[~(fit2 > 0)] = 0.0
    p = (cu @ Q.T) * (0.5 * sd * shrink)[:, None] + (0.5 * mean)[:, None]
    np.clip(p, 0.5 / n, 1.0 - 0.5 / n, out=p)
    return p


def _ancestry_moments(Q: np.ndarray, a2: np.ndarray) -> dict:
    """The sums over samples that :func:`_ancestry_ratio`'s closed form
    needs for one residual (``a2`` = a_i^2): computed once per residual,
    O(n q^2)."""
    n = Q.shape[0]
    return {"qmax": float(np.sqrt(np.max(np.einsum("ij,ij->i", Q, Q)))) if n else 0.0,
            "a2sum": float(np.sum(a2)), "v": Q.T @ a2, "M": (Q * a2[:, None]).T @ Q,
            "qbar": Q.mean(axis=0), "QtQn": (Q.T @ Q) / max(n, 1)}


def _ancestry_ratio(cu: np.ndarray, zz: np.ndarray, Q: np.ndarray, mean: np.ndarray,
                    sd: np.ndarray, a2: np.ndarray, moments: Optional[dict] = None) -> np.ndarray:
    """Covariate-specific genotype variance of retrospective scores, as a
    ratio to the pooled one (rows: variants).

    Sample i's allele frequency p_ij is half of variant j's genotype count
    fitted on the covariates, the fit's deviations from the mean shrunk by
    (F - 1) / F (zero if F < 1) with F its regression F statistic, so that
    covariates unrelated to the genotype leave the pooled frequency; it is
    kept in [1/(2n), 1 - 1/(2n)]. ``cu`` = z_j'Q are the standardized
    genotypes' projections on the orthonormal design basis ``Q`` (the
    intercept first), ``zz`` their sums of squares, and ``mean`` and ``sd``
    undo the standardization. pi_ij = p_ij (1 - p_ij) is sample i's binomial
    genotype variance up to a constant, as in SPAmix (Ma et al. 2025).
    Returns rho_j = (sum_i a_i^2 pi_ij / sum_i a_i^2) / mean_i pi_ij, the
    factor by which the variance of sum_i a_i z_ij departs from
    zvar_j |a|^2 when allele frequencies follow the covariates (ancestry
    principal components among them) and ``a2`` (a_i^2) varies with
    ancestry.

    p_ij = b_j + s_j Q_i'c_j is linear in the covariates, so unless a
    frequency is clipped both sums are quadratics in c_j: with v = Q'a2 and
    M = Q' diag(a2) Q (``moments``, :func:`_ancestry_moments`; computed here
    if not given), O(q^2) per variant instead of O(n q). A variant whose
    frequencies could reach a clip limit (|Q_i'c| <= |Q_i| |c|) takes the
    per-sample sums; one whose covariates predict nothing (s_j = 0) has
    rho_j = 1. Equal to the per-sample sums up to rounding.
    """
    if Q.shape[1] < 2:
        return np.ones(cu.shape[0])
    n, q = Q.shape
    fit2 = np.einsum("ij,ij->i", cu, cu)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = fit2 * (n - q) / ((q - 1) * np.maximum(zz - fit2, 0.0))
        shrink = np.where(np.isfinite(F), np.clip(1.0 - 1.0 / F, 0.0, 1.0), 1.0)
    shrink[~(fit2 > 0)] = 0.0
    b = 0.5 * mean
    s = 0.5 * sd * shrink
    out = np.ones(cu.shape[0])
    if moments is None:
        moments = _ancestry_moments(Q, a2)
    spread = np.abs(s) * np.sqrt(fit2) * moments["qmax"]
    live = s != 0
    closed = live & (b - spread >= 0.5 / n) & (b + spread <= 1.0 - 0.5 / n)
    if closed.any():
        c, bb, ss = cu[closed], b[closed], s[closed]
        base, lin, quad = bb * (1.0 - bb), ss * (1.0 - 2.0 * bb), ss * ss
        num = (base * moments["a2sum"] + lin * (c @ moments["v"])
               - quad * np.einsum("ij,jk,ik->i", c, moments["M"], c))
        den = base + lin * (c @ moments["qbar"]) - quad * np.einsum("ij,jk,ik->i", c, moments["QtQn"], c)
        out[closed] = num / (moments["a2sum"] * den)
    rest = live & ~closed
    if rest.any():
        p = _allele_probabilities(cu[rest], zz[rest], Q, mean[rest], sd[rest])
        p *= 1.0 - p
        out[rest] = (p @ a2) / (moments["a2sum"] * np.mean(p, axis=1))
    return out


def _projected_residuals(st: _Setup, W: np.ndarray, cache: Optional[dict] = None) -> np.ndarray:
    """(I - QQ') W, kept in ``cache`` (if given) for later calls."""
    if cache is not None and "Wp" in cache:
        return cache["Wp"]
    Wp = st.lg.project(W)
    if cache is not None:
        cache["Wp"] = Wp
    return Wp


def _retro_stats(st: _Setup, W: np.ndarray, retrospective: bool = False,
                 cache: Optional[dict] = None) -> dict:
    """Uncalibrated retrospective chi2 of every variant against its group's
    column of W: n_eff (z'w)^2 / (z'z |w|^2).

    ``retrospective`` adds the test of a row-scaled (sampling-weighted)
    model. With a_g = s (I - QQ') w_g, the weighted residual (orthogonal to
    the covariates), the score z_j'a_g has variance zvar_j |a_g|^2 when the
    genotypes are exchangeable given the covariates, whatever the weights;
    zvar_j = (sum z^2 - |Q_X' z|^2) / n_eff is the unweighted genotype
    variance after covariates. When allele frequencies vary with the
    covariates the variance is zvar_j |a_g|^2 rho_j instead
    (:func:`_ancestry_ratio`). ``chi2_retro`` = (z_j'a_g)^2 / ``V`` with
    ``V`` = zvar_j |a_g|^2 rho_j, and ``A`` holds the a_g. ``cache`` keeps
    the per-sample quantities (they depend on W alone) across calls on
    further variants of the same samples.
    """
    m = st.lg.m
    num = np.zeros(m)
    zz = np.array(st.lg.zz)
    if cache is not None and "wn" in cache:
        wn = cache["wn"]
    else:
        wn = np.einsum("ij,ij->j", W, W)
        if cache is not None:
            cache["wn"] = wn
    Wp = _projected_residuals(st, W, cache)  # Z_j w = z_j (I - QQ') w
    if retrospective:
        A = Wp if st.s is None else Wp * st.s[:, None]
        A2 = A * A
        inv_s = None if st.s is None else 1.0 / st.s
        zvar, rho = np.zeros(m), np.zeros(m)
        anc = {} if cache is None else cache.setdefault("ancestry_moments", {})
    scorer = None if retrospective else getattr(st.lg, "score_numerators", None)
    fused = None if scorer is None else scorer(Wp)
    if fused is not None:
        num = fused  # one parallel read of the calls, no decoded rows
    # Otherwise widen at most 16 MiB of variant rows, retaining each full sample
    # reduction. The minimum one-row tile and native BLAS scratch are separate.
    tile = max(1, (16 * 1024**2) // max(8 * st.lg.n, 1))
    small = getattr(st.lg, "_small_residual", None)
    for idx, g, Z64 in (() if fused is not None else st.lg.wide_slices(tile)):
        num[idx] = Z64 @ Wp[:, g]
        if retrospective:
            # Z64 is wide_slices()'s scratch tile and is not used scaled again.
            if inv_s is None:
                z = Z64
            elif Z64.flags.writeable:
                Z64 *= inv_s
                z = Z64
            else:
                z = Z64 * inv_s
            cu = z @ st.Q_raw
            zsq = np.einsum("ij,ij->i", z, z)
            raw_ss = zsq - np.einsum("ij,ij->i", cu, cu)
            # Either the weighted or the unweighted design can nearly
            # absorb a marker. Undoing weights after rounding loses its
            # residual. The weighted norm in lg.zz is already repaired.
            repair = (raw_ss <= _residual_cutoff(st.lg.n, st.lg.dtype)) & (zz[idx] > 0)
            if small is not None:
                repair |= small[idx]
            if repair.any():
                take = idx[repair]
                raw = st.lg.centred_calls(take) / st.lg.sd[take, None]
                cu[repair] = raw @ st.Q_raw
                zsq[repair] = np.einsum("ij,ij->i", raw, raw)
                raw_ss[repair] = _projected_norms(raw, st.Q_raw, cu[repair])
                num[take] = raw @ A[:, g]
            zvar[idx] = raw_ss / st.n_eff
            if g not in anc:
                anc[g] = _ancestry_moments(st.Q_raw, A2[:, g])
            rho[idx] = _ancestry_ratio(cu, zsq, st.Q_raw, st.lg.mean[idx], st.lg.sd[idx], A2[:, g],
                                       moments=anc[g])
    if small is not None and not retrospective:
        # A rounded raw row need not be nearly orthogonal to Wp even
        # when the actual marker is almost entirely in the design.
        for idx, g in st.lg.slices(tile):
            take = idx[small[idx]]
            if take.size:
                num[take] = st.lg._projected64(take) @ Wp[:, g]
    wg = wn[st.lg.groups]
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = st.n_eff * num * num / (zz * wg)
    chi2[~(zz > 0)] = np.nan
    out = {"chi2": chi2, "num": num, "zz": zz, "wnorm2": wg}
    if retrospective:
        V = zvar * np.einsum("ij,ij->j", A, A)[st.lg.groups] * rho
        with np.errstate(divide="ignore", invalid="ignore"):
            chi2_retro = num * num / V
        chi2_retro[~((zz > 0) & (V > 0))] = np.nan
        out.update({"V": V, "chi2_retro": chi2_retro, "A": A, "rho": rho})
    return out


def _genotype_spa(st: _Setup, A: np.ndarray, idx: np.ndarray, U: np.ndarray, V: np.ndarray,
                  lam, n_threads: int, two_sided: str = "distance",
                  status: Optional[np.ndarray] = None) -> tuple:
    """Retrospective saddlepoint p-values (and logs) of scores
    ``U`` = z_j'a_g for variants ``idx``. ``lam``: a scalar or one value per
    LOCO group (lambda_g = 1 / kappa_g under ``relatedness``).

    With covariates, genotypes are independent Binomial(2, p_ij) draws at
    the covariate-predicted allele frequencies, conditional on the observed
    missing-call mask. This assumes Hardy-Weinberg equilibrium conditional
    on those covariates. An intercept-only design retains the empirical
    genotype distribution. Scores are first centred and scaled by
    sqrt(lam K''(0) / V), so that the bulk agrees with the calibrated
    normal statistic; ``two_sided`` as in :func:`mixmogam._spa.spa_pvalue`.
    An unavailable tail has a NaN p-value: one RuntimeWarning counts the
    reasons, unless ``status`` (int8, one per variant) receives their codes.
    """
    from mixmogam._spa import _binomial_spa, _unavailable, spa_pvalue

    n = st.lg.n
    p = np.full(idx.size, np.nan)
    log_p = np.full(idx.size, np.nan)
    codes = np.zeros(idx.size, dtype=np.int8) if status is None else status
    groups = st.lg.groups[idx]
    lam_vec = np.ndim(lam) > 0  # a per-group lambda_g (1 / kappa_g)
    lam_all = lam
    for g in np.unique(groups):
        lam = float(lam_all[g]) if lam_vec else lam_all
        a = np.ascontiguousarray(A(g) if callable(A) else A[:, g])
        a2 = float(a @ a)
        sel = np.flatnonzero(groups == g)
        # Keep per-sample probability and genotype tiles bounded.
        tile = min(256, max(1, (8 * 1024**2) // (32 * n)))
        for start in range(0, sel.size, tile):
            rows = sel[start : start + tile]
            z = st.lg._decode(idx[rows], scaled=False)
            if st.Q_raw.shape[1] > 1:
                z64 = z.astype(np.float64)
                js = idx[rows]
                af = _allele_probabilities(z64 @ st.Q_raw, np.einsum("ij,ij->i", z64, z64),
                                            st.Q_raw, st.lg.mean[js], st.lg.sd[js])
                called = np.asarray(st.lg.gt.G[:, js]).T != -1
                variance = (2 * af * (1 - af) * called) @ (a * a)
                raw_score = U[rows] * st.lg.sd[js] + st.lg.mean[js] * a.sum()
                ratio = lam * variance / (V[rows] * st.lg.sd[js] ** 2)
                tile_codes = np.empty(rows.size, dtype=np.int8)
                p[rows], log_p[rows] = _binomial_spa(raw_score, a, af, called, st.lg.mean[js],
                                                     var_ratio=ratio, two_sided=two_sided,
                                                     n_threads=n_threads, variance=variance,
                                                     status=tile_codes)
                codes[rows] = tile_codes
                continue
            values, freqs = np.zeros((rows.size, 4)), np.zeros((rows.size, 4))
            for r in range(rows.size):
                vals, counts = np.unique(z[r], return_counts=True)
                values[r, : vals.size], freqs[r, : vals.size] = vals, counts / n
            mean = np.sum(values * freqs, axis=1, keepdims=True)
            var = np.sum((values - mean) ** 2 * freqs, axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = lam * a2 * var / V[rows]
            tile_codes = np.empty(rows.size, dtype=np.int8)
            p[rows], log_p[rows] = spa_pvalue(U[rows], a, values, freqs, var_ratio=ratio,
                                              two_sided=two_sided, n_threads=n_threads,
                                              _status=tile_codes)
            codes[rows] = tile_codes
    if status is None:
        _unavailable(codes)
    return p, log_p


def _genotype_tails(st: _Setup, A: np.ndarray, U: np.ndarray, V: np.ndarray,
                    chi2_normal: np.ndarray, lam: float, threshold: float, n_threads: int,
                    two_sided: str = "distance", *, status=None, exact=None) -> tuple:
    """:func:`_saddlepoint_tails` with the genotype saddlepoint of scores
    ``U`` against the coefficients ``A`` (one column per group), and the
    counts of unavailable tails by reason (``extra["spa_unavailable"]``),
    named in one RuntimeWarning."""
    from mixmogam._spa import _unavailable

    report = status is None
    if report:
        status = np.zeros(U.size, dtype=np.int8)

    def spa(idx):
        codes = np.empty(idx.size, dtype=np.int8)
        out = _genotype_spa(st, A, idx, U[idx], V[idx], lam, n_threads, two_sided, status=codes)
        status[idx] = codes
        return out

    return (*_saddlepoint_tails(chi2_normal, threshold, spa, exact=exact), _unavailable(status) if report else None)


def _saddlepoint_tails(chi2_normal: np.ndarray, threshold: float, spa, *, exact=None) -> tuple:
    """p-values and chi2 statistics with saddlepoint tails above |z| =
    ``threshold``: ``spa(idx)`` returns (p, log p) of those variants. An
    unavailable tail (NaN log p) leaves p and chi2 NaN, never the normal
    tail; the count is of saddlepoint results."""
    from scipy.special import ndtri_exp

    p = stats.chi2.sf(chi2_normal, 1)
    chi2 = chi2_normal.copy()
    use_spa = np.isfinite(chi2_normal) & (chi2_normal > threshold * threshold)
    if exact is not None:
        idx, log_p = exact
        use_spa[idx] = False
        p[idx] = np.exp(log_p)
        chi2[idx] = ndtri_exp(log_p - np.log(2.0)) ** 2
    tail = np.flatnonzero(use_spa)
    n_spa = 0
    if tail.size:
        p_spa, log_p = spa(tail)
        ok = np.isfinite(log_p) & (log_p <= 0) & (p_spa >= 0) & (p_spa <= 1)
        p[tail] = np.where(ok, p_spa, np.nan)
        chi2[tail] = np.nan
        chi2[tail[ok]] = ndtri_exp(log_p[ok] - np.log(2.0)) ** 2
        n_spa = int(ok.sum())
    return p, chi2, n_spa


CALIBRATION_OVERSAMPLE = 1.25


def _calibration_draw(st: _Setup, n_cal: int, rng) -> np.ndarray:
    """Calibration candidates, drawn before the LOCO residuals exist.

    BOLT-LMM-inf (Loh et al. 2015) calibrates on random SNPs whose GRAMMAR
    (Aulchenko et al. 2007) chi2, a function of
    the residuals, is below 5. Polymorphic SNPs drawn in random order and
    filtered afterwards (rejection sampling: the same distribution) let the
    candidates' prospective solves share the residuals' CG passes. About a
    quarter more are drawn than needed; a short second solve covers a
    shortfall.
    """
    if (not isinstance(n_cal, (int, np.integer)) or isinstance(n_cal, (bool, np.bool_))
            or n_cal < 1):
        raise ValueError("n_calibration must be a positive integer")
    pool = np.nonzero(st.lg.zz > 0)[0]
    if pool.size == 0:
        raise ValueError("calibration needs polymorphic SNPs outside the covariate span")
    size = min(pool.size, int(np.ceil(CALIBRATION_OVERSAMPLE * n_cal)) + 4)
    return rng.choice(pool, size=size, replace=False)


def _solve_with_calibration(st: _Setup, delta: float, rhs: np.ndarray, col_group: np.ndarray,
                            cand: np.ndarray, weights=None, tol: float = 1e-6, pre=None):
    """LOCO solves for ``rhs`` and for the candidates' genotypes, batched.

    Returns the ``rhs`` solutions, the candidates' rows and solutions, and
    the CG information of the shared run.
    """
    Zc = st.lg.rows(cand)
    groups = np.concatenate([np.asarray(col_group, dtype=np.int64), st.lg.groups[cand]])
    X, info = _loco_solve(st, delta, np.column_stack([rhs, Zc.T]), groups,
                          weights=weights, tol=tol, pre=pre)
    r = rhs.shape[1]
    return X[:, :r], {"cand": cand, "Z": Zc, "V": X[:, r:]}, info


def _calibration_quadratics(Z: np.ndarray, V: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Contract up to three accepted rows and their solves at a time."""
    quad = np.empty(keep.size)
    lo = 0
    while lo < keep.size:
        hi = min(lo + 2, keep.size)
        if hi + 1 == keep.size:
            hi += 1  # keep the final row in the same multi-row contraction
        ix = keep[lo:hi]
        quad[lo:hi] = np.einsum("ij,ji->i", Z[ix], np.asfortranarray(V[:, ix]))
        lo = hi
    return quad


def _calibrate_inf(st: _Setup, vg: float, delta: float, rs: dict, n_cal: int, rng,
                   drawn: dict, weights=None, pre=None, tol: float = 1e-6) -> dict:
    """BOLT-LMM-inf calibration constant from exact prospective statistics.

    For ``n_cal`` random SNPs with GRAMMAR chi2 < 5, c_j = D_prosp / D_retro
    with D_prosp = vg z'(K_{-g} + delta I)^{-1} z and D_retro = (z'z / n_eff)
    |w|^2; the constant is mean(c_j). ``cv`` = sd(c_j) / mean(c_j) measures
    how far the proportional-denominator assumption is from holding.
    ``drawn`` holds the candidates solved together with the residuals
    (:func:`_solve_with_calibration`); the first ``n_cal`` that qualify are
    used, as from uniform sampling among all qualifying SNPs.
    """
    qualifies = (rs["chi2"] < 5.0) & (rs["zz"] > 0)
    if not qualifies.any():
        qualifies = rs["zz"] > 0  # as before: no SNP below 5, use any
    if not qualifies.any():
        raise ValueError("calibration needs polymorphic SNPs outside the covariate span")
    cand, Zc, V = drawn["cand"], drawn["Z"], drawn["V"]
    keep = np.nonzero(qualifies[cand])[0][:n_cal]
    sel = cand[keep]
    quad = _calibration_quadratics(Zc, V, keep)
    if weights is None:
        norm2 = np.einsum("ij,ij->j", V, V)[keep]
    short = min(n_cal, int(qualifies.sum())) - sel.size
    if short > 0:
        rest = np.setdiff1d(np.nonzero(qualifies)[0], cand)
        extra = rng.choice(rest, size=min(short, rest.size), replace=False)
        Ze = st.lg.rows(extra)
        Ve, _ = _loco_solve(st, delta, Ze.T, st.lg.groups[extra], weights=weights, tol=tol, pre=pre)
        sel = np.r_[sel, extra]
        quad = np.r_[quad, _calibration_quadratics(Ze, Ve, np.arange(extra.size))]
        if weights is None:
            norm2 = np.r_[norm2, np.einsum("ij,ij->j", Ve, Ve)]
    order = np.argsort(sel)
    sel = sel[order]
    d_prosp = vg * quad[order]
    d_retro = rs["zz"][sel] / st.n_eff * rs["wnorm2"][sel]
    ratio = d_prosp / d_retro
    c = float(np.mean(ratio))
    out = {"c": c, "cv": float(np.std(ratio) / c), "ratios": ratio, "snps": sel,
           "d_prosp": d_prosp}
    if weights is None:
        # Sensitivity only. If the omitted fraction f contributes independent
        # noise, Cov(y) = (1-f) vg H + f (vg+ve) I for H = K_-g + delta I.
        # The same v = H^-1 z gives both terms of v' Cov(y) v.
        f = st.lg.m_group[st.lg.groups[sel]] / st.lg.m
        d_alt = (1 - f) * d_prosp + f * vg * (1 + delta) * norm2[order]
        out["c_omitted"] = float(np.mean(d_alt / d_retro))
    return out


def _loco_eigh(st: _Setup, k: int, n_iter: int = 4, oversampling: int = 12,
               random_state=0, weights=None) -> list:
    """Top-k eigenpairs of every LOCO kinship K_{-g}, batched.

    Randomized subspace iteration (Halko et al. 2011) run for all groups at
    once: each pass over the genotypes applies every K_{-g} to its own
    block of columns (:meth:`LocoGenotypes.matmul_loco`). When the search
    spans the residual space one shared basis suffices. Returns one
    ``(values, vectors, lam_bar)`` per group; ``lam_bar`` is the mean of the
    remaining eigenvalues in the d-dimensional covariate-residual space,
    (trace K_{-g} - sum values) / (d - k) for k < d, or 0 when k == d.
    """
    lg = st.lg
    n, G = lg.n, lg.n_groups
    d = int(st.n_eff)
    if d < 1:
        raise ValueError("spectral approximation requires positive residual degrees of freedom")
    k = max(1, min(k, d))
    L = min(k + oversampling, d)
    col_group = np.repeat(np.arange(G), L)
    rng = np.random.default_rng(random_state)
    w = np.ones(lg.m) if weights is None else np.asarray(weights, dtype=np.float64)
    sq = np.bincount(lg.groups, weights=w * lg.zz, minlength=G)
    wsum = np.bincount(lg.groups, weights=w, minlength=G)

    def orth(Y):
        return np.concatenate(
            [np.linalg.qr(Y[:, g * L : (g + 1) * L], mode="reduced")[0] for g in range(G)],
            axis=1)

    if L == d:
        # A basis of the entire residual space works for every group.
        # Iterating K on it could lose null directions of a low-rank K.
        basis = np.linalg.qr(lg.project(rng.standard_normal((n, d))), mode="reduced")[0]
        # Accumulate in float64. Float32 noise on zero eigenvalues is
        # amplified when the residual variance is small.
        own = np.zeros((G, d, d))
        for idx, g, Z in lg.wide_slices((16 * 1024**2) // (8 * n)):
            A = Z @ basis
            own[g] += A.T @ (A if weights is None else A * w[idx, None])
        total = own.sum(axis=0)
    else:
        Q = orth(lg.matmul_loco(rng.standard_normal((n, G * L)), col_group, weights))
        for _ in range(n_iter - 1):
            Q = orth(lg.matmul_loco(Q, col_group, weights))
        KQ = lg.matmul_loco(Q, col_group, weights)
    out = []
    for g in range(G):
        if L == d:
            Qg = basis
            B = (total - own[g]) / (wsum.sum() - wsum[g])
        else:
            Qg = Q[:, g * L : (g + 1) * L]
            B = Qg.T @ KQ[:, g * L : (g + 1) * L]
        vals, vecs = np.linalg.eigh(0.5 * (B + B.T))
        order = np.argsort(vals)[::-1][:k]
        vals = np.maximum(vals[order], 0.0)
        trace_g = (sq.sum() - sq[g]) / (wsum.sum() - wsum[g])
        lam_bar = max((trace_g - vals.sum()) / (d - k), 0.0) if d > k else 0.0
        out.append((vals, Qg @ vecs[:, order], lam_bar))
    return out


def _spectral_values(st, rows, P, vals, lam_bar, delta):
    np.square(P, out=P)
    values = P @ (1.0 / (vals + delta))
    # At full width the tail is exactly empty. Subtracting rounded
    # norms would amplify storage error by 1/delta.
    if vals.size < st.n_eff:
        tail = np.maximum(st.lg.zz[rows] - P.sum(axis=1), 0.0)
        values += tail / (lam_bar + delta)
    return values


def _spectral_quadform(st: _Setup, bases: list, delta: float) -> np.ndarray:
    """z_j' M_g z_j for every variant, with its group's
    M_g = U (L + d)^{-1} U' + (I - U U') / (lam_bar + d).

    The low-rank-plus-flat approximation of z'(K_{-g} + delta I)^{-1} z:
    exact on the leading (structure) eigenvectors of the LOCO kinship, a
    constant on its bulk. ``bases`` holds one ``(values, vectors, lam_bar)``
    per LOCO group (or a single entry used for every group).
    """
    out = np.zeros(st.lg.m)
    # Z_j u = z_j (I - QQ') u. Slices arrive in group order, so one projected
    # basis is held at a time; rows are widened in tiles of at most 32 MiB.
    tile = max(1, (32 * 1024**2) // max(8 * st.lg.n, 1))
    current, basis = None, None
    for idx, g, Z in st.lg.raw_slices():
        key = g if len(bases) > 1 else 0
        if key != current:
            current, basis = key, None  # release the previous projection first
            vals, U, lam_bar = bases[key]
            basis = (vals, st.lg.project(U), lam_bar)
        vals, U, lam_bar = basis
        for start in range(0, idx.size, tile):
            rows = idx[start : start + tile]
            # U is already projected, so residual and raw rows are
            # interchangeable except for cancellation near rank loss.
            P = st.lg._repair_rows(rows, Z[start : start + tile].astype(np.float64)) @ U
            out[rows] = _spectral_values(st, rows, P, vals, lam_bar, delta)
    return out


def _spectral_calibration_quadform(st: _Setup, bases: list, delta: float, snps: np.ndarray) -> np.ndarray:
    """The spectral quadratic form at the calibration variants only."""
    out = np.zeros(st.lg.m)
    selected = np.zeros(st.lg.m, dtype=bool)
    selected[snps] = True
    current, basis = None, None
    tile = max(1, (32 * 1024**2) // max(8 * st.lg.n, 1))
    for idx, g in st.lg.slices():
        rows = idx[selected[idx]]
        if not rows.size:
            continue
        key = g if len(bases) > 1 else 0
        if key != current:
            current = key
            vals, U, lam_bar = bases[key]
            basis = (vals, st.lg.project(U), lam_bar)
        vals, U, lam_bar = basis
        for start in range(0, rows.size, tile):
            take = rows[start:start + tile]
            P = st.lg._repair_rows(take, st.lg._decode(take).astype(np.float64)) @ U
            out[take] = _spectral_values(st, take, P, vals, lam_bar, delta)
    return out


def _carrier_family_columns(st: _Setup, p, rel, threshold, p_max, fam_max, maf_max,
                            binary) -> dict:
    """(iv) Per-variant ``carrier_families`` (NaN unless p < ``p_max`` and
    MAF < ``maf_max``: common variants have carriers in many families, and
    a hit's whole carrier graph would be costly) and
    ``few_carrier_families`` (<= ``fam_max``). Saddlepoint tails assume
    independent carriers; carriers clustered in 1-3 families read
    1.2-2.3x nominal at 1e-3 under kappa_g in simulated rare binary nulls,
    in every MAC bin (simulation estimate from internal review runs, not
    archived in this repo)."""
    from mixmogam._relatedness import carrier_families

    p = np.asarray(p, dtype=np.float64)
    fam = np.full(p.size, np.nan)
    half = st.lg.mean / 2.0
    maf = np.minimum(half, 1.0 - half)
    idx = np.flatnonzero(np.isfinite(p) & (p < p_max) & (maf < maf_max))
    fam[idx] = carrier_families(st.lg, rel, idx, threshold)
    few = np.zeros(p.size, dtype=bool)
    few[idx] = fam[idx] <= fam_max
    n_few = int(few.sum())
    if binary and n_few:
        warnings.warn(
            f"relatedness: {n_few} variant(s) with p < {p_max:g} have their minor-allele "
            f"carriers in <= {fam_max} families (few_carrier_families); the saddlepoint "
            "assumes independent carriers and such tests read 1.2-2.3x nominal at 1e-3 in "
            "simulated families. Confirm them in an unrelated subset", RuntimeWarning,
            stacklevel=4)
    return {"carrier_families": fam, "few_carrier_families": few,
            "carrier_families_p": float(p_max), "n_few_carrier_families": n_few}


def _result(st: _Setup, gt, chi2, beta_z, se_z, extra: dict, p=None) -> GwasResult:
    if any(extra.get(key) is False for key in ("cv_converged", "loco_converged")):
        warnings.warn("variational fit did not converge; inspect cv_converged/loco_converged before using results",
                      RuntimeWarning, stacklevel=3)
    sd = st.lg.sd
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = np.where(sd > 0, beta_z / sd, np.nan)
        se = np.where(sd > 0, se_z / sd, np.nan)
    if p is None:
        p = stats.chi2.sf(chi2, 1)
    ctx = extra.pop("_carrier_ctx", None)
    if ctx is not None:
        extra.update(_carrier_family_columns(st, p, *ctx))
    res = GwasResult(
        chromosome=np.asarray(gt.chromosome),
        position=np.asarray(gt.position),
        p=p,
        variant_ids=np.asarray(gt.variant_ids),
        f_stat=chi2,
        beta=beta,
        se=se,
        af=st.lg.mean / 2.0,
        effect_allele=gt.allele1, other_allele=gt.allele2,
        n=st.lg.n,
    )
    res.extra.update({"statistic": "chi2", "n": st.lg.n,
                      "n_loco_groups": st.lg.n_groups, "loco_groups": list(st.labels)})
    res.extra.update(extra)
    return res


SPECTRAL_WIDTHS = (64, 128, 256, 512)
SPECTRAL_CV_TARGET = 0.03


def _spectral_denominator(st: _Setup, vg: float, delta: float, cal: dict,
                          n_spectral="auto", weights=None, shared_bases=None) -> dict:
    """Structure-aware denominators D_j = c' vg z' M_g z (mixmogam extension).

    M_g is the low-rank-plus-flat approximation of (K_{-g} + delta I)^{-1}
    on the top-k eigenvectors of the SNP's own LOCO kinship
    (:func:`_loco_eigh`, :func:`_spectral_quadform`); c' is calibrated on the
    same prospective SNPs as BOLT-LMM-inf's constant. The LOCO basis
    matters: a basis from the full kinship contains each SNP's own LD
    block, which reintroduces proximal contamination into the denominator.

    ``n_spectral="auto"`` widens k through 64, 128, 256, 512 until the
    spread of the ratio over the calibration SNPs falls below 3%: the bulk
    of an LD-rich kinship is not flat, and the calibration SNPs measure how
    much of it the basis misses. An integer fixes k.
    """
    widths = (SPECTRAL_WIDTHS if n_spectral == "auto" else (int(n_spectral),))
    if min(widths) < 1:
        raise ValueError("n_spectral must be a positive integer or 'auto'")
    widths = tuple(dict.fromkeys(min(k, max(1, int(st.n_eff))) for k in widths))
    best = None
    for width_index, k in enumerate(widths):
        bases = shared_bases if shared_bases is not None else _loco_eigh(st, k, weights=weights)
        if n_spectral == "auto" and width_index + 1 < len(widths):
            # A different GEMM shape can change the last bits of a
            # calibration quadratic form. Only skip a whole-genome pass
            # for a clear rejection; check the full calculation near the
            # threshold or when cancellation makes it ill-conditioned.
            selected = _spectral_calibration_quadform(st, bases, delta, cal["snps"])
            ratio = cal["d_prosp"] / (vg * selected[cal["snps"]])
            mean = float(np.mean(ratio))
            cv = float(np.std(ratio) / mean)
            least = min(min(float(np.min(vals + delta)), bulk + delta) for vals, _, bulk in bases)
            with np.errstate(divide="ignore", invalid="ignore"):
                condition = (np.max(st.lg.zz[cal["snps"]] /
                                    (least * np.abs(selected[cal["snps"]])))
                             if least > 0 and np.size(cal["snps"]) else np.inf)
            margin = (max(1e-10, 64 * np.finfo(float).eps * (st.lg.n + k) * condition)
                      if np.isfinite(condition) else np.inf)
            if np.isfinite(cv) and np.isfinite(margin) and cv > SPECTRAL_CV_TARGET + margin:
                continue
        A = _spectral_quadform(st, bases, delta)
        ratio = cal["d_prosp"] / (vg * A[cal["snps"]])
        c_s = float(np.mean(ratio))
        best = {"D": c_s * vg * A, "c": c_s, "cv": float(np.std(ratio) / c_s),
                "ratios": ratio, "k": k}
        if best["cv"] <= SPECTRAL_CV_TARGET:
            break
    return best


def _inf_core(st: _Setup, fit, n_cal: int, rng, tol: float,
              denominator: str = "constant", n_spectral="auto", basis=None, shared_bases=None) -> dict:
    """BOLT-LMM steps 1a-1b on a prepared setup.

    ``denominator="constant"`` is BOLT-LMM-inf: D_j = c (z'z / n_eff) |w|^2.
    ``"spectral"`` uses :func:`_spectral_denominator`. ``kappa`` = D_constant
    / D is the per-SNP factor that turns the constant-calibrated statistic
    into the structure-aware one.
    """
    if denominator not in ("constant", "spectral"):
        raise ValueError(f"unknown denominator {denominator!r}")
    G = st.lg.n_groups
    if basis is not None:
        pre = _preconditioner(st, basis)
    else:
        op = _KOp(st.lg)
        pre = SpectralPreconditioner(op.matmul, st.lg.n, op.trace, k=min(64, st.lg.n - 2))
    cand = _calibration_draw(st, n_cal, rng)
    U, drawn, info = _solve_with_calibration(st, fit.delta, np.repeat(st.y_p[:, None], G, axis=1),
                                             np.arange(G), cand, tol=tol, pre=pre)
    rs = _retro_stats(st, U)
    cal = _calibrate_inf(st, fit.vg, fit.delta, rs, n_cal, rng, drawn, pre=pre, tol=tol)
    D_const = cal["c"] * rs["zz"] / st.n_eff * rs["wnorm2"]
    if denominator == "constant":
        D = D_const
    else:
        sp = _spectral_denominator(st, fit.vg, fit.delta, cal, n_spectral, shared_bases=shared_bases)
        cal = {**cal, "c_constant": cal["c"], "cv_constant": cal["cv"],
               "c": sp["c"], "cv": sp["cv"], "ratios": sp["ratios"], "k": sp["k"]}
        D = sp["D"]
    # A polymorphic variant absorbed by the covariates has no estimable
    # effect. Mask the denominator before deriving any of the outputs.
    D[~(rs["zz"] > 0)] = np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = rs["num"] ** 2 / D
        # prospective-equivalent effect sizes: D approximates vg z'V^-1 z
        beta_z = rs["num"] * fit.vg / D
        se_z = fit.vg / np.sqrt(D)
        kappa = D_const / D
    return {"U": U, "rs": rs, "cal": cal, "chi2": chi2, "beta_z": beta_z,
            "se_z": se_z, "kappa": kappa, "cg_iterations": info["iterations"]}


def _fit_extra(fit) -> dict:
    return {"delta": fit.delta, "vg": fit.vg, "ve": fit.ve,
            "pseudo_heritability": fit.pseudo_heritability}


# BOLT-LMM


# calibration_cv above which the constant denominator warns: 0.5% without
# structure, 2% with K - 1 ancestry PCs, 13-23% under strong structure
# (archive 20261003T081812Z-structure-calibration; review of 16 November);
# the spectral denominator's own target is 3%.
_CALIBRATION_CV_WARN = 0.05


def _warn_calibration_spread(cv, denominator: str, method: str) -> None:
    """Warn when one calibration constant cannot fit the calibration SNPs."""
    if denominator == "constant" and cv is not None and np.isfinite(cv) and cv > _CALIBRATION_CV_WARN:
        warnings.warn(
            f"{method}: the prospective/retrospective ratio varies over the calibration SNPs "
            f"(calibration_cv {cv:.3f} > {_CALIBRATION_CV_WARN}), so one constant cannot calibrate "
            "every variant: in the simulated F_ST 0.3 null panel, low-loading variants read "
            "inflated and high-loading variants read deflated (null lambda_GC 1.34 -> 0.64 "
            "from lowest to highest loading quintile; direction depends on the covariance "
            "structure), and effects carry the same error. "
            "Include ancestry principal components among the covariates, or use "
            "denominator='spectral'", RuntimeWarning, stacklevel=3)


def _loco_diagnostics(st, cal, method, *, retrospective=False):
    """Compare two models of the variance of the infinitesimal LOCO score."""
    fraction = st.lg.m_group / st.lg.m
    c, alt = cal.get("c_constant", cal["c"]), cal["c_omitted"]
    # Spread measures heterogeneity between markers. Even a small spread
    # can conceal a common scale error when LOCO excludes substantial signal.
    if not retrospective and abs(alt - c) > 0.05 * c:
        warnings.warn(
            f"{method}: the largest LOCO group contains {fraction.max():.1%} of markers. "
            f"Treating omitted genetic variance as independent noise changes the "
            f"infinitesimal calibration constant from {c:.3g} to {alt:.3g}. "
            "Concentrated signal can make this marker-share proxy conservative. "
            "Check null markers on simulated traits with effects elsewhere or compare "
            "with exact LOCO refits. This sensitivity check does not adjust p-values.",
            RuntimeWarning, stacklevel=3)
    out = {"loco_omitted_fraction": fraction, "calibration_constant": c,
           "calibration_omitted": alt}
    if not retrospective:
        out["expected_null_scale"] = 1.0 / c
    return out


def _retrospective_pairs(st, gt, spec, threshold):
    """Resolve external pairs and the trace correction once for all traits."""
    if spec is None and threshold is None:
        return None

    import os
    from mixmogam._relatedness import covariate_factor, resolve_relatedness

    if isinstance(spec, str) and spec == "auto":
        raise ValueError("retrospective calibration requires external pairs, not relatedness='auto'")
    if threshold is not None and not isinstance(spec, (str, os.PathLike)):
        raise ValueError("relatedness_threshold requires a relatedness file")
    threshold = 0.025 if threshold is None else threshold
    if not 0 <= threshold < 0.5:
        raise ValueError("relatedness_threshold is a KING kinship in [0, 0.5)")
    rel, info = resolve_relatedness(spec, gt, mean=None, model_idx=None, threshold=threshold, options={})
    if np.any((rel.upper.data < 0) | (rel.upper.data > 1)):
        raise ValueError("retrospective relatedness must be in [0, 1] (twice kinship)")
    if not rel.n_pairs:
        warnings.warn("No relatedness pairs retained. Assuming unrelated samples. "
                      "Check sample IDs and the kinship threshold.", RuntimeWarning, stacklevel=3)
    cx, trace = covariate_factor(rel, st.Q_raw, st.n_eff)
    # A design spanning all genetic variation can leave a few rounding
    # units of apparent variance after the trace subtraction.
    if not np.isfinite(trace) or rel.n - trace <= 64 * np.finfo(float).eps * rel.n:
        raise ValueError("relatedness leaves no positive genotype variance after covariate projection")
    return rel, {**rel.summary(), **info, "c_X": cx, "trace_QPhiQ": trace}


def _retrospective_test(st, core, pairs, extra):
    """Keep the original effect estimate. Only its sampling variance changes."""
    scale = np.ones(st.lg.n_groups)
    if pairs is not None:
        rel, info = pairs
        kappa = rel.kappa(_projected_residuals(st, core["U"]))
        scale = kappa * info["c_X"]
        if not np.all(np.isfinite(scale) & (kappa > 64 * np.finfo(float).eps)):
            raise ValueError("nonpositive or invalid retrospective variance, check relatedness pairs")
        extra["relatedness"] = {**info, "kappa": kappa}
    extra["calibration_by_group"] = scale
    c = core["cal"]["c"]
    core["chi2"] = core["rs"]["chi2"]
    if pairs is None:
        core["se_z"] /= np.sqrt(c)
    else:
        core["chi2"] /= scale[st.lg.groups]
        core["se_z"] *= np.sqrt(scale / c)[st.lg.groups]


def _marker_test(st, core, marker, extra):
    """:func:`_retrospective_test` with a genotype variance per marker and stratum."""
    from mixmogam._marker import variance_ratio

    strata, sd = marker
    rs = core["rs"]
    scale = variance_ratio(sd, strata.state(_projected_residuals(st, core["U"]))["energy"], st.lg.groups,
                           rs["zz"] * st.lg.sd**2 / st.n_eff * rs["wnorm2"])
    core["chi2"] = rs["chi2"] / scale
    core["se_z"] *= np.sqrt(scale / core["cal"]["c"])
    extra.update(calibration_by_variant=scale, variance_mode=strata.mode,
                 variance_stratum_sizes=strata.size.copy())


def bolt_inf(y, gt, X=None, *, max_loco_groups: int = 25, n_calibration: int = 30,
             denominator: str = "constant", n_spectral="auto",
             relatedness=None, relatedness_threshold=None,
             cg_tol: float = 1e-6, slq_tol: float = 1e-6, random_state: int = 0,
             block: int = 4096, trait_batch_size: int = 8,
             variance_groups=None, variance_axis=None) -> GwasResult | list[GwasResult]:
    """BOLT-style inf (mixmogam): infinitesimal mixed-model association with LOCO, after BOLT-LMM-inf.

    ``random_state`` (default 0) seeds REML probes, the spectral basis and calibration SNPs.

    Steps 1a-1b of Loh et al. (2015): variance components on all SNPs (not
    refitted per LOCO group, BOLT's default), V_{-g}^{-1} y for every LOCO
    group by batched conjugate gradients, the retrospective statistic for
    every SNP, and the calibration constant from exact prospective
    statistics at ``n_calibration`` random SNPs. No n x n matrix is formed.
    ``extra["calibration_omitted"]`` assesses sensitivity to treating each
    group's marker share as independent omitted variance. Compare it with
    ``extra["calibration_constant"]`` (c). ``extra["expected_null_scale"]``
    is 1/c, the expected mean chi-square under constant calibration if the
    uncalibrated retrospective null has unit mean. These diagnostics leave
    inference unchanged.
    The Lanczos REML run stops once h2 has converged to ``slq_tol`` (at
    most 24 steps; 0 runs all 24; :meth:`mixmogam.lmm.LMM.fit`).

    ``denominator="spectral"`` (mixmogam extension, not BOLT-LMM) replaces
    the proportional denominator by a structure-aware one; see
    :func:`_inf_core`.

    Experimental ``denominator="retrospective"`` uses the retrospective
    score directly. It assumes exchangeable null genotypes after covariate
    adjustment unless external ``relatedness`` is supplied. Include ancestry
    covariates. Supply a Relatedness, a sparse matrix, zero-based
    (i, j, r) arrays with r = twice kinship, or a KING .kin0 or GCTA
    .grm.sp file (files keep kinship > relatedness_threshold, default
    0.025). No internal pair estimation. The original effect estimates
    retain the constant calibration. Standard errors and tests use
    ``extra["calibration_by_group"]`` in ``extra["loco_groups"]`` order.
    ``calibration_constant``, ``calibration_cv`` and ``calibration_omitted``
    describe the reference calculation only. ``expected_null_scale`` is
    omitted for this option.

    Experimental ``denominator="marker"`` estimates genotype variance within
    strata and uses the same fixed effects and relatedness inputs. Supply
    one label per sample in ``variance_groups`` (2 to 32 groups), or a
    continuous ``variance_axis``. Include all group contrasts or the axis
    itself in X. Only the variance calculation bins the axis by rank (up
    to 16 strata, ties together). Each stratum needs at least two people.
    The working genotype covariance of a pair is twice kinship times the
    product of the two stratum standard deviations. This assumes adequate
    within-stratum sample sizes and a correctly adjusted mean. The active
    factors are in ``extra["calibration_by_variant"]``, in test order.
    Effects still use the original constant.

    A samples-by-traits matrix with multiple columns returns one result per
    column. The traits share a design, genotype moments, spectral basis and
    trace probes. trait_batch_size limits simultaneous phenotype Lanczos
    vectors (default 8). Each trait retains its own stopping rule, LOCO
    solves and calibration. A fixed integer seed reproduces the probes and
    calibration SNP draws of separate calls.
    """
    _validate_cg_tol(cg_tol)
    y = np.asarray(y, dtype=np.float64)
    many = y.ndim == 2 and y.shape[0] == gt.n_samples and y.shape[1] > 1
    if (isinstance(trait_batch_size, (bool, np.bool_))
            or not isinstance(trait_batch_size, (int, np.integer)) or trait_batch_size < 1):
        raise ValueError("trait_batch_size must be a positive integer")
    if not np.isfinite(y).all():
        raise ValueError("y contains NaN or infinite values")
    retro = denominator in ("retrospective", "marker")
    if denominator != "marker" and (variance_groups is not None or variance_axis is not None):
        raise ValueError("variance_groups and variance_axis require denominator='marker'")
    if not retro and (relatedness is not None or relatedness_threshold is not None):
        raise ValueError("bolt-inf relatedness requires denominator='retrospective' or 'marker'")
    if retro and n_spectral != "auto":
        raise ValueError("n_spectral does not apply to retrospective calibration")
    st = _setup(y[:, 0] if many else y, gt, X, max_loco_groups, block)
    pairs = _retrospective_pairs(st, gt, relatedness, relatedness_threshold) if retro else None
    marker = None
    if denominator == "marker":
        from mixmogam._marker import MarkerVariance, _marker_sd
        strata = MarkerVariance.prepare(st.Q_raw, None if pairs is None else pairs[0],
                                        variance_groups, variance_axis)
        marker = strata, _marker_sd(st.lg, strata.codes, strata.size, strata.df)
    basis = _spectral_basis(st, random_state=random_state)
    if many:
        model = LMM(st.y, X=st.X, K=basis["op"], add_intercept=False, random_state=random_state,
                    _validated_design=True)
        fits = list(model._reml_many(y, (basis["values"], basis["vectors"]), slq_tol,
                                     trait_batch_size))
        shared_bases = None
        if denominator == "spectral" and n_spectral != "auto":
            if int(n_spectral) < 1:
                raise ValueError("n_spectral must be a positive integer or 'auto'")
            shared_bases = _loco_eigh(st, min(int(n_spectral), st.n_eff))
        results = []
        for target, fit in zip(y.T, fits):
            setup = replace(st, y=target, y_raw=target, y_p=st.lg.project(target))
            results.append(_bolt_inf_result(setup, gt, fit, basis, n_calibration, random_state,
                                            cg_tol, denominator, n_spectral, shared_bases, pairs, marker))
        return results
    fit = fit_variance_components(st, random_state=random_state, basis=basis, slq_tol=slq_tol)
    return _bolt_inf_result(st, gt, fit, basis, n_calibration, random_state, cg_tol,
                            denominator, n_spectral, pairs=pairs, marker=marker)


def _bolt_inf_result(st, gt, fit, basis, n_calibration, random_state, cg_tol, denominator,
                     n_spectral, shared_bases=None, pairs=None, marker=None):
    rng = np.random.default_rng(random_state)
    retro = denominator in ("retrospective", "marker")
    core = _inf_core(st, fit, n_calibration, rng, cg_tol, "constant" if retro else denominator,
                     n_spectral, basis=basis,
                     shared_bases=shared_bases)
    _warn_calibration_spread(core["cal"]["cv"], denominator, "bolt-inf")
    extra = {"method": "bolt-inf" if denominator == "constant" else f"bolt-inf-{denominator}",
             "denominator": denominator, **_fit_extra(fit),
             "calibration": core["cal"]["c"], "calibration_cv": core["cal"]["cv"],
             "calibration_ratios": core["cal"]["ratios"],
             "spectral_k": core["cal"].get("k"),
             "cg_iterations": core["cg_iterations"],
             **_loco_diagnostics(st, core["cal"], "bolt-inf", retrospective=retro)}
    if retro:
        del extra["calibration"]
        if marker is None:
            _retrospective_test(st, core, pairs, extra)
        else:
            if pairs is not None:
                extra["relatedness"] = pairs[1].copy()
            _marker_test(st, core, marker, extra)
    return _result(st, gt, core["chi2"], core["beta_z"], core["se_z"], extra)


def _bolt_grid(grid):
    try:
        values = np.asarray(grid)
    except ValueError as exc:
        raise ValueError("grid must contain (f2, p) pairs") from exc
    if (values.ndim != 2 or not len(values) or values.shape[1] != 2
            or values.dtype.kind not in "iuf" or not np.isfinite(values).all()
            or np.any((values[:, 0] < 0) | (values[:, 0] > 1))
            or np.any((values[:, 1] <= 0) | (values[:, 1] >= 1))):
        raise ValueError("grid must contain finite (f2, p) pairs with 0 <= f2 <= 1 and 0 < p < 1")
    points = [tuple(row) for row in values.tolist()]
    if (0.5, 0.5) not in points:
        points.insert(0, (0.5, 0.5))
    return points


def _bolt_cv_targets(st, folds, n_folds, n_grid):
    """Fit the nuisance regression on training rows and apply it to all rows."""
    Q = st.lg.Q
    n, q = Q.shape
    transform = np.empty((n_folds, q, q))
    targets = np.empty((n, n_folds * n_grid))
    for f in range(n_folds):
        train = folds != f
        if train.sum() <= q:
            raise ValueError("each BOLT training fold must leave residual degrees of freedom")
        if q == 1:  # intercept
            transform[f, 0, 0] = np.sqrt(n / train.sum())
            residual = st.y - st.y[train].mean()
        else:
            # Q is just a well-conditioned basis for the common design.
            # Fit only training outcomes. Reuse its small change of basis
            # to project every marker from the same fold's products.
            basis, R = linalg.qr(Q[train], mode="economic")
            if np.linalg.matrix_rank(R, tol=n * np.finfo(float).eps) < q:
                raise ValueError("covariates must have full rank in each BOLT training fold")
            transform[f] = linalg.solve_triangular(R, np.eye(q))
            residual = st.y - Q @ (transform[f] @ (basis.T @ st.y[train]))
        targets[:, f::n_folds] = residual[:, None]
    return targets, transform


def bolt(y, gt, X=None, *, max_loco_groups: int = 25, n_calibration: int = 30,
         denominator: str = "constant", n_spectral="auto",
         grid=BOLT_GRID, n_folds: int = 5, min_cv_gain: float = 0.01,
         ld_window_bp: int = 1_000_000, vb_max_iter: int = 100, vb_tol: float = 1e-5,
         gram_cache_bytes: float = 1e9, gram_cache_dir=None, cg_tol: float = 1e-6, slq_tol: float = 1e-6,
         random_state: int = 0, block: int = 4096, rust: bool = False) -> GwasResult:
    """BOLT-style mixture (mixmogam) for association with LOCO.

    ``random_state`` (default 0) seeds REML probes, calibration SNPs and fold assignment.

    ``rust=True`` runs the mixture's coordinate sweeps in the optional Rust
    backend (:mod:`mixmogam._rust`); results agree with the default sweeps
    to rounding.

    Steps 2a-2b of Loh et al. (2015) on top of :func:`bolt_inf`. The prior
    is p N(0, (1 - f2) s2 / p) + (1 - p) N(0, f2 s2 / (1 - p)) with
    s2 = vg / M (total prior variance fixed by the REML fit); (f2, p) is
    chosen by ``n_folds``-fold cross-validated prediction over ``grid``.
    If absent, the infinitesimal reference (0.5, 0.5) is prepended to the
    evaluated grid reported in ``extra["cv_grid"]``. Both phenotype and
    marker regressions on covariates are trained within each split.
    Pooled held-out R^2 uses the training-fitted covariate-only predictor
    as its baseline. This is internal tuning, as genotype standardization
    and REML variance components are shared across folds.
    The mixture is used only when its CV prediction R^2 beats the
    infinitesimal model's by the relative margin ``min_cv_gain``. This is
    mixmogam's rule, not BOLT-LMM's: BOLT-LMM v2.5 requires a 1% relative
    reduction in prediction MSE on the first CV fold (``predBoostMin``,
    src/BoltMain.cpp:555, src/BoltParEstCV.cpp:234), i.e.
    Delta R^2 >= 0.01 (1 - R^2_inf), which is stricter than
    Delta R^2 > 0.01 R^2_inf whenever R^2_inf < 0.5.
    LOCO residuals come from the same variational iteration, and the
    statistic is calibrated by matching LD Score regression intercepts to
    BOLT-LMM-inf. With little LD-score variation (CV below 0.2) the two
    medians are matched instead. A failed block jackknife for the intercept
    ratio or an invalid median ratio triggers a warning and returns the
    infinitesimal test (``extra["use_mixture"]`` is false). Effects and
    standard errors always come from the infinitesimal fit.
    ``gram_cache_bytes`` budgets the blocks kept in RAM. Set ``gram_cache_dir``
    to an existing scratch directory to map overflow blocks for this fit.
    Otherwise sweeps recompute them. Each fitted stage reports ``ram_bytes``,
    ``disk_bytes`` and ``sweep_gram_builds`` in ``extra["gram_cache"]``.
    ``slq_tol`` is :func:`bolt_inf`'s.

    ``denominator="spectral"`` (mixmogam extension, heuristic for the
    mixture statistic) multiplies each SNP's mixture statistic by the
    structure-aware factor kappa_j of the infinitesimal model before the
    calibration, and calibrates against the structure-aware BOLT-LMM-inf.
    """
    _validate_cg_tol(cg_tol)
    if (not isinstance(n_folds, (int, np.integer)) or isinstance(n_folds, (bool, np.bool_))
            or not 2 <= n_folds <= gt.n_samples):
        raise ValueError("n_folds must be an integer between 2 and the sample count")
    n_folds = int(n_folds)
    for key, value in (("ld_window_bp", ld_window_bp), ("vb_max_iter", vb_max_iter)):
        if (not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_))
                or value < 0):
            raise ValueError(f"{key} must be a nonnegative integer")
    for key, value in (("vb_tol", vb_tol), ("min_cv_gain", min_cv_gain)):
        if (not isinstance(value, (int, float, np.integer, np.floating))
                or isinstance(value, (bool, np.bool_)) or not np.isfinite(value)):
            raise ValueError(f"{key} must be finite")
    if vb_tol < 0:
        raise ValueError("vb_tol must be nonnegative")
    grid = _bolt_grid(grid)
    _require_rust(rust)
    rng = np.random.default_rng(random_state)
    st = _setup(y, gt, X, max_loco_groups, block)
    basis = _spectral_basis(st, random_state=random_state)
    fit = fit_variance_components(st, random_state=random_state, basis=basis, slq_tol=slq_tol)
    inf = _inf_core(st, fit, n_calibration, rng, cg_tol, denominator, n_spectral, basis=basis)
    n, m, G = st.lg.n, st.lg.m, st.lg.n_groups
    s2 = fit.vg / m
    snp_scale = (st.lg.zz > 0).astype(np.float64)

    def prior_row(f2, p):
        return (p, (1.0 - f2) * s2 / p, f2 * s2 / (1.0 - p))

    # Step 2a: cross-validated choice of (f2, p)
    folds = rng.permutation(n) % n_folds
    targets, transform = _bolt_cv_targets(st, folds, n_folds, len(grid))
    eng = VBEngine(st.lg, folds=folds, gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir,
                   _warn_on_partial=True, rust=rust, _fold_transform=transform)
    P = len(grid) * n_folds
    col_fold = np.tile(np.arange(n_folds), len(grid))
    prior = np.array([prior_row(*grid[c // n_folds]) for c in range(P)])
    cv = eng.fit(targets, col_fold, np.full(P, -1),
                 PRIOR_MIXTURE, prior, np.full(P, fit.ve), snp_scale=snp_scale,
                 max_iter=vb_max_iter, tol=vb_tol)
    pred = cv["prediction"]
    sse = np.zeros(len(grid))
    null_ss = 0.0
    for f in range(n_folds):
        test = folds == f
        baseline = targets[test, f]
        null_ss += baseline @ baseline
        sse += np.sum((baseline[:, None] - pred[test, f::n_folds])**2, axis=0)
    if not null_ss > 0 or not np.isfinite(null_ss) or not np.isfinite(sse).all():
        raise ValueError("BOLT cross-validation comparison unavailable for degenerate prediction errors")
    r2 = 1.0 - sse / null_ss
    best = int(np.argmin(sse))
    r2_inf = r2[grid.index((0.5, 0.5))]
    use_mixture = r2_inf > 0 and (r2[best] - r2_inf) > min_cv_gain * r2_inf
    _warn_calibration_spread(inf["cal"]["cv"], denominator, "bolt")
    extra = {"method": "bolt", "effect_method": "bolt-inf", "denominator": denominator, **_fit_extra(fit),
             **_loco_diagnostics(st, inf["cal"], "bolt"),
             "calibration_inf": inf["cal"]["c"], "calibration_cv": inf["cal"]["cv"],
             "calibration_ratios": inf["cal"]["ratios"], "spectral_k": inf["cal"].get("k"),
             "cv_grid": list(grid), "cv_r2": r2, "cv_best": grid[best],
             "cv_iterations": cv["iterations"], "cv_converged": cv["converged"],
             "sweep_backend": cv["sweep_backend"],
             "gram_cache": {"cv": cv["gram_cache"]},
             "use_mixture": bool(use_mixture)}
    # The CV fit's (m, folds x grid) effects and (n, folds x grid) residuals,
    # predictions and masks are not needed once its scores are taken.
    del cv, pred, targets
    if not use_mixture:
        reason = ("infinitesimal CV R² was nonpositive" if r2_inf <= 0 else
                  "mixture did not beat the infinitesimal model in CV")
        extra["note"] = f"{reason}; BOLT-style inf (mixmogam) statistics"
        return _result(st, gt, inf["chi2"], inf["beta_z"], inf["se_z"], extra)

    # Step 2b: LOCO posterior-mean residuals and LD Score calibration
    loco = eng.fit(np.repeat(st.y_p[:, None], G, axis=1), np.full(G, -1), np.arange(G),
                    PRIOR_MIXTURE, np.tile(prior_row(*grid[best]), (G, 1)),
                    np.full(G, fit.ve), snp_scale=snp_scale, max_iter=vb_max_iter, tol=vb_tol)
    # Only the residuals of the LOCO fit are used; the engine's Gram cache
    # and the (m, groups) effects go before the LD scores need memory.
    loco_iterations, loco_converged = loco["iterations"], loco["converged"]
    extra["sweep_backend"] = loco["sweep_backend"] or extra["sweep_backend"]
    extra["gram_cache"]["loco"] = loco["gram_cache"]
    resid = loco["resid"]
    del loco, eng
    rs = _retro_stats(st, resid)
    del resid
    if denominator == "spectral":
        rs["chi2"] = rs["chi2"] * inf["kappa"]
    ell = ld_scores(st.lg, window_bp=ld_window_bp)
    ok = np.isfinite(ell) & np.isfinite(inf["chi2"]) & np.isfinite(rs["chi2"])
    ell_cv = float(np.std(ell[ok]) / max(np.mean(ell[ok]), 1e-12)) if ok.any() else 0.0
    extra.update({"ld_score_cv": ell_cv, "loco_iterations": loco_iterations,
                  "loco_converged": loco_converged})
    fallback_reason = None
    if ell_cv >= 0.2:
        # A LOCO group can merge chromosomes whose positions start over.
        cal_mix = ldsc_calibration_ratio(inf["chi2"], rs["chi2"], ell, n,
                                         groups=gt.chromosome, position=gt.position)
        extra.update({"ldsc_intercept_inf": cal_mix["intercept_inf"],
                      "ldsc_intercept_inf_se": cal_mix["intercept_inf_se"],
                      "ldsc_intercept_mixture_raw": cal_mix["intercept_mix"],
                      "ldsc_intercept_mixture_raw_se": cal_mix["intercept_mix_se"],
                      "ldsc_n_blocks": cal_mix["n_blocks"],
                      "calibration_se": cal_mix["calibration_se"]})
        if cal_mix["usable"]:
            c_mix = cal_mix["calibration"]
            how = "ldsc"
        else:
            fallback_reason = cal_mix["reason"]
    else:
        # without LD-score variation the LDSC intercept is not identified
        # (intercept and slope are collinear); match the bulk instead
        fin = (np.isfinite(rs["chi2"]) & np.isfinite(inf["chi2"])
               & (rs["chi2"] >= 0.0) & (inf["chi2"] >= 0.0))
        med_raw = float(np.median(rs["chi2"][fin])) if fin.any() else float("nan")
        med_inf = float(np.median(inf["chi2"][fin])) if fin.any() else float("nan")
        c_mix = med_raw / med_inf if med_inf > 0.0 else float("nan")
        if np.isfinite(c_mix) and c_mix > 0.0:
            how = "median (LD scores uninformative)"
        else:
            fallback_reason = "median calibration factor is non-positive or non-finite"
    if fallback_reason is not None:
        warnings.warn(
            f"bolt: mixture calibration rejected ({fallback_reason}); "
            "returning BOLT-style inf statistics instead",
            RuntimeWarning, stacklevel=2)
        extra.update({
            "use_mixture": False,
            "calibration": float("nan"),
            "calibration_method": f"fallback ({fallback_reason})",
            "note": f"mixture calibration rejected ({fallback_reason}); BOLT-style inf (mixmogam) statistics",
        })
        return _result(st, gt, inf["chi2"], inf["beta_z"], inf["se_z"], extra)
    chi2 = rs["chi2"] / c_mix
    # As in BOLT-LMM, report infinitesimal effect estimates alongside the
    # mixture test. In-sample mixture residuals give attenuated slopes;
    # calibrating their significance does not calibrate those slopes.
    extra.update({"calibration": c_mix, "calibration_method": how})
    return _result(st, gt, chi2, inf["beta_z"], inf["se_z"], extra)


# HRATT, after LDAK-KVIK


def _kappa_guard(kap: np.ndarray, floor: float) -> np.ndarray:
    """Clip kappa_g below ``floor`` with a warning (a pathological pair list)."""
    kap = np.asarray(kap, dtype=np.float64)
    if np.any(kap < floor):
        warnings.warn(f"relatedness: kappa_g {float(kap.min()):.3f} < {floor:g} in "
                      f"{int(np.sum(kap < floor))} LOCO group(s), clipped to {floor:g}; check the "
                      "relatedness pairs (sign, scale 2 x kinship, sample alignment)",
                      RuntimeWarning, stacklevel=3)
        kap = np.maximum(kap, floor)
    return kap


# Above this many bytes of float64 rows the structure test accumulates its
# correlations over sample tiles (512 rows: from 131,072 samples on).
_STRUCTURE_WORK_BYTES = 512 * 1024**2


def _subset_basis(Qs: np.ndarray) -> np.ndarray:
    """Orthonormal basis of the covariates restricted to a sample subset.

    The rows of Q from the full-sample projection span the subset's
    covariates (and its intercept); a covariate constant on the subset
    makes them rank-deficient, and its direction is dropped.
    """
    U, d, _ = linalg.svd(Qs, full_matrices=False)
    tol = (d[0] if d.size else 0.0) * max(Qs.shape) * np.finfo(float).eps
    return np.ascontiguousarray(U[:, d > tol])


def _reference_size(v: Optional[np.ndarray], B: np.ndarray) -> float:
    """Sample size of the structure test: tr(PV)^2 / tr(PVPV), with V =
    diag(v) the working weights and P the projector off the orthonormal
    covariate basis B. It is 1 / E r^2 of independent variants to first
    order (E of the numerator over E of the denominator): n - rank exactly
    unweighted, a few samples low (conservative) under dispersed weights."""
    if v is None:
        return float(B.shape[0] - B.shape[1])
    W = B.T @ (v[:, None] * B)
    trace = float(np.sum(v) - np.trace(W))
    square = float(np.sum(v * v) - 2.0 * np.einsum("ij,ij,i->", B, B, v * v) + np.sum(W * W))
    return trace * trace / square


def _varies_within(lg: LocoGenotypes, sel: np.ndarray, keep: np.ndarray, B: np.ndarray,
                   tile: int) -> np.ndarray:
    """Whether the calls of each variant ``sel`` vary on the samples ``keep``
    beyond the span of the unscaled covariates there (orthonormal ``B``).
    Judged on the centred calls, which are exactly constant where the stored
    rows (standardized, row-scaled, rounded to float32) carry rounding that
    no threshold on their norms separates from a small variance under
    unequal weights. The sums are accumulated over sample tiles."""
    gg, gB, first = np.zeros(sel.size), np.zeros((sel.size, B.shape[1])), 0
    for start in range(0, lg.n, tile):
        stop = min(lg.n, start + tile)
        take = keep[start:stop]
        if take.any():
            g = lg.centred_calls(sel, start, stop)[:, take]
            gg += np.einsum("ij,ij->i", g, g)
            gB += g @ B[first : first + g.shape[1]]
            first += g.shape[1]
    return gg - np.einsum("ij,ij->i", gB, gB) > max(32, first) * np.finfo(float).eps * gg


def structure_test(st: _Setup, n_snps: int = 512, rng=None, samples=None) -> dict:
    """LDAK-KVIK's test for strong structure (operation 1a).

    Mean squared correlation between ``n_snps`` evenly spread SNPs on
    different chromosomes. Without structure n r^2 averages ~1, so the
    statistic is ``excess = n_eff * mean(r^2) - 1`` (LDAK-KVIK: n rho^2 > 0.1);
    structure is strong when excess > 0.1 and its z-score (standard error
    from the spread over SNPs, conservatively treating each SNP as one
    unit) exceeds 3. n_eff is n - q unweighted. In a row-scaled (weighted)
    model it is tr(PV)^2 / tr(PVPV), with V the working weights and P the
    projector off the scaled covariates: 1 / E r^2 of independent variants
    to first order, 2-5% low with lognormal weights and 150 samples, and
    near the Kish size of the weights less q when q is small.
    ``samples`` (integer row indices) restricts the test to those samples, e.g. a
    maximal unrelated set. The covariates are projected out again within
    them, a variant counts only if its calls vary there beyond the
    covariates, and n_eff is theirs. The working weights and the means
    imputed for no-calls stay those of every sample, so a binary trait with
    covariates differs from the subset fitted alone.
    Rows of more than ``_STRUCTURE_WORK_BYTES`` (512 SNPs at 131,072
    samples) are not formed at once: the cross-products and the rows'
    products with the subset's covariate basis are accumulated over sample
    tiles, and the projection is applied to the sums. The statistic then
    differs only by rounding. Without a pair of usable variants on
    different chromosomes the excess and z are NaN.
    """
    rng = np.random.default_rng(0) if rng is None else rng
    m = st.lg.m
    k = min(n_snps, m)
    base = np.linspace(0, m - 1, k)
    jitter = rng.uniform(-0.5, 0.5, k) * (m / k)
    sel = np.unique(np.clip(np.round(base + jitter), 0, m - 1).astype(np.int64))
    n = st.lg.n
    tile = max(1, (_STRUCTURE_WORK_BYTES // 8) // (8 * sel.size))  # an eighth of the budget
    # A SNP with no variance left after covariates (or within ``samples``)
    # has no correlations; scoring its pairs as r^2 = 0 would hide structure.
    valid = st.lg.zz[sel] > 0
    keep = None
    if samples is None:
        n_ref = _reference_size(st.v, st.lg.Q)
    else:
        samples = np.asarray(samples)
        if samples.dtype == bool:
            raise TypeError("samples holds row indices; pass np.flatnonzero(mask) for a mask")
        if samples.size == 0:
            raise ValueError("samples is empty")
        if samples.ndim != 1 or samples.dtype.kind not in "iu":
            raise TypeError("samples must be a one-dimensional array of integer row indices")
        if samples.min() < 0 or samples.max() >= n:
            raise IndexError("samples holds a row index outside 0..n-1")
        keep = np.zeros(n, dtype=bool)
        keep[samples] = True
        samples = np.flatnonzero(keep)
        B = _subset_basis(st.lg.Q[samples])
        n_ref = _reference_size(None if st.v is None else st.v[samples], B)
    if 8 * sel.size * n <= _STRUCTURE_WORK_BYTES:
        Z = st.lg.rows(sel)
        if samples is not None:
            Z = Z[:, samples]
            within = np.einsum("ij,ij->i", Z, Z)
            ZB = Z @ B
            Z -= ZB @ B.T
        norms2 = np.einsum("ij,ij->i", Z, Z)
        cross = Z @ Z.T
        del Z
    else:
        if keep is not None:
            ZB = np.zeros((sel.size, B.shape[1]))
            first = 0
        cross = np.zeros((sel.size, sel.size))
        for start in range(0, n, tile):
            stop = min(n, start + tile)
            Z = st.lg.rows(sel, start=start, stop=stop)
            if keep is not None:
                Z = Z[:, keep[start:stop]]
                ZB += Z @ B[first : first + Z.shape[1]]
                first += Z.shape[1]
            cross += Z @ Z.T
        del Z
        if keep is not None:
            within = np.diag(cross).copy()
            cross -= ZB @ ZB.T
        norms2 = np.maximum(np.diag(cross), 0.0)
    if keep is not None:
        # The stored rows are rounded to float32 before the covariates are
        # removed and after, each time by at most 2**-24 of the row's norm
        # then. A variant constant on the samples (beyond the covariates)
        # keeps only that rounding there, so a residue above 1e-3 of those
        # norms varies; the rest are judged on their calls. z_S = Z_S + c Q_S'
        # and Q_S c' lies in span(B): |z_S|^2 = |residue|^2 + |Z_S B + c Q_S' B|^2.
        decoded = norms2 + np.sum((ZB + st.lg._projection[sel] @ (st.lg.Q[samples].T @ B)) ** 2, axis=1)
        close = np.flatnonzero(valid & (norms2 <= 1e-6 * (within + decoded)))
        if close.size:
            valid[close] = _varies_within(st.lg, sel[close], keep,
                                          B if st.s is None else _subset_basis(st.Q_raw[samples]), tile)
    norms = np.where(valid, np.sqrt(norms2), 1.0)
    R = cross / np.outer(norms, norms)
    chrom = np.asarray(st.lg.gt.chromosome)[sel]
    use = (chrom[:, None] != chrom[None, :]) & valid[:, None] & valid[None, :]
    count = use.sum(axis=1)
    has = count > 0
    if not has.any():
        return {"excess": np.nan, "z": np.nan, "strong": False, "n_snps": int(sel.size)}
    per_snp = n_ref * (np.where(use, R * R, 0.0).sum(axis=1)[has] / count[has])
    excess = float(np.mean(per_snp) - 1.0)
    se = float(np.std(per_snp) / np.sqrt(max(per_snp.size, 1)))
    z = excess / se if se > 0 else np.inf
    return {"excess": excess, "z": float(z), "strong": bool(excess > 0.1 and z > 3.0),
            "n_snps": int(sel.size)}


def _he_products(lg: LocoGenotypes, P32: np.ndarray, Wt: np.ndarray):
    """One pass over the genotypes for :func:`_he_alpha`, shared by all alphas.

    For each column W of ``Wt``, unprojected: KP = z' W z P32 (A, n, c),
    X = z' W C (A, n, q) with C the covariate coefficients, S = C' W C
    (A, q, q) and the diagonal of z' W z (n, A). The backward products of
    all alphas are one GEMM per sample tile into one (n, A, c + q)
    accumulator; KP and X are views of it. Each column sums over variants
    as a per-alpha product would (the same bits on Accelerate; other BLAS
    builds may round differently).
    """
    n, A = lg.n, Wt.shape[1]
    q, c = lg.Q.shape[1], P32.shape[1]
    cols = c + q
    acc = np.zeros((n, A, cols))
    KP = acc[:, :, :c].transpose(1, 0, 2)
    # The diagonal of Z' W Z from unprojected rows: with Z_j = z_j - c_j Q',
    # sum_j w_j Z_ij^2 = sum_j w_j z_ij^2 - 2 Q_i . X_i + Q_i S Q_i', where
    # X = z' W C rides along the product GEMM and S = C' W C is q x q.
    cross = acc[:, :, c:].transpose(1, 0, 2)
    S = np.zeros((A, q, q))
    diag = np.zeros((n, A))
    # Sample tiles of ceil(n / A) rows keep the product buffer at one
    # alpha's n x (c + q). No tile is a single row unless n is: NumPy
    # sends one-row products through GEMV, which sums in another order.
    stile = -(-n // A)
    while stile < n and (n - 1) % stile == 0:
        stile += 1
    # Per-slice buffers, reused (grown to the largest slice): the products
    # with appended coefficients, their weighted copies for every alpha, the
    # tile product and the squared sample tiles.
    prod = np.empty((stile, A * cols), dtype=lg.dtype)
    T = None
    for idx, _, Z in lg.raw_slices():
        k = idx.size
        if T is None or T.shape[0] < k:
            T = np.empty((k, cols), dtype=lg.dtype)
            Tw = np.empty((k, A, cols), dtype=lg.dtype)
            tile = max(1, (16 * 1024**2) // max(k * T.itemsize, 1))
            square = np.empty((k, min(tile, n)), dtype=lg.dtype)
        coef = lg._projection[idx]
        np.matmul(Z, P32, out=T[:k, :c])
        T[:k, c:] = coef
        wb = Wt[idx].astype(lg.dtype)
        np.multiply(T[:k, None, :], wb[:, :, None], out=Tw[:k])
        Twk = Tw[:k].reshape(k, A * cols)
        for start in range(0, n, stile):
            width = min(stile, n - start)
            np.matmul(Z[:, start : start + width].T, Twk, out=prod[:width])
            acc[start : start + width] += prod[:width].reshape(width, A, cols)
        for a in range(A):
            S[a] += (coef.T * Wt[idx, a]) @ coef
        # Square bounded sample tiles; each product reduces the whole slice.
        for start in range(0, n, tile):
            width = min(tile, n - start)
            Zs = np.multiply(Z[:, start : start + width], Z[:, start : start + width],
                             out=square[:k, :width])
            diag[start : start + width] += Zs.T @ wb
    return KP, cross, S, diag


def _he_alpha(st: _Setup, f: np.ndarray, alphas, n_probes: int, rng, *, fit_h2=False,
              strict=True, design_weights=None) -> dict:
    """Pick the frequency-weight power alpha by randomized Haseman-Elston regression.

    HE regression: Haseman & Elston (1972); Rademacher trace probes:
    Hutchinson (1990); randomized HE: Wu & Sankararaman (2018), one pass
    for several components: Pazokitoroudi et al. (2020); frequency weights
    without LD weights: Speed et al. (2017).

    For each alpha, K_alpha = Z' W_alpha Z / sum(W_alpha) with
    W_alpha = [f (1 - f)]^(1 + alpha). HE regresses the off-diagonal
    products y_i y_j on K_ij, and at the least-squares h2 its residual sum
    of squares falls by (sum_{i != j} y_i y_j K_ij)^2 / sum_{i != j} K_ij^2,
    which is the fit score maximized over alpha. tr(K^2) comes from
    ``n_probes`` Rademacher probes shared by every alpha (common random
    numbers); one pass over the genotypes serves all alphas. This is the
    single-component version of LDAK-KVIK's partitioned randomized HE.

    ``design_weights`` (sampling weights D, mean one) make the variance fit
    design-consistent in the row-scaled model: the noise covariance is
    ve S D S and each diagonal moment is weighted by 1/D (off-diagonal
    moments already carry the pair weights w_i w_k). Alpha selection, an
    off-diagonal score, is unchanged.

    ``strict=False`` leaves out ``variance_fit`` when the moments do not
    identify h2, which can happen in a few hundred unrelated people.
    """
    if not isinstance(n_probes, (int, np.integer)) or n_probes < 2:
        raise ValueError("he_probes must be an integer of at least two")
    alphas = np.asarray(alphas, dtype=np.float64)
    if alphas.ndim != 1 or not alphas.size or not np.isfinite(alphas).all():
        raise ValueError("alphas must be a non-empty finite sequence")
    lg = st.lg
    n, A = lg.n, len(alphas)
    Wt = np.column_stack([(f * (1.0 - f)) ** (1.0 + a) for a in alphas])  # (m, A)
    ys = st.y_p / np.sqrt(np.sum(st.y_p**2) / st.n_eff)
    P = np.column_stack([ys, rng.choice(np.array([-1.0, 1.0]), size=(n, n_probes))])
    # Z P = z (I - QQ') P and sum Z' t = (I - QQ') sum z' t: the probes and
    # the accumulated products are projected once, never the genotypes.
    P32 = lg.project(P).astype(lg.dtype)
    q = lg.Q.shape[1]
    KP, cross, S, diag = _he_products(lg, P32, Wt)
    tot = Wt.sum(axis=0)
    for a in range(A):
        KP[a] = lg.project(KP[a])
        if q:
            diag[:, a] += np.einsum("ik,ik->i", lg.Q @ S[a] - 2.0 * cross[a], lg.Q)
    KP /= tot[:, None, None]
    diag /= tot
    scores = np.empty(A)
    h2 = np.empty(A)
    for a in range(A):
        yky = float(ys @ KP[a][:, 0] - np.sum(ys * ys * diag[:, a]))
        k2 = float(np.mean(np.sum(KP[a][:, 1:] ** 2, axis=0)) - np.sum(diag[:, a] ** 2))
        if not np.isfinite([yky, k2]).all() or k2 <= 0:
            scores[a], h2[a] = -np.inf, np.nan
            continue
        scores[a] = yky * yky / k2
        h2[a] = yky / k2
    if not np.isfinite(scores).any():
        raise ValueError("HE alpha selection has no identifiable finite candidate; increase probes or use alpha_method='reml'")
    scores[~np.isfinite(scores)] = -np.inf
    best = int(np.argmax(scores))
    result = {"alpha": alphas[best], "weights": Wt[:, best], "scores": scores, "h2_he": h2}
    if fit_h2:
        # Reuse the products already needed to select alpha. Residual noise
        # has covariance I - QQ' (S D S with design weights D), so fit both K
        # and the noise term; reusing the off-diagonal slope above would
        # ignore the noise term's off-diagonals.
        from mixmogam._he import UnidentifiedHE, fit_he_moments, fit_projected_he

        probe_norm2 = np.sum(KP[best, :, 1:] ** 2, axis=0)
        yky_full = float(ys @ KP[best, :, 0])
        if design_weights is None:
            try:
                result["variance_fit"] = fit_projected_he(
                    yky=yky_full, y2=float(ys @ ys), trace_k=float(diag[:, best].sum()),
                    probe_norm2=probe_norm2, df=st.n_eff)
            except UnidentifiedHE:
                if strict:
                    raise
        else:
            D = np.asarray(design_weights, dtype=np.float64)
            d = diag[:, best]
            delta = 1.0 / D - 1.0
            Qb = lg.Q
            qn = np.einsum("ik,ik->i", Qb, Qb)
            B = (Qb * D[:, None]).T @ Qb  # Q' D Q
            N = D * (1.0 - 2.0 * qn) + np.einsum("ik,ik->i", Qb @ B, Qb)  # diag(S D S)
            y2 = ys * ys
            result["variance_fit"] = fit_he_moments(
                t_kk=float(np.mean(probe_norm2)) + float(np.sum(delta * d * d)),
                t_kn=float(np.sum(D * d) + np.sum(delta * d * N)),
                t_nn=float(np.sum(D * D) - 2.0 * np.sum(D * D * qn) + np.sum(B * B)
                           + np.sum(delta * N * N)),
                t_ky=float(yky_full + np.sum(delta * d * y2)),
                t_ny=float(np.sum(D * y2) + np.sum(delta * N * y2)),
                probe_norm2=probe_norm2)
    return result


def hratt(y, gt, X=None, *, trait: str = "quantitative", sample_weights=None,
          max_loco_groups: int = 25, alphas=HRATT_ALPHAS,
          alpha_method: str = "he", he_probes: int = 32,
          heritability_method: str = "auto",
          grid=HRATT_GRID, cv_fraction: float = 0.1, loco_folds: int = 10,
          n_calibration: int = 30, denominator: str = "constant", n_spectral="auto",
          structure_snps: int = 512, vb_max_iter: int = 100, vb_tol: float = 1e-5,
          cv_tol: Optional[float] = None, cg_tol: float = 1e-6, slq_tol: float = 1e-6,
          spa_threshold: float = 2.0, spa_two_sided: str = "distance",
          random_state: int = 0, stage1: str = "enet", stage1_kwargs: Optional[dict] = None,
          block: int = 4096, n_threads: int = 1,
          gram_cache_bytes: float = 2e9, gram_cache_dir=None, model_snps=None,
          model_snps_options: Optional[dict] = None, model_snps_include=None,
          model_snps_h2_check: bool = True, model_snps_stream=None,
          relatedness=None, relatedness_threshold: float = 0.025,
          relatedness_correction: str = "auto",
          relatedness_options: Optional[dict] = None, variance_groups=None,
          variance_axis=None, rust: bool = False) -> GwasResult:
    """HRATT, the Heritability-weighted Residual Association Two-step Test.

    ``random_state`` (default 0) seeds variance probes, marker draws and fold assignment.

    Elastic-net LOCO polygenic scores with retrospective tests. Inspired
    by LDAK-KVIK (Hof & Speed 2025) and following its technical
    documentation, but not LDAK-KVIK: variance fitting, the variational
    sweep and the calibration solves are this package's own (below), and
    results differ from the reference program's. (1a) structure test;
    (1b) the frequency-weight power alpha (Speed et al. 2017, no LD
    weights) is chosen among ``alphas`` by randomized
    Haseman-Elston regression (``alpha_method="he"``, all alphas in one
    pass; :func:`_he_alpha`) or by the REML likelihood of each weighted
    kinship (``"reml"``, one REML fit per alpha), and h2 is estimated by HE
    or REML at the chosen alpha (``heritability_method``), giving
    per-SNP heritabilities
    h2_j = w_j h2 / W with w_j = [f_j (1 - f_j)]^(1 + alpha) (no LD
    thinning: every SNP keeps weight w_j); (1d) the elastic-net prior
    p Laplace + (1 - p) N(0, F h2_j / (1 - p)) with (p, F) chosen on a
    ``cv_fraction`` hold-out over ``grid``; (1e) cross-fitted LOCO scores by
    variational Bayes: ``loco_folds`` (k, default 10) genome-wide fits, each
    on all but one fold of the samples, and a sample's score for group c is
    its fold's fit without group c's variants (REGENIE's level-0 design).
    Covariate projection, the initial binary null fit, variance components
    and model selection are shared across folds. The tuning holdout
    samples individuals independently of the fold assignments.
    With strong structure each
    group's model is refitted without its variants instead (k x groups fits,
    ``extra["loco_refit"]``), since dropping one chromosome's share of a
    genome-wide fit leaves ancestry in the residual. (2) For unweighted
    quantitative traits, U_j = (z'(y - b_c P_c))^2 / (z'z s^2) scaled by
    lambda. Here z is the genotype residual after covariate projection.
    The least-squares slope b_c is fitted to out-of-fold scores over the
    full cohort and kept in [0, 1]. Binary traits use a logistic slope
    as described below. lambda = 1
    without strong structure; otherwise lambda = lambda' sum T / sum U over
    SNPs with lambda U < 6 and lambda' T < 6, where T are the ridge-score
    statistics and lambda' their GRAMMAR-Gamma calibration (the BOLT-LMM-inf
    constant). The phenotype is analysed on the unit-variance scale; effect
    sizes are returned in phenotype units. In-sample LOCO fits
    (``loco_folds=1``: this package's earlier default) absorb part of each effect into the score, which attenuates
    effect estimates (by about a third in simulations)
    and can give rare binary outcomes offsets that nearly
    separate the cases.

    ``stage1`` selects the whole-genome predictor of (1e); see
    :mod:`mixmogam.stage1` for the contract and the model notes.
    ``"enet"`` (default) is the elastic-net variational fit above.
    ``"ldpred3-inf"`` and ``"ldpred3-lassosum2"`` replace it with
    cross-fitted LDpred3 effects fit from covariate-adjusted marginal
    statistics and in-cohort LD blocks: deterministic, with per-fit cost
    nearly independent of the sample size once the LD is built, and exact
    LOCO under the block-independent model. ``"auto"`` fits the elastic net and
    ``ldpred3-inf`` and keeps whichever scores better on the ``cv_fraction``
    hold-out (lassosum2 is not a candidate). The LDpred3
    options need the separate ``ldpred3`` package, quantitative traits and
    ``loco_folds >= 2``; ``stage1_kwargs`` (``block_size``, lassosum2's fit
    keywords) configure them. Give lassosum2 ``penalty_factors`` in the
    order of the selected model SNPs. Opt-in prototypes (stage1-ldpred3-int8):
    ``stage1_kwargs["ld"]`` in
    ``"f32"`` (default), ``"d8-proj"`` (the float32 blocks rounded to int8
    D8), ``"d8-hardcall"`` (D8 built from the hard calls with the
    covariates removed as a rank-q correction; no float rows formed) or
    ``"f32-hardcall"``, and ``stage1_kwargs["ld_cache"]`` (an
    :class:`mixmogam._ld8.LDCache` or a directory) to reuse a built cover
    across traits of one panel, covariates and model-SNP subset;
    ``extra["stage1_info"]`` records the LD build or cache hit and the fit
    times. ``stage1_kwargs["ld_split"] = "train"`` builds one cover per
    cross-fit training set (the LD of exactly the rows whose marginals the
    fit reads; same pass, k + 1 times the storage), and
    ``stage1_kwargs["ld_psd"]`` (``"check"``, the D8 default: per-block
    lambda_min recorded, a warning when lassosum2's smallest s cannot keep
    (1 - s) R + s I PSD; ``"floor"``: raise lassosum2's smallest s, or ridge
    the other fits to a minimum eigenvalue of 1e-3 after rounding,
    ``"ridge"`` applies this bound to all fits, ``"off"`` skips the check) guards the int8
    spectrum. ``model_snps`` and ``relatedness`` combine with every LDpred3
    option. Gates: an explicit LDpred3 stage 1 refuses ``sample_weights``
    (weighted marginals do not follow LDpred3's beta_hat ~ N(R beta, R/N))
    and refuses every LDpred3 stage 1 (``ldpred3-inf``, ``-lassosum2``)
    under strong structure after the covariates (block-diagonal
    LD cannot absorb ancestry; inf's leak grows with N / m through its
    ridge m / (N h2); add ancestry PCs to ``X``, or pass
    ``stage1_kwargs["allow_strong_structure"]=True``, which runs with a
    warning); ``"auto"`` keeps the elastic net in both cases, and the
    elastic net itself warns under strong structure (null lambda_GC
    1.01-1.13 without PCs, in simulations, and 0.60-1.17 when an
    environmental effect also followed ancestry, with effects 5-14% low on
    average; with ``relatedness`` the lambda
    calibration is replaced by kappa_g and the warning is stronger: up to
    ~1.2, and ~1.4-2.9 for LDpred3 stage 1s, also in simulations).
    (Behaviour change from 5fd7806f, where all ran silently; a3c523d6 had
    narrowed the refusal to lassosum2, which was reverted.) With ``model_snps`` the h2 shared by the
    LDpred3 fits (the inf ridge m / (N h2)) is the model-SNP
    GRM's h2, not the full panel's (HM3 smoke, by REML: 0.44 vs 0.69), so
    LDpred3-inf shrinks more on a subset; this is consistent with the
    subset model but not with a full-panel h2. A two-valued ``y`` with ``trait="quantitative"``
    warns (pass ``trait="binary"`` for case-control data, or filter
    ``UserWarning`` to silence it). Variance components and prior selection still
    use the whole trait, and the genome-wide h2 the infinitesimal fit shares
    over its blocks leaks the tested chromosome second-order (documented in
    :mod:`mixmogam.stage1`).

    ``heritability_method="auto"``, the default, fits h2 by HE: it reuses the
    selected alpha's HE products to fit the covariance ``vg K + ve (I - QQ')``,
    with nonnegative variance components. It reports the unconstrained estimates, boundary
    status and Monte Carlo precision in ``extra["he_variance"]``. This is
    single-component HE, not LDAK's partitioned estimator with large-effect
    exclusions. Alpha selection remains the same off-diagonal HE score.
    ``"auto"`` uses REML instead when strong structure remains after the
    covariates, where the leading ancestry axes decide the HE estimate and the
    tests are inflated, and when the HE moments do not identify h2, which can
    happen in a few hundred unrelated people. In the second case ``"he"`` and
    weighted fits raise an error; increase ``he_probes``. With
    ``alpha_method="reml"`` it is REML too. ``"reml"`` always uses
    REML, the default before 2.3.0.dev19 without sampling weights.
    ``extra["heritability_method"]`` names the estimator used. The existing
    variational noise floor of 0.001 on
    the unit-variance scale still applies, and is reported for HE fits.
    LDAK optionally revises its HE estimate by Monte
    Carlo REML (by default for smaller samples or strong structure).
    Each REML fit's Lanczos run stops once h2 has converged to ``slq_tol``
    (at least 8 and at most 24 passes over the genotypes; ``slq_tol=0``
    runs all 24; :meth:`mixmogam.lmm.LMM.fit`).

    ``vb_tol`` stops each variational fit (at most ``vb_max_iter`` sweeps).
    ``cv_tol`` (default None: ``vb_tol``) replaces it for the hold-out grid
    fit of (1d) alone, and ``extra["cv_converged"]`` then refers to it.
    ``cv_tol=1e-4`` roughly halves that fit's sweeps but changes the
    estimator: on 5,000 x 40,000 panels it changed the chosen grid model in
    4 of 32 runs, each time away from the converged choice (near ties;
    log10 p moved by up to 1.45 and at most one call at 0.05/m changed),
    and where the hold-out fit does not converge at ``vb_tol`` (strong
    structure without principal components) it changed 37-48 calls at
    0.05/m in 2 of 3 runs; on 20,000 x 10,000 panels it changed no choice
    in 32 runs. With ``stage1="auto"`` this fit also gives the hold-out
    error compared with LDpred3's.

    ``gram_cache_bytes`` budgets the blocks kept in RAM. An existing scratch
    directory passed as ``gram_cache_dir`` stores overflow in temporary
    mappings for this fit. Otherwise sweeps recompute those blocks.
    Each stage reports ``ram_bytes``, ``disk_bytes`` and ``sweep_gram_builds``
    in ``extra["gram_cache"]``. With cross-fitted scores the hold-out and
    cross-fitted fits share one RAM budget. Their caches are prepared
    together in one pass and both are held during the hold-out fit. At
    5,000 samples x 400,000 variants about 1.2 GB, of which the cross-fit
    keeps 1.1 GB. The default, 2 GB, holds 680,000 variants without
    covariates and 500,000 with ten.

    ``n_threads`` controls parallel genotype preparation and coordinate
    sweeps across independent candidate models and LOCO fits. Every sweep
    retains its SNP order. The default is one worker. With the default sweep
    backend, larger counts require Numba and must fit within its configured
    limit. With ``rust=True``, that limit applies only to genotype preparation
    and testing, which run serially if Numba is unavailable.
    Large fits also parallelize residual matrix products over sample rows.
    Those products can round differently across thread counts. The fit
    temporarily limits detected BLAS pools to one thread. For Apple Accelerate set
    VECLIB_MAXIMUM_THREADS=1 before Python starts to avoid nested threading.
    During the parallel model sweeps, Numba's OpenMP workers spin between
    launches where the runtime would put them to sleep at once (as on Apple
    silicon): 1.1-1.25x faster at four threads on a wide panel (less with
    many samples), for 1.5-2x the process CPU time. Setting KMP_BLOCKTIME or
    OMP_WAIT_POLICY keeps the runtime's own policy.

    ``model_snps`` fits stage 1 (structure test, variance components,
    the elastic-net prior choice, the LOCO scores and, under strong
    structure, lambda) on a subset of the variants, as BOLT-LMM's
    ``--modelSnps``, LDAK-KVIK's thinned predictors and REGENIE's step 1
    do; stage 2 still tests every variant against those scores. It takes
    ``"auto"`` (:func:`mixmogam._thin.thin_variants`: MAF above 1%, then
    greedy r2 < 0.5 pruning within 100 kb, both settable through
    ``model_snps_options``, e.g. ``{"min_maf": 0.05, "max_r2": 0.2,
    "window_bp": 250_000, "ld_samples": 10_000, "max_snps": 1_000_000}``),
    ``"hm3"`` (the panel's HapMap3 variants: by default the 1,444,196
    HapMap3+ variants of ldpred3's UK Biobank LD reference, a superset of
    LDpred2's 1,054,330, which ``{"map": "hm3-ldpred2"}`` selects; matched by rsID and/or chromosome:position in GRCh37 or GRCh38,
    :func:`mixmogam._hm3.match_hm3`; options ``build``, ``map``,
    ``min_frac``, ``min_snps``, ``min_maf``, ``drop_ambiguous``; when fewer
    than half of the map's variants on the panel's chromosomes, or fewer
    than 300,000, match it warns and falls back to ``"auto"``), variant indices, a boolean mask or variant IDs. For
    human panels with HapMap3 coverage (imputed arrays, sequencing) the
    documented choice is ``"hm3"``; otherwise ``"auto"``. The subset keeps the
    full panel's LOCO groups, so a variant on chromosome c, model SNP or
    not, is tested against scores fitted without chromosome c's model
    SNPs. Subsets of mapped packed panels stay mapped on disk.
    ``None`` (default) fits stage 1 on every variant, unchanged.
    Not available with ``denominator="spectral"`` (its per-variant factors
    exist only for model SNPs) or with the LDpred3 stage 1.
    ``model_snps_include`` adds variants to any subset (indices, a mask,
    variant IDs, or regions ``"chr:pos"``/``"chr:start-end"``), e.g. known
    large-effect loci, which sparse architectures need in stage 1; they
    keep the LOCO rule (scores for chromosome c never contain them when
    they lie on c).

    ``relatedness`` (the kappa_g correction, Spec A) corrects for
    close relatives exactly instead of through lambda. For a null variant
    in LOCO group g the statistic's expectation given the residual a_g is
    kappa_g = a_g' Phi a_g / a_g'a_g (Phi = I + 2 x kinship off the
    diagonal), so ``relatedness_correction="kappa"`` (the default when
    ``relatedness`` is given) reports U / (kappa_g c_X), with c_X = n_eff /
    (n - tr(Q' Phi Q)) for the covariates Q; weighted tests multiply their
    retrospective variance by kappa_g, binary tests that of w (y - mu_g),
    and the saddlepoint takes lambda_g = 1 / kappa_g as its per-group
    variance ratio. lambda is then 1. Without ``relatedness``, close
    relatives are left to the structure lambda; with sampling weights that
    path is unpredictable (null lambda 0.70-1.92 in simulated families), so
    weighted analyses of related samples need ``relatedness``.
    :func:`~mixmogam.association.gwas_by_group` applies ``relatedness``
    inside each group only (pairs that cross the split are dropped); do not
    split relatives across groups. A supplied pedigree or pair list is
    assumed complete: every close relative of every sample is present.
    Relatives missing from it lower kappa_g when omitted pairs have
    positively correlated residuals, shrinking the test denominator and
    potentially inflating test statistics (the exact direction depends on
    pair signs and refits); leftover residual sharing can also trip the
    unrelated-set structure test and masquerade as strong structure (an
    explicit LDpred3 stage 1 then refuses the run).
    ``relatedness`` takes (i, j, r = 2
    phi) arrays or a :class:`mixmogam._relatedness.Relatedness` (e.g. a
    pedigree's, :func:`~mixmogam._relatedness.pedigree_relatedness`: no
    genotype pass; preferred), a KING / PLINK 2 ``.kin0`` path or a GCTA
    ``.grm.sp`` prefix (IDs aligned to ``gt.sample_ids``; pairs outside are
    dropped and counted; files keep phi > ``relatedness_threshold``), or
    ``"auto"``: KING-robust on at most 50,000 common (MAF >= 0.05) variants
    that are not model SNPs (model SNPs bias kappa_g down through the fit),
    for n <= 50,000 only, keeping phi above the noise floor (the max of
    ``relatedness_threshold``, max(0, location) + 4 x the KING noise SD,
    and master's 4·MAD bound). There is no upper-half structure
    switch. The SD is 1.4826·MAD of a seeded pair subsample. A
    negative location
    does not pull the floor or the trigger cutoff down.
    ``relatedness='auto'`` is reliable without population structure.
    Under structure the MAD can be inflated, the 4-SD floor can sit
    above 0.0625, 0.125 or even 0.25, and 3rd-degree, 2nd-degree or
    full-sib pairs may drop out of Phi (two populations at F_ST 0.08 with
    PCs: floor 0.24-0.26, 14-86% of sib pairs dropped, null lambda_GC
    +0.05 against a pedigree; 16 November review simulation); supply a
    pedigree or pairs (e.g. KING run within ancestry groups). Family
    cross-fit folds also link KING pairs above the refit trigger's n-aware
    cutoff before its cap. The LOCO-refit trigger still counts pre-floor
    pairs, so a refit can fire even when Phi is empty; a warning then
    says relatives were detected but not modeled in Phi.
    The structure test is repeated on
    a maximal unrelated set, which then decides the ancestry-PC warning
    (relatives alone trip the all-sample test; both are in
    ``extra["structure"]``). Cross-fitting keeps each family in one fold
    (``relatedness_options["crossfit_folds"]``, below). With random folds
    the cross-fitted LOCO scores are refitted per group (k x groups fits)
    when there is evidence of relatives; under strong structure they are
    refitted with either fold design (``extra["loco_refit_reason"]``).
    Evidence is
    any supplied pair (pedigree, register, ``.kin0`` / ``.grm.sp`` file or
    arrays) with phi > ``relatedness_threshold``; for ``"auto"`` (KING
    estimated here) at least ``relatedness_options["loco_refit_min_related"]``
    (1%) of the samples must be in a pair above a noise-aware cutoff, not
    merely above the 4-SD floor that also fills Phi. The 4-SD floor still
    admits a number of noise pairs that grows with n² (244 pairs, 1.33% of
    samples, on an unrelated n=20,000 panel with floor 0.042, which tripped
    the older 1% rule; simulation estimate from internal review runs, not
    archived in this repo). The trigger therefore counts
    only pre-floor KING pairs with
    phi > max(``relatedness_threshold``, location + z σ_eff),
    with σ_eff = σ̂ times the empirical-to-Gaussian upper-quantile ratio
    when the tail is heavier than Gaussian, and z set so the expected
    number of null pairs among N = n(n-1)/2 (all sample pairs, not the
    subsample) is about 1
    (``extra["relatedness"]["refit_trigger"]``). The cutoff is capped at
    KING's 2nd/3rd-degree bound (0.0884). A warning fires once the
    effective cutoff exceeds 0.0625 (nominal 3rd-degree / first-cousin
    phi): those relatives then no longer count toward the trigger, and
    a pedigree or external pairs should be supplied. If the uncapped
    cutoff also exceeds 0.0884, the same warning says the trigger is
    capped (the refit is not disabled). A handful of true close pairs below
    ``loco_refit_min_related`` does not fire: the leak the refit removes
    grows with the related fraction (paired in-model null excess -0.007
    to +0.001 at 1% related, <= 0.006 at <= 10%, 0.04-0.14 at 100%;
    estimates from review simulations, n = 2,000, not archived), so
    below 1% the 1.3-3.8x stage-1 cost is not worth it.
    ``extra["relatedness"]["related_fraction"]`` is still the fraction in
    any floor-kept pair.
    Why family folds: folds that split families leak in two ways. (a) A
    sample's LOCO score is fitted on folds that hold its relatives, so it
    reads their phenotypes, and these carry the tested variant through the
    alleles the relatives share. Subtracting the score then removes part of
    the variant's effect from the trait but not from the genotype, so
    effects shrink toward zero, the bias of GRAMMAR (Aulchenko et al. 2007);
    kappa_g corrects the variance, so p-values stay calibrated. In
    simulated sibships of four, random-fold effects were 0.80-0.84 of the
    truth (0.73-0.80 with household c2 = 0.25), against 0.97-1.05 with
    family folds and the exact LMM. With a fifth of the samples in sib pairs
    they were 1% low, and binary one-step effects were 8% lower than with
    family folds. In follow-up simulations during the 16 November
    remediation, with both parents genotyped (h2 = 0.6, c2 = 0.2),
    random-fold effects were 0.64-0.72 of the exact LMM's. In an eight-seed
    repeat the mean family-fold slope against the exact LMM was 0.976
    (Monte Carlo standard error 0.016). The simulation outputs are outside
    this repository. ``extra["relatedness"]["crossfit_leak"]`` is the mean squared
    relatedness r_ij^2 to relatives in other folds (about 0.6 for sibships
    of four in random folds, 0.9 with their parents, 0 in family folds), and
    random folds warn above 0.05. (b) A genome-wide fit's chromosome-g model SNPs absorb
    family-shared noise of the test samples' relatives, and dropping their
    share leaves it in the residual (null model SNPs read a mean chi-square
    of 1.06-1.19 with household c2 = 0.2, rising with n; refitted
    0.99-1.04; simulation estimate from internal review runs, not archived
    in this repo). ``"crossfit_folds": "family"`` (the default since 2.3.0)
    keeps each family (connected pairs with phi > ``relatedness_threshold``)
    in one fold, which removes both leaks without the refit and its
    1.3-3.8x stage-1 CPU: calibrated in the review grid (unlinked 0.999,
    in-model 1.008; review simulations, n = 2,000, not archived). Binary
    traits also balance cases across the family folds. The families' shared
    signal stays in the residual, so with kappa_g the QTL chi-square is
    below that of random folds with the refit (0.66-0.92x in family-rich
    panels at n = 2,000, 0.75x at 10k; 0.72-0.90x in the 16 November
    sibships); ``relatedness_correction="gls"`` recovers it (below). ``"random"`` (the default before 2.3.0) splits families and
    refits each group when there is evidence of relatives; its p-values are
    calibrated but its effects are not, so use it only when effects are not
    needed. Families larger than 500 samples can unbalance the
    folds. Only their members are assigned individually, with a warning
    and the relatives refit. If too few independent units remain to fill
    all k folds, the fit falls back to random folds.
    ``relatedness_options={"loco_refit": False}`` disables the
    random-fold refit for research comparisons only (in-model nulls can be
    inflated; not recommended), ``True`` forces it. An explicit
    ``ldpred3-inf`` stage 1 keeps block-exact LOCO given the shared
    genome-wide h2 (the chromosomal subtraction is the leave-chromosome-out
    fit; in-model null mean chi-square was 1.048 without a second refit in
    the review simulations, next to 1.033 for refitted enet), so it needs no
    relatives refit (``extra["loco_refit_reason"]`` is ``"n/a (block-exact
    LOCO)"`` with random folds), but family folds apply to it as to the
    elastic net: with random folds its effects were 0.82 of the truth
    against 0.99 with family folds (same 16 November simulations).
    ``ldpred3-lassosum2`` is not block-exact once its
    hyperparameters are chosen on all chromosomes (lassosum2 in-model null
    mean chi-square 1.122 without refit in the same simulations); with
    random folds and relatives it uses the same auto-refit as the elastic
    net. The "no in-model leak" wording does not apply to it.
    ``"gls"`` (opt-in, unweighted quantitative) whitens the residual with
    a sparse family covariance Cov(w) = s_e I + s_f R fitted to it: the
    score is z'b with b = P w (P the GLS projector off the covariates), and
    effects are the GLS slopes z'Pw / z'Pz. By default
    (``relatedness_options["gls_variance"] = "retrospective"``) the score's
    variance is its variance given the phenotypes, sigma_z^2 b' Phi b, as
    for kappa_g (MASTOR's construction, Jakobsdottir & McPeek 2013), which
    holds whatever the phenotype distribution. It gains power: with family
    folds in simulated sibships of four (household c2 = 0.3, 12 seeds
    each), QTL chi-square 27.6 against 13.7 for kappa, and 19.6 against
    13.5 when the families were ascertained on the trait, with null mean
    chi-square 1.008-1.012 (kappa 1.011-1.015; review simulations of 16
    November, not archived in this repo). ``"prospective"`` takes z'Pz
    instead (before 2.3.0 the only variance): it read 0.90 in the same
    unascertained panels, conservative because sib correlations near 0.5
    hold s_f at its bound, and 1.017 under ascertainment with a household
    effect in earlier review runs (kappa 0.998). With both parents genotyped
    (h2 = 0.6, household c2 = 0.2), the null mean chi-square was 1.047
    (Monte Carlo standard error 0.014 over eight seeds) with the
    prospective variance and 1.008 (0.009) with the retrospective
    variance. The simulation outputs are outside this repository. GLS needs one dense
    inverse per related cluster (``"max_cluster"``, 5,000 samples), so
    kappa_g stays the default. ``"lambda"`` is the behaviour without
    ``relatedness``, ``"none"`` no correction.

    The maximal unrelated set of the structure test splits only pairs with
    phi > ``relatedness_options["unrelated_min_phi"]`` (default 0.0442, 3rd
    degree); below ``"unrelated_min_n"`` (100) samples the test falls back to
    every sample, with a warning. Strong structure among the unrelated with
    no covariates warns that kappa_g has replaced lambda
    (``"structure_without_pcs": "error"`` raises instead). ``"auto"``
    refuses haploid / 0-1-coded or inbred calls (median |F| >
    ``"king_max_abs_f"``, 0.5; KING-robust assumes outbred diploids) and
    warns at |F| > 0.05 or more than 5 n pairs. External kinship must not
    be estimated on the stage-1 model SNPs (kappa_g is biased down: up to
    1.09 in simulation with small subsets); pass the variants it was
    estimated on as ``"kinship_variants"`` (indices, a mask, IDs or a path to
    an ID list such as PLINK ``.prune.in``) and HRATT warns when more than
    ``"kinship_max_model_overlap"`` (10%) of them are model SNPs; a ``.kin0``
    file alone carries no variant list, so this cannot be checked otherwise.
    ``extra["relatedness"]`` records the pairs, kappa_g, c_X, the checks
    and the KING settings.

    Rare variants with relatives (MAF < ~5%): kappa_g corrects the variance
    of the score, not its shape. When a variant's carriers cluster in a few
    families the score is heavier-tailed than the saddlepoint's (or the
    normal's) independent-carrier tail: binary nulls read 1.2-2.3x nominal
    at 1e-3 (up to ~3.5x at 1e-4) in every MAC bin in internal review
    simulations (not archived in this repo),
    worst with carriers in 1-3 families, and up to 3.6x at 1e-3 and 5x at
    1e-4 when whole sibships carry (16 November review); a MAC floor does
    not fix it. Each
    variant with p < ``relatedness_options["carrier_families_p"]`` (1e-4)
    and MAF < ``"carrier_families_max_maf"`` (0.05) gets
    ``extra["carrier_families"]`` (distinct families among its
    minor-allele carriers; NaN otherwise) and ``extra
    ["few_carrier_families"]`` (<= ``"carrier_families_max"``, 3), also
    exported as result columns; binary traits warn when any is flagged.
    Confirm such hits in an unrelated subset (or by gene-dropping); a
    family-aware saddlepoint is not implemented.

    A subset's stage 1 sees only the polygenic signal its SNPs tag. In
    simulated nuclear families the median null chi-square (lambda_GC)
    rose as the subset shrank (internal simulations, not archived): the
    LOCO scores removed less of the relatives' shared polygenic signal
    (their slope stayed calibrated). So ``extra["model_snps"]["warnings"]`` (also
    issued as RuntimeWarnings) records: (a) a predicted rise of the null
    mean chi-square above 0.02, the structure-test excess (for relatives
    about sum_{j != i} K_ij^2 averaged over samples, e.g. 0.25 times the
    fraction of samples with one full sibling) times the h2 the subset
    misses by randomized HE (``predicted_inflation``; the h2 check costs one
    extra pass over the panel and one over the subset with ``he_probes``
    probes, and ``model_snps_h2_check=False`` skips it and this warning);
    (b) with ``model_snps="hm3"``, an autosome on which matching kept under
    half of the map's variants although the panel has variants there; (c)
    ``"auto"`` keeping more than 80% of the variants (the subset copy then
    costs storage for little time saved). Informational, in
    ``extra["model_snps"]["notes"]``: an HE h2 ratio (subset / every
    variant) below 0.85. Both HE fits use the alpha that HE selects on the
    full panel (``h2_check["alpha"]``). The ratio measures tagging, not
    inflation risk: HapMap3-like sets sit near 0.7 and are calibrated in
    unrelated samples. ``relatedness_signal["flag"]`` (excess > 0.05 with
    z > 3) is recorded as a relatedness-detector trigger, not a warning.
    The structure test (and so lambda calibration and the LOCO refit) is
    run on every variant, not on the subset. HapMap3+ (the bundled
    default) roughly halves the inflation of HapMap3 in dense families and
    40% full-sib samples (simulated, n = 2,000), but does not remove it
    (nuclear families with low-frequency causal variants: +0.044 in the null
    mean chi-square); there a 20% 'auto' subset or every variant is safer.

    Mapped packed inputs keep their subsets mapped automatically. For other
    inputs, ``model_snps_stream`` keeps the subset on disk instead of in RAM
    (n k / 4 bytes, 180 GB for HapMap3+ at n = 5e5): one pass writes the subset's
    rows to a page-aligned two-bit file that every stage-1 pass maps and
    reads sequentially, with read-ahead and drop-behind advice so resident
    memory does not grow with the subset. Results are bit-identical to the
    in-RAM copy. ``True``/``"on"`` always streams, ``"auto"`` streams when
    n k / 4 exceeds ``threshold_bytes`` (default 8 GiB), and a dict sets
    ``mode``, ``cache_dir`` (keep the file there and reuse it while the
    panel, the subset and the samples are unchanged; default: a temporary
    file, unlinked once mapped), ``threshold_bytes``, ``window_bytes``
    (read-ahead, default 64 MiB) and ``verify`` (re-hash a reused file).
    Default ``None`` uses ordinary selection (mapped for mapped packed
    inputs, otherwise in RAM). ``extra["model_snps"]["stream"]``
    records the decision, path, size, cache hit and extraction time.

    ``denominator="spectral"`` (mixmogam extension, heuristic for the
    elastic-net statistic): with strong structure, U and T are multiplied by
    the structure-aware factors kappa_j of the weighted ridge model, T is
    then already calibrated (lambda' = 1), and lambda matches the two.

    Experimental ``denominator="marker"`` (unweighted quantitative traits)
    estimates each variant's genotype variance within strata of the samples
    and tests its score against the variance this implies given the LOCO
    residual, as :func:`bolt_inf` does. Give one label per sample in
    ``variance_groups`` or a continuous ``variance_axis``, and include the
    group contrasts or the axis in X. Pairs from ``relatedness`` enter the
    variance, which replaces kappa_g and lambda. Effects are the unscaled
    slopes. ``extra["calibration_by_variant"]`` holds each variance over the
    pooled one.

    ``sample_weights`` (finite and positive, e.g. inverse probabilities of
    participation; scaled to mean one) fit step 1 by weighted least squares
    in row-scaled form, with ``heritability_method="auto"`` choosing HE whose
    noise term and diagonal moments are made design-consistent (REML has no
    likelihood under sampling weights). Each variant is tested by the score
    of its weighted least-squares slope against the LOCO residual, z'a with
    a = w r (the weighted residual), and the variance that score has when
    genotypes are drawn given the covariates: zvar |a|^2 rho_j, with zvar
    the unweighted genotype variance after covariates and rho_j the factor
    from allele frequencies that vary with the covariates (as in SPAmix;
    :func:`_ancestry_ratio`; one when the covariates do not predict the
    genotype). Weights that vary with ancestry therefore need ancestry
    principal components among the covariates; HRATT warns when strong
    structure remains after them. At unit weights and rho_j = 1 this is the
    unweighted statistic. Above |z| = ``spa_threshold`` the saddlepoint
    approximation uses covariate-specific Binomial(2, p_ij) genotypes
    (conditional Hardy-Weinberg equilibrium); an intercept-only design
    uses empirical genotype frequencies. It gives both tails
    beyond +-|u| (``spa_two_sided="distance"``, as in SAIGE and REGENIE) or
    twice the tail beyond u (``"doubled"``, LDAK's default). The latter
    targets half the level per tail. A tail it cannot give has p = NaN,
    counted by reason in ``extra["spa_unavailable"]``: a score that the
    rescaling to the calibrated z (by lambda times the null genotype
    variance over the test's) moves beyond every attainable value, or an
    unresolved root. lambda multiplies the statistic.
    Effects are weighted least-squares slopes, multiplied by lambda under
    strong structure without ``relatedness`` (as LDAK-KVIK's step 2 reports
    lambda beta-hat; the per-dataset lambda is not in the standard errors).
    The Huber-White sandwich is
    not used: with heavy-tailed weighted residuals a few samples carry each
    score, and it is anti-conservative for low-frequency variants (design
    notes).

    A two-valued ``y`` with ``trait="quantitative"`` (the default) is
    fitted as a Gaussian linear-probability model and warns; use
    ``trait="binary"`` for case-control data, or filter ``UserWarning``
    to silence the warning.
    ``trait="binary"`` (outcomes 0/1) fits step 1 as weighted linear
    regression of the working response (y - mu0) / (mu0 (1 - mu0)), with
    working weights mu0 (1 - mu0) of the covariate-only null logistic fit
    (times any sampling weights): one IRLS step, as LDAK-KVIK's binary step 1
    is "based on weighted linear regression". Step 2 refits the null
    logistic model per LOCO group with the logit-scale LOCO polygenic score
    as a covariate, its coefficient kept in [0, 1] as above
    (``extra["offset_slope"]``). A slope above one or a divergent fit
    with a positive slope score at zero triggers a retry with a fixed
    offset. If that also fails, or the score is collinear, has a
    nonpositive slope or diverges with a slope score at zero that is not
    positive, the score is dropped (counted in ``offsets_dropped``).
    In-sample scores are fixed offsets.
    At convergence the adjusted score reduces to
    z'a, a = w (y - mu) (w = 1 without weights). Check
    ``extra["null_converged"]`` before interpreting the retrospective test.
    With missing calls the logistic null and test use the called samples.
    For sparse markers with exchangeable case labels, a finite
    ``spa_threshold`` enables conditional enumeration (see the quickstart).
    Check ``n_exact`` and ``n_sparse_approx`` in ``extra``. Approximate
    sparse tests can overreject. Otherwise the genotype saddlepoint applies
    above |z| = ``spa_threshold`` (default 2). Use ``np.inf`` for normal
    tails only. This variance
    does not trust the fitted probabilities, as the model-based variance
    sum mu (1 - mu) g~^2 does (design notes). Effects are one-step log odds
    ratios per counted allele, conditional on the score, not logistic MLEs.
    Their standard errors describe the null-score linearization and are
    independent of the tail rule. CSV/DataFrame exports label these
    ``beta_one_step`` and ``se_null_score``; posterior probabilities are
    unavailable for these approximations.
    ``denominator="spectral"`` is unavailable with weights or binary traits.

    ``rust=True`` runs the elastic-net coordinate sweeps in the optional Rust
    backend (:mod:`mixmogam._rust`), 16 candidate models per SNP in AVX2
    lanes, on up to ``n_threads`` workers over groups of 16 models. Each
    sweep gives identical output across thread counts for the same inputs.
    Matrix products elsewhere in the fit can round differently. The result's
    ``extra["sweep_backend"]`` records the backend used in fitting or model
    selection, or None when both skipped the sweeps. Requesting a missing
    backend raises ImportError.

    Step 1 and step 2 can also run apart (:func:`mixmogam.steps.hratt_step1`,
    :func:`mixmogam.steps.hratt_step2`): the step-1 fit is saved once and
    step 2 streams any number of genotype files (per chromosome, sample
    order free, also imputed dosages) in bounded blocks, with the same
    statistics as this function.
    """
    state, cache = _hratt_stage1(**locals())
    st_test = cache["st_test"]
    return _hratt_test(state, st_test, gt, st_test.lg.n_threads, rsU=cache["rsU"])


def _hratt_stage1(y, gt, X=None, *, trait: str = "quantitative", sample_weights=None,
                  max_loco_groups: int = 25, alphas=HRATT_ALPHAS,
                  alpha_method: str = "he", he_probes: int = 32,
                  heritability_method: str = "auto",
                  grid=HRATT_GRID, cv_fraction: float = 0.1, loco_folds: int = 10,
                  n_calibration: int = 30, denominator: str = "constant", n_spectral="auto",
                  structure_snps: int = 512, vb_max_iter: int = 100, vb_tol: float = 1e-5,
                  cv_tol: Optional[float] = None, cg_tol: float = 1e-6, slq_tol: float = 1e-6,
                  spa_threshold: float = 2.0, spa_two_sided: str = "distance",
                  random_state: int = 0, stage1: str = "enet", stage1_kwargs: Optional[dict] = None,
                  block: int = 4096, n_threads: int = 1,
                  gram_cache_bytes: float = 2e9, gram_cache_dir=None, model_snps=None,
                  model_snps_options: Optional[dict] = None, model_snps_include=None,
                  model_snps_h2_check: bool = True, model_snps_stream=None,
                  relatedness=None, relatedness_threshold: float = 0.025,
                  relatedness_correction: str = "auto",
                  relatedness_options: Optional[dict] = None, variance_groups=None,
                  variance_axis=None, rust: bool = False) -> tuple:
    """Step 1 of :func:`hratt` (same arguments): everything up to the LOCO
    residuals and their calibration (lambda, kappa_g). Returns ``(state,
    cache)``: the state :func:`_hratt_test` tests variants against, and the
    step-1 panel's prepared genotypes ``st_test`` with any statistics already
    computed on them."""
    if trait not in ("quantitative", "binary"):
        raise ValueError("trait must be 'quantitative' or 'binary'")
    if trait == "quantitative":
        yv = np.asarray(y, dtype=np.float64).ravel()
        if np.unique(yv[np.isfinite(yv)]).size == 2:
            warnings.warn("y takes two values but trait='quantitative': it is fitted as a "
                          "Gaussian trait (a linear probability model); for case-control "
                          "data use trait='binary'. To silence this, pass trait='binary' or "
                          "filter UserWarning", UserWarning, stacklevel=2)
    if heritability_method not in ("auto", "he", "reml"):
        raise ValueError("heritability_method must be 'auto', 'he' or 'reml'")
    _require_rust(rust)
    weighted = sample_weights is not None
    if weighted and heritability_method == "reml":
        raise ValueError("REML has no likelihood under sampling weights; use heritability_method='he' or 'auto'")
    if weighted and alpha_method == "reml":
        raise ValueError("alpha_method='reml' is not available with sampling weights")
    if (weighted or trait == "binary") and denominator == "spectral":
        raise ValueError("denominator='spectral' is not available with sampling weights or binary traits")
    if heritability_method == "auto" and (weighted or alpha_method == "reml"):  # one choice each
        heritability_method = "he" if weighted else "reml"
    if heritability_method == "he" and alpha_method != "he":
        raise ValueError("heritability_method='he' requires alpha_method='he'")
    if not (isinstance(spa_threshold, (int, float, np.floating)) and spa_threshold >= 0):
        raise ValueError("spa_threshold must be a nonnegative number (np.inf disables SPA)")
    if spa_two_sided not in ("distance", "doubled"):
        raise ValueError("spa_two_sided must be 'distance' or 'doubled'")
    if denominator not in ("constant", "spectral", "marker"):
        raise ValueError(f"unknown denominator {denominator!r}")
    marker = denominator == "marker"
    if not marker and (variance_groups is not None or variance_axis is not None):
        raise ValueError("variance_groups and variance_axis require denominator='marker'")
    if marker and (weighted or trait == "binary"):
        raise ValueError("denominator='marker' is for quantitative traits without sampling weights. "
                         "The other tests already let genotype variance follow the covariates")
    if marker and relatedness_correction != "auto":
        raise ValueError("denominator='marker' takes the pairs of relatedness= into its variance, "
                         "without a relatedness_correction")
    if alpha_method not in ("he", "reml"):
        raise ValueError(f"unknown alpha_method {alpha_method!r}; use 'he' or 'reml'")
    if not isinstance(loco_folds, (int, np.integer)) or isinstance(loco_folds, bool) or loco_folds < 1:
        raise ValueError("loco_folds must be a positive integer (1: in-sample LOCO fits)")
    if stage1 not in STAGE1_METHODS:
        raise ValueError(f"stage1 must be one of {list(STAGE1_METHODS)}, got {stage1!r}")
    if stage1_kwargs is not None and not isinstance(stage1_kwargs, dict):
        raise ValueError("stage1_kwargs must be a dict of LDpred3 fit options or None")
    if stage1 == "enet" and stage1_kwargs:
        raise ValueError("stage1_kwargs are LDpred3 options and cannot be used with stage1='enet'")
    _validate_cg_tol(cg_tol)
    for key, value in (("vb_tol", vb_tol), ("cv_tol", vb_tol if cv_tol is None else cv_tol),
                       ("slq_tol", slq_tol), ("cv_fraction", cv_fraction)):
        if (isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating))
                or not np.isfinite(value) or value < 0):
            raise ValueError(f"{key} must be finite and nonnegative")
    if not 0 < cv_fraction < 1:
        raise ValueError("cv_fraction must be strictly between 0 and 1")
    if (isinstance(vb_max_iter, (bool, np.bool_)) or not isinstance(vb_max_iter, (int, np.integer))
            or vb_max_iter < 1):
        raise ValueError("vb_max_iter must be a positive integer")
    alphas = np.asarray(alphas, dtype=np.float64)
    if alphas.ndim != 1 or not alphas.size or not np.isfinite(alphas).all():
        raise ValueError("alphas must be a non-empty finite sequence")
    try:
        values = np.asarray(grid)
    except ValueError as exc:
        raise ValueError("grid must contain (p, F) pairs") from exc
    if (values.ndim != 2 or not len(values) or values.shape[1] != 2
            or values.dtype.kind not in "iuf" or not np.isfinite(values).all()
            or np.any((values < 0) | (values > 1))
            or np.any((values[:, 0] == 0) != (values[:, 1] == 1))
            or np.any((values[:, 0] == 1) != (values[:, 1] == 0))):
        raise ValueError("grid needs finite (p, F) pairs in (0, 1), pure ridge (0, 1) or pure lasso (1, 0)")
    grid = [tuple(row) for row in values.tolist()]
    if stage1 != "enet":
        if trait != "quantitative":
            raise ValueError(f"stage1 {stage1!r} is for quantitative traits; the binary "
                             "working model keeps the elastic-net stage 1")
        if loco_folds < 2:
            raise ValueError(f"stage1 {stage1!r} needs cross-fitted scores: loco_folds >= 2")
        if weighted and stage1 != "auto":
            # LDpred3's working model beta_hat ~ N(R beta, R / N) needs the
            # marginals' noise covariance to be the LD the fit uses. Under
            # sampling weights the weighted slopes' noise covariance is the
            # w^2-weighted LD over Kish's n, the signal's the w-weighted LD:
            # a per-fold Kish n fixes the scale only (internal review, not archived).
            raise ValueError(f"stage1 {stage1!r} needs unweighted samples: under sample_weights "
                             "the weighted marginal regressions do not follow LDpred3's "
                             "beta_hat ~ N(R beta, R / N) model; use stage1='enet'")
    n_threads = _validate_n_threads(n_threads, rust=rust)
    prep_threads = _numba_workers(n_threads) if rust else n_threads
    counts = np.unique(y, return_counts=True)[1] if trait == "binary" else [gt.n_samples]
    if sum(max(1, round(cv_fraction * int(n))) for n in counts) >= gt.n_samples:
        raise ValueError("cv_fraction leaves no training samples after rounding")
    if loco_folds > gt.n_samples:
        raise ValueError(f"loco_folds exceeds the number of samples ({loco_folds} folds, {gt.n_samples} samples)")
    if weighted:
        sample_weights = _normalize_weights(sample_weights, gt.n_samples)
    if model_snps is not None:
        if denominator == "spectral":
            raise ValueError("model_snps is not available with denominator='spectral'")
    elif model_snps_options is not None:
        raise ValueError("model_snps_options needs model_snps='auto' or 'hm3'")
    elif model_snps_include is not None:
        raise ValueError("model_snps_include adds to a model_snps subset; without model_snps "
                         "stage 1 already uses every variant")
    from mixmogam._stream import stream_options

    stream = stream_options(model_snps_stream)
    if stream is not None and model_snps is None:
        raise ValueError("model_snps_stream streams a model_snps subset; set model_snps")
    rel_opt = None
    if relatedness_correction not in ("auto", "kappa", "lambda", "none", "gls"):
        raise ValueError("relatedness_correction must be 'auto', 'kappa', 'lambda', 'none' or 'gls'")
    if relatedness is not None:
        from mixmogam._relatedness import RELATEDNESS_OPTIONS

        if relatedness_correction == "auto":
            relatedness_correction = "kappa"
        if relatedness_correction == "gls" and (trait != "quantitative" or weighted):
            raise ValueError("relatedness_correction='gls' is implemented for unweighted "
                             "quantitative traits; use 'kappa'")
        if not (np.isfinite(relatedness_threshold) and 0 <= relatedness_threshold < 0.5):
            raise ValueError("relatedness_threshold is a KING kinship in [0, 0.5)")
        unknown = set(relatedness_options or {}) - set(RELATEDNESS_OPTIONS)
        if unknown:
            raise ValueError(f"unknown relatedness_options: {sorted(unknown)}")
        rel_opt = {**RELATEDNESS_OPTIONS, **(relatedness_options or {})}
        if rel_opt["loco_refit"] not in ("auto", True, False):
            raise ValueError("relatedness_options['loco_refit'] must be 'auto', True or False")
        if rel_opt["crossfit_folds"] not in ("random", "family"):
            raise ValueError("relatedness_options['crossfit_folds'] must be 'random' or 'family'")
        if rel_opt["gls_variance"] not in ("retrospective", "prospective"):
            raise ValueError("relatedness_options['gls_variance'] must be 'retrospective' or "
                             "'prospective'")
        if rel_opt["structure_without_pcs"] not in ("warn", "error"):
            raise ValueError("relatedness_options['structure_without_pcs'] must be 'warn' or 'error'")
        if rel_opt["denominator"] not in ("exact", "gamma"):
            raise ValueError("relatedness_options['denominator'] must be 'exact' or 'gamma'")
    else:
        if relatedness_correction in ("kappa", "gls"):
            raise ValueError(f"relatedness_correction={relatedness_correction!r} needs relatedness=")
        if relatedness_options is not None:
            raise ValueError("relatedness_options needs relatedness=")
        if relatedness_correction == "none":
            warnings.warn(
                "relatedness_correction='none' without relatedness= is ignored; "
                "without a relatedness source the correction is 'lambda', not 'none'",
                RuntimeWarning,
                stacklevel=2,
            )
        relatedness_correction = "lambda"
    if marker:
        relatedness_correction = "marker"
    kappa_on = relatedness is not None and relatedness_correction in ("kappa", "gls", "marker")
    rng = np.random.default_rng(random_state)
    st = _setup(y, gt, X, max_loco_groups, block, n_threads=prep_threads,
                sample_weights=sample_weights, trait=trait,
                readahead=None if stream is None else stream["window_bytes"],
                prefetch="advise" if stream is None else stream["prefetch"])
    n = st.lg.n
    st_test = st  # stage 2 always tests every variant
    model_info = None
    if model_snps is not None:
        st, model_info = _model_snp_setup(st_test, gt, model_snps, model_snps_options,
                                          include=model_snps_include,
                                          stream=stream)
    if linalg.norm(st.y_p) <= 10 * np.finfo(float).eps * linalg.norm(st.y):
        raise ValueError("phenotype has no residual variation after covariate adjustment")
    sy = float(np.sqrt(np.sum(st.y_p**2) / st.n_eff))
    if not np.isfinite(sy) or sy <= np.sqrt(np.finfo(float).tiny):
        raise ValueError("phenotype has no residual variation after covariate adjustment")
    ys = st.y_p / sy

    # The structure test reads structure_snps rows of the panel that stage 2
    # tests (every variant), not of a model-SNP subset: on HapMap3-like
    # subsets it flagged "strong structure" that the full panel does not
    # show, and the resulting lambda inflated every statistic (SG HM3
    # recheck). Calibration then runs on the subset when this test is strong.
    struct = structure_test(st_test, structure_snps, rng)
    rel, rel_info = None, None
    struct_all = struct
    if relatedness is not None:
        # Spec A/C: relatives alone trip the all-sample test. The test on a
        # maximal unrelated set (its own random stream, so the rest of the
        # fit is unchanged) decides the LOCO refit, lambda and the warning.
        from mixmogam._relatedness import resolve_relatedness, unrelated_set

        seed = 0 if random_state is None else random_state
        rel, rel_info = resolve_relatedness(
            relatedness, gt, mean=st_test.lg.mean,
            model_idx=None if model_info is None else model_info["indices"],
            threshold=relatedness_threshold, options=rel_opt,
            rng=np.random.default_rng([seed, 0x4B49]))
        # Only pairs closer than unrelated_min_phi (3rd degree) are split:
        # dropping every listed pair (distant pedigree links, KING noise)
        # left 38 of 2,000 samples on the SG's isolate panel.
        keep = unrelated_set(rel, min_phi=rel_opt["unrelated_min_phi"])
        if keep.size < min(rel_opt["unrelated_min_n"], n):
            warnings.warn(
                f"relatedness: the unrelated set (no pair with phi > "
                f"{rel_opt['unrelated_min_phi']:g}) has {keep.size} of {n} samples, under "
                f"relatedness_options['unrelated_min_n'] = {rel_opt['unrelated_min_n']}; the "
                "structure test uses every sample instead, which relatives can trip (a "
                "possibly spurious ancestry-PC warning)", RuntimeWarning, stacklevel=2)
            struct = {**struct_all, "on": "all (unrelated set too small)",
                      "n_unrelated": int(keep.size), "all_samples": struct_all}
        else:
            struct_unrel = (struct_all if keep.size == n else
                            structure_test(st_test, structure_snps,
                                           np.random.default_rng([seed, 0x5553]), samples=keep))
            struct = {**struct_unrel, "on": "unrelated", "n_unrelated": int(keep.size),
                      "all_samples": struct_all}
        rel_info.update({"correction": relatedness_correction, **rel.summary(),
                         "s2": float(2.0 * np.sum(rel.upper.data ** 2) / n),
                         "n_unrelated": int(keep.size)})
        if struct["strong"] and kappa_on and not marker:
            no_cov = st_test.lg.Q.shape[1] <= 1  # intercept only
            rel_info["structure_without_covariates"] = bool(no_cov)
            if no_cov:
                # P5: kappa_g replaces lambda, so with no covariates nothing
                # corrects the structure (SG grid, no PCs: null mean chi2
                # 1.05-1.08 against <= 1.013 with lambda; LDpred3 1.4-2.9
                # in the same simulations).
                msg = ("strong population structure among unrelated samples and no covariates: "
                       "with relatedness= kappa_g replaces the lambda calibration, which "
                       "corrected part of it, so nothing removes the ancestry left in the "
                       "LOCO scores (null mean chi-square 1.05-1.08 in simulation against "
                       "<= 1.013 with lambda; null lambda_GC up to ~1.2 for the elastic net "
                       "and ~1.4-2.9 for LDpred3 stage 1s without PCs, in simulations). "
                       "Include ancestry principal components among the covariates")
                king = rel_info.get("king") or {}
                if king.get("threshold", 0.0) > king.get("threshold_requested", np.inf):
                    from mixmogam._relatedness import dropped_degree

                    lost = dropped_degree(king["threshold"])
                    if lost:
                        msg += (f". The structure also raised the KING-auto noise floor to phi "
                                f"{king['threshold']:.3f} (requested {king['threshold_requested']:g}), "
                                f"which can drop {lost} from kappa_g; PCs do not lower it "
                                "(KING runs on genotypes), so supply a pedigree or pairs "
                                "(e.g. KING run within ancestry groups)")
                if rel_opt["structure_without_pcs"] == "error":
                    raise ValueError(msg)
                warnings.warn(msg, RuntimeWarning, stacklevel=2)
            else:
                warnings.warn("strong population structure remains among unrelated samples "
                              "after the covariates, and with relatedness set kappa_g replaces "
                              "the lambda calibration: kappa_g corrects for relatives, not for "
                              "structure, so nothing removes the ancestry left in the LOCO "
                              "scores (null lambda_GC up to ~1.2 for the elastic net and "
                              "~1.4-2.9 for LDpred3 stage 1s without PCs, in simulations). "
                              "Include ancestry principal components among the covariates",
                              RuntimeWarning, stacklevel=2)
    if marker:
        from mixmogam._marker import MarkerVariance

        strata = MarkerVariance.prepare(st.Q_raw, rel, variance_groups, variance_axis)
        if struct["strong"]:
            warnings.warn("strong population structure remains after the covariates. "
                          "denominator='marker' replaces the lambda calibration and sets the "
                          "variance of each score, not its mean, so nothing removes the ancestry "
                          "left in the LOCO scores. Include ancestry principal components among "
                          "the covariates. Relatives not given in relatedness= also make this "
                          "test strong", RuntimeWarning, stacklevel=2)
    # The LOCO refit (k x groups fits, each without its group's variants).
    # Strong structure needs it; so do relatives (internal review simulations):
    # cross-fit folds split families, so fold f's genome-wide fit lets
    # group g's model SNPs absorb family-shared noise of the test samples'
    # relatives, and dropping g's share afterwards leaves it in the residual
    # (in-model null mean chi2 1.06-1.19 at c2 = 0.2, growing with n).
    refit, refit_reason = bool(struct["strong"]), ("structure" if struct["strong"] else None)
    family_folds, fam_labels, split_families = False, None, False
    if rel is not None:
        mode = rel_opt["loco_refit"]
        u = rel.upper.tocoo()
        close = u.data / 2.0 > relatedness_threshold
        n_rel = int(np.unique(np.r_[u.row[close], u.col[close]]).size)
        rel_info["n_pairs_above_threshold"] = int(close.sum())
        rel_info["related_fraction"] = n_rel / n
        # (i) Evidence for relatives: supplied pairs (pedigree, register,
        # external KING / GCTA files) count from one pair. KING-auto pairs
        # need >= loco_refit_min_related (1%) of samples in a close pair.
        # For KING-auto, "close" is the n-aware trigger cutoff
        # (max(0, loc) + z σ̂, E[null pairs] ≈ 1), not the 4-SD floor:
        # that floor already lets hundreds of noise pairs through at
        # n = 20,000 (internal review simulation).
        # Below 1% related the leak is estimated as <= ~0.0014 even
        # scaled linearly from 100% (review simulations, n = 2,000,
        # not archived), so the refit's 1.3-3.8x stage-1 CPU buys nothing.
        estimated = str(rel_info.get("source", "")).startswith("king-auto")
        if estimated:
            # resolve_relatedness already ran the trigger on pre-floor
            # pairs and recorded detected vs modeled counts. Reuse that
            # result so the 0.0625-cutoff warning is not emitted twice.
            # Never count only post-floor Phi pairs (M9).
            trig = rel_info.get("refit_trigger")
            if trig is None:
                from mixmogam._relatedness import king_refit_trigger

                king = rel_info.get("king") or {}
                pre = rel_info.get("king_prefloor") or {}
                if pre.get("i") is not None and np.size(pre["i"]):
                    ti, tj, tphi = pre["i"], pre["j"], np.asarray(pre["r"], dtype=np.float64) / 2.0
                else:
                    ti, tj, tphi = u.row, u.col, u.data / 2.0
                loc = king.get("noise_location", king.get("noise_median", 0.0))
                trig = king_refit_trigger(
                    n, ti, tj, tphi,
                    noise_sd=float(king.get("noise_sd", 0.0)),
                    noise_median=float(king.get("noise_median", 0.0)),
                    noise_location=None if loc is None else float(loc),
                    relatedness_threshold=relatedness_threshold,
                    min_related=rel_opt["loco_refit_min_related"],
                    noise_tail_ratio=float(king.get("noise_tail_ratio", 1.0)),
                    n_variants=king.get("n_variants"))
                rel_info["refit_trigger"] = trig
            evidence = bool(trig["evidence"])
            rel_info["n_pairs_detected"] = int(trig["n_pairs"])
            rel_info["n_pairs_modeled"] = int(close.sum())
        else:
            evidence = n_rel > 0
            rel_info["n_pairs_detected"] = int(close.sum())
            rel_info["n_pairs_modeled"] = int(close.sum())
        rel_info["relatives_evidence"] = bool(evidence)
        # Family folds replace the relatives refit, so they follow the same
        # evidence (a supplied pair, or KING-auto's trigger); KING noise
        # pairs alone keep the ordinary folds, as without relatedness.
        if rel_opt["crossfit_folds"] == "family" and int(loco_folds) > 1 and evidence:
            fam_rel = rel
            if estimated:
                # KING-auto: the noise floor that fills Phi can sit above
                # close relatives (to phi ~0.25 under structure); the folds
                # also link the pre-floor pairs above the trigger's n-aware
                # cutoff before its 0.0884 cap (about one null pair expected
                # among all pairs), so that noise pairs cannot chain families
                # into one component too large for the folds.
                pre = rel_info.get("king_prefloor") or {}
                trig_info = rel_info.get("refit_trigger") or {}
                cut = float(trig_info.get("cutoff_uncapped", trig_info.get("cutoff", np.inf)))
                if pre.get("i") is not None and np.size(pre["i"]) and np.isfinite(cut):
                    from mixmogam._relatedness import Relatedness

                    pr = np.asarray(pre["r"], dtype=np.float64)
                    keep = pr / 2.0 > max(cut, relatedness_threshold)
                    if keep.any():
                        uu = rel.upper.tocoo()
                        fam_rel = Relatedness(n, np.r_[uu.row, np.asarray(pre["i"])[keep]],
                                              np.r_[uu.col, np.asarray(pre["j"])[keep]],
                                              np.r_[uu.data, pr[keep]], source="family folds")
            fam_labels = _family_components(fam_rel, relatedness_threshold)
            sizes = np.bincount(fam_labels)
            largest = int(sizes.max())
            rel_info["family_folds"] = {"largest_family": largest}
            if largest < 2:
                # No pair above the threshold: nothing can leak, and the
                # ordinary folds keep results equal to a run without
                # relatedness (random and case-stratified draws).
                fam_labels = None
                rel_info["family_folds"]["applied"] = False
            elif largest > 500 or sizes.size < loco_folds:
                split_families = True
                oversized = sizes > 500
                members = np.flatnonzero(oversized[fam_labels])
                if (np.any((sizes > 1) & ~oversized)
                        and np.count_nonzero(~oversized) + members.size >= loco_folds):
                    fam_labels[members] = sizes.size + np.arange(members.size)
                    randomized = int(members.size)
                    action = ("Assigning members of families larger than 500 individually "
                              "and keeping smaller families together")
                else:
                    fam_labels = None
                    randomized = n
                    action = "Using random folds"
                rel_info["family_folds"]["randomized_samples"] = randomized
                warnings.warn(
                    f"Whole families cannot balance {loco_folds} folds. The largest family "
                    f"has {largest:,} of {n:,} samples. {action}. The relatives LOCO refit "
                    "is disabled when loco_refit is False, or for block-exact 'ldpred3-inf' "
                    "when loco_refit is not True. "
                    "Splitting relatives can bias effects toward zero. Check "
                    "extra['relatedness']['crossfit_leak'].", RuntimeWarning, stacklevel=2)
            family_folds = fam_labels is not None
        if mode is True:
            refit, refit_reason = True, refit_reason or "forced"
        elif mode is False:
            refit, refit_reason = False, None
        elif not refit and evidence and (not family_folds or split_families):
            refit, refit_reason = True, "relatives"
    # ldpred3-inf is block-exact given the shared genome-wide h2 (review
    # in-model null mean chi-square 1.048 without a second refit, next
    # to 1.033 for refitted enet), so the relatives auto-refit is not
    # needed. Family folds still apply: random folds let the fit of a
    # sample's own fold-out set read its relatives' phenotypes, which carry
    # the tested variant (effects 0.82 of the truth against 0.99 with
    # family folds, sibships of four, review simulation of 16 November).
    # lassosum2 is not block-exact: its hyperparameters are chosen on all
    # chromosomes (1.122 without refit in the same simulations), so the
    # relatives auto-refit applies to it as well.
    if _ldpred3_block_exact_loco(stage1):
        if refit_reason == "relatives":
            refit, refit_reason = False, "n/a (block-exact LOCO)"
    if struct["strong"] and (weighted or trait == "binary") and not kappa_on:
        warnings.warn("strong population structure remains after the covariates; the tests of "
                      "weighted and binary traits model allele frequencies by the covariates, "
                      "so include ancestry principal components among them. Close relatives "
                      "also make this test strong, and PCs do not correct them: if the samples "
                      "include relatives, pass relatedness= (CLI --relatedness: a KING .kin0 "
                      "file, sparse GCTA GRM prefix or 'auto')",
                      RuntimeWarning, stacklevel=2)
    design = st.w if (st.w is not None and st.v is not None) else None
    vc = _hratt_variance(st, struct, alphas, alpha_method, heritability_method, he_probes, rng,
                         random_state, design_weights=design, slq_tol=slq_tol)
    h2, w, heritability_method = vc["h2"], vc["w"], vc["method"]
    if struct["strong"] and heritability_method == "he" and not weighted:
        from mixmogam._spa import _caller_level
        warnings.warn("heritability_method='he' under strong population structure after the covariates: the "
                      "leading ancestry axes decide the HE estimate, and the tests can be inflated (mean null "
                      "chi-square 1.2 and 6 in two simulated designs without principal components). Include "
                      "ancestry principal components among the covariates, or use heritability_method='auto', "
                      "which fits REML here", RuntimeWarning, stacklevel=_caller_level())
    if model_info is not None:
        model_info["warnings"] = _model_snp_warnings(
            st, st_test, struct, vc["alpha"], model_info, he_probes, random_state,
            model_snps_h2_check, design, alphas=alphas, kappa_on=kappa_on)
        model_info["structure_test_on"] = "panel" if rel is None else "panel, unrelated set"

    h2j = w * h2 / float(np.sum(w))
    h2j[st.lg.zz == 0] = 0.0
    s2e = max(1.0 - h2, 1e-3)

    binary = trait == "binary"
    held = _holdout(n, cv_fraction, rng, strata=st.y_raw if binary else None)
    folds = None
    if loco_folds > 1:
        if family_folds:
            folds = _family_folds(fam_labels, int(loco_folds), rng,
                                  strata=st.y_raw if binary else None)
            rel_info["family_folds"]["fold_sizes"] = np.bincount(folds, minlength=int(loco_folds)).tolist()
        else:
            folds = _crossfit_folds(n, int(loco_folds), rng, strata=st.y_raw if binary else None)
    if rel is not None and folds is not None:
        leak = _crossfit_leak(rel, folds, relatedness_threshold)
        rel_info["crossfit_leak"] = leak
        if not family_folds and leak > _CROSSFIT_LEAK_WARN:
            warnings.warn(
                f"random cross-fit folds split families: a sample's relatives in its training "
                f"folds carry the tested variant into its LOCO score, which biases effects "
                f"toward zero (mean squared relatedness to relatives in other folds "
                f"{leak:.3f}; effects were 6-36% low at 0.2-0.9 in simulated families, <1% "
                f"at 0.04). Family folds "
                f"(relatedness_options['crossfit_folds'] = 'family', the default) avoid it",
                RuntimeWarning, stacklevel=2)
    elif rel is not None and int(loco_folds) == 1 and rel_info.get("relatives_evidence"):
        warnings.warn(
            "loco_folds=1 with relatives: in-sample LOCO scores read each sample's own and its "
            "relatives' phenotypes, which carry the tested variant, so effects shrink toward "
            "zero (about 0.2 of the truth in simulated sibships, 16 November review). Use "
            "loco_folds >= 2, whose folds keep families whole", RuntimeWarning, stacklevel=2)
    stage1_kwargs = dict(stage1_kwargs or {})
    allow_strong = bool(stage1_kwargs.pop("allow_strong_structure", False))
    ldp_strong = stage1 not in ("enet", "auto") and struct["strong"] and h2 > 0
    if ldp_strong and not allow_strong:
        # LDpred3's block-diagonal LD has no cross-chromosome (ancestry)
        # terms, so without PCs every LDpred3 fit can load ancestry onto its
        # blocks and leak it into the LOCO scores. inf's leak is set by its
        # ridge m / (N h2): nearly inert at N/m <~ 0.15, inflated above it
        # in simulations (CW panels N/m ~ 0.6: null lambda_GC 1.46-1.60,
        # type-I 4.8-6.3x at 1e-3; 1.4-2.9 with kappa_g only; SG
        # reproduction; internal review runs, not archived); biobank HM3 runs sit near N/m ~ 0.36.
        # lassosum2: 1.3-1.5 (2-12 with kappa_g only).
        err = (f"stage1 {stage1!r}: the structure test finds strong population structure "
               "after the covariates, and LDpred3's block-diagonal LD cannot absorb "
               "ancestry (null lambda_GC 1.2-1.6, up to ~2.9 with relatedness, in "
               "simulations without PCs). Add ancestry principal components to X; or use "
               "stage1='enet' or 'auto' (stage1_kwargs allow_strong_structure=True "
               "overrides)")
        if kappa_on and rel_info is not None and not str(rel_info.get("source", "")).startswith("king-auto"):
            err += (" If relatedness was supplied as a pedigree or pair file, relatives "
                    "missing from it can also trip the structure test")
        raise ValueError(err)
    if ldp_strong:
        warnings.warn(f"stage1 {stage1!r} under strong population structure after the covariates "
                      "(allow_strong_structure=True): block-diagonal LD cannot absorb ancestry "
                      "and null calibration can fail (lambda_GC 1.2-1.6 without PCs, in "
                      "simulations); add ancestry principal components to X",
                      RuntimeWarning, stacklevel=2)
    elif (struct["strong"] and h2 > 0 and stage1 in ("enet", "auto") and not (kappa_on or marker)
          and not (weighted or trait == "binary")):
        # The refitted elastic net plus the lambda calibration is the best
        # stage 1 without PCs, but not exact: null lambda_GC 1.01-1.13 in the
        # internal review structure panels, and 0.60-1.17 (effects 5-14% low)
        # when an environmental effect also followed ancestry (16 November
        # review; lambda inherits the ridge calibration's per-dataset error;
        # neither archived). With kappa_g (no lambda) the
        # warning above covers it; weighted / binary traits warn above too.
        warnings.warn("strong population structure remains after the covariates: the elastic-net "
                      "stage 1 with the lambda calibration is the most robust choice without PCs, "
                      "but in simulations null lambda_GC still reached 1.01-1.13, and "
                      "0.60-1.17 with effects 5-14% low when an environmental effect also "
                      "followed ancestry; include "
                      "ancestry principal components among the covariates. Close relatives "
                      "also make this test strong, and PCs do not correct them: if the samples "
                      "include relatives, pass relatedness= (CLI --relatedness: a KING .kin0 "
                      "file, sparse GCTA GRM prefix or 'auto')",
                      RuntimeWarning, stacklevel=2)
    if stage1 == "auto" and h2 > 0 and (weighted or struct["strong"]):
        # The LDpred3 candidate needs unweighted samples and no strong
        # structure after the covariates (see the gates above).
        scores = _hratt_fit_scores(st, ys, h2j, s2e, grid, held, n_threads, vb_max_iter, vb_tol,
                                   keep_prediction=binary, folds=folds, refit=refit,
                                   gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir, cv_tol=cv_tol,
                                   rust=rust)
        scores["stage1_selection"] = {"heldout_mse_enet": float(np.min(scores["mse"])),
                                      "heldout_mse_ldpred3": float("nan"), "chosen": "enet",
                                      "reason": ("sample_weights" if weighted else
                                                 "strong structure")
                                      + ": LDpred3 candidate skipped"}
        scores["stage1_name"] = "enet"
    elif stage1 == "auto" and h2 > 0:
        scores = _hratt_fit_scores(st, ys, h2j, s2e, grid, held, n_threads, vb_max_iter, vb_tol,
                                   keep_prediction=binary, folds=folds, refit=refit,
                                   gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir, cv_tol=cv_tol,
                                   rust=rust)
        alt = ldpred3_stage1_scores(st, ys, h2, folds, held, method="ldpred3-inf",
                                    keep_prediction=binary, refit=False,
                                    **(stage1_kwargs or {}))
        enet_mse = float(np.min(scores["mse"]))
        alt_mse = float(alt["mse"][0])
        pick = "ldpred3-inf" if alt_mse < enet_mse else "enet"
        if pick != "enet":
            alt["sweep_backend"] = scores["sweep_backend"]
            scores = alt
        scores["stage1_selection"] = {"heldout_mse_enet": enet_mse,
                                      "heldout_mse_ldpred3": alt_mse, "chosen": pick}
        scores["stage1_name"] = pick
    elif stage1 == "enet" or stage1 == "auto":  # auto without polygenic variance
        scores = _hratt_fit_scores(st, ys, h2j, s2e, grid, held, n_threads, vb_max_iter, vb_tol,
                                   keep_prediction=binary, folds=folds, refit=refit,
                                   gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir, cv_tol=cv_tol,
                                   rust=rust)
        scores["stage1_name"] = "enet"
    else:
        scores = ldpred3_stage1_scores(st, ys, h2, folds, held, method=stage1,
                                       keep_prediction=binary, refit=refit,
                                       **(stage1_kwargs or {}))
        scores["stage1_name"] = stage1
    if st.v is not None:  # the held-out error per unit of working weight
        weight_scale = held.size / float(np.sum(st.v[held]))
        scores["mse"] = scores["mse"] * weight_scale
        if "stage1_selection" in scores:
            scores["stage1_selection"]["heldout_mse_enet"] *= weight_scale
            scores["stage1_selection"]["heldout_mse_ldpred3"] *= weight_scale
    resid = scores.pop("resid")

    extra = {"method": "hratt", "denominator": denominator, "alpha": vc["alpha"], "h2": h2,
             "heritability_method": heritability_method,
             "alpha_method": alpha_method, "alpha_scores": vc["alpha_scores"],
             "structure": struct,
             "cv_grid": scores.get("cv_grid", list(grid)), "cv_mse": scores["mse"],
             "cv_best": scores.get("cv_best", grid[scores["best"]]),
             "cv_converged": scores["cv_converged"],
             "sweep_backend": scores.get("sweep_backend"),
             "loco_folds": int(loco_folds),
             "crossfit_folds": "family" if family_folds else "random",
             "loco_refit": bool(scores.get("refit", False)),
             "loco_refit_reason": (
                 refit_reason if (scores.get("refit") or
                                  refit_reason == "n/a (block-exact LOCO)")
                 else None),
             "loco_iterations": scores["loco_iterations"],
             "loco_converged": scores["loco_converged"]}
    if scores["stage1_name"] != "enet" or "stage1_selection" in scores:
        extra["stage1"] = scores["stage1_name"]
    if "stage1_selection" in scores:
        extra["stage1_selection"] = scores["stage1_selection"]
    if "stage1_info" in scores:
        extra["stage1_info"] = scores.pop("stage1_info")
    if "gram_cache" in scores:
        extra["gram_cache"] = scores["gram_cache"]
    if "offset_slope" in scores and not binary:
        extra["offset_slope"] = scores["offset_slope"]
    if heritability_method == "he":
        extra.update({"he_variance": vc["he"]["variance_fit"], "vb_residual_variance": s2e,
                      "vb_noise_floor_applied": bool(1.0 - h2 < 1e-3)})
    if trait != "quantitative" or weighted:
        extra["trait"] = trait
    if weighted:
        kish = float(np.sum(st.w) ** 2 / np.sum(st.w * st.w))
        extra.update({"kish_n": kish, "design_effect": n / kish})
    if model_info is not None:
        extra["model_snps"] = model_info
    kap_g, c_X = None, 1.0
    if rel is not None:
        from mixmogam._relatedness import covariate_factor

        if relatedness_correction == "kappa" and not binary:
            # kappa_g = a_g' Phi a_g / a_g'a_g of the residual each score is
            # taken against: the projected LOCO residual, or the weighted
            # residual of the retrospective (weighted) test.
            A_rel = st_test.lg.project(resid)
            if weighted and st_test.s is not None:
                A_rel *= st_test.s[:, None]
            kap_g = _kappa_guard(rel.kappa(A_rel), rel_opt["kappa_floor"])
            del A_rel
            # c_X: the genotype variance after covariates (z'Pz / n_eff, or
            # zvar of the retrospective test on the unscaled design Q_raw)
            # has expectation sigma^2 (n - tr(Q' Phi Q)) / n_eff, not sigma^2.
            c_X, trq = covariate_factor(rel, st_test.Q_raw if weighted else st_test.lg.Q,
                                        st_test.n_eff)
            rel_info["trace_QPhiQ"] = trq
        elif relatedness_correction == "gls":
            # The family variance components of each group's residual belong
            # to step 1; step 2 takes the GLS scores (and gamma, if needed).
            Wp = st_test.lg.project(resid)
            s_f, s_e = rel.family_vc(Wp)
            rel_info.update({"kappa": rel.kappa(Wp), "s_f": s_f, "s_e": s_e,
                             "gls_variance": rel_opt["gls_variance"]})
            del Wp
            # The retrospective GLS variance sigma_z^2 b' Phi b estimates
            # sigma_z^2 by z'z c_X / n_eff, as kappa_g's does.
            c_X, trq = covariate_factor(rel, st_test.lg.Q, st_test.n_eff)
            rel_info.update({"c_X": c_X, "trace_QPhiQ": trq})
        if kap_g is not None:
            rel_info.update({"kappa": kap_g, "c_X": c_X})
        extra["relatedness"] = rel_info
    variance = None
    if marker:
        variance = strata.state(st_test.lg.project(resid))
        extra.update(variance_mode=strata.mode, variance_stratum_sizes=strata.size.copy())
    lam, rsU = 1.0, None
    if struct["strong"] and h2 > 0 and relatedness_correction == "lambda":
        # At the HE residual-zero boundary, use the same declared noise
        # floor for ridge calibration as for VB. A zero ridge would leave
        # the projected LOCO operator singular in the covariate directions.
        residual_variance = s2e if heritability_method == "he" else 1.0 - h2
        if st is st_test:
            # The stage-1 panel is the tested panel: its statistics calibrate
            # lambda, and step 2 reuses them (spectral: multiplied by kappa_j).
            rsU = _retro_stats(st_test, resid, retrospective=weighted and not binary)
            lam, kappa, lam_extra = _hratt_lambda(st, ys, rsU["chi2"], h2, residual_variance, w,
                                                  vc["basis"], n_calibration, denominator,
                                                  n_spectral, cg_tol, rng)
            if kappa is not None:
                rsU["spectral_kappa"] = kappa
        else:
            # lambda is a stage-1 quantity: calibrated on the model SNPs'
            # own statistics, then applied to every tested variant.
            U_model = _retro_stats(st, resid)["chi2"]
            lam, _, lam_extra = _hratt_lambda(st, ys, U_model, h2, residual_variance, w,
                                              vc["basis"], n_calibration, denominator,
                                              n_spectral, cg_tol, rng)
        extra.update(lam_extra)
    extra["lambda"] = lam
    state = {"trait": trait, "binary": binary, "weighted": weighted, "denominator": denominator,
             "correction": relatedness_correction, "lam": lam, "sy": sy,
             "resid": None if binary else resid,
             "prediction": scores.pop("prediction") if binary else None,
             "crossfit": folds is not None, "kap_g": kap_g, "c_X": c_X, "variance": variance,
             "rel": rel, "rel_opt": rel_opt, "relatedness_threshold": relatedness_threshold,
             "spa_threshold": spa_threshold, "spa_two_sided": spa_two_sided,
             "random_state": random_state, "gls_gamma": None, "extra": extra}
    del resid
    return state, {"st_test": st_test, "rsU": rsU}


def _clone_extra(value):
    if isinstance(value, dict):
        return {k: _clone_extra(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_clone_extra(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.copy()
    return value


def _hratt_extra(state):
    """Keep the diagnostics and group corrections used by later scans private."""
    return _clone_extra(state["extra"])


def _hratt_test(state: dict, st: _Setup, gt, n_threads: int = 1, *, rsU=None,
                cache: Optional[dict] = None) -> GwasResult:
    """(2) HRATT's tests of the variants of ``st`` (genotypes ``gt``) against
    a step-1 ``state`` (:func:`_hratt_stage1`).

    Every statistic is per variant given the state, so any partition of the
    variants gives the same values. ``rsU`` holds the step-1 panel's own
    statistics when computed for lambda, including any spectral factors.
    ``cache`` keeps what depends only on the samples (the
    projected residuals, the binary null fits, the GLS P w and, while still
    needed, the covariance inverses) across calls on further variants.
    """
    extra = _hratt_extra(state)
    rel, rel_opt = state["rel"], state["rel_opt"]
    lam, sy = state["lam"], state["sy"]
    weighted, binary = state["weighted"], state["binary"]
    kap_g, c_X = state["kap_g"], state["c_X"]
    if rel is not None:
        extra["_carrier_ctx"] = (rel, state["relatedness_threshold"], rel_opt["carrier_families_p"],
                                 rel_opt["carrier_families_max"],
                                 rel_opt["carrier_families_max_maf"], binary)
    if binary:
        return _hratt_binary_step2(st, gt, state["prediction"], sy, lam, state["spa_threshold"],
                                   n_threads, extra, crossfit=state["crossfit"],
                                   two_sided=state["spa_two_sided"],
                                   rel=rel if state["correction"] == "kappa" else None,
                                   kappa_floor=None if rel_opt is None else rel_opt["kappa_floor"],
                                   cache=cache)
    spa_threshold, spa_two_sided = state["spa_threshold"], state["spa_two_sided"]
    gls = None
    if state["correction"] == "gls":
        from mixmogam._relatedness import gls_stats

        Wp = _projected_residuals(st, state["resid"], cache)
        gls = gls_stats(st.lg, Wp, rel, denominator=rel_opt["denominator"],
                        n_gamma=rel_opt["n_gamma"], max_cluster=rel_opt["max_cluster"],
                        rng=np.random.default_rng([0 if state["random_state"] is None
                                                   else state["random_state"], 0x7663]),
                        s_f=extra["relatedness"]["s_f"], s_e=extra["relatedness"]["s_e"],
                        gamma=state["gls_gamma"], cache=cache)
        extra["relatedness"]["gamma"] = None if gls["gamma"] is None else gls["gamma"].copy()
    elif rsU is None:
        rsU = _retro_stats(st, state["resid"], retrospective=weighted, cache=cache)
    p = None
    if weighted:
        # lambda, a structure correction of the model-based statistic,
        # multiplies the retrospective one; saddlepoint tails above the
        # threshold.
        # kappa_g multiplies the retrospective variance (lambda_g = 1/kappa_g,
        # also the saddlepoint's variance ratio, per LOCO group)
        lam_g = np.full(st.lg.n_groups, lam) if kap_g is None else 1.0 / (kap_g * c_X)
        lam_j = lam_g[st.lg.groups]
        p, chi2, n_spa, unavailable = _genotype_tails(
            st, rsU["A"], rsU["num"], rsU["V"], lam_j * rsU["chi2_retro"],
            lam_g if kap_g is not None else lam, spa_threshold, n_threads, spa_two_sided)
        extra.update({"spa_threshold": float(spa_threshold), "spa_two_sided": spa_two_sided,
                      "n_spa": n_spa, "spa_unavailable": unavailable})
        with np.errstate(divide="ignore", invalid="ignore"):
            ok = (rsU["zz"] > 0) & (rsU["V"] > 0)
            scale = lam if kap_g is None else 1.0
            variance = lam * rsU["V"] if kap_g is None else rsU["V"] / lam_j
            beta_z = np.where(ok, scale * rsU["num"] / rsU["zz"] * sy, np.nan)
            se_z = np.where(ok, np.sqrt(variance) / rsU["zz"] * sy, np.nan)
        return _result(st, gt, chi2, beta_z, se_z, extra, p=p)
    elif gls is not None:
        if rel_opt.get("gls_variance", "prospective") == "retrospective":
            # MASTOR's construction (Jakobsdottir & McPeek 2013): the GLS
            # score num = z'P w = z'b against its variance given the
            # phenotypes, sigma_z^2 b'Phi b, with sigma_z^2 = z'z c_X / n_eff
            # as for kappa_g. Valid whatever the phenotype distribution
            # (ascertainment, a misfitted family covariance); effects stay
            # the GLS slopes num / den. Step-1 files written before this
            # option read as prospective.
            with np.errstate(divide="ignore", invalid="ignore"):
                V = st.lg.zz / st.n_eff * c_X * gls["bphib"][st.lg.groups]
                ok = (V > 0) & (gls["den"] > 0)
                chi2 = np.where(ok, lam * gls["num"] ** 2 / V, np.nan)
                beta_z = np.where(ok, gls["num"] / gls["den"] * sy, np.nan)
                se_z = np.where(ok, np.sqrt(V / lam) / gls["den"] * sy, np.nan)
            return _result(st, gt, chi2, beta_z, se_z, extra, p=p)
        with np.errstate(divide="ignore", invalid="ignore"):
            ok = (st.lg.zz > 0) & (gls["den"] > 0)
            chi2 = np.where(ok, lam * gls["chi2"], np.nan)
            beta_z = np.where(ok, gls["num"] / gls["den"] * sy, np.nan)
            se_z = np.where(ok, sy / np.sqrt(lam * gls["den"]), np.nan)
        return _result(st, gt, chi2, beta_z, se_z, extra, p=p)
    elif kap_g is not None or state["correction"] == "marker":
        if kap_g is not None:
            correction = kap_g[st.lg.groups] * c_X
        else:
            from mixmogam._marker import _marker_sd, variance_ratio

            v = state["variance"]
            correction = variance_ratio(_marker_sd(st.lg, v["codes"], v["size"], v["df"]), v["energy"],
                                        st.lg.groups, rsU["zz"] * st.lg.sd**2 / st.n_eff * rsU["wnorm2"])
            extra["calibration_by_variant"] = correction
        chi2 = rsU["chi2"] / correction
        with np.errstate(divide="ignore", invalid="ignore"):
            ok = rsU["zz"] > 0
            beta_z = np.where(ok, rsU["num"] / rsU["zz"] * sy, np.nan)
            se_z = np.where(ok, sy * np.sqrt(rsU["wnorm2"] * correction / (st.n_eff * rsU["zz"])), np.nan)
        return _result(st, gt, chi2, beta_z, se_z, extra, p=p)
    # A spectral factor rescales the test but leaves the slope unchanged.
    # Keep it explicitly so the standard error is defined at zero score.
    kappa = rsU.get("spectral_kappa")
    chi2 = lam * (rsU["chi2"] if kappa is None else rsU["chi2"] * kappa)
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = rsU["zz"] > 0
        beta_z = np.where(ok, lam * rsU["num"] / rsU["zz"] * sy, np.nan)
        variance = lam * rsU["wnorm2"] / (st.n_eff * rsU["zz"])
        if kappa is not None:
            variance /= kappa
        se_z = np.where(ok, sy * np.sqrt(variance), np.nan)
    return _result(st, gt, chi2, beta_z, se_z, extra, p=p)


def _model_snp_setup(st: _Setup, gt, model_snps, options, n_threads=None,
                     include=None, stream: Optional[dict] = None) -> tuple:
    """The stage-1 working model on the model SNPs, and its record.

    The subset's LocoGenotypes keeps the panel's group of every variant and
    the panel's group count, so LOCO score column g excludes exactly the
    model SNPs of the panel's group g. Allele frequencies for thinning come
    from the prepared moments (no genotype pass), and so do the subset's
    moments (the panel's rows, bit-identical to preparing them again).
    With ``stream`` (normalized ``model_snps_stream``) the subset's calls
    use the reusable on-disk cache (see :mod:`mixmogam._stream`). Ordinary
    selection also keeps mapped packed inputs on disk, in a temporary file.
    """
    # Older callers supplied the worker count positionally. The prepared
    # panel already carries the effective count, including Rust adjustments.
    del n_threads
    from mixmogam._thin import resolve_model_snps

    half = st.lg.mean / 2.0
    maf = np.minimum(half, 1.0 - half)
    idx, source, settings = resolve_model_snps(gt, model_snps, maf, options)
    include_info = None
    if include is not None:
        from mixmogam._thin import resolve_include

        inc, include_info = resolve_include(gt, include)
        include_info["added"] = int(np.setdiff1d(inc, idx).size)
        idx = np.union1d(idx, inc).astype(np.int64)
    if idx.size < 2:
        raise ValueError(f"model_snps selected {idx.size} variants; stage 1 needs at least two")
    groups = st.lg.groups[idx]
    per_group = np.bincount(groups, minlength=st.lg.n_groups)
    if np.count_nonzero(per_group) < 2:
        raise ValueError("model_snps must cover at least two LOCO groups")
    stream_info = None
    subset_bytes = float(gt.n_samples) * idx.size / 4.0
    streaming = (stream is not None and idx.size < st.lg.m
                 and (stream["mode"] == "on" or subset_bytes > stream["threshold_bytes"]))
    if idx.size == st.lg.m:
        sub = gt  # every variant: the same calls, no copy
    elif streaming:
        from mixmogam._stream import open_subset_cache

        calls, stream_info = open_subset_cache(gt, idx, st.lg.mean[idx], st.lg.sd[idx], stream)
        sub = gt._from_validated(
            calls, sample_ids=gt.sample_ids, chromosome=gt.chromosome[idx],
            position=gt.position[idx], variant_ids=gt.variant_ids[idx],
            allele1=None if gt.allele1 is None else gt.allele1[idx],
            allele2=None if gt.allele2 is None else gt.allele2[idx])
    else:
        sub = gt.variant_mask(idx)
    moments = (st.lg.mean[idx], st.lg.sd[idx], st.lg._projection[idx], st.lg.zz[idx])
    lg = LocoGenotypes(sub, groups, st.lg.Q, block=st.lg.block, dtype=st.lg.dtype,
                       n_threads=st.lg.n_threads, row_scale=st.lg.row_scale,
                       n_groups=st.lg.n_groups, moments=moments,
                       readahead=stream["window_bytes"] if streaming else None,
                       prefetch=stream["prefetch"] if streaming else "advise")
    info = {"n": int(idx.size), "source": source, "options": settings,
            "per_group": per_group, "indices": idx}
    if stream is not None:
        info["stream"] = {"mode": stream["mode"], "streamed": bool(streaming),
                          "subset_bytes": subset_bytes,
                          "threshold_bytes": stream["threshold_bytes"],
                          **(stream_info or {})}
    if include_info is not None:
        info["include"] = include_info
    return replace(st, lg=lg), info


H2_RATIO_NOTE = 0.85
RELATED_EXCESS = 0.05
PREDICTED_INFLATION_WARN = 0.02
CHROM_MATCH_WARN = 0.5
AUTO_KEEP_WARN = 0.8


def _model_snp_warnings(st: _Setup, st_full: _Setup, struct: dict, alpha: float, info: dict,
                        he_probes: int, random_state, h2_check: bool, design,
                        alphas=HRATT_ALPHAS, kappa_on: bool = False) -> list:
    """Warnings of a model-SNP subset (see :func:`hratt`); each is issued as
    a RuntimeWarning and returned as a dict. Informational findings go to
    ``info["notes"]`` without a warning. The h2 check uses its own random
    stream, so it changes no other result.

    The h2 check picks alpha by randomized HE on the full panel (one pass
    serves every alpha) and evaluates the subset at that alpha, so both
    estimates share one weighting (a subset picks more negative alphas,
    which made ratios incomparable across maps). The ratio itself measures
    tagging, not inflation risk: below 0.85 it is a note. The calibration
    warning is driven by the predicted inflation (structure-test excess x h2
    missed by the subset) above 0.02; excess > 0.05 with z > 3 is recorded
    as the relatedness-detector trigger only.
    """
    out = []
    notes = info.setdefault("notes", [])
    m, k = st_full.lg.m, st.lg.m
    frac = k / m

    def emit(kind, text, **fields):
        warnings.warn(f"model_snps: {text}", RuntimeWarning, stacklevel=4)
        out.append({"kind": kind, "message": text, **fields})

    hm3 = (info.get("options") or {}).get("hm3") or {}
    low = hm3.get("low_chromosomes") if str(info["source"]) == "hm3" else None
    if low:
        per = hm3.get("per_chromosome", {})
        detail = ", ".join(f"chr{c} {per[c]['matched']:,}/{per[c]['map']:,}" for c in low)
        emit("hm3_chromosome", f"HapMap3 matching kept under {100 * CHROM_MATCH_WARN:.0f}% of the "
                               f"map's variants on chromosome(s) {detail} (matched/map) although the "
                               "panel has variants there; a chromosome with few model SNPs "
                               "leaves its relatives' polygenic signal in the LOCO scores. "
                               "Check that chromosome's build, naming and variant IDs.",
             chromosomes=list(low))
    if h2_check and k < m:
        seed = 0 if random_state is None else random_state
        est, alpha_full = {}, float("nan")
        try:
            f = np.clip(st_full.lg.mean / 2.0, 1e-6, 1 - 1e-6)
            grid = list(alphas)
            he = _he_alpha(st_full, f, grid, he_probes, np.random.default_rng([seed, 0x6832]),
                           design_weights=design)
            alpha_full = float(he["alpha"])
            est["full"] = float(np.asarray(he["h2_he"])[grid.index(he["alpha"])])
        except ValueError:
            est["full"] = float("nan")
        if np.isfinite(alpha_full):
            try:
                f = np.clip(st.lg.mean / 2.0, 1e-6, 1 - 1e-6)
                he = _he_alpha(st, f, [alpha_full], he_probes,
                               np.random.default_rng([seed, 0x6832]), design_weights=design)
                est["subset"] = float(he["h2_he"][0])
            except ValueError:
                est["subset"] = float("nan")
        else:
            est["subset"] = float("nan")
        ratio = est["subset"] / est["full"] if est["full"] > 0 else float("nan")
        info["h2_check"] = {"h2_he_subset": est["subset"], "h2_he_full": est["full"],
                            "ratio": ratio, "alpha": alpha_full, "alpha_rule": "full-panel HE",
                            "alpha_stage1": float(alpha)}
        if np.isfinite(ratio) and est["full"] > 0.05 and ratio < H2_RATIO_NOTE:
            notes.append({"kind": "h2", "ratio": ratio, "message": (
                f"the {k:,} model SNPs tag {est['subset']:.3f} of the trait by HE against "
                f"{est['full']:.3f} on all {m:,} variants (ratio {ratio:.2f}, alpha {alpha_full:g}); "
                "usual for HapMap3-like sets and harmless in unrelated samples; it costs some "
                "stage-1 power" + ("; calibration with relatives is handled by kappa_g"
                                   if kappa_on else ""))})
    related = struct["excess"] > RELATED_EXCESS and struct["z"] > 3.0
    info["relatedness_signal"] = {"structure_excess": float(struct["excess"]),
                                  "z": float(struct["z"]), "flag": bool(related),
                                  "flag_rule": f"excess > {RELATED_EXCESS} and z > 3 (detector trigger)"}
    pred = None
    if kappa_on:
        info["relatedness_signal"]["kappa"] = "relatedness= active: kappa_g replaces the prediction"
    elif "h2_check" in info and np.isfinite(info["h2_check"]["ratio"]):
        c = info["h2_check"]
        pred = float(max(struct["excess"], 0.0) * max(c["h2_he_full"] - c["h2_he_subset"], 0.0))
        info["relatedness_signal"]["predicted_inflation"] = pred
    if pred is not None and pred > PREDICTED_INFLATION_WARN:
        emit("related", f"predicted rise of the null mean chi-square {pred:.3f} > "
                        f"{PREDICTED_INFLATION_WARN} (structure-test excess {struct['excess']:.3f}, "
                        f"z {struct['z']:.1f}, x h2 missed by the {k:,} model SNPs "
                        f"{info['h2_check']['h2_he_full'] - info['h2_check']['h2_he_subset']:.3f}). "
                        "Relatives share polygenic signal the subset's LOCO scores miss. If the "
                        "samples include relatives, pass relatedness= (CLI --relatedness: a KING .kin0 "
                        "file, sparse GCTA GRM prefix or 'auto') so kappa_g corrects them, and include "
                        "ancestry principal components among the covariates for structure. "
                        "Otherwise enlarge model_snps (a 20% 'auto' subset or every variant) or "
                        "compare lambda_GC / the LD-score intercept with a full stage-1 run on "
                        "one trait. Under population stratification the excess also reflects "
                        "structure, so the prediction is then an upper bound.",
             predicted_inflation=pred, excess=float(struct["excess"]))
    if str(info["source"]).startswith("auto") and frac > AUTO_KEEP_WARN:
        emit("auto_keeps_most", f"'auto' kept {k:,} of {m:,} variants ({100 * frac:.0f}%); the "
                                "subset copy costs storage for little time saved. Use "
                                "model_snps_options={'max_snps': ...}, stricter thinning, or "
                                "model_snps=None.", frac=frac)
    return out


def _hratt_variance(st: _Setup, struct: dict, alphas, alpha_method: str, heritability_method: str,
                    he_probes: int, rng, random_state, design_weights=None,
                    slq_tol: float = 1e-6) -> dict:
    """(1b) The frequency-weight power alpha and the variance components at it.

    Returns the chosen ``alpha``, its variant weights ``w``, ``h2`` and the
    ``method`` that gave it, the spectral ``basis`` shared with the ridge
    solves under strong structure (or None), the per-alpha ``alpha_scores``
    and the HE products ``he`` (or None).

    ``heritability_method="auto"`` is HE, with two exceptions. Under strong
    structure it is REML: HE weights the eigenvectors of K by their squared
    eigenvalues, so the leading ancestry axes decide its h2 (mean null
    chi-square 6 in admixed panels without principal components, against 1
    with REML). Where the HE moments do not identify h2 it is REML too.
    """
    if heritability_method == "auto" and struct["strong"]:
        heritability_method = "reml"
    f = np.clip(st.lg.mean / 2.0, 1e-6, 1 - 1e-6)
    # Under strong structure the ridge solves need a preconditioner: REML
    # computes its deflation basis explicitly so that they can share it.
    # Without strong structure REML deflates nothing: the Lanczos quadrature
    # resolves the bulk, and an isolated outlier (an inversion-like LD block
    # the structure test does not flag) within its steps. The 128-wide basis
    # would cost 6 passes over 140 columns, about a seventh of a REML fit,
    # and with ancestry covariates it kept no eigenvalue; with nothing kept,
    # skipping it changes no result (the trace probes have their own stream).
    basis, fit, he = None, None, None
    slq = {"slq_tol": slq_tol} if struct["strong"] else {"slq_deflate": 0, "slq_tol": slq_tol}
    if alpha_method == "he":
        he = _he_alpha(st, f, list(alphas), he_probes, rng,
                       fit_h2=heritability_method != "reml", strict=heritability_method != "auto",
                       design_weights=design_weights)
        alpha, w = he["alpha"], he["weights"]
        alpha_scores = he["scores"]
        if heritability_method == "auto":
            heritability_method = "he" if "variance_fit" in he else "reml"
        if heritability_method == "he":
            h2 = he["variance_fit"]["h2"]
        else:
            basis = _spectral_basis(st, w, random_state) if struct["strong"] else None
            fit = fit_variance_components(st, weights=w, random_state=random_state, basis=basis,
                                          **slq)
    elif alpha_method == "reml":
        fits = []
        for a in alphas:
            w_a = (f * (1.0 - f)) ** (1.0 + a)
            basis_a = _spectral_basis(st, w_a, random_state) if struct["strong"] else None
            fit_a = fit_variance_components(st, weights=w_a, random_state=random_state,
                                            basis=basis_a, **slq)
            fits.append((fit_a.ll, a, w_a, fit_a, basis_a))
        _, alpha, w, fit, basis = max(fits, key=lambda t: t[0])
        alpha_scores = np.array([t[0] for t in fits])
    else:
        raise ValueError(f"unknown alpha_method {alpha_method!r}; use 'he' or 'reml'")
    if heritability_method == "reml":
        h2 = float(fit.pseudo_heritability)
    return {"alpha": alpha, "w": w, "h2": h2, "method": heritability_method, "basis": basis,
            "alpha_scores": alpha_scores, "he": he}


def _holdout(n: int, fraction: float, rng, strata=None) -> np.ndarray:
    """(1d) Indices of the cross-validation hold-out.

    Without ``strata`` this is one draw of ``round(fraction * n)`` samples.
    With ``strata`` (one label per sample), each stratum contributes its
    rounded share, at least one sample, so rare classes are represented.
    """
    if strata is None:
        return rng.choice(n, size=max(1, int(round(fraction * n))), replace=False)
    strata = np.asarray(strata)
    held = [rng.choice(members, size=max(1, int(round(fraction * members.size))), replace=False)
            for members in (np.flatnonzero(strata == label) for label in np.unique(strata))]
    return np.sort(np.concatenate(held))


def _family_components(rel, threshold: float) -> np.ndarray:
    """Connected components of the pairs with phi > ``threshold`` (one
    label per sample; unrelated samples are singletons)."""
    from scipy.sparse.csgraph import connected_components

    return connected_components(rel.threshold_phi(threshold).Koff, directed=False)[1]


def _family_folds(labels: np.ndarray, k: int, rng, strata=None) -> np.ndarray:
    """(v) Cross-fit folds that keep each family (component) whole: largest
    first (random order within a size) into the currently smallest fold.

    With ``strata`` (binary traits: one label per sample) the families that
    hold members of the rarest stratum go first, most such members first,
    each into the fold with the fewest of them so far (then the smallest),
    so that rare cases spread over the folds as in :func:`_crossfit_folds`;
    the other families then fill the folds by size. The rarest stratum is
    taken as there (smallest, then by first member), so swapping case and
    control labels leaves the folds unchanged."""
    sizes = np.bincount(labels)
    order = rng.permutation(sizes.size)
    order = order[np.argsort(-sizes[order], kind="stable")]
    load = np.zeros(k, dtype=np.int64)
    fold_of = np.empty(sizes.size, dtype=np.int64)
    if strata is not None:
        strata = np.asarray(strata)
        members = [np.flatnonzero(strata == v) for v in np.unique(strata)]
        members.sort(key=lambda idx: (idx.size, idx[0]))
        rare = np.bincount(labels[members[0]], minlength=sizes.size)
        first = order[np.argsort(-rare[order], kind="stable")]
        first = first[rare[first] > 0]
        rare_load = np.zeros(k, dtype=np.int64)
        for c in first:
            f = int(np.lexsort((load, rare_load))[0])
            fold_of[c] = f
            rare_load[f] += rare[c]
            load[f] += sizes[c]
        order = order[rare[order] == 0]
    for c in order:
        f = int(np.argmin(load))
        fold_of[c] = f
        load[f] += sizes[c]
    return fold_of[labels]


# Mean squared relatedness to relatives in other folds above which random
# folds warn: effects were < 1% low at 0.04 (a fifth of samples in sib pairs)
# and 3% low at 0.1 in the 16 November review simulations.
_CROSSFIT_LEAK_WARN = 0.05


def _crossfit_leak(rel, folds: np.ndarray, threshold: float) -> float:
    """Mean over samples of sum_j r_ij^2 over the relatives j (pairs with
    phi > ``threshold``) in a different cross-fit fold: the relatives whose
    phenotypes a sample's LOCO score can read. Random folds score about
    0.6 for sibships of four (effects ~16-27% low in simulation), family
    folds 0 up to pairs below the threshold."""
    u = rel.threshold_phi(threshold).upper.tocoo()
    if u.nnz == 0:
        return 0.0
    other = folds[u.row] != folds[u.col]
    return float(2.0 * np.sum(u.data[other] ** 2) / rel.n)


def _crossfit_folds(n: int, k: int, rng, strata=None) -> np.ndarray:
    """(1e) Fold labels 0..k-1 of the cross-fitted LOCO fits: a random split
    into near-equal folds, made within each stratum (one label per sample)
    when ``strata`` is given, so that rare cases spread over the folds.
    Strata are taken smallest first (then by first member), not by label, so
    that swapping case and control labels leaves the folds unchanged."""
    folds = np.empty(n, dtype=np.int64)
    members = [np.arange(n)] if strata is None else [np.flatnonzero(strata == v) for v in np.unique(strata)]
    members.sort(key=lambda idx: (idx.size, idx[0]))
    start = 0
    for idx in members:
        folds[rng.permutation(idx)] = (start + np.arange(idx.size)) % k
        start = (start + idx.size) % k
    return folds



def _ldpred3_block_exact_loco(stage1) -> bool:
    """True for ``ldpred3-inf``: given a fixed per-marker prior h2 / m, dropping
    one chromosome's share of a block-diagonal fit *is* the leave-chromosome
    out refit. ``ldpred3-lassosum2`` chooses its hyperparameters on all
    chromosomes, so it is not block-exact.
    Tests and measurement scripts may monkeypatch this.
    """
    return stage1 == "ldpred3-inf"


def _hratt_fit_scores(st: _Setup, ys: np.ndarray, h2j: np.ndarray, s2e: float, grid, held,
                      n_threads: int, vb_max_iter: int, vb_tol: float,
                      keep_prediction: bool = False, folds=None, refit: bool = False,
                      gram_cache_bytes: float = 1e9, gram_cache_dir=None, cv_tol: Optional[float] = None,
                      rust: bool = False) -> dict:
    """(1d)-(1e) Hold-out choice of the elastic-net prior, then the LOCO fits.

    Returns the LOCO residuals (``resid``), the chosen grid index ``best``
    with the held-out ``mse``, and convergence records; with
    ``keep_prediction`` also the LOCO predictions. The hold-out fit stops
    at ``cv_tol`` (None: ``vb_tol``), the LOCO fits at ``vb_tol``. The
    cross-validation effects are released before the LOCO fit, and the LOCO
    effects and the engine's Gram cache before returning. Cross-fitted scores prepare both
    fits' Gram caches in one pass before the hold-out fit, within one
    ``gram_cache_bytes`` (:func:`mixmogam._vb._prepare_crossfit_grams`);
    the hold-out fit's cache is released before the cross-fit, whose first
    sweep can use the freed budget to extend its cache.

    With ``folds`` (labels 0..k-1, :func:`_crossfit_folds`) the LOCO scores
    are cross-fitted: as in REGENIE's level 0, k genome-wide fits,
    fold f's on the other folds (conditional on the selected model),
    group g's score of a sample in fold f being fold f's prediction without
    group g's own variants (:func:`_out_of_fold_loco`); or, with ``refit``
    (strong structure), k x groups fits, each group's without its variants.
    A genome-wide fit spreads the ancestry signal over every chromosome, so
    under strong structure dropping one group's share leaves ancestry in the
    residual (null lambda_GC 1.5-4.4 at Fst 0.15 without principal
    components, against 0.9-1.1 refitted). Each group's residual is then
    the projected phenotype less its score times the score's least-squares
    coefficient fitted over all samples and kept in [0, 1]
    (``offset_slope``). Without polygenic variance (all ``h2j``
    zero) every cross-fitted score and every hold-out prediction is zero.
    """
    n, G = st.lg.n, st.lg.n_groups

    def prior_row(p, F):
        lam = np.sqrt(2.0 * p / (1.0 - F)) if p > 0 else 0.0
        v = F / (1.0 - p) if p < 1 else 0.0
        return (p, lam, v)

    cv_folds = np.ones(n, dtype=np.int64)
    cv_folds[held] = 0  # fold 0 is held out; fold 1 is never held out
    eng = VBEngine(st.lg, folds=cv_folds, n_threads=n_threads,
                   gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir, _warn_on_partial=True,
                   rust=rust)
    crossfit = None
    if folds is not None and np.any(h2j > 0):
        # Both fits' Grams from one pass over the genotypes, within one budget
        crossfit = VBEngine(st.lg, folds=folds, n_threads=n_threads,
                            gram_cache_bytes=gram_cache_bytes, gram_cache_dir=gram_cache_dir, _warn_on_partial=True,
                            rust=rust)
        _prepare_crossfit_grams(eng, crossfit)
    Pn = len(grid)
    prior = np.array([prior_row(*g_) for g_ in grid], dtype=np.float64)
    tol = vb_tol if cv_tol is None else cv_tol
    cv_backend = None
    if (folds is not None and crossfit is None and Pn and tol > 0
            and isinstance(vb_max_iter, (int, np.integer)) and vb_max_iter > 0
            and np.all(h2j == 0.0)):
        # Every effect is fixed at zero by the prior. Reduce the prediction
        # errors in the same layout as with a fitted grid.
        mse = np.mean(np.repeat(ys[held, None], Pn, axis=1) ** 2, axis=0)
        cv_converged = True
        gram_cache = {"cv": {"budget_bytes": float(gram_cache_bytes), "required_bytes": 0,
                             "total_blocks": 0, "cached_blocks": 0, "retained_bytes": 0,
                             "ram_bytes": 0, "disk_bytes": 0, "cached_blocks_before_sweeps": 0, "sweep_gram_builds": 0}}
    else:
        cv = eng.fit(np.repeat(ys[:, None], Pn, axis=1), np.zeros(Pn, dtype=np.int64),
                     np.full(Pn, -1), PRIOR_ENET, prior, np.full(Pn, s2e), snp_scale=h2j,
                     max_iter=vb_max_iter, tol=tol, _compute_prediction=False)
        # Only the held-out fitted values are needed: decode just those samples.
        mse = np.mean((ys[held, None] - eng.predict(cv["beta"], rows=held)) ** 2, axis=0)
        cv_converged = cv["converged"]
        cv_backend = cv["sweep_backend"]
        gram_cache = {"cv": cv["gram_cache"]}
        del cv  # the (m, grid) effects and (n, grid) mask are not needed again
    best = int(np.argmin(mse))

    # (1e) LOCO elastic-net scores
    if folds is None:
        loco = eng.fit(np.repeat(ys[:, None], G, axis=1), np.full(G, -1), np.arange(G),
                       PRIOR_ENET, np.tile(prior_row(*grid[best]), (G, 1)), np.full(G, s2e),
                       snp_scale=h2j, max_iter=vb_max_iter, tol=vb_tol)
        resid, prediction, slope = loco["resid"], loco["prediction"], None
    elif crossfit is None:  # no polygenic variance, no scores
        eng, loco = None, {"iterations": 0, "converged": True}
        prediction, slope = np.zeros((n, G)), np.zeros(G)
        resid = np.repeat(ys[:, None], G, axis=1)
    else:
        eng, crossfit = crossfit, None  # the hold-out fit's Gram cache goes first
        k = int(folds.max()) + 1
        col_fold = np.repeat(np.arange(k), G) if refit else np.arange(k)
        col_group = np.tile(np.arange(G), k) if refit else np.full(k, -1)
        P = col_fold.size
        loco = eng.fit(np.repeat(ys[:, None], P, axis=1), col_fold, col_group,
                       PRIOR_ENET, np.tile(prior_row(*grid[best]), (P, 1)), np.full(P, s2e),
                       snp_scale=h2j, max_iter=vb_max_iter, tol=vb_tol,
                       _compute_prediction=False, _extend_grams=True)
        if refit:
            prediction = np.empty((n, G))
            for f in range(k):
                rows = np.flatnonzero(folds == f)
                cols = np.flatnonzero(col_fold == f)
                prediction[rows] = eng.predict(loco["beta"][:, cols], rows=rows)
        else:
            prediction = _out_of_fold_loco(st.lg, loco["beta"], folds)
        # Shrink an over-dispersed score, never inflate one: a slope above
        # one would undo the prior's shrinkage, and one below zero is noise.
        score = residualize_score(st.lg, ys, prediction)
        resid, slope = score["resid"], score["offset_slope"]
    # Only the LOCO residuals (and predictions) are used; the engine's Gram
    # cache and the (m, groups) effects go before the calibration solves.
    used_refit = bool(folds is not None and refit and np.any(h2j > 0))
    out = {"resid": resid, "best": best, "mse": mse, "cv_converged": cv_converged,
           "loco_iterations": loco["iterations"], "loco_converged": loco["converged"],
           "refit": used_refit, "gram_cache": gram_cache,
           "sweep_backend": loco.get("sweep_backend") or cv_backend}
    if "gram_cache" in loco:
        gram_cache["loco"] = loco["gram_cache"]
    if slope is not None:
        out["offset_slope"] = slope
    if keep_prediction:
        out["prediction"] = prediction
    del loco, eng
    return out


def _out_of_fold_loco(lg: LocoGenotypes, beta: np.ndarray, folds: np.ndarray) -> np.ndarray:
    """(1e) Out-of-fold LOCO scores (n, groups) from k genome-wide fits.

    ``beta`` (m, k) holds fold f's effects in column f. A sample in fold f
    gets, for group g, fold f's fitted value Z'beta_f without group g's
    variants: its total less the group's own share, with the covariate
    projection Q (c'beta) split the same way. One pass over the genotypes.
    """
    n, G, k = lg.n, lg.n_groups, beta.shape[1]
    q = lg.Q.shape[1]
    own = np.zeros((n, G))  # each sample's group shares of z'beta under its fold's fit
    coef = np.zeros((k, q, G))  # c'beta per fold and group
    pick = np.arange(n)
    buffer = np.empty(2 * 1024**2)  # 16 MiB of float64 tiles, reused
    for idx, g in lg.slices():
        bb = beta[idx]
        rows = max(1, (16 * 1024**2) // (8 * idx.size))
        for start, stop, z in lg.wide_tiles(idx, rows, buffer):
            part = z.T @ bb
            own[start:stop, g] += part[pick[: stop - start], folds[start:stop]]
        if q:
            coef[:, :, g] += (lg._projection[idx].T @ bb).T
    out = own.sum(axis=1, keepdims=True) - own
    if q:
        for f in range(k):
            rows = folds == f
            out[rows] -= lg.Q[rows] @ (coef[f].sum(axis=1, keepdims=True) - coef[f])
    return out


# lambda multiplies every HRATT statistic and effect under strong structure;
# simulated panels read 0.73-1.44 (16 November review), a duplicated panel 70.
_LAMBDA_PLAUSIBLE = (0.5, 2.0)


def _hratt_lambda(st: _Setup, ys: np.ndarray, U: np.ndarray, h2: float, residual_variance: float,
                  w: np.ndarray, basis, n_calibration: int, denominator: str, n_spectral, cg_tol,
                  rng) -> tuple:
    """(2) The calibration lambda under strong structure.

    Ridge-prior LOCO scores: their OLS statistic is the BOLT-LMM-inf
    retrospective statistic, lambda' its prospective calibration. Returns
    ``(lambda, kappa, extra)`` where kappa holds the per-variant spectral
    factors, or None for a constant denominator.
    """
    n, G = st.lg.n, st.lg.n_groups
    delta = residual_variance / h2
    # The ridge residuals and the calibration SNPs share one batched CG
    # run, preconditioned by the REML deflation basis when there is one.
    if basis is not None:
        pre = _preconditioner(st, basis)
    else:
        op = _KOp(st.lg, w)
        pre = SpectralPreconditioner(op.matmul, n, op.trace, k=min(64, n - 2))
    cand = _calibration_draw(st, n_calibration, rng)
    Wr, drawn, _ = _solve_with_calibration(st, delta, np.repeat(ys[:, None], G, axis=1),
                                           np.arange(G), cand, weights=w, tol=cg_tol, pre=pre)
    rsT = _retro_stats(st, Wr)
    cal = _calibrate_inf(st, h2, delta, rsT, n_calibration, rng, drawn, weights=w,
                         pre=pre, tol=cg_tol)
    lam_p = 1.0 / cal["c"]
    T = rsT["chi2"]
    extra = {}
    kappa = None
    if denominator == "spectral":
        sp = _spectral_denominator(st, h2, delta, cal, n_spectral, weights=w)
        with np.errstate(divide="ignore", invalid="ignore"):
            kappa = (cal["c"] * rsT["zz"] / st.n_eff * rsT["wnorm2"]) / sp["D"]
        T = T * kappa / cal["c"]  # = num_T^2 / D_spectral: calibrated
        U = U * kappa
        lam_p = 1.0
        cal = {**cal, "cv": sp["cv"], "ratios": sp["ratios"]}
        extra["spectral_k"] = sp["k"]
    lam, converged, n_sel = lam_p, False, 0
    for _ in range(20):
        S = (lam * U < 6) & (lam_p * T < 6) & np.isfinite(U) & np.isfinite(T)
        n_sel = int(np.count_nonzero(S))
        sum_u = float(np.sum(U[S]))
        if not sum_u > 0:
            # Nothing to match (no variant passes both screens, or every
            # passing U is zero): keep the ridge calibration itself.
            warnings.warn(
                "HRATT lambda: no variant with a positive statistic passes the calibration "
                f"screen (lambda U < 6 and lambda' T < 6); using lambda' = {lam_p:.3f}. Check "
                "for duplicated samples, and include ancestry principal components",
                RuntimeWarning, stacklevel=3)
            lam, n_sel = lam_p, 0
            break
        new = lam_p * float(np.sum(T[S])) / sum_u
        if abs(new - lam) < 1e-10:
            converged = True
            break
        lam = new
    if not converged and n_sel:
        warnings.warn(f"HRATT lambda: the fixed point did not settle in 20 steps (lambda {lam:.4f})",
                      RuntimeWarning, stacklevel=3)
    if not _LAMBDA_PLAUSIBLE[0] <= lam <= _LAMBDA_PLAUSIBLE[1]:
        warnings.warn(
            f"HRATT lambda = {lam:.3f} is outside [{_LAMBDA_PLAUSIBLE[0]}, {_LAMBDA_PLAUSIBLE[1]}] "
            "and multiplies every statistic and effect; the ridge calibration is unreliable "
            "here (e.g. duplicated samples or strong structure without principal components). "
            "Include ancestry principal components among the covariates", RuntimeWarning,
            stacklevel=3)
    extra.update({"lambda_prime": lam_p, "calibration_cv": cal["cv"],
                  "calibration_ratios": cal["ratios"], "lambda_converged": bool(converged),
                  "lambda_n_variants": n_sel})
    return lam, kappa, extra


def _hratt_binary_step2(st: _Setup, gt, prediction, sy, lam, spa_threshold, n_threads,
                        extra, crossfit: bool = False, two_sided: str = "distance",
                        rel=None, kappa_floor=None, cache: Optional[dict] = None) -> GwasResult:
    """Logistic score tests of a binary trait with LOCO polygenic scores
    (step 2 of binary HRATT).

    Per LOCO group the null logistic model is refitted with the group's
    score (sampling-weighted when there are weights): as a covariate with a
    coefficient fitted in [0, 1] when the scores are cross-fitted (``crossfit``), as
    a fixed offset otherwise. The score z_j'a_g of the residual a_g = w (y -
    mu_g) is tested against its variance when genotypes are drawn given the
    covariates, zvar_j |a_g|^2 rho_j, as in the weighted quantitative test;
    lambda multiplies the statistic, and above |z| = ``spa_threshold`` the
    genotype saddlepoint approximation (``two_sided`` tails) replaces the
    normal tail. Unlike the model-based variance sum mu (1 - mu) g~^2, this
    does not assume the fitted probabilities: an in-sample LOCO offset that
    absorbs part of a rare outcome shrinks score and variance together (a
    pilot with 50 cases in 5,000 gave lambda_GC 0.55 with the model-based
    variance, 1.04 with this one). Effects are one-step log odds ratios
    U / J per counted allele, with null-score uncertainty sqrt(V/lambda)/J.
    """
    from mixmogam._binary import LocoNulls, SparseTails, called_tests, score_pass
    from mixmogam._spa import _caller_level, _unavailable

    y = st.y_raw
    if cache is not None and "binary_fits" in cache:
        fits = cache["binary_fits"]
    else:
        try:
            fits = LocoNulls(y, st.X_raw, prediction, st.s, sy, st.w, crossfit)
        except ValueError as exc:
            if crossfit:
                raise
            raise ValueError(f"{exc}; with in-sample LOCO scores (loco_folds=1) the offset can nearly "
                             "separate rare cases; use loco_folds >= 2") from None
        if cache is not None:
            cache["binary_fits"] = fits
    sp = score_pass(st.lg, y, st.X_raw, fits, weights=st.w, s=st.s, Q=st.Q_raw, cache=cache)
    U, J, A = sp["U"], sp["J"], sp["A"]
    w = np.ones(y.size) if st.w is None else st.w
    V = sp["zvar"] * fits.norms[st.lg.groups] * sp["rho"]
    valid = (J > 0) & (V > 0) & (st.lg.zz > 0) & ~sp["masked"]
    lam_spa = lam
    lam_j = lam
    if rel is not None:
        # Spec A: kappa_g of a_g = w (y - mu_g) and c_X (zvar's covariate
        # bias, on the unscaled design) multiply V; the saddlepoint takes
        # lambda_g = 1 / (kappa_g c_X) as its per-group variance ratio.
        from mixmogam._relatedness import covariate_factor

        if cache is not None and "binary_kappa" in cache:
            kap, c_X, trq = cache["binary_kappa"]
        else:
            kap = _kappa_guard(np.array([rel.kappa(A(g)[:, None])[0]
                                         for g in range(len(fits.models))]), kappa_floor)
            c_X, trq = covariate_factor(rel, st.Q_raw, st.n_eff)
            if cache is not None:
                cache["binary_kappa"] = (kap, c_X, trq)
        extra["relatedness"].update({"kappa": kap.copy(), "c_X": c_X, "trace_QPhiQ": trq})
        lam_spa = 1.0 / (kap * c_X)
        lam_j = lam_spa[st.lg.groups]
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2_normal = np.where(valid, lam_j * U * U / V, np.nan)
    status = np.zeros(U.size, dtype=np.int8)
    sparse = SparseTails(st, fits, lam, rel, extra, spa_threshold, two_sided)
    exact = sparse.select(st.lg.mean, y, valid, lambda rows: st.lg.gt.G[:, rows].T)
    p, chi2, n_spa, _ = _genotype_tails(st, A, U, V, chi2_normal, lam_spa, spa_threshold,
                                         n_threads, two_sided, status=status, exact=exact)
    with np.errstate(divide="ignore", invalid="ignore"):
        beta_z = np.where(valid, U / J, np.nan)
        # Uncertainty of the null-score linearization, independent of the
        # choice of tail approximation. This is not a fitted logistic MLE.
        se_z = np.where(valid, np.sqrt(V / lam_j) / J, np.nan)
    failed = False
    if sp["masked"].any():
        count, failed = called_tests(st, fits, sp["masked"], crossfit, lam, rel, kappa_floor,
                                     spa_threshold, two_sided, n_threads, status, beta_z, se_z, p, chi2, sparse)
        n_spa += count
        if failed:
            warnings.warn("Binary null fit unavailable on a called subset. Its tests are NaN.",
                          RuntimeWarning, stacklevel=_caller_level())
    unavailable = _unavailable(status)
    if sparse.n_approx:
        warnings.warn("Binary HRATT has sparse variants without exact conditional tests. "
                      "Their approximate p-values can overreject. Check minor allele counts "
                      "in cases and controls and validate hits under the sampling design.",
                      RuntimeWarning, stacklevel=_caller_level())
    extra.update({"n_exact": sparse.n_exact, "n_sparse_approx": sparse.n_approx,
                  "n_cases": int(y.sum()),
                  "n_controls": int(y.size - y.sum()),
                  "prevalence": float(np.sum(w * y) / np.sum(w)),
                  "null_converged": bool(not failed and all(f["converged"] for f in fits.models)),
                  "mu0_clipped": st.mu0_clipped, "offset_sd": fits.offset_sd,
                  "spa_threshold": float(spa_threshold), "spa_two_sided": two_sided,
                  "n_spa": n_spa, "spa_unavailable": unavailable,
                  "effect_method": "one-step-logistic"})
    if crossfit:
        extra.update({"offset_slope": np.array([f["slope"] for f in fits.models]),
                      "offsets_dropped": int(sum(f["dropped"] for f in fits.models))})
    return _result(st, gt, chi2, beta_z, se_z, extra, p=p)
