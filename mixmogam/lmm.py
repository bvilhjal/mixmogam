"""Linear mixed-model engine for GWAS.

Variance components are fitted with the EMMA algorithm (Kang et al., Genetics,
2008): an exact grid search over the log ratio of residual to genetic variance
followed by bracketed root refinement, in REML or ML flavor. Association
scans use the EMMAX formulation (Kang et al., Nat Genet, 2010) evaluated in
batched BLAS-3 blocks: each SNP block costs one GEMM (whitening in eigen
coordinates; two with a truncated spectrum) and a rank-q residualization,
never a per-SNP least-squares solve.

This module is the exact (eigendecomposition) engine. With a truncated
spectrum (``n_eig < n``) the V^{-1/2} transform uses a randomized top-k
eigenbasis with the dropped tail treated as a flat bulk at its mean
eigenvalue. That is an approximation of this package's own design (not
BOLT-LMM's, which never truncates the spectrum), and it is measurably
anti-conservative at default width: lambda_GC 1.30 at n = 10,000 with
k = 1024 (sim study 20261003T001500Z, re-read with the corrected
lambda_GC). Large-n association should go through
:func:`mixmogam.association.gwas` (BOLT-LMM / HRATT two-step statistics with
LOCO); a truncated scan warns.
"""

from __future__ import annotations

import inspect
import warnings
from dataclasses import dataclass, field, replace
from typing import Callable, Optional, Sequence, Union

import numpy as np
from scipy import linalg, optimize, stats

from mixmogam._slq import (lanczos_quadrature_batch, rademacher_probes,
                           randomized_eigh_op, trace_estimator)

__all__ = ["LMM", "LMFit"]

_EXACT_N_MAX = 8000  # n above which the exact O(n^3) eigh is skipped
# width of the truncated basis; calibration of truncated scans depends on
# k / n (lambda_GC 1.02 at k/n = 0.26, 1.30 at k/n = 0.10), so truncated
# scans are an approximation, not a default path
_DEFAULT_TOP_K = 1024
# fewest Lanczos steps an adaptive REML run stops at (``slq_tol``)
_SLQ_MIN_STEPS = 8


@dataclass(frozen=True)
class LMFit:
    """Null-model fit; bound operations require it to remain the current fit."""

    method: str
    delta: float  # ve / vg ratio
    vg: float
    ve: float
    ll: float
    pseudo_heritability: float
    beta: np.ndarray  # covariate effects (GLS estimates)
    rss: float  # sum of squared residuals, y - X @ beta
    n_grid: int
    newton_used: bool
    tail_mass: float = 0.0  # trace(K) - sum(top-k eigenvalues)
    solver: str = "exact"
    model: Optional["LMM"] = field(default=None, repr=False, compare=False)

    def _current_model(self):
        if self.model is None:
            raise ValueError("LMFit was constructed without a model reference")
        if self.model._fit is None or self.beta is not self.model._fit.beta:
            raise ValueError("this LMFit was superseded by a refit; use the current fit")
        return self.model

    def scan(self, snps, **kwargs) -> dict:
        """:meth:`LMM.scan` against this null fit (which must be current)."""
        return self._current_model().scan(snps, **kwargs)

    def blup(self) -> np.ndarray:
        """:meth:`LMM.blup` at this fit (which must be current)."""
        return self._current_model().blup()

    def predict(self, X=None) -> np.ndarray:
        """:meth:`LMM.predict` at this fit (which must be current)."""
        return self._current_model().predict(X)


@dataclass(frozen=True)
class _VarianceFit:
    """Variance optimization only; deliberately not a scannable null fit."""

    method: str
    delta: float
    vg: float
    ve: float
    ll: float
    pseudo_heritability: float
    n_grid: int
    newton_used: bool
    solver: str
    # OLS needs this quadratic to estimate ve already. Retain it so the
    # public fit neither repeats projection nor reconstructs a rounded RSS.
    ols_rss: Optional[float] = field(default=None, repr=False)


def _as_1d_float(a: Sequence[float], name: str, dtype=np.float64) -> np.ndarray:
    out = np.asarray(a, dtype=dtype)
    if out.ndim == 2 and out.shape[1] == 1:
        out = out[:, 0]
    if out.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional or a single column, one row per sample")
    if out.size == 0:
        raise ValueError(f"{name} must be non-empty")
    return out


def _design_matrix(
    X: Optional[np.ndarray], n: int, add_intercept: bool
) -> np.ndarray:
    cols = []
    if add_intercept:
        cols.append(np.ones((n, 1)))
    if X is not None:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[:, None]
        if X.ndim != 2 or not np.isfinite(X).all():
            raise ValueError("covariates must be a finite one- or two-dimensional array")
        if X.shape[0] != n:
            raise ValueError(
                f"covariates have {X.shape[0]} rows, y has {n} observations"
            )
        cols.append(X)
    if not cols:
        raise ValueError("empty design matrix; keep the intercept or pass X")
    design = np.hstack(cols)
    if design.shape[1] >= n:
        raise ValueError("the design must leave positive residual degrees of freedom")
    norms = np.linalg.norm(design, axis=0)
    if np.any(norms == 0) or np.linalg.matrix_rank(design / norms) < design.shape[1]:
        raise ValueError("covariates must have full column rank (an intercept is added by default)")
    return design


def _separated_extremes(values: np.ndarray, vectors: np.ndarray,
                        ratio: float = 4.0) -> tuple[np.ndarray, np.ndarray]:
    """Keep the leading Ritz pairs that stand out from the bulk.

    A pair is kept while its eigenvalue is at least ``ratio`` times the
    bulk reference (the median of the candidate values). Spectra without
    outliers keep nothing -- the tight bulk is exactly the regime Gauss
    quadrature resolves well.
    """
    if values.size == 0:
        return values, vectors
    bulk = float(np.median(values))
    # A zero bulk is common for low-rank kinships. Zero (or roundoff-sized)
    # modes are not separated extremes and may lie in the covariate space.
    cutoff = max(ratio * bulk, 32 * np.finfo(float).eps * float(np.max(values)))
    keep = int(np.sum((values > 0.0) & (values >= cutoff)))
    return values[:keep], vectors[:, :keep]


def _rule_nodes(rules) -> tuple[np.ndarray, np.ndarray]:
    """(rules, nodes)-shaped clipped nodes and their masses norm2 * w,
    zero-padded to the longest rule."""
    width = max(r.theta.size for r in rules)
    theta = np.zeros((len(rules), width))
    mass = np.zeros((len(rules), width))
    for c, r in enumerate(rules):
        theta[c, : r.theta.size] = np.maximum(r.theta, 0.0)
        mass[c, : r.theta.size] = r.norm2 * r.weights
    return theta, mass


def _spectral_traces(theta, mass, deltas, rank, top):
    """Log determinant and inverse trace with the unit bulk known exactly.

    The probes cover a residual subspace of dimension ``rank``; ``top``
    contains the separately deflated eigenvalues. Centering f at 1 removes
    the random probe-norm multiplier from the known identity contribution.
    """
    x = np.asarray(deltas, dtype=np.float64).reshape(-1, 1)
    base = 1.0 + x
    v = theta.reshape(1, -1) + x
    weights = mass.ravel()
    logdet = rank * np.log1p(x[:, 0]) + (np.log(v) - np.log(base)) @ weights
    tr_inv = rank / base[:, 0] + ((1.0 - theta.ravel()) / v / base) @ weights
    logdet += np.log(top + x).sum(axis=1)
    tr_inv += (1.0 / (top + x)).sum(axis=1)
    return logdet, tr_inv


def _reml_grid(theta, mass, deltas, p, y_top_coef, lam_d) -> tuple[np.ndarray, np.ndarray]:
    """REML ll and dll of :meth:`LMM._slq_pack` at every delta at once.

    ``theta``/``mass`` from :func:`_rule_nodes` (row 0 the phenotype rule,
    then the trace probes). Equal to the scalar evaluators up to rounding;
    used only to decide when a Lanczos run has converged.
    """
    x = deltas[:, None]
    inv_y = 1.0 / (theta[0] + x)
    top = y_top_coef**2 / (lam_d + x)
    s1 = inv_y @ mass[0] + top.sum(axis=1)
    s3 = inv_y**2 @ mass[0] + (top / (lam_d + x)).sum(axis=1)
    logdet, tr_inv = _spectral_traces(theta[1:], mass[1:] / (theta.shape[0] - 1),
                                     deltas, p - lam_d.size, lam_d)
    ll = 0.5 * (p * (np.log(p / (2.0 * np.pi)) - 1.0 - np.log(s1)) - logdet)
    return ll, 0.5 * (p * s3 / s1 - tr_inv)


_REML_NGRID, _REML_LO, _REML_HI, _REML_TOL = 100, -10.0, 10.0, 1e-6
_SLQ_PROBES, _SLQ_STEPS, _SLQ_DEFLATE = 48, 24, 128


class LMM:
    """Linear mixed model y = X beta + u + e, u ~ N(0, vg K), e ~ N(0, ve I).

    Parameters
    ----------
    y : (n,) array
        Phenotype. Must be complete; drop or impute missing values first.
    X : (n, q) array or None
        Covariates (an intercept is added by default).
    K : (n, n) array, operator or None
        Kinship / relationship matrix. ``None`` gives an ordinary linear
        model, which shares the same scanning machinery. An operator (e.g.
        :class:`~mixmogam.kinship.GenotypeKinship`) has ``.n`` and
        ``.matmul(X)``. One that declares a NumPy ``.dtype`` narrower than
        float64 and whose ``matmul`` has a ``dtype`` parameter must return
        the float64 product for ``dtype=np.float64``: the conjugate-gradient
        solves then check their residuals with it. Otherwise they trust the
        recurrence residual.
    add_intercept : bool
        Whether to prepend an intercept column to ``X``.
    n_eig : "auto" or int
        Number of leading eigenpairs of K to compute. ``"auto"`` uses the
        full spectrum while ``n <= 8000`` and a randomized top-1024 basis
        (with a flat-bulk tail correction) above that; truncated scans are
        approximate (see the module docstring). An int ``>= n`` forces
        the exact full spectrum.
    random_state :
        Seed for the randomized eigensolver.
    """

    def __init__(
        self,
        y,
        X=None,
        K=None,
        add_intercept: bool = True,
        n_eig: Union[str, int] = "auto",
        random_state: Union[int, np.random.Generator, None] = 0,
        _validated_design: bool = False,
    ):
        self.y = _as_1d_float(y, "y")
        self.n = self.y.size
        if not np.isfinite(self.y).all():
            raise ValueError("y contains NaN or infinite values")
        self.X = (_design_matrix(X, self.n, add_intercept) if not _validated_design
                  else np.asarray(X, dtype=np.float64))
        self.q = self.X.shape[1]
        self.K = None
        self._kop = None  # duck-typed operator with .matmul(X) and .n
        self._eig: Optional[dict] = None
        self._eig_R: Optional[tuple[np.ndarray, np.ndarray]] = None
        self._resid_projector: Optional[np.ndarray] = None
        self._design_r: Optional[np.ndarray] = None
        if K is not None:
            if hasattr(K, "matmul") and getattr(K, "n", None) is not None:
                if K.n != self.n:
                    raise ValueError(
                        f"operator K has n={K.n}, y has {self.n} observations"
                    )
                self._kop = K  # streaming kinship; never materialized
            else:
                K = np.asarray(K, dtype=np.float64)
                if K.shape != (self.n, self.n):
                    raise ValueError(
                        f"K has shape {K.shape}, expected {(self.n, self.n)}"
                    )
                if not np.isfinite(K).all():
                    raise ValueError("K must be finite")
                # Validate and average in bounded row blocks. np.allclose on
                # the full transpose and 0.5 * (K + K.T) otherwise create
                # several n-by-n temporaries before fitting even starts.
                block = max(1, min(128, self.n))
                for start in range(0, self.n, block):
                    stop = min(start + block, self.n)
                    if not np.allclose(K[start:stop], K[:, start:stop].T,
                                       rtol=1e-7, atol=1e-10):
                        raise ValueError("K must be symmetric")
                self.K = np.empty_like(K)
                for start in range(0, self.n, block):
                    stop = min(start + block, self.n)
                    self.K[start:stop] = 0.5 * (K[start:stop] + K[:, start:stop].T)
        if n_eig == "auto":
            dense_ok = self.K is not None and self.n <= _EXACT_N_MAX
            n_eig = self.n if dense_ok else min(_DEFAULT_TOP_K, self.n - 1)
        self.n_eig = int(n_eig)
        self.random_state = random_state
        self._fit: Optional[LMFit] = None  # see fit_result
        self._fit_options: Optional[dict] = None  # fit()'s keyword arguments
        self._basis_cache: dict = {}  # dtype -> cast eigenbasis

    def _with_design(self, y, X) -> "LMM":
        """Model of ``y`` on the design ``X`` that shares this model's
        validated kinship, spectrum and cast bases instead of checking and
        copying K again. Nothing may modify the shared K in place."""
        lmm = LMM(y, X=X, add_intercept=False, n_eig=self.n_eig, random_state=self.random_state)
        lmm.K, lmm._kop = self.K, self._kop
        if self._eig is not None:  # a model computing its own spectrum casts its own bases
            lmm._eig, lmm._basis_cache = self._eig, self._basis_cache
        return lmm

    @property
    def fit_result(self) -> Optional[LMFit]:
        """The cached null fit of :meth:`fit`, bound to this model."""
        return None if self._fit is None else replace(self._fit, model=self)

    @fit_result.setter
    def fit_result(self, fit: Optional[LMFit]) -> None:
        """Replace the cached null fit, or clear it with ``None``."""
        # stored without its model back-reference: an LMM <-> LMFit cycle
        # kept K and its eigendecomposition alive until the cyclic GC ran,
        # e.g. 25 stranded LOCO models (~8 GB at n = 4,000) per exact gwas()
        self._fit = None if fit is None else replace(fit, model=None)
        self._fit_options = None  # fit() records its own after assigning

    # Eigenspaces

    @property
    def resid_projector(self) -> np.ndarray:
        """Q (n, q): orthonormal basis of the covariate space."""
        if self._resid_projector is None:
            self._resid_projector, self._design_r = linalg.qr(self.X, mode="economic")
        return self._resid_projector

    def _covariate_beta(self, coefficients):
        """Map coefficients of Q back to the user's X = Q R coordinates."""
        return linalg.solve_triangular(self._design_r, coefficients, check_finite=False)

    def _residualized_y(self, y=None) -> np.ndarray:
        y = self.y if y is None else y
        Q = self.resid_projector
        residual = y - Q @ (Q.T @ y)
        # Reject projection roundoff as evidence of residual variation.
        if linalg.norm(residual) <= 10 * np.finfo(float).eps * linalg.norm(y):
            raise ValueError("phenotype has no residual variation after covariate adjustment")
        return residual

    def _kdot(self, X: np.ndarray) -> np.ndarray:
        """K @ X through the dense matrix or the streaming operator."""
        return self.K @ X if self.K is not None else self._kop.matmul(X)

    def _exact_apply(self, delta: float):
        """``apply_exact`` of the CG solves: (K + delta I) P with the
        operator's product in float64, when it declares a NumPy float dtype
        narrower than float64 and its ``matmul`` takes ``dtype`` by keyword;
        otherwise None."""
        kop = self._kop
        try:
            dtype = np.dtype(kop.dtype)
            param = inspect.signature(kop.matmul).parameters.get("dtype")
        except (AttributeError, TypeError, ValueError):  # no or foreign dtype, opaque matmul
            return None
        if not (dtype.kind == "f" and dtype.itemsize < 8 and param is not None
                and param.kind in (param.POSITIONAL_OR_KEYWORD, param.KEYWORD_ONLY)):
            return None
        return lambda P, cols: kop.matmul(P, dtype=np.float64) + delta * P

    def _cg_failure(self, solve: str, info: dict) -> RuntimeError:
        from mixmogam._cg import ConvergenceError

        hint = ("" if not info["rechecked"] else f"; its float64 residual stayed above the tolerance, "
                f"so a {np.dtype(self._kop.dtype).name} kinship operator's matmul(X, dtype=np.float64) "
                "must return the product in float64")
        return ConvergenceError(f"{solve} conjugate-gradient solve did not converge{hint}")

    def eigen(self) -> dict:
        """Spectrum of K as ``{values, vectors, tail_mass, full}`` (cached).

        ``values`` are sorted descending; ``full`` marks the exact full
        spectrum. When truncated, ``vectors`` spans the top-k subspace and
        ``tail_mass`` records the spectral mass outside it.
        """
        if self._eig is None:
            if self.K is None and self._kop is None:
                self._eig = {
                    "values": np.ones(self.n),
                    "vectors": np.eye(self.n),
                    "tail_mass": 0.0,
                    "full": True,
                }
            elif self.n_eig >= self.n:
                if self.K is None:
                    raise RuntimeError(
                        "the exact full spectrum needs a dense K; use a "
                        "GenotypeKinship operator with the default top-k "
                        "spectrum instead"
                    )
                values, vectors = _dense_eigh(self.K)
                if values[0] < -1e-7 * max(float(np.max(np.abs(values))), 1.0):
                    raise ValueError("K must be positive semidefinite")
                values = np.maximum(values, 0.0)
                self._eig = {
                    "values": values[::-1].copy(),
                    "vectors": _reverse_columns(vectors),
                    "tail_mass": 0.0,
                    "full": True,
                }
            else:
                # one matvec-based randomized solver for dense and
                # streaming kinships alike, so truncated bases (and the
                # scans built on them) are implementation-independent.
                # Fixed-width truncation (not variance-adaptive): GRM
                # spectra from many independent markers carry a
                # Marchenko-Pastur bulk that does not decay, so a
                # captured-mass criterion would grow toward full rank;
                # the cap with the reported tail-mass audit is the right
                # contract.
                values, vectors = randomized_eigh_op(
                    self._kdot, self.n, self.n_eig,
                    random_state=self.random_state,
                )
                if self._kop is not None:
                    try:  # operators may expose a streaming diagonal
                        trace = float(np.asarray(self._kop.diagonal()).sum())
                    except AttributeError:
                        trace = float("nan")
                else:
                    trace = float(np.trace(self.K))
                tail = (
                    float("nan")
                    if not np.isfinite(trace)
                    else trace - float(values.sum())
                )
                lam_bar = tail / max(self.n - values.size, 1)
                self._eig = {
                    "values": values,
                    "vectors": vectors,
                    "tail_mass": tail,
                    "lam_bar": lam_bar,
                    "full": False,
                }
        return self._eig

    def eig_R(self) -> tuple[np.ndarray, np.ndarray]:
        """REML eigenspace of S K S with S = I - X (X'X)^-1 X'.

        Returns (values, vectors) with vectors of shape (n, n - q): the
        eigenpairs of K in an orthonormal basis of the complement of X, the
        nonzero part of S (K + I) S minus 1 (Kang et al. 2008, eq. A7).
        Without K the values are 1, as in :meth:`eigen`. Exact full spectrum
        only; large-n models should use the SLQ solver.
        """
        if self._eig_R is None:
            if self._kop is not None:
                raise RuntimeError(
                    "exact REML eigenspace requires a dense K; streaming "
                    "kinship operators use the 'slq' solver"
                )
            # A basis of the complement itself, not the shifted S K S + I:
            # there the covariates' eigenvalue 1 ties with every null mode
            # of S K S and eigh may return any mix of the two.
            C = linalg.qr(self.resid_projector, mode="full")[0][:, self.q :]
            if self.K is None:
                values, vectors = np.ones(self.n - self.q), C
            else:
                M = C.T @ self.K @ C
                try:
                    values, W = linalg.eigh(
                        M, overwrite_a=True, check_finite=False, driver="evr"
                    )
                except np.linalg.LinAlgError:
                    values, W = linalg.eigh(
                        M, overwrite_a=True, check_finite=False, driver="evd"
                    )
                vectors = C @ W
            self._eig_R = (values, vectors)
        return self._eig_R

    # V^{-1/2} application (exact or truncated with identity tail)

    def _apply_inv_sqrt(
        self, A: np.ndarray, delta: float, dtype=np.float64, sample_space: bool = False
    ) -> np.ndarray:
        """Whiten A by some W with W'W = (K + delta I)^{-1}.

        Full spectrum: W = diag((lam + delta)^-1/2) U', in eigen
        coordinates: one GEMM. GLS fits and EMMAX statistics do not depend
        on the choice of W as long as covariates, phenotype and SNPs share
        it, so the symmetric root U W, which takes a second GEMM, is used
        only with ``sample_space=True`` (e.g. to permute sample entries).
        Truncated spectrum (always sample space): delta^-1/2 A + U_k
        (diag((lam_k + delta)^-1/2 - delta^-1/2)) U_k' A, with delta replaced
        by delta + lam_bar (the mean dropped eigenvalue) in the bulk term:
        exact when the dropped eigenvalues are all equal.
        """
        key = np.dtype(dtype)
        if self.K is None and self._kop is None:
            return np.array(A, dtype=key, copy=True)
        eig = self.eigen()
        # the eigenbasis is cast once per dtype and cached, so float32
        # scans run genuine float32 GEMMs end-to-end (scales stay in
        # float64 until the final cast, preserving accuracy)
        U = self._basis_cache.get(key)
        if U is None:
            U = eig["vectors"].astype(key, copy=False)
            self._basis_cache[key] = U
        lam = np.maximum(eig["values"], 0.0)
        A = np.asarray(A, dtype=key)
        if eig["full"]:
            s = ((lam + delta) ** -0.5).astype(key)
            out = s[:, None] * (U.T @ A) if A.ndim == 2 else s * (U.T @ A)
            return U @ out if sample_space else out
        # mean-bulk tail: the dropped spectrum (a Marchenko-Pastur bulk
        # near its mean) is scaled at its average eigenvalue rather than
        # at zero -- exact for a flat tail, and first-order correct for
        # the tight bulk GRM spectra actually produce
        lam_bar = eig.get("lam_bar", 0.0)
        base_scale = np.float64(delta + lam_bar) ** -0.5
        corr = ((lam + delta) ** -0.5 - base_scale).astype(key)
        proj = U.T @ A
        upd = corr[:, None] * proj if proj.ndim == 2 else corr * proj
        return A * key.type(base_scale) + U @ upd

    # Likelihood machinery (EMMA exact + stochastic Lanczos quadrature)

    def _reml_op(self):
        """matvec of S K S with S = I - Q Q', Q the covariate basis."""
        Q = self.resid_projector
        kdot = self._kdot

        def mv(x):
            x = x - Q @ (Q.T @ x)
            Kx = kdot(x)
            return Kx - Q @ (Q.T @ Kx)

        return mv

    def _exact_pack(self, method: str):
        """Exact ll/dll/s1 evaluators from ONE eigendecomposition, each of
        one delta or of a vector of them.

        REML is evaluated through the matrix determinant lemma:
        after X = Q R cancels R from the determinant correction, the GLS
        quadratic and log|Q'V^-1 Q| need only U'Q (n x q) and U'y once the
        spectrum of K is known, so the second O(n^3)
        eigendecomposition of K in the complement of X (the v1/EMMA
        construction, kept as :meth:`eig_R` for reference tests) is
        unnecessary.
        """
        if self._kop is not None:
            raise RuntimeError(
                "the exact solver needs a dense K; streaming kinship "
                "operators use the 'slq' solver"
            )
        eig = self.eigen()
        if eig["full"]:
            lam = eig["values"]  # descending, paired with U's columns
            U = eig["vectors"]
        else:  # exact fit even when the scan truncates the spectrum
            vals, vecs = _dense_eigh(self.K)
            lam = vals[::-1].copy()
            U = _reverse_columns(vecs)
        # X = Q R: the two REML log determinants involving R cancel.
        # Work in Q coordinates to avoid squaring the condition number of X.
        W = U.T @ self.resid_projector
        # Remove an arbitrary fixed-effect component before spectral
        # projection. The likelihood is unchanged, but a large intercept
        # can no longer destroy RSS through subtraction of large squares.
        y0 = self._residualized_y()
        w = U.T @ y0
        Ww = W * w[:, None]
        # The evaluators must not close over self: brentq's wrapper keeps
        # them in a reference cycle, which would strand K and its spectrum.
        q = self.q
        df = self.n if method == "ml" else self.n - q

        def gram(D):
            """W' diag(D) W for every row of D, one product per column of W."""
            A = np.empty((*D.shape[:-1], q, q))
            for j in range(q):
                A[..., j, j:] = A[..., j:, j] = D @ (W[:, j:] * W[:, j:j + 1])
            return A

        def pieces(d):
            D = 1.0 / (lam + np.asarray(d)[..., None])
            A = gram(D)
            beta = np.linalg.solve(A, (D @ Ww)[..., None])[..., 0]
            e = w - beta @ W.T
            return D, A, e, np.sum(D * e * e, axis=-1)

        def s1_at(d):
            return pieces(d)[-1]

        def ll_at(d):
            D, A, _, rss = pieces(d)
            logdet = -np.log(D).sum(axis=-1)
            if method == "reml":
                L = np.linalg.cholesky(A)
                logdet += 2 * np.log(np.diagonal(L, axis1=-2, axis2=-1)).sum(axis=-1)
            return 0.5 * (df * (np.log(df / (2 * np.pi)) - 1 - np.log(rss)) - logdet)

        def dll_at(d):
            D, A, e, rss = pieces(d)
            trace = D.sum(axis=-1)
            if method == "reml":
                trace -= np.trace(np.linalg.solve(A, gram(D * D)), axis1=-2, axis2=-1)
            # Envelope theorem: the derivative of the profiled RSS is
            # -e' V^{-2} e. No subtraction of nearly equal quadratics.
            return 0.5 * (df * np.sum((D * e) ** 2, axis=-1) / rss - trace)

        return ll_at, dll_at, s1_at

    def _slq_pack(self, method: str, probes: int, steps: int, deflate: int,
                  basis: Optional[tuple[np.ndarray, np.ndarray]] = None,
                  stop_tol: float = 0.0, deltas: Optional[np.ndarray] = None,
                  tol: float = 1e-6):
        """Lanczos-quadrature ll/dll/s1 evaluators (no eigendecomposition).

        Extreme eigenvalues are deflated with a randomized top-d pass and
        handled analytically; Gauss quadrature then only resolves the tight
        bulk of the spectrum, where it converges quickly. ``basis`` supplies
        those top eigenpairs (descending) of the REML operator S K S, e.g.
        from a covariate-projected genotype operator, for which K = S K S
        and the same basis also serves a CG preconditioner.

        With ``stop_tol > 0`` a REML run stops before ``steps`` once the h2
        that the fit on grid ``deltas`` (refinement ``tol``) would return
        from the rules so far has converged (:meth:`_fit_variance_components`).
        """
        op, lam, vectors, Z, rng = self._slq_common(probes, deflate, basis)
        y_rest, coef, stop = self._slq_target(self.y, lam, vectors, method, stop_tol, deltas, tol)
        rules = lanczos_quadrature_batch(op, np.column_stack([y_rest, Z]), steps, stop)
        return self._slq_evaluators(method, rules, lam, coef, probes, steps, deflate, rng)

    def _slq_common(self, probes, deflate, basis):
        """The deflated operator and trace starts depend only on the cohort."""
        rng = np.random.default_rng(self.random_state)
        op = self._reml_op()
        Q = self.resid_projector

        has_kinship = self.K is not None or self._kop is not None
        lam_d = np.empty(0)
        U_d = np.empty((self.n, 0))
        if deflate > 0 and has_kinship:
            if basis is not None:
                lam_d, U_d = basis[0][:deflate], basis[1][:, :deflate]
            else:
                lam_d, U_d = randomized_eigh_op(
                    op, self.n, min(deflate, self.n - 1), random_state=self.random_state
                )
            # deflate only well-separated extremes: the analytic
            # top-eigenvalue accounting is exact only for an invariant
            # subspace, and subspace iteration cannot converge the
            # near-degenerate bulk boundary. Directions inside the tight
            # bulk are left to the quadrature, which handles them well.
            lam_d, U_d = _separated_extremes(lam_d, U_d)

        def op_defl(x):
            c = U_d.T @ x
            return op(x) - U_d @ (lam_d[:, None] * c if c.ndim == 2 else lam_d * c)

        def project_bulk(x):
            x = x - Q @ (Q.T @ x)
            return x - U_d @ (U_d.T @ x)

        Z = rademacher_probes(self.n, probes, rng, pre=project_bulk)
        return op_defl, lam_d, U_d, Z, rng

    def _slq_target(self, y, lam_d, U_d, method, stop_tol, deltas, tol):
        y_proj = self._residualized_y(y)
        y_top_coef = U_d.T @ y_proj
        y_rest = y_proj - U_d @ y_top_coef
        p = self.n - self.q
        stop = None
        if method == "reml" and stop_tol > 0:
            # After pass j the j-step rules give the h2 a j-step run would
            # fit (to rounding). Stop once it moved less than stop_tol twice
            # running, and only while each of the last three fits found a
            # bracketed root: with more samples than variants the early rules
            # can sit on the grid end (h2 0.99995) for many passes before
            # moving to the interior (0.5), and their changes there are
            # exactly zero.
            # ML is not stopped: its trace rules come from a separate run.
            checks = []

            def stop(j, rules_at):
                if j < _SLQ_MIN_STEPS - 2:  # the first stop needs three fits
                    return False
                theta, mass = _rule_nodes(rules_at())

                def grid(x):
                    return _reml_grid(theta, mass, np.asarray(x, dtype=np.float64).reshape(-1),
                                      p, y_top_coef, lam_d)

                lls, dlls = grid(deltas)
                delta, _, bracketed = self._refine_delta(
                    deltas, lls, dlls, lambda x: float(grid(x)[0][0]),
                    lambda x: float(grid(x)[1][0]), tol)
                checks.append((1.0 / (1.0 + delta), bracketed))
                if len(checks) < 3:
                    return False
                (h0, b0), (h1, b1), (h2, b2) = checks[-3:]
                return b0 and b1 and b2 and abs(h2 - h1) < stop_tol and abs(h1 - h0) < stop_tol

        return y_rest, y_top_coef, stop

    def _reml_many(self, Y, basis, stop_tol, batch_size):
        """One probe set for all traits. Freeze each trait's rules at its own stop."""
        if not np.isfinite(stop_tol) or stop_tol < 0:
            raise ValueError("slq_tol must be a nonnegative number")
        grid = np.exp(np.linspace(_REML_LO, _REML_HI, _REML_NGRID + 1))
        op, lam, vectors, Z, rng = self._slq_common(_SLQ_PROBES, _SLQ_DEFLATE, basis)

        def run_batch(block):
            targets = [self._slq_target(y, lam, vectors, "reml", stop_tol, grid, _REML_TOL)
                       for y in block.T]
            width = len(targets)
            saved = [None] * width

            def stop(j, rules_at):
                if j < _SLQ_MIN_STEPS - 2:
                    return False
                all_rules = rules_at()
                traces = all_rules[width:]
                for k, (_, _, check) in enumerate(targets):
                    if saved[k] is None:
                        rules = [all_rules[k], *traces]
                        if check(j, lambda: rules):
                            saved[k] = rules
                return all(r is not None for r in saved)

            starts = np.column_stack([*(t[0] for t in targets), Z])
            final = lanczos_quadrature_batch(op, starts, _SLQ_STEPS, stop if stop_tol else None)
            for k, (_, coef, _) in enumerate(targets):
                rules = saved[k] if saved[k] is not None else [final[k], *final[width:]]
                pack = self._slq_evaluators("reml", rules, lam, coef, _SLQ_PROBES, _SLQ_STEPS,
                                            _SLQ_DEFLATE, rng)
                yield self._optimize_variances("reml", "slq", grid, _REML_TOL, *pack)

        for i in range(0, Y.shape[1], batch_size):
            yield from run_batch(Y[:, i:i + batch_size])

    def _slq_evaluators(self, method, rules, lam_d, y_top_coef, probes, steps, deflate, rng):
        y_rule, tr_rules = rules[0], rules[1:]
        d, p = lam_d.size, self.n - self.q
        def s1_at(delta):
            top = float(np.sum(y_top_coef**2 / (lam_d + delta))) if d else 0.0
            return top + y_rule.apply(lambda t: 1.0 / (np.maximum(t, 0.0) + delta))

        def s3_at(delta):
            top = (
                float(np.sum(y_top_coef**2 / (lam_d + delta) ** 2)) if d else 0.0
            )
            return top + y_rule.apply(lambda t: 1.0 / (np.maximum(t, 0.0) + delta) ** 2)

        theta_r, mass_r = _rule_nodes(tr_rules)

        def traces_r(delta):
            return _spectral_traces(theta_r, mass_r / len(tr_rules), delta, p - d, lam_d)

        def evaluators(df, traces):
            def ll_at(delta):
                return float(0.5 * (df * (np.log(df / (2.0 * np.pi)) - 1.0 - np.log(s1_at(delta)))
                                    - traces(delta)[0][0]))

            def dll_at(delta):
                return float(0.5 * (df * s3_at(delta) / s1_at(delta) - traces(delta)[1][0]))

            return ll_at, dll_at, s1_at

        if method == "ml":
            lam_k = np.empty(0)
            U_k = None
            if deflate > 0 and (self.K is not None or self._kop is not None):
                lam_k, U_k = randomized_eigh_op(
                    self._kdot,
                    self.n,
                    min(deflate, self.n - 1),
                    random_state=self.random_state,
                )
                lam_k, U_k = _separated_extremes(lam_k, U_k)

            def _k_op(x):
                out = self._kdot(x)
                if U_k is not None:
                    c = U_k.T @ x
                    out = out - U_k @ (lam_k[:, None] * c if c.ndim == 2 else lam_k * c)
                return out

            k_rules = trace_estimator(
                _k_op, self.n, probes, steps, rng,
                pre=None if U_k is None else lambda x: x - U_k @ (U_k.T @ x))
            theta_k, mass_k = _rule_nodes(k_rules)
            n = self.n

            def traces_k(delta):
                return _spectral_traces(theta_k, mass_k / len(k_rules), delta,
                                         n - lam_k.size, lam_k)

            return evaluators(n, traces_k)

        return evaluators(p, traces_r)

    def _refine_delta(self, deltas, lls, dlls, ll_at, dll_at, tol):
        """Bracketed root refinement of the log-likelihood derivative."""
        max_ll_i = int(np.argmax(lls))
        crosses = np.nonzero((dlls[1:] < 0.0) & (dlls[:-1] > 0.0))[0]
        if crosses.size == 0:
            return float(deltas[max_ll_i]), float(lls[max_ll_i]), False
        i = int(crosses[np.argmax((lls[1:] + lls[:-1])[crosses] * 0.5)])
        opt_delta = 0.5 * (deltas[i] + deltas[i + 1])
        used_newton = True
        try:
            new_delta = optimize.brentq(
                dll_at, deltas[i], deltas[i + 1], xtol=tol, maxiter=100
            )
        except ValueError:
            new_delta = opt_delta
        in_bracket = deltas[i] - tol <= new_delta <= deltas[i + 1] + tol
        at_lower = i == 0 and 0.0 < new_delta <= deltas[1] + tol
        at_upper = i == len(deltas) - 2 and new_delta >= deltas[i] - tol
        if in_bracket or at_lower or at_upper:
            opt_delta = new_delta
        opt_ll = ll_at(opt_delta)
        if opt_ll < lls[max_ll_i]:
            opt_delta = float(deltas[max_ll_i])
            opt_ll = float(lls[max_ll_i])
            used_newton = False
        return float(opt_delta), float(opt_ll), used_newton

    # Fitting

    def fit(
        self,
        method: str = "reml",
        ngrids: int = _REML_NGRID,
        llim: float = _REML_LO,
        ulim: float = _REML_HI,
        tol: float = _REML_TOL,
        recompute: bool = False,
        solver: str = "auto",
        slq_probes: int = _SLQ_PROBES,
        slq_steps: int = _SLQ_STEPS,
        slq_deflate: int = _SLQ_DEFLATE,
        slq_tol: float = 1e-6,
    ) -> LMFit:
        """Fit variance components on the null (covariates-only) model.

        ``solver='auto'`` uses the exact EMMA grid while the full spectrum
        is available and the stochastic Lanczos quadrature solver otherwise
        (truncated spectrum or ``solver='slq'``). Returns an
        :class:`LMFit` and caches it on ``self.fit_result``; :meth:`scan`
        uses the cached fit.

        Each Lanczos step is one pass over a streaming kinship, and a pass
        costs about the same for 1 to 64 columns. 24 steps reproduced the
        heritability of 96 steps to five digits in every tested spectrum
        (no structure, F_ST 0.1 with and without PCs, h2 0.95, fewer markers
        than samples); the error is Monte Carlo in the trace probes, so the
        defaults spend the columns on 48 probes rather than on steps.

        For REML ``slq_steps`` is a cap: the run stops after step j >= 8
        once the heritability fitted from the rules so far changed by less
        than ``slq_tol`` at each of the last two steps and the last three
        fits each found a bracketed root (not a grid end). Early stops moved
        h2 by at most 3e-6 from the 24-step fit in every tested spectrum (a
        late step can still add a node that shifts it by a few 1e-6),
        against a Monte Carlo SD of 2-6e-3. ``slq_tol=0`` runs all
        ``slq_steps``; ML always does.
        """
        variance = self._fit_variance_components(
            method=method, ngrids=ngrids, llim=llim, ulim=ulim, tol=tol,
            recompute=recompute, solver=solver, slq_probes=slq_probes,
            slq_steps=slq_steps, slq_deflate=slq_deflate, slq_tol=slq_tol)
        options = dict(method=method, ngrids=ngrids, llim=llim, ulim=ulim, tol=tol, solver=solver,
                       slq_probes=slq_probes, slq_steps=slq_steps, slq_deflate=slq_deflate,
                       slq_tol=slq_tol)
        if self._fit is not None and self._fit_options == options and not recompute:
            return self.fit_result
        if variance.solver == "ols":
            beta = self._covariate_beta(self.resid_projector.T @ self.y)
            rss = variance.ols_rss
            tail = 0.0
        else:
            if self._kop is not None or not self.eigen()["full"]:
                # A streaming null fit completes GLS through CG; callers
                # needing only variances avoid this separate spectral solve.
                beta = self._gls_beta_cg(variance.delta)
                tail = float("nan") if self._eig is None else self._eig["tail_mass"]
            else:
                H_inv_sqrt_y, H_inv_sqrt_X = (
                    self._apply_inv_sqrt(a, variance.delta, np.float64)
                    for a in (self.y, self.resid_projector)
                )
                XtX = H_inv_sqrt_X.T @ H_inv_sqrt_X
                beta = self._covariate_beta(
                    linalg.solve(XtX, H_inv_sqrt_X.T @ H_inv_sqrt_y, assume_a="pos"))
                tail = self.eigen()["tail_mass"]
            residuals = self.y - self.X @ beta
            rss = float(residuals @ residuals)

        self.fit_result = LMFit(
            method=variance.method,
            delta=variance.delta,
            vg=variance.vg,
            ve=variance.ve,
            ll=variance.ll,
            pseudo_heritability=variance.pseudo_heritability,
            beta=beta,
            rss=rss,
            n_grid=variance.n_grid,
            newton_used=variance.newton_used,
            tail_mass=tail,
            solver=variance.solver,
            model=self,
        )
        self._fit_options = options
        return self.fit_result

    def _fit_variance_components(
        self,
        method: str = "reml",
        ngrids: int = _REML_NGRID,
        llim: float = _REML_LO,
        ulim: float = _REML_HI,
        tol: float = _REML_TOL,
        recompute: bool = False,
        solver: str = "auto",
        slq_probes: int = _SLQ_PROBES,
        slq_steps: int = _SLQ_STEPS,
        slq_deflate: int = _SLQ_DEFLATE,
        slq_tol: float = 1e-6,
        deflation_basis: Optional[tuple[np.ndarray, np.ndarray]] = None,
    ) -> _VarianceFit:
        """Optimize variances without the GLS completion needed by scans.

        A matching complete public fit may supply the variances. Otherwise
        this operation leaves the public fit and its option cache untouched:
        it does not create an incomplete ``LMFit`` or supersede a current one.
        """
        if method not in ("reml", "ml"):
            raise ValueError(f"unknown method {method!r}; use 'reml' or 'ml'")
        if solver not in ("auto", "exact", "slq"):
            raise ValueError(f"unknown solver {solver!r}; use 'exact' or 'slq'")
        options = dict(method=method, ngrids=ngrids, llim=llim, ulim=ulim, tol=tol, solver=solver,
                       slq_probes=slq_probes, slq_steps=slq_steps, slq_deflate=slq_deflate,
                       slq_tol=slq_tol)
        if self._fit is not None and self._fit_options == options and not recompute:
            fit = self._fit
            return _VarianceFit(fit.method, fit.delta, fit.vg, fit.ve, fit.ll,
                                fit.pseudo_heritability, fit.n_grid, fit.newton_used,
                                fit.solver, fit.rss if fit.solver == "ols" else None)
        if (not isinstance(ngrids, (int, np.integer)) or ngrids < 1
                or not np.isfinite([llim, ulim, tol]).all() or llim >= ulim or tol <= 0):
            raise ValueError("fit requires a positive grid size, llim < ulim and positive tol")
        if not np.isfinite(slq_tol) or slq_tol < 0:
            raise ValueError("slq_tol must be a nonnegative number (0: run all slq_steps)")
        y0 = self._residualized_y()
        if self.K is None and self._kop is None:
            rss = float(y0 @ y0)
            df = self.n if method == "ml" else self.n - self.q
            if rss <= np.finfo(float).tiny:
                raise ValueError("phenotype has no residual variation after covariate adjustment")
            ve = rss / df
            ll = -0.5 * df * (np.log(2 * np.pi * ve) + 1)
            return _VarianceFit(method, np.inf, 0.0, ve, ll, 0.0, 0, False,
                                "ols", ols_rss=rss)
        if solver == "auto":
            can_exact = self._kop is None and (
                self.K is None or self.eigen()["full"]
            )
            solver = "exact" if can_exact else "slq"
        deltas = np.exp(np.linspace(llim, ulim, ngrids + 1))
        if solver == "exact":
            ll_at, dll_at, s1_at = self._exact_pack(method)
        elif solver == "slq":
            ll_at, dll_at, s1_at = self._slq_pack(method, slq_probes, slq_steps,
                                                  slq_deflate, deflation_basis,
                                                  slq_tol, deltas, tol)
        else:
            raise ValueError(f"unknown solver {solver!r}; use 'exact' or 'slq'")

        return self._optimize_variances(method, solver, deltas, tol, ll_at, dll_at, s1_at)

    def _optimize_variances(self, method, solver, deltas, tol, ll_at, dll_at, s1_at):
        if solver == "exact":  # 128 deltas at a time bound the (deltas, n) scratch
            parts = [deltas[i:i + 128] for i in range(0, deltas.size, 128)]
            lls, dlls = (np.concatenate([at(part) for part in parts]) for at in (ll_at, dll_at))
        else:
            lls = np.array([ll_at(d) for d in deltas])
            dlls = np.array([dll_at(d) for d in deltas])
        opt_delta, opt_ll, used_newton = self._refine_delta(
            deltas, lls, dlls, ll_at, dll_at, tol
        )

        df = self.n if method == "ml" else self.n - self.q
        vg = float(s1_at(opt_delta)) / df
        ve = vg * opt_delta
        if not np.isfinite([opt_ll, vg, ve]).all() or vg <= 0:
            raise ValueError("variance fit failed: phenotype must have residual variation")

        return _VarianceFit(method, opt_delta, vg, ve, opt_ll,
                            1.0 / (1.0 + opt_delta), len(deltas) - 1, used_newton, solver)

    def _operator_trace(self) -> float:
        """trace(K) of the streaming operator (exact when it exposes one)."""
        if self.K is not None:
            return float(np.trace(self.K))
        tr = getattr(self._kop, "trace", None)
        if tr is not None:
            return float(tr)
        try:
            return float(np.asarray(self._kop.diagonal()).sum())
        except AttributeError:
            rng = np.random.default_rng(self.random_state)
            Z = rng.choice(np.array([-1.0, 1.0]), size=(self.n, 32))
            return float(np.einsum("ij,ij->", Z, self._kdot(Z)) / 32)

    def _gls_beta_cg(self, delta: float) -> np.ndarray:
        """GLS covariate effects (X'V^-1 X)^-1 X'V^-1 y with CG solves."""
        from mixmogam._cg import SpectralPreconditioner, batched_pcg

        pre = SpectralPreconditioner(self._kdot, self.n, self._operator_trace(),
                                     k=min(64, self.n - 2),
                                     random_state=self.random_state)
        Q = self.resid_projector
        rhs = np.column_stack([Q, self.y])
        exact = self._exact_apply(delta)
        W, info = batched_pcg(lambda P, cols: self._kdot(P) + delta * P, rhs,
                           lambda R: pre(R, delta), tol=1e-8, max_iter=1000, apply_exact=exact)
        if not info["converged"]:
            raise self._cg_failure("GLS", info)
        WX, Wy = W[:, : self.q], W[:, self.q]
        return self._covariate_beta(linalg.solve(Q.T @ WX, Q.T @ Wy, assume_a="pos"))

    # Scanning

    def _scan_factors(self, dtype: np.dtype, sample_space: bool = False) -> dict:
        """Precomputed pieces of the batched scan for the fitted delta, in
        the coordinates of :meth:`_apply_inv_sqrt` with ``sample_space``."""
        if (self.K is not None or self._kop is not None) and self.fit_result is None:
            raise ValueError("call fit() before scan() on a mixed model")
        if self.n - self.q - 1 <= 0:
            raise ValueError("association tests require positive residual degrees of freedom")
        if np.dtype(dtype) not in (np.dtype(np.float32), np.dtype(np.float64)):
            raise ValueError("scan dtype must be float32 or float64")
        delta = self.fit_result.delta if self.fit_result is not None else 1.0
        Xt = self._apply_inv_sqrt(self.resid_projector, delta, dtype, sample_space)
        # Remove fixed effects in float64 before the optional float32 scan.
        y0 = self._residualized_y()
        yt = self._apply_inv_sqrt(y0, delta, dtype, sample_space)
        Q, _ = linalg.qr(Xt, mode="economic", check_finite=False)
        Q = Q.astype(dtype, copy=False)
        r = yt - Q @ (Q.T @ yt)
        rss0 = float(r @ r)
        if rss0 <= np.finfo(dtype).tiny:
            raise ValueError("phenotype has no residual variation after covariate adjustment")
        return {
            "delta": delta,
            "Q": Q,
            "r": r,
            "rss0": rss0,
            "df": self.n - self.q - 1,
        }

    def scan(
        self,
        snps,
        block: int = 2048,
        dtype=np.float32,
        with_betas: bool = False,
        callback: Optional[Callable[[int], None]] = None,
    ) -> dict:
        """Batched single-SNP association scan (EMMAX).

        Parameters
        ----------
        snps : (m, n) array-like, or an object exposing ``iter_snp_blocks``
            SNP-major genotype matrix; missing values should already be
            imputed (see :class:`mixmogam.genotypes.Genotypes`). With a
            truncated spectrum the transformed covariate space is
            residualized exactly; the identity-tail correction applies to
            SNP blocks as to everything else.
        block : int
            Number of SNPs processed per GEMM block.
        dtype : numpy dtype
            Scan arithmetic (float32 by default; float64 for exactness).
        with_betas : bool
            Also return per-SNP effect sizes and standard errors.
        callback : callable, optional
            Called as ``callback(n_snps_done)`` after each block.

        Returns
        -------
        dict with keys ``ps``, ``f_stats``, ``rss``, ``var_perc`` and, if
        ``with_betas``, ``betas`` and ``ses``.
        """
        if (self.K is not None or self._kop is not None) and self.fit_result is None:
            raise ValueError("call fit() before scan() on a mixed model")
        if (self.K is not None or self._kop is not None) and not self.eigen()["full"]:
            warnings.warn(
                "scan with a truncated spectrum is approximate and was "
                "anti-conservative in simulations (lambda_GC 1.30 at n=10k, "
                "k=1024); use mixmogam.gwas(..., method='bolt-inf') for "
                "large-n association",
                stacklevel=2,
            )
        fac = self._scan_factors(dtype)
        return _whitened_scan(lambda A: self._apply_inv_sqrt(A, fac["delta"], dtype),
                              fac, self.n, snps, block, dtype, with_betas, callback)

    # Prediction

    def _v_inv_vec(self, v: np.ndarray, delta: float) -> np.ndarray:
        """Apply (K + delta I)^-1 to a vector through the eigenbasis."""
        if self._kop is not None or not self.eigen()["full"]:
            from mixmogam._cg import batched_pcg

            exact = self._exact_apply(delta)
            out, info = batched_pcg(lambda P, cols: self._kdot(P) + delta * P,
                                    v, tol=1e-8, max_iter=2000, apply_exact=exact)
            if not info["converged"]:
                raise self._cg_failure("prediction", info)
            return out
        eig = self.eigen()
        lam = np.maximum(eig["values"], 0.0)
        U = eig["vectors"]
        if eig["full"]:
            return U @ ((1.0 / (lam + delta)) * (U.T @ v))
        lam_bar = eig.get("lam_bar", 0.0)
        base = v / (delta + lam_bar)
        corr = 1.0 / (lam + delta) - 1.0 / (delta + lam_bar)
        return base + U @ (corr * (U.T @ v))

    def blup(self) -> np.ndarray:
        """gBLUP of breeding values u ~ N(0, vg K) at the fitted delta."""
        fit = self.fit_result if self._fit is not None else self.fit()
        if self.K is None and self._kop is None:
            return np.zeros(self.n)
        r = self.y - self.X @ fit.beta
        w = self._v_inv_vec(r, fit.delta)
        # vg K (vg K + ve I)^-1 r = K (K + delta I)^-1 r.
        return self._kdot(w)

    def predict(self, X=None) -> np.ndarray:
        """Predict E[y] = X beta (plus gBLUP if a kinship was fitted).

        ``X`` has one row per sample of the model and holds either the
        covariates alone, as in ``LMM(y, X=X)``, for which a model with an
        intercept adds the column of ones, or every column of the design
        ``self.X``, which is the default.
        """
        fit = self.fit_result if self._fit is not None else self.fit()
        Xn = self.X
        if X is not None:
            X = np.asarray(X, dtype=np.float64)
            if X.ndim == 1:
                X = X[:, None]
            covariates_only = X.shape[1:] == (self.q - 1,) and bool(np.all(self.X[:, 0] == 1.0))
            Xn = _design_matrix(X, self.n, add_intercept=covariates_only)
            if Xn.shape[1] != self.q:
                raise ValueError(f"X has {X.shape[1]} columns; the design has {self.q}, "
                                 "including any intercept")
        pred = Xn @ fit.beta
        if self.K is not None or self._kop is not None:
            pred = pred + self.blup()
        return pred


def _dense_eigh(K: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Ascending spectrum of a dense symmetric K. Divide and conquer (evd)
    was 23-42% faster than MRRR (evr) at n = 2,000-4,000 on an M2 Pro; it
    needs about 2 n^2 more workspace, and MRRR remains the fallback."""
    try:
        return linalg.eigh(K, check_finite=False, driver="evd")
    except np.linalg.LinAlgError:
        return linalg.eigh(K, check_finite=False, driver="evr")


def _reverse_columns(V: np.ndarray) -> np.ndarray:
    """V[:, ::-1] in place: descending order without a negative-stride view,
    which NumPy copies before every product (1.6-4 times slower)."""
    n = V.shape[1]
    tmp = np.empty(V.shape[0], dtype=V.dtype)
    for j in range(n // 2):
        k = n - 1 - j
        tmp[:] = V[:, j]
        V[:, j] = V[:, k]
        V[:, k] = tmp
    return V


def _whitened_scan(whiten, fac: dict, n: int, snps, block: int, dtype,
                   with_betas: bool = False,
                   callback: Optional[Callable[[int], None]] = None) -> dict:
    """EMMAX F tests of SNP blocks against a whitened null model.

    ``whiten(A)`` maps an (n, k) block of raw SNP columns through any W
    with W'W = V^{-1}; ``fac`` holds the orthonormal basis ``Q`` of the
    whitened covariates, the whitened residual ``r``, its sum of squares
    ``rss0`` and the residual degrees of freedom ``df``, all computed with
    the same W. The statistics do not depend on the choice of W.
    """
    Q, r, rss0, df = fac["Q"], fac["r"], fac["rss0"], fac["df"]
    tiny = np.finfo(dtype).tiny

    ps, f_stats, rss_list, var_perc = [], [], [], []
    betas, ses = [], []
    done = 0
    if not isinstance(block, (int, np.integer)) or block <= 0:
        raise ValueError("block must be a positive integer")
    for S in _iter_snp_blocks(snps, block, dtype):
        S32 = np.asarray(S, dtype=dtype)
        if S32.ndim != 2 or S32.shape[1] != n or not np.isfinite(S32).all():
            raise ValueError("SNP blocks must be finite and match the phenotype sample count")
        G = whiten(S32.T)
        norm0 = np.einsum("ij,ij->j", G, G)
        G -= Q @ (Q.T @ G)  # residualize against covariates
        num = G.T @ r  # (k,)
        den = np.einsum("ij,ij->j", G, G)
        # A SNP in the covariate span has no identifiable effect.
        ok = den > np.maximum(tiny, (32 * np.finfo(dtype).eps) ** 2 * norm0)
        den = np.where(ok, den, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            t2 = (num * num) / np.maximum(den, tiny)
            rss = np.maximum(rss0 - t2, 0.0)
            f_stat = t2 / rss * df
            p = stats.f.sf(f_stat, 1, df)
        ps.append(p)
        f_stats.append(f_stat)
        rss_list.append(rss)
        var_perc.append(1.0 - rss / rss0)
        if with_betas:
            betas.append(num / np.maximum(den, tiny))
            ses.append(
                np.sqrt(np.maximum(rss / (df * np.maximum(den, tiny)), 0.0))
            )
        done += S32.shape[0]
        if callback is not None:
            callback(done)

    def join(arrays):
        return np.concatenate(arrays) if arrays else np.empty(0)

    out = {
        "ps": join(ps),
        "f_stats": join(f_stats),
        "rss": join(rss_list),
        "var_perc": join(var_perc),
        "h0_rss": rss0,
        "n": n,
    }
    if with_betas:
        out["betas"] = join(betas)
        out["ses"] = join(ses)
    return out


def _iter_snp_blocks(snps, block: int, dtype=np.float32):
    if hasattr(snps, "iter_snp_blocks"):
        yield from snps.iter_snp_blocks(block=block, dtype=dtype)
        return
    if isinstance(snps, np.ndarray):
        for i in range(0, snps.shape[0], block):
            yield snps[i : i + block]
        return
    for item in snps:
        yield item if np.ndim(item) == 2 and np.asarray(item).shape[0] > 1 else np.atleast_2d(item)
