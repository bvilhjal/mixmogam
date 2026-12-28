"""Exact REML through Cholesky factorizations, for the dense LOCO scan.

The exact LOCO scan used to take one dense eigendecomposition per group.
LAPACK's symmetric eigensolvers ran on about one core here, whereas a
Cholesky factorization of the same matrix is a parallel BLAS-3 kernel: at
n = 4,000 on an Apple M2 Pro, 0.12 s against 6.4 s. The REML likelihood at
a variance ratio delta needs only log|K + delta I| and whitened quadratic
forms, both available from one factorization, so a short one-dimensional
search over log delta replaces the spectrum. The EMMAX statistics of a
scan do not depend on which square root of (K + delta I)^-1 whitens the
data, so SNP blocks are whitened with triangular solves.

Each LOCO group independently searches a coarse grid over the EMMA
limits. Brent's method refines each grid-detected likelihood peak,
including competing boundaries. The best of these fits is independent
of traversal order for fixed group membership. A coarse grid can miss
a peak between nodes, so a finer search can give a different optimum.
"""

from __future__ import annotations

import ctypes
import math
from typing import Optional

import numpy as np
from scipy import linalg, optimize
from scipy.linalg import cython_blas
from scipy.linalg.lapack import dgeqrf, dormqr, dpbtrf, dsytrd, dsytrd_lwork, dtbtrs

from mixmogam.lmm import _design_matrix

__all__ = ["BandREML", "CholeskyREML", "TridiagonalREML"]

# LMM.fit's default limits of the EMMA grid over log(delta).
LOG_DELTA_LIMITS = (-10.0, 10.0)
COARSE_POINTS = 21
LOCAL_STEP = 0.05
X_TOL = 1e-5  # absolute, in log(delta)
HALF_BANDWIDTH = 64  # of BandREML's reduced kinship


_GOLDEN = 0.3819660112501051  # (3 - sqrt(5)) / 2
_SQRT_EPS = math.sqrt(np.finfo(float).eps)


def _brent(f, a, b, c, fa, fb, fc, lo, hi):
    """Brent's minimization (parabolic steps, golden-section fallback) on
    [lo, hi] from the evaluated points a, b, c with fb <= fa, fc.

    The termination rule and step safeguards are those of SciPy's bounded
    method (absolute tolerance ``X_TOL``); the difference is the start:
    x = b, with the other two points as w and v, so the first step can be
    the parabola through all three.
    """
    x, fx = b, fb
    (w, fw), (v, fv) = sorted([(a, fa), (c, fc)], key=lambda t: t[1])
    step = previous = hi - lo  # permits a first parabolic step
    for _ in range(500):  # SciPy's default evaluation limit
        tol1 = _SQRT_EPS * abs(x) + X_TOL / 3.0
        tol2 = 2.0 * tol1
        mid = 0.5 * (lo + hi)
        if abs(x - mid) <= tol2 - 0.5 * (hi - lo):
            return x, fx
        golden = True
        if abs(previous) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            if abs(p) < abs(0.5 * q * previous) and q * (lo - x) < p < q * (hi - x):
                previous, step = step, p / q
                golden = False
                u = x + step
                if (u - lo) < tol2 or (hi - u) < tol2:
                    step = tol1 if mid >= x else -tol1
        if golden:
            previous = (hi - x) if x < mid else (lo - x)
            step = _GOLDEN * previous
        u = x + (step if abs(step) >= tol1 else math.copysign(tol1, step))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                lo = x
            else:
                hi = x
            v, fv, w, fw, x, fx = w, fw, x, fx, u, fu
        else:
            if u < x:
                lo = u
            else:
                hi = u
            if fu <= fw or w == x:
                v, fv, w, fw = w, fw, u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x, fx


class CholeskyREML:
    """REML (or ML) variance ratio of y = X b + u + e, u ~ N(0, vg K).

    ``K`` is a dense, symmetric positive semidefinite (n, n) float64 matrix
    and is used read-only; one (n, n) work buffer in K's memory order holds
    the current factorization, so refilling it is a plain copy (K being
    symmetric, the buffer is factorized through its Fortran-order view).
    ``fit`` returns the optimum and leaves its Cholesky factor available
    through :meth:`factor`.
    """

    def __init__(self, K: np.ndarray, y, X=None, method: str = "reml"):
        if method not in ("reml", "ml"):
            raise ValueError(f"unknown method {method!r}; use 'reml' or 'ml'")
        self.K = K
        self.y = np.asarray(y, dtype=np.float64).ravel()
        self.n = self.y.size
        if K.shape != (self.n, self.n):
            raise ValueError(f"K has shape {K.shape}, expected {(self.n, self.n)}")
        self.X = _design_matrix(X, self.n, add_intercept=True)
        self.q = self.X.shape[1]
        self.method = method
        self.df = self.n if method == "ml" else self.n - self.q
        self.Q = Q = linalg.qr(self.X, mode="economic")[0]
        self.y0 = self.y - Q @ (Q.T @ self.y)
        if linalg.norm(self.y0) <= 10 * np.finfo(float).eps * linalg.norm(self.y):
            raise ValueError("phenotype has no residual variation after covariate adjustment")
        # X = Q R; R cancels from log|X'H^-1 X| - log|X'X|.
        self._xy = np.column_stack([Q, self.y0])
        self._work = np.empty((self.n, self.n), order="F" if K.flags.f_contiguous else "C")
        self._work_at: Optional[float] = None  # log delta held in the buffer
        self.evaluations = 0

    def _factorize(self, log_delta: float) -> Optional[np.ndarray]:
        np.copyto(self._work, self.K)
        self._work.flat[:: self.n + 1] += math.exp(log_delta)
        self._work_at = None
        try:
            # Only the lower triangle is used by the likelihood and the scan.
            L, _ = linalg.cho_factor(self._fortran_work(), lower=True, overwrite_a=True,
                                     check_finite=False)
        except np.linalg.LinAlgError:
            return None
        self._work_at = log_delta
        return L

    def _whiten(self, log_delta: float) -> Optional[tuple[np.ndarray, float]]:
        """(L^-1 [Q y0], log|K + delta I|) with L L' = K + delta I, or None
        when K + delta I is not numerically positive definite."""
        L = self._factorize(log_delta)
        if L is None:
            return None
        W = linalg.solve_triangular(L, self._xy, lower=True, check_finite=False)
        return W, 2.0 * float(np.log(np.diag(L)).sum())

    def loglik(self, log_delta: float) -> float:
        """Profile log-likelihood at delta = exp(log_delta); -inf when
        K + delta I is not numerically positive definite or the whitened
        residual sum of squares is zero (a perfect fit)."""
        self.evaluations += 1
        whitened = self._whiten(log_delta)
        if whitened is None:
            return -math.inf
        W, logdet = whitened
        Xw, yw = W[:, : self.q], W[:, self.q]
        A = Xw.T @ Xw
        chol_a = linalg.cho_factor(A, check_finite=False)
        beta = linalg.cho_solve(chol_a, Xw.T @ yw, check_finite=False)
        e = yw - Xw @ beta
        rss = float(e @ e)
        if not rss > 0.0:
            return -math.inf
        if self.method == "reml":
            logdet += 2.0 * float(np.log(np.diag(chol_a[0])).sum())
        df = self.df
        return 0.5 * (df * (math.log(df / (2 * math.pi)) - 1 - math.log(rss)) - logdet)

    @staticmethod
    def _refine(f, a: float, b: float, c: float, fb: float) -> tuple[float, float]:
        """Minimize f = -loglik inside a bracket a < b < c (or c < b < a).

        Brent's method with an absolute tolerance of 1e-5 in log delta, a
        relative 1e-5 in delta (the EMMA root finder uses an absolute 1e-6
        in delta). Parabolic steps land well inside it: on the 3,000 x
        44,000 benchmark panel the variance ratios moved by at most 2e-6 in
        log from those at 1e-6, and log10 p by 2.6e-6, with 13% fewer
        factorizations. A relative tolerance in log delta would chase
        rounding noise near delta = 1. The three bracket
        values are already known (``f`` caches them), so the first step is
        the parabola through them rather than a golden-section probe. The
        later steps and the stopping rule are those of SciPy's bounded
        method, which cannot start from known points.
        """
        lo, hi = min(a, c), max(a, c)
        if not lo < b < hi:  # a bracket collapsed onto a grid limit
            res = optimize.minimize_scalar(f, bounds=(lo, hi), method="bounded",
                                           options={"xatol": X_TOL})
            x, fx = float(res.x), float(res.fun)
        else:
            x, fx = _brent(f, a, b, c, f(a), fb, f(c), lo, hi)
        return (x, fx) if fx <= fb else (b, fb)


    def _coarse(self, f) -> tuple[float, float, bool]:
        lo, hi = LOG_DELTA_LIMITS
        grid = np.linspace(lo, hi, COARSE_POINTS)
        vals = np.array([f(x) for x in grid])
        # Pick the left end of a tied minimum, including either grid limit.
        peaks = np.flatnonzero((vals < np.r_[np.inf, vals[:-1]]) &
                               (vals <= np.r_[vals[1:], np.inf]))
        if not peaks.size:  # no finite likelihood
            return lo, math.inf, False
        candidates = [
            self._refine(f, grid[max(i - 1, 0)], grid[i], grid[min(i + 1, grid.size - 1)], vals[i])
            for i in peaks
        ]
        # A second peak may lie on a shoulder, between two grid nodes
        # outside every bracket. A four-point cubic predicts the midpoint
        # cheaply. Only an actual likelihood evaluation can open a bracket.
        for i in range(1, grid.size - 2):
            a, b, c, d = vals[i - 1:i + 3]
            if not (a < b < c < d or a > b > c > d):
                continue
            if (9 * (b + c) - a - d) / 16 < min(b, c):
                mid = (grid[i] + grid[i + 1]) / 2
                fm = f(mid)
                if fm < min(b, c):
                    candidates.append(self._refine(f, grid[i], mid, grid[i + 1], fm))
        multimodal = len(candidates) > 1
        x, fx = min(candidates, key=lambda t: t[1])
        return x, fx, multimodal

    def _local(self, f, x0: float) -> tuple[float, float]:
        """Climb from x0 to a bracket within the grid limits, then refine."""
        lo, hi = LOG_DELTA_LIMITS
        x0 = min(max(x0, lo), hi)
        f0 = f(x0)
        xr, xl = min(x0 + LOCAL_STEP, hi), max(x0 - LOCAL_STEP, lo)
        fr = f(xr) if xr > x0 else math.inf
        if fr < f0:
            sign, a, b, fb = 1.0, x0, xr, fr
        else:
            fl = f(xl) if xl < x0 else math.inf
            if fl < f0:
                sign, a, b, fb = -1.0, x0, xl, fl
            else:
                # x0 beats both neighbours: the usual case for a warm start
                # near the optimum, or x0 at a grid limit. Refine within
                # [xl, xr]; a nearby interior optimum can beat x0.
                return self._refine(f, xl, x0, xr, f0)
        step = LOCAL_STEP
        while True:
            step *= 1.618034
            c = b + sign * step
            if not lo < c < hi:
                edge = hi if sign > 0 else lo
                fe = f(edge)
                if fe <= fb:
                    # The last expansion can jump over an interior optimum.
                    # Compare the boundary with a refinement of that interval.
                    return self._refine(f, b, edge, edge, fe)
                return self._refine(f, a, b, edge, fb)
            fc = f(c)
            if fc > fb:
                return self._refine(f, a, b, c, fb)
            a, b, fb = b, c, fc

    def fit(self, start: Optional[float] = None, grid: bool = False) -> dict:
        """Maximize the profile likelihood over log(delta).

        ``start`` (a log delta, e.g. the previous LOCO group's optimum)
        triggers a local search; without it, or with ``grid=True``, a
        coarse grid over the EMMA limits comes first. Returns ``delta``,
        ``log_delta``, the log-likelihood ``ll``, ``pseudo_heritability``
        (1 / (1 + delta)), the number of factorizations ``evaluations`` and
        ``multimodal``, whether the grid detected multiple candidate peaks
        (including boundaries). Local searches return False for this flag.
        """
        self.evaluations = 0
        cache: dict[float, float] = {}

        def f(x) -> float:
            x = float(x)
            if x not in cache:
                cache[x] = -self.loglik(x)
            return cache[x]

        multimodal = False
        if start is None or grid:
            x, fx, multimodal = self._coarse(f)
        else:
            x, fx = self._local(f, float(start))
        if not math.isfinite(fx):
            raise ValueError("REML fit failed: K + delta I is not positive definite on the grid")
        self.log_delta = x
        delta = math.exp(x)
        return {"delta": delta, "log_delta": x, "ll": -fx,
                "pseudo_heritability": 1.0 / (1.0 + delta),
                "evaluations": self.evaluations, "multimodal": multimodal}

    def factor(self) -> np.ndarray:
        """Cholesky factor of K + delta I at the fitted delta, in the lower
        triangle of the work buffer (read it with ``lower=True``; the upper
        triangle is stale). Valid until the next likelihood evaluation."""
        if self._work_at != self.log_delta:
            if self._factorize(self.log_delta) is None:
                raise ValueError("K + delta I is not positive definite at the fitted delta")
        return self._fortran_work()

    def _fortran_work(self) -> np.ndarray:
        """The work buffer as a Fortran-order matrix (its transpose view if
        C-ordered; the factorized matrix is symmetric)."""
        return self._work if self._work.flags.f_contiguous else self._work.T


def _banded_whiten(ab: np.ndarray, rot: np.ndarray) -> Optional[tuple[np.ndarray, float]]:
    """(L^-1 rot, log|L L'|) for the lower band ``ab`` (overwritten) of L L',
    or None when it is not numerically positive definite."""
    L, info = dpbtrf(ab, lower=1, overwrite_ab=1)
    if info == 0:
        W, info = dtbtrs(L, rot, uplo="L")
        if info == 0:
            return W, 2.0 * float(np.log(L[0]).sum())
    return None


class TridiagonalREML(CholeskyREML):
    """:class:`CholeskyREML` whose likelihood search uses one tridiagonal
    reduction of K.

    LAPACK's dsytrd gives K = U T U' with U orthogonal and T tridiagonal, so
    K + delta I = U (T + delta I) U' has the same determinant, and [Q y0]
    has the same quadratic forms after one rotation to U' [Q y0] (dormqr).
    Each evaluation is then a banded Cholesky factorization and solve,
    O(n q^2) rather than O(n^3). :meth:`factor` rebuilds the dense factor at
    the optimum for the marker scan. A failed reduction leaves every
    evaluation dense; a failed banded call, only that evaluation.
    """

    def __init__(self, K: np.ndarray, y, X=None, method: str = "reml"):
        super().__init__(K, y, X, method)
        self._tri = None
        n = self.n
        np.copyto(self._work, self.K)
        A, d, e, tau, info = dsytrd(self._fortran_work(), lower=1, overwrite_a=1,
                                    lwork=int(dsytrd_lwork(n, lower=1)[0]))
        if info != 0:
            return
        # The reflectors lie below the subdiagonal, the layout dormqr takes
        # from rows 2..n. It would copy that strided block, so pack it into
        # the leading (n - 1)^2 entries of the same buffer instead.
        packed = A.ravel(order="F")[: (n - 1) ** 2].reshape((n - 1, n - 1), order="F")
        for j in range(n - 1):
            packed[:, j] = A[1:, j]
        rot = np.array(self._xy, order="F")
        lwork = int(dormqr("L", "T", packed, tau, rot[1:], lwork=-1)[1][0])
        rot[1:], _, info = dormqr("L", "T", packed, tau, rot[1:], lwork=lwork)
        if info == 0:
            self._tri = (d, e, rot)

    def _whiten(self, log_delta: float) -> Optional[tuple[np.ndarray, float]]:
        if self._tri is None:
            return super()._whiten(log_delta)
        d, e, rot = self._tri
        ab = np.empty((2, self.n), order="F")
        np.add(d, math.exp(log_delta), out=ab[0])
        ab[1, :-1] = e
        ab[1, -1] = 0.0
        return _banded_whiten(ab, rot) or super()._whiten(log_delta)


def _blas(name: str, *argtypes):
    """The BLAS routine SciPy exports to Cython. Unlike the f2py wrappers it
    takes a leading dimension, so a trailing block is updated in place."""
    capsule = cython_blas.__pyx_capi__[name]
    api = ctypes.pythonapi
    get_name = ctypes.PYFUNCTYPE(ctypes.c_char_p, ctypes.py_object)(("PyCapsule_GetName", api))
    get_pointer = ctypes.PYFUNCTYPE(ctypes.c_void_p, ctypes.py_object, ctypes.c_char_p)(
        ("PyCapsule_GetPointer", api))
    return ctypes.CFUNCTYPE(None, *argtypes)(get_pointer(capsule, get_name(capsule)))


_CHR, _PTR = ctypes.c_char_p, ctypes.c_void_p
_INT, _DBL = ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)
# (side | trans, uplo, two sizes, alpha, A, lda, B, ldb, beta, C, ldc)
_SIGNATURE = (_CHR, _CHR, _INT, _INT, _DBL, _PTR, _INT, _PTR, _INT, _DBL, _PTR, _INT)
_dsymm, _dsyr2k = _blas("dsymm", *_SIGNATURE), _blas("dsyr2k", *_SIGNATURE)


def _band_reduce(A: np.ndarray, rhs: np.ndarray, b: int) -> Optional[tuple[np.ndarray, np.ndarray]]:
    """Reduce symmetric A to B = U' A U of half-bandwidth b.

    ``A`` is a Fortran-order (n, n) float64 matrix; its lower triangle is
    read and overwritten. Returns the lower band of B, (b + 1, n) as dpbtrf
    takes it, and U' rhs, or None if LAPACK rejects a panel. Each step QR
    factorizes the b columns below a diagonal block, I - V T V', and applies
    it from both sides to the trailing block S as S - W V' - V W' with
    W = S V T - V (T' V' S V T) / 2, so the O(n^3) work is dsymm and dsyr2k.
    """
    n = A.shape[0]
    rot = np.array(rhs, dtype=np.float64, order="F")
    ab = np.zeros((b + 1, n), order="F")
    lda, one, zero, minus = (ctypes.byref(x) for x in (ctypes.c_int(A.strides[1] // 8), ctypes.c_double(1.0),
                                                       ctypes.c_double(0.0), ctypes.c_double(-1.0)))
    for j in range(0, n, b):
        w = min(b, n - j)
        for k in range(w):
            ab[: w - k, j + k] = A[j + k:j + w, j + k]
        lo, N = j + w, n - j - w
        if N == 0:
            break
        qr, tau, _, info = dgeqrf(A[lo:, j:lo])
        if info != 0:
            return None
        r = tau.size  # min(N, w) reflectors
        for k in range(w):  # R lies below the diagonal block, inside the band
            h = min(k + 1, r)
            ab[w - k:w - k + h, j + k] = qr[:h, k]
        V = np.asfortranarray(np.tril(qr[:, :r], -1))
        V[np.arange(r), np.arange(r)] = 1.0
        VtV = V.T @ V
        T = np.zeros((r, r))
        for k in range(r):
            T[:k, k] = -tau[k] * (T[:k, :k] @ VtV[:k, k])
            T[k, k] = tau[k]
        VT = np.asfortranarray(V @ T)
        W = np.empty((N, r), order="F")
        S = A[lo:, lo:].ctypes.data
        size, rank = ctypes.byref(ctypes.c_int(N)), ctypes.byref(ctypes.c_int(r))
        _dsymm(b"L", b"L", size, rank, one, S, lda, VT.ctypes.data, size, zero, W.ctypes.data, size)
        W -= V @ (0.5 * (VT.T @ W))
        _dsyr2k(b"L", b"N", size, rank, minus, W.ctypes.data, size, V.ctypes.data, size, one, S, lda)
        rot[lo:] -= V @ (VT.T @ rot[lo:])
    return ab, rot


class BandREML(CholeskyREML):
    """:class:`CholeskyREML` whose likelihood search uses one reduction of K
    to half-bandwidth 64.

    As in :class:`TridiagonalREML`, K + delta I = U (B + delta I) U' keeps
    the determinant and, after one rotation to U' [Q y0], the quadratic
    forms. Stopping at a band leaves every O(n^3) step a matrix product,
    where dsytrd does half its work in matrix-vector products. Each
    evaluation is a banded Cholesky factorization and solve,
    O(n b (b + q)). :meth:`factor` rebuilds the dense factor at the optimum
    for the marker scan. A failed reduction leaves every evaluation dense; a
    failed banded call, only that evaluation.
    """

    def __init__(self, K: np.ndarray, y, X=None, method: str = "reml"):
        super().__init__(K, y, X, method)
        np.copyto(self._work, self.K)
        self._band = _band_reduce(self._fortran_work(), self._xy, min(HALF_BANDWIDTH, self.n - 1))

    def _whiten(self, log_delta: float) -> Optional[tuple[np.ndarray, float]]:
        if self._band is None:
            return super()._whiten(log_delta)
        ab, rot = self._band
        ab = ab.copy(order="F")
        ab[0] += math.exp(log_delta)
        return _banded_whiten(ab, rot) or super()._whiten(log_delta)
