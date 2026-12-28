"""Batched preconditioned conjugate gradients for (K + delta I) systems.

BOLT-LMM never factorizes the covariance: every V^{-1} it needs is a
conjugate-gradient solve whose matrix products stream over the genotypes.
Here many right-hand sides (one per LOCO group, or one per calibration
SNP) share each pass. Strong population structure puts a few kinship
eigenvalues far above the bulk, which slows plain CG; the spectral
preconditioner inverts the leading eigenpairs exactly and treats the rest
as a flat bulk.
"""

from __future__ import annotations

from typing import Callable

import numpy as np

from mixmogam._slq import randomized_eigh_op

__all__ = ["ConvergenceError", "SpectralPreconditioner", "batched_pcg"]


_MAX_RESTARTS = 3


class ConvergenceError(RuntimeError):
    """A conjugate-gradient solve exhausted its convergence budget."""


class SpectralPreconditioner:
    """M^{-1} = U (L + d)^{-1} U' + (I - U U') / (lam_bar + d) for K + d I.

    ``U, L`` are the top-k eigenpairs of K from randomized subspace
    iteration; ``lam_bar`` is the mean of the remaining eigenvalues,
    (trace - sum L) / (n - k).
    """

    def __init__(self, matmul: Callable[[np.ndarray], np.ndarray], n: int,
                 trace: float, k: int = 64, random_state=0):
        k = max(1, min(k, n - 2))
        self.values, self.vectors = randomized_eigh_op(
            matmul, n, k, n_iter=4, random_state=random_state
        )
        self.lam_bar = max((trace - float(self.values.sum())) / (n - k), 0.0)

    @classmethod
    def from_eigenpairs(cls, values: np.ndarray, vectors: np.ndarray, n: int,
                        trace: float, k: int = 64) -> "SpectralPreconditioner":
        """Use the top-k of already computed eigenpairs (sorted descending)."""
        pre = cls.__new__(cls)
        k = max(1, min(k, n - 2, values.size))
        pre.values, pre.vectors = values[:k], vectors[:, :k]
        pre.lam_bar = max((trace - float(pre.values.sum())) / (n - k), 0.0)
        return pre

    def __call__(self, R: np.ndarray, delta: float) -> np.ndarray:
        U = self.vectors
        P = U.T @ R
        out = (R - U @ P) / (self.lam_bar + delta)
        return out + U @ (P / (self.values[:, None] + delta))


def _validate_cg_tol(tol):
    # A nonzero RHS starts at relative residual one. A loose or NaN
    # threshold can otherwise mark the zero iterate as converged.
    if (not isinstance(tol, (int, float, np.integer, np.floating))
            or isinstance(tol, (bool, np.bool_)) or not 0 < tol < 1):
        raise ValueError("cg_tol must be finite and strictly between 0 and 1")


def batched_pcg(
    apply_A: Callable[[np.ndarray, np.ndarray], np.ndarray],
    B: np.ndarray,
    precond: Callable[[np.ndarray], np.ndarray] | None = None,
    tol: float = 1e-6,
    max_iter: int = 500,
    apply_exact: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
) -> tuple[np.ndarray, dict]:
    """Solve A X = B column-wise with one shared ``apply_A`` per iteration.

    ``apply_A(P, cols)`` returns A times the (n, len(cols)) block P, whose
    columns are the original columns ``cols`` -- columns may carry
    different operators (e.g. different LOCO kinships). Converged columns
    are frozen. A caller whose ``apply_A`` rounds below float64 passes
    ``apply_exact``, the same product in float64: once every column's
    recurrence residual is below ``tol``, it recomputes B - A X, and columns
    above ``tol`` restart from their iterate, at most three times. Without
    it the recurrence residual, which float64 products do not move far
    from, is trusted.
    Returns ``(X, info)`` with ``info["iterations"]``, the final relative
    residual norms ``info["relres"]``, ``info["converged"]``, whether
    every column's residual (the recomputed one, when checked) reached
    ``tol`` within ``max_iter`` iterations, and ``info["rechecked"]``,
    whether ``apply_exact`` ran.
    """
    _validate_cg_tol(tol)
    B = np.asarray(B, dtype=np.float64)
    vec = B.ndim == 1
    if vec:
        B = B[:, None]
    n, r = B.shape
    X = np.zeros_like(B)
    Rres = B.copy()
    bnorm = np.linalg.norm(B, axis=0)
    bnorm[bnorm == 0] = 1.0
    Zp = precond(Rres) if precond is not None else Rres.copy()
    Pd = Zp.copy()
    rz = np.einsum("ij,ij->j", Rres, Zp)
    active = np.ones(r, dtype=bool)
    relres = np.linalg.norm(Rres, axis=0) / bnorm
    active &= relres > tol
    it = restarts = 0
    rechecked = False
    while True:
        updated = np.nonzero(active)[0]  # residuals the recurrence will update
        while active.any() and it < max_iter:
            it += 1
            cols = np.nonzero(active)[0]
            AP = apply_A(Pd[:, cols], cols)
            pAp = np.einsum("ij,ij->j", Pd[:, cols], AP)
            alpha = rz[cols] / pAp
            X[:, cols] += Pd[:, cols] * alpha
            Rres[:, cols] -= AP * alpha
            relres[cols] = np.linalg.norm(Rres[:, cols], axis=0) / bnorm[cols]
            done = relres[cols] <= tol
            active[cols[done]] = False
            cols = cols[~done]
            if cols.size == 0:
                break
            Zc = precond(Rres[:, cols]) if precond is not None else Rres[:, cols].copy()
            rz_new = np.einsum("ij,ij->j", Rres[:, cols], Zc)
            beta = rz_new / rz[cols]
            Pd[:, cols] = Zc + Pd[:, cols] * beta
            rz[cols] = rz_new
        if active.any() or updated.size == 0 or apply_exact is None:
            break
        # The recurrence drifts from B - A X, by far more than tol when
        # apply_A narrows its operands; only a fresh residual is trusted.
        Rres[:, updated] = B[:, updated] - apply_exact(X[:, updated], updated)
        rechecked = True
        relres[updated] = np.linalg.norm(Rres[:, updated], axis=0) / bnorm[updated]
        cols = updated[relres[updated] > tol]
        active[cols] = True
        if cols.size == 0 or restarts == _MAX_RESTARTS:
            break
        restarts += 1
        Zc = precond(Rres[:, cols]) if precond is not None else Rres[:, cols].copy()
        Pd[:, cols] = Zc
        rz[cols] = np.einsum("ij,ij->j", Rres[:, cols], Zc)
    # Not "no active column": a NaN residual compares False with tol and never becomes active.
    converged = bool(np.all(np.isfinite(relres) & (relres <= tol)))
    info = {"iterations": it, "relres": relres, "converged": converged, "rechecked": rechecked}
    return (X[:, 0] if vec else X), info

