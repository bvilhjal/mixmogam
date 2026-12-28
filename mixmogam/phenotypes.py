"""Phenotype container with the v1 transformation suite, and a rank transform."""

from __future__ import annotations

from typing import Callable, Dict, Optional, Sequence
import warnings

import numpy as np
from scipy import linalg, special, stats

__all__ = ["Phenotypes", "rank_normal"]


def _anscombe(x):
    return 2.0 * np.sqrt(x + 3.0 / 8.0)


def _arcsin_sqrt(x):
    return np.arcsin(np.sqrt(np.clip(x, 0, 1)))


_TRANSFORMS: Dict[str, Callable] = {
    "identity": lambda x: x,
    "log": np.log,
    "sqrt": np.sqrt,
    "sqr": np.square,
    "exp": np.exp,
    "anscombe": _anscombe,
    "arcsin_sqrt": _arcsin_sqrt,
}


def _normal_scores(v):
    return special.ndtri((stats.rankdata(v) - 0.375) / (v.size + 0.25))


def _relative_sd(r, Q):
    """SD of ``r``, up to a constant, as a log-linear function of the covariates ``Q``."""
    r2 = r * r
    center = np.log(np.mean(r2))
    eta = np.full(r.size, center)
    # Fisher scoring for a gamma likelihood with a log link. A covariate
    # that fits someone exactly has no finite optimum, hence the limits.
    for _ in range(50):
        step = eta + r2 * np.exp(-eta) - 1.0
        step = np.clip(Q @ (Q.T @ step), center - 4.0, center + 4.0)
        change, eta = np.max(np.abs(step - eta)), step
        if change < 1e-6:
            break
    d = eta - np.mean(eta)
    # Under equal variance |d|^2 is phi (q - 1) on average. Shrink by that
    # share, which leaves little noise from covariates without an effect.
    phi = np.mean((r2 * np.exp(-eta) - 1.0) ** 2)
    noise, signal = phi * (Q.shape[1] - 1), float(d @ d)
    return np.exp(0.5 * d * (1.0 - noise / signal)) if signal > noise else np.ones(r.size)


def rank_normal(y, X=None):
    """Rank-based normal scores of a quantitative trait, adjusted for covariates.

    1. Replace the trait by the normal scores of its ranks and project out
       ``X`` (an intercept is added).
    2. Divide by an SD that may differ along the covariates.
    3. Take normal scores again and project out ``X`` again.

    Extreme values end near the largest of n normal scores (3.4 SD for 2,000
    people, 4.7 for 500,000), so one person cannot carry the test of a
    low-count variant. Groups with different trait variances end on one
    scale if ``X`` tells them apart. Ranking before the first covariate fit
    keeps extreme values out of that fit.

    ``y`` is (n,) or (n, traits) and finite. The result has the same shape.
    Effects estimated from it are in SD units of the transformed trait.
    """
    from mixmogam.lmm import _design_matrix

    y = np.asarray(y, dtype=np.float64)
    if y.ndim not in (1, 2) or not np.isfinite(y).all():
        raise ValueError("y must hold finite values, one row per sample")
    Q = linalg.qr(_design_matrix(X, y.shape[0], add_intercept=True), mode="economic")[0]
    out = np.empty((y.shape[0], y.size // y.shape[0]))
    for k, trait in enumerate(y.reshape(out.shape).T):
        if np.unique(trait).size < 3:
            raise ValueError("a rank transform needs a trait with at least three distinct values")
        if np.linalg.norm(trait - Q @ (Q.T @ trait)) <= 10 * np.finfo(float).eps * np.linalg.norm(trait):
            raise ValueError("phenotype has no residual variation after covariate adjustment")
        r = _normal_scores(trait)
        r -= Q @ (Q.T @ r)
        # Rounding keeps people with equal traits and covariates tied.
        r = _normal_scores(np.round(r / _relative_sd(r, Q), 10))
        out[:, k] = r - Q @ (Q.T @ r)
    return out.reshape(y.shape)


def _transformed(y, X, name, options):
    """The ``transform=`` option of :func:`mixmogam.gwas` and step 1 of HRATT."""
    if name != "rank-normal":
        raise ValueError(f"unknown transform {name!r}, use 'rank-normal'")
    if options.get("trait") == "binary" or options.get("sample_weights") is not None:
        raise ValueError("transform='rank-normal' is for quantitative traits without sampling weights")
    return rank_normal(y, X)


def _warn_extreme_value(y, X, af=None, stacklevel=3):
    """Warn when one value could decide the test of a low-count variant.

    With k carriers, the one with the largest residual (``size`` SD) shifts z
    by size / sqrt(k). ``af`` holds the tested allele frequencies, if known.
    """
    from mixmogam.lmm import _design_matrix

    D = _design_matrix(X, y.size, add_intercept=True)
    r = y - D @ np.linalg.lstsq(D, y, rcond=None)[0]
    size = np.max(np.abs(r)) / np.sqrt(r @ r / (y.size - D.shape[1]))
    # Normal residuals get here in one scan out of a thousand.
    if not 2 * y.size * stats.norm.sf(size) < 1e-3:
        return
    subject = "variants"
    if af is not None:
        count = 2 * y.size * np.minimum(af, 1 - np.asarray(af))
        low = np.count_nonzero((count > 0) & (count < size**2))
        if not low:
            return
        subject = f"{low:,} variants"
    warnings.warn(
        f"the largest trait residual is {size:.1f} SD (n = {y.size:,}). In {subject} with fewer than "
        f"{size**2:,.0f} minor alleles one carrier with that value shifts z by more than 1, and p-values "
        "can be far too small. transform='rank-normal' (CLI --transform rank-normal) limits such values",
        RuntimeWarning, stacklevel=stacklevel)


class Phenotypes:
    """Named traits over a shared sample axis with tracked transformations.

    ``data[pid]`` holds ``{"values": float array, "transformation": str,
    "raw_values": array or None}``. Values may contain NaN (missing).
    ``replicates`` is None unless you assign one group label per row, for
    :meth:`convert_to_averages`. :func:`mixmogam.io.phenofile.read_phenotypes`
    never sets it and rejects repeated samples.
    """

    def __init__(self, sample_ids: Sequence[str]):
        self.sample_ids = np.asarray(sample_ids)
        self.data: Dict[str, dict] = {}
        self.replicates: Optional[np.ndarray] = None

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------

    def add(self, pid: str, values) -> None:
        """Add or replace trait ``pid``: one value per sample, NaN if missing."""
        values = np.asarray(values, dtype=np.float64).ravel()
        if values.size != self.sample_ids.size:
            raise ValueError(
                f"trait {pid!r}: {values.size} values for "
                f"{self.sample_ids.size} samples"
            )
        self.data[pid] = {"values": values, "transformation": "identity",
                          "raw_values": None}

    def __contains__(self, pid: str) -> bool:
        return pid in self.data

    def __len__(self) -> int:
        return len(self.data)

    def pids(self):
        """Trait names, in the order they were added."""
        return list(self.data.keys())

    # ------------------------------------------------------------------
    # Access and alignment
    # ------------------------------------------------------------------

    def values(self, pid: str) -> np.ndarray:
        """Current values of trait ``pid``, after any transformation."""
        return self.data[pid]["values"]

    def transformation(self, pid: str) -> str:
        """The last transformation applied to ``pid`` ("identity" if none)."""
        return self.data[pid]["transformation"]

    def complete(self, pid: str):
        """(sample_ids, values) restricted to non-missing entries."""
        v = self.values(pid)
        ok = np.isfinite(v)
        return self.sample_ids[ok], v[ok]

    def align(self, sample_ids: Sequence[str], pid: str):
        """Values for ``sample_ids`` (NaN where absent or missing)."""
        if np.unique(self.sample_ids).size != self.sample_ids.size:
            raise ValueError("duplicate sample IDs; aggregate replicates before alignment")
        order = {s: i for i, s in enumerate(self.sample_ids)}
        out = np.full(len(sample_ids), np.nan)
        for j, s in enumerate(sample_ids):
            if s in order:
                out[j] = self.values(pid)[order[s]]
        return out

    # ------------------------------------------------------------------
    # Transformations
    # ------------------------------------------------------------------

    def transform(self, pid: str, name: str, revert: bool = False) -> None:
        """Apply transformation ``name`` to the non-missing values of ``pid``.

        Transformations stack. ``revert=True`` instead restores the
        untransformed values (``name`` must still be a listed transformation).
        """
        if name not in _TRANSFORMS:
            raise ValueError(f"unknown transformation {name!r}")
        rec = self.data[pid]
        fwd = _TRANSFORMS[name]
        if revert:
            if rec["raw_values"] is None:
                raise ValueError(f"trait {pid!r} has no transformation to revert")
            rec["values"] = rec["raw_values"]
            rec["raw_values"] = None
            rec["transformation"] = "identity"
        else:
            if rec["raw_values"] is None:  # keep the untransformed values
                rec["raw_values"] = rec["values"].copy()
            v = rec["values"]
            ok = np.isfinite(v)
            out = v.copy()
            out[ok] = fwd(v[ok])
            rec["values"] = out
            rec["transformation"] = name

    def box_cox(self, pid: str, lam: Optional[float] = None) -> float:
        """Box-Cox with lambda chosen by Shapiro-Wilk normality (v1 style)."""
        rec = self.data[pid]
        v = rec["values"]
        ok = np.isfinite(v) & (v > 0)
        if not ok.all():
            raise ValueError("box_cox requires positive, complete values")
        if lam is None:
            lams = np.linspace(-2, 2, 41)
            best, best_p = 0.0, -np.inf
            for l in lams:
                t = self._bc(v, l)
                p = stats.shapiro(t).pvalue
                if p > best_p:
                    best, best_p = l, p
            lam = float(best)
        if rec["raw_values"] is None:
            rec["raw_values"] = rec["values"].copy()
        rec["values"] = self._bc(v, lam)
        rec["transformation"] = f"box_cox({lam:.3f})"
        return lam

    @staticmethod
    def _bc(x, lam):
        if abs(lam) < 1e-8:
            return np.log(x)
        return (np.power(x, lam) - 1.0) / lam

    def most_normal(self, pid: str) -> str:
        """Apply the most-normalizing transform from the standard set.

        Candidates are restricted to their domains; arcsin_sqrt requires
        values in [0, 1]. Constant transforms are excluded.
        """
        rec = self.data[pid]
        v = rec["values"]
        ok = np.isfinite(v)
        pos = v[ok]
        candidates = ["identity"]
        if pos.size < 3 or np.ptp(pos) == 0:
            return "identity"
        if (pos > 0).all():
            candidates += ["log"]
        if (pos >= 0).all():
            candidates += ["sqrt", "anscombe"]
            if (pos <= 1).all():
                candidates += ["arcsin_sqrt"]
        best, best_p = "identity", -np.inf
        for name in candidates:
            fwd = _TRANSFORMS[name]
            try:
                t = fwd(pos)
            except ValueError:
                continue
            if not np.isfinite(t).all() or np.ptp(t) == 0:
                continue
            p = stats.shapiro(t).pvalue
            if p > best_p:
                best, best_p = name, p
        if best != "identity":
            self.transform(pid, best)
        return best

    # ------------------------------------------------------------------
    # Replicates / incidence
    # ------------------------------------------------------------------

    def convert_to_averages(self, pid: str) -> None:
        """Average a single untransformed trait over the groups in
        ``replicates``, which you assign first (file readers do not).

        Multiple traits share a sample axis and cannot be shortened one
        at a time. Aggregate those inputs explicitly before construction.
        """
        if self.replicates is None:
            raise ValueError("no replicate ids recorded")
        if len(self.data) != 1 or self.data[pid]["raw_values"] is not None:
            raise ValueError("replicate averaging requires a single untransformed trait")
        v = self.values(pid)
        reps = self.replicates
        uniq, inv = np.unique(reps, return_inverse=True)
        sums = np.bincount(inv, weights=np.where(np.isfinite(v), v, 0.0))
        cnts = np.bincount(inv, weights=np.isfinite(v).astype(float))
        with np.errstate(invalid="ignore", divide="ignore"):
            means = np.where(cnts > 0, sums / np.maximum(cnts, 1), np.nan)
        keep = np.ones(self.sample_ids.size, dtype=bool)
        first = {}
        for i, u in enumerate(inv):
            if u not in first:
                first[u] = i
            else:
                keep[i] = False
        rec = self.data[pid]
        rec["values"] = means[inv[keep]]
        self.sample_ids = self.sample_ids[keep]
        self.replicates = None
