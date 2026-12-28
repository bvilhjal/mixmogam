"""Marker-specific variance of a quantitative LOCO score.

Within stratum a, estimate the variance v_ja of marker j from dosage
dispersion about the stratum mean. Let Phi have unit diagonal and twice
kinship off diagonal. Under Cov(G_j) = diag(sqrt(v_j)) Phi diag(sqrt(v_j)),
a projected LOCO residual w gives score variance

    D_j = sum_ab sqrt(v_ja v_jb) w_a' Phi_ab w_b.

The small matrix in this sum depends on the chromosome and trait. Only
the standard deviations depend on the marker. Never form an n by n Phi.
BOLT-style inf and HRATT use D_j through its ratio to the pooled variance.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import warnings

import numpy as np

from ._fast import HAS_NUMBA

MAX_GROUPS = 32


def _partition(Q, groups, axis):
    if (groups is None) == (axis is None):
        raise ValueError("denominator='marker' needs exactly one of variance_groups or variance_axis")
    name = "variance_groups" if groups is not None else "variance_axis"
    a = np.asarray(groups if groups is not None else axis)
    if a.shape != (len(Q),):
        raise ValueError(f"{name} must have one value per sample")

    def require_contrast(x):
        z = x - x.mean()
        norm = np.linalg.norm(z)
        if not np.isfinite(norm) or norm == 0 or np.linalg.norm(z - Q @ (Q.T @ z)) > 1e-8 * norm:
            raise ValueError(f"include {name} in X (all group contrasts or the continuous axis)")

    if groups is not None:
        if a.dtype.kind in "biuf":
            if not np.isfinite(a).all():
                raise ValueError("variance_groups must be finite")
        elif a.dtype.kind not in "SUO" or not all(isinstance(s, (str, bytes)) and s.strip() for s in a):
            raise ValueError("variance_groups must contain numbers or nonempty strings")
        levels, codes = np.unique(a, return_inverse=True)
        if not 2 <= len(levels) <= MAX_GROUPS:
            raise ValueError(f"variance_groups needs 2 to {MAX_GROUPS} groups")
        for j in range(1, len(levels)):
            require_contrast(codes == j)
    else:
        if a.dtype.kind not in "iuf" or not np.isfinite(a).all():
            raise ValueError("variance_axis must contain finite numeric values")
        require_contrast(a.astype(float))
        # Keep equal axis values together. The middle rank, rather than a
        # quantile of the values, also handles a mass at either endpoint.
        _, inverse, count = np.unique(a, return_inverse=True, return_counts=True)
        bins = min(16, max(2, len(a) // 64))
        mid = (2 * count.cumsum() - count) * bins // (2 * len(a))
        _, codes = np.unique(mid[inverse], return_inverse=True)
    size = np.bincount(codes)
    if len(size) < 2 or np.any(size < 2):
        raise ValueError(f"{name} needs at least two strata with at least two samples each")
    return codes, size


if HAS_NUMBA:
    from numba import njit

    @njit(cache=True, nogil=True)
    def _count_rows(G, codes, counts):
        # Keep the active counters in cache on sample-major input.
        for start in range(0, G.shape[1], 64):
            for i in range(G.shape[0]):
                for j in range(start, min(start + 64, G.shape[1])):
                    counts[j, codes[i], G[i, j] & 3] += 1

    @njit(cache=True, nogil=True)
    def _count_columns(G, codes, counts):
        for j in range(G.shape[1]):
            for i in range(G.shape[0]):
                counts[j, codes[i], G[i, j] & 3] += 1


def _counts(calls, codes, k):
    """Genotype counts (variants, strata, call), missing calls last."""
    counts = np.zeros((calls.shape[1], k, 4), dtype=np.int64)
    if not HAS_NUMBA:
        for j, column in enumerate(calls.T):
            counts[j].flat[:] = np.bincount(4 * codes + (column & 3), minlength=4 * k)
    else:
        (_count_rows if calls.strides[1] == 1 else _count_columns)(calls, codes, counts)
    return counts


def _marker_sd(lg, codes, size, df):
    """One bounded pass over hard calls. Match the scan's no-call imputation.
    ``lg`` keeps the result for further traits with the same strata."""
    lg._check_source()
    kept = getattr(lg, "_strata", None)
    if kept is not None and np.array_equal(kept[0], codes) and np.array_equal(kept[1], df):
        return kept[2]
    sd = np.empty((lg.m, len(size)))
    # Limit decoded two-bit input to 2 MiB (at least one variant) per thread.
    block = min(2048, max(1, (2 << 20) // lg.n))

    def one(start):
        s = slice(start, min(start + block, lg.m))
        c0, c1, c2, missing = _counts(lg.gt.G[:, s], codes, len(size)).transpose(2, 0, 1)
        fill = lg.mean[s, None]
        mean = (c1 + 2 * c2 + missing * fill) / size
        ss = (c0 * mean**2 + c1 * (1 - mean)**2 + c2 * (2 - mean)**2
              + missing * (fill - mean)**2)
        sd[s] = np.sqrt(ss / df)

    with ThreadPoolExecutor(lg.n_threads) as pool:  # decoding and counting release the GIL
        list(pool.map(one, range(0, lg.m, block)))
    lg._strata = codes, df, sd
    return sd


def _dosage_sd(Z, codes, size, df):
    """The same for dosages, one column per variant."""
    sd = np.empty((Z.shape[1], len(size)))
    for a in range(len(size)):
        part = Z[codes == a]
        part -= part.mean(axis=0)
        sd[:, a] = np.sqrt(np.einsum("ij,ij->j", part, part) / df[a])
    return sd


@dataclass
class MarkerVariance:
    """Variance strata of the samples and the related pairs among them."""
    codes: np.ndarray
    size: np.ndarray
    df: np.ndarray
    pairs: tuple | None
    mode: str

    @classmethod
    def prepare(cls, Q, related, groups, axis):
        codes, size = _partition(Q, groups, axis)
        # E[sum_i (G_ij - mean_aj)^2] = v_ja tr((I - 11'/n_a) Phi_aa).
        df = size - 1.0
        pairs = None
        if related is not None:
            coo = related.upper.tocoo()
            i, j, r = coo.row, coo.col, coo.data
            within = codes[i] == codes[j]
            df -= 2 * np.bincount(codes[i[within]], r[within], minlength=len(size)) / size
            if np.any(df <= 64 * np.finfo(float).eps * size):
                raise ValueError("no positive genotype variance within a stratum, check relatedness")
            pairs = i, j, 2 * r, codes[i] * len(size) + codes[j]
        return cls(codes, size, df, pairs, "groups" if groups is not None else "axis")

    def state(self, W):
        """What a test needs besides the genotypes. ``energy`` holds, for each
        column w of the projected residuals, the sums of w_i Phi_ij w_j over
        i in stratum a and j in stratum b."""
        k = len(self.size)
        energy = np.empty((W.shape[1], k, k))
        for E, w in zip(energy, W.T):
            E[:] = np.diag(np.bincount(self.codes, w * w, minlength=k))
            if self.pairs is not None:
                i, j, twice_r, cell = self.pairs
                E += np.bincount(cell, twice_r * w[i] * w[j], minlength=k * k).reshape(k, k)
        return {"codes": self.codes, "size": self.size, "df": self.df, "energy": energy, "mode": self.mode}


def variance_ratio(sd, energy, groups, pooled):
    """D_j over the pooled variance ``pooled`` of each score, on the genotype
    scale of ``sd``. NaN where there is no test."""
    D = np.empty(len(sd))
    for g in np.unique(groups):
        j = np.flatnonzero(groups == g)
        # No BLAS: a value must not depend on how variants are split into blocks.
        D[j] = np.einsum("ij,ij->i", np.einsum("ij,jk->ik", sd[j], energy[g]), sd[j])
    tested = pooled > 0
    if np.any(tested & ~(np.isfinite(D) & (D >= 0))):
        raise ValueError("invalid marker variance, check strata and relatedness")
    if np.any(tested & (D == 0)):
        warnings.warn("markers with zero score variance within the variance strata have no test "
                      "or standard error", RuntimeWarning, stacklevel=3)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(tested & (D > 0), D / pooled, np.nan)
