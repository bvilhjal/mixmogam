"""In-sample LD scores and the LD Score regression intercept.

BOLT-LMM calibrates its Gaussian-mixture statistic so that the LD Score
regression intercept (Bulik-Sullivan et al. 2015) matches that of the
infinitesimal statistic, which is calibrated against the exact
prospective test. The intercept separates confounding-like inflation
(constant in LD) from polygenic signal (proportional to LD score).
"""

from __future__ import annotations

import numpy as np

__all__ = ["ld_scores", "ldsc_intercept", "ldsc_calibration_ratio"]


def _repair_products(lg, C, left, right):
    """Recompute pairs touching a small residual without subtracting Grams."""
    which = np.flatnonzero(lg._small_residual[left])
    tile = lg._tile_size()
    for i in range(0, which.size, tile):
        take = which[i:i + tile]
        Z = lg._projected64(left[take])
        for j in range(0, right.size, tile):
            part = slice(j, j + tile)
            C[take, part] = Z @ lg._projected64(right[part]).T


def ld_scores(lg, window_bp: int = 1_000_000, block: int = 128,
              max_memory_gib: float = 1.0) -> np.ndarray:
    """LD score of every variant from the standardized genotypes in ``lg``.

    l_j is the sum of bias-adjusted r^2 for same-chromosome variants within
    ``window_bp``. For independent isotropic residual directions in d
    dimensions, E[r^2] = 1/d. The adjustment (d r^2 - 1)/(d - 1)
    centers that null and leaves a perfect correlation at one. Weighted
    rows retain the historical n - 1 approximation, since their null
    directions need not be isotropic. Covariates leave products through the prepared
    coefficients, and each pair is credited once to both variants. A
    variant with no variance left after covariates has no correlations: it
    adds nothing to its neighbours' scores and its own score is NaN. Windows
    wider than the working-memory budget are decoded and multiplied in
    column chunks. ``max_memory_gib`` bounds the target block, decoded
    window, and their correlation workspaces conservatively; as elsewhere,
    one target block and one complete window row are the minimum allocation.
    Chunking changes neither the window definition nor the genotype values.
    A target block is multiplied by the union of its rows' windows, so a
    ``block`` that spans several windows computes pairs it then discards.
    """
    if (not isinstance(block, (int, np.integer)) or isinstance(block, (bool, np.bool_))
            or block < 1):
        raise ValueError("block must be a positive integer")
    if (not isinstance(max_memory_gib, (int, float, np.integer, np.floating))
            or isinstance(max_memory_gib, (bool, np.bool_))
            or not np.isfinite(max_memory_gib) or max_memory_gib <= 0):
        raise ValueError("max_memory_gib must be positive and finite")
    gt = lg.gt
    n = lg.n
    chrom = np.asarray(gt.chromosome)
    pos = np.asarray(gt.position, dtype=np.int64)
    coef = lg._projection
    q = coef.shape[1]
    d = n - max(q, 1)  # With no explicit Q, standardization still centers.
    if d <= 1:
        raise ValueError("LD scores need at least two residual dimensions")
    if lg.row_scale is not None:
        d = n - 1
    out = np.zeros(lg.m)
    budget = int(max_memory_gib * 1024**3)
    row_bytes = max(n * lg.dtype.itemsize, 1)
    if lg._small_residual is not None:
        row_bytes += 8 * n  # one direct float64 residual per decoded row at most
    # Reserve about a quarter of the budget for the target rows. Correlation
    # tiles below conservatively charge 64 float64 bytes per target variant.
    work_block = max(1, min(block, budget // (4 * row_bytes)))
    for c in np.unique(chrom):
        idx = np.flatnonzero(chrom == c)
        idx = idx[np.argsort(pos[idx], kind="stable")]
        p_c = pos[idx]
        norms = lg.zz[idx] / n
        starts = np.arange(0, idx.size, work_block)
        stops = np.minimum(starts + work_block, idx.size)
        highs = np.searchsorted(p_c, p_c[stops - 1] + window_bp, side="right")
        widest = int(np.max(highs - starts)) if starts.size else 0
        target_bytes = min(work_block, max(idx.size, 1)) * row_bytes
        tile_rows = min(work_block, max(idx.size, 1))
        bytes_per_window_row = row_bytes + 64 * tile_rows
        capacity = max(1, (budget - target_bytes) // max(bytes_per_window_row, 1))
        rows = np.empty((min(max(widest, 1), capacity), n), dtype=lg.dtype)
        for s, e, hi in zip(starts, stops, highs):
            target = lg._decode(idx[s:e])
            for a in range(s, hi, capacity):
                b = min(a + capacity, hi)
                window = rows[: b - a]
                lg._decode(idx[a:b], out=window)
                C = (target @ window.T).astype(np.float64)
                if q:
                    C -= coef[idx[s:e]] @ coef[idx[a:b]].T
                if lg._small_residual is not None:
                    _repair_products(lg, C, idx[s:e], idx[a:b])
                    _repair_products(lg, C.T, idx[a:b], idx[s:e])
                C /= n
                denom = np.sqrt(np.outer(norms[s:e], norms[a:b]))
                r2 = (C / np.where(denom > 0, denom, 1.0)) ** 2
                r2_adj = r2 - (1.0 - r2) / (d - 1)
                # A pair with a zero-variance variant has no r^2 to adjust:
                # counting it as 0 would still subtract 1 / (d - 1).
                near = (np.abs(p_c[s:e, None] - p_c[None, a:b]) <= window_bp) & (denom > 0)
                r2_adj = np.where(near, r2_adj, 0.0)
                out[idx[s:e]] += r2_adj.sum(axis=1)
                # Pairs inside the target block already occur in both target
                # rows. Credit only columns beyond it to the later variants.
                later = max(a, e)
                if b > later:
                    out[idx[later:b]] += r2_adj[:, later - a :].sum(axis=0)
    out[~(lg.zz > 0)] = np.nan
    return out


def _wls_2x2(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[float, float]:
    """Weighted linear regression y ~ a + b x; returns (nan, nan) if rank-deficient."""
    sw = float(np.sum(w))
    if not (np.isfinite(sw) and sw > 0):
        return float("nan"), float("nan")
    # Center before forming products. The normal-equation determinant
    # subtracts nearly equal numbers when the weighted LD scores cluster.
    xm, ym = (w @ x) / sw, (w @ y) / sw
    dx = x - xm
    wx = w * dx
    ss = wx @ dx
    if not (np.isfinite(ss) and ss > 1e-12 * sw * xm * xm):
        return float("nan"), float("nan")
    b = float(wx @ (y - ym) / ss)
    a = float(ym - b * xm)
    if not (np.isfinite(a) and np.isfinite(b)):
        return float("nan"), float("nan")
    return a, b


def _ldsc_fit(x: np.ndarray, y: np.ndarray, n_iter: int) -> tuple[float, float]:
    if x.size < 2:
        return float("nan"), float("nan")
    a, b = _wls_2x2(x, y, 1.0 / x)
    if not np.isfinite(a):
        return float("nan"), float("nan")
    for _ in range(n_iter):
        pred = np.maximum(a + b * x, 1e-3)
        a, b = _wls_2x2(x, y, 1.0 / (x * pred * pred))
        if not np.isfinite(a):
            return float("nan"), float("nan")
    return a, b


def ldsc_intercept(chi2: np.ndarray, ldscore: np.ndarray, n: int,
                   max_chi2: float | None = None, n_iter: int = 2) -> dict:
    """Weighted LD Score regression of chi2 on LD score; returns the fit.

    E[chi2_j] = a + (n h2 / M) l_j. Weights follow LDSC: 1 / (l_j
    (a + n h2 l_j / M)^2) from the previous iterate (heteroscedasticity
    and LD redundancy), with l_j floored at 1. Variants with chi2 outside
    ``[0, max_chi2]`` (default max(80, 0.001 n)) are excluded, as in LDSC.
    Returns ``usable=False`` with NaN coefficients when fewer than two
    usable variants remain or the weighted design is rank-deficient.
    """
    chi2 = np.asarray(chi2, dtype=np.float64)
    l = np.asarray(ldscore, dtype=np.float64)
    if l.ndim != 1 or chi2.shape != l.shape:
        raise ValueError("chi2 and ldscore must be matching vectors")
    if max_chi2 is None:
        max_chi2 = max(80.0, 0.001 * n)
    ok = np.isfinite(chi2) & np.isfinite(l) & (chi2 >= 0.0) & (chi2 <= max_chi2)
    x, y = np.maximum(l[ok], 1.0), chi2[ok]
    a, b = _ldsc_fit(x, y, n_iter)
    usable = bool(np.isfinite(a) and np.isfinite(b))
    return {"intercept": a, "slope": b, "n_used": int(ok.sum()),
            "mean_chi2": float(y.mean()) if y.size else float("nan"),
            "usable": usable}


def ldsc_calibration_ratio(
    chi2_inf: np.ndarray,
    chi2_mix: np.ndarray,
    ldscore: np.ndarray,
    n: int,
    *,
    groups: np.ndarray | None = None,
    position: np.ndarray | None = None,
    max_chi2: float | None = None,
    n_iter: int = 2,
    n_blocks: int = 200,
    min_blocks: int = 10,
    min_block_snps: int = 20,
    min_intercept_z: float = 2.0,
    max_ratio_rel_se: float = 0.20,
) -> dict:
    """Estimate and block-jackknife-validate the LDSC intercept ratio a_mix / a_inf.

    Pass chromosome labels as ``groups`` and within-chromosome coordinates
    as ``position``. Omitted keys preserve input order within ties. Each fit
    keeps its own chi-square filter. Only variants usable in both fits
    count toward the minimum number of SNPs per block. With ``position``
    given, variants at one chromosome and position stay in one block, and
    fewer than ``min_blocks`` such blocks make the ratio unusable.

    Contiguous delete-one-block jackknife replicates in genomic order check
    that both regressions are full-rank, both intercepts stay strictly
    positive and reliably separated from zero, and the ratio itself has
    bounded relative standard error.
    """
    c_inf = np.asarray(chi2_inf, dtype=np.float64)
    c_mix = np.asarray(chi2_mix, dtype=np.float64)
    l = np.asarray(ldscore, dtype=np.float64)
    if l.ndim != 1 or any(np.shape(v) != l.shape for v in (c_inf, c_mix, groups, position)
                          if v is not None):
        raise ValueError("statistics, LD scores and genomic coordinates must be matching vectors")
    if min_blocks < 2 or min_block_snps < 1 or n_blocks < 2:
        raise ValueError("LDSC jackknife needs at least two blocks and one variant per block")
    if max_chi2 is None:
        max_chi2 = max(80.0, 0.001 * n)
    ok_inf = np.isfinite(c_inf) & np.isfinite(l) & (c_inf >= 0.0) & (c_inf <= max_chi2)
    ok_mix = np.isfinite(c_mix) & np.isfinite(l) & (c_mix >= 0.0) & (c_mix <= max_chi2)
    l = np.maximum(l, 1.0)
    a_inf, _ = _ldsc_fit(l[ok_inf], c_inf[ok_inf], n_iter)
    a_mix, _ = _ldsc_fit(l[ok_mix], c_mix[ok_mix], n_iter)
    out = {
        "usable": False,
        "reason": "",
        "calibration": float("nan"),
        "calibration_se": float("nan"),
        "intercept_inf": a_inf,
        "intercept_inf_se": float("nan"),
        "intercept_mix": a_mix,
        "intercept_mix_se": float("nan"),
        "n_blocks": 0,
        "n_used_inf": int(ok_inf.sum()),
        "n_used_mix": int(ok_mix.sum()),
    }
    if not (np.isfinite(a_inf) and np.isfinite(a_mix)):
        out["reason"] = "LDSC regression is rank-deficient or has too few usable variants"
        return out
    if not (a_inf > 0.0 and a_mix > 0.0):
        out["reason"] = (f"non-positive LDSC intercept (inf={a_inf:.4g}, "
                         f"mixture={a_mix:.4g})")
        return out
    paired = ok_inf & ok_mix
    m = int(paired.sum())
    B = min(int(n_blocks), m // int(min_block_snps))
    if B < min_blocks:
        out["reason"] = f"too few paired variants ({m}) for {min_blocks}-block LDSC jackknife"
        return out
    keys = tuple(np.asarray(v) for v in (position, groups) if v is not None)
    order = np.lexsort(keys) if keys else np.arange(l.size)
    po = paired[order]
    # Use the same genomic cuts in both regressions, including singly
    # eligible variants in the deletion for their own genomic interval.
    cuts = np.flatnonzero(po)[np.arange(1, B) * m // B]
    if position is not None:
        # Rows at one locus are not independent replicates. Move each cut
        # back to the first row of its locus, then drop cuts that would leave
        # a block with fewer than min_block_snps paired variants.
        first = np.zeros(l.size, dtype=bool)
        first[0] = True
        for k in keys:
            k = k[order]
            first[1:] |= k[1:] != k[:-1]
        cuts = np.maximum.accumulate(np.where(first, np.arange(l.size), 0))[cuts]
        before = np.cumsum(po) - po
        kept = [0]
        for c in cuts:
            if before[c] - before[kept[-1]] >= min_block_snps and m - before[c] >= min_block_snps:
                kept.append(c)
        cuts = np.array(kept[1:], dtype=np.int64)
        B = cuts.size + 1
        if B < min_blocks:
            out["reason"] = (f"too few LDSC jackknife blocks ({B} < {min_blocks}) "
                             "with each position in one block")
            return out
    edges = np.r_[0, cuts, l.size]
    lo, ci, oi = l[order], c_inf[order], ok_inf[order]
    cm, om = c_mix[order], ok_mix[order]
    ji = np.empty(B, dtype=np.float64)
    jm = np.empty(B, dtype=np.float64)
    for b in range(B):
        s, e = edges[b], edges[b + 1]
        mi = oi.copy()
        mi[s:e] = False
        mm = om.copy()
        mm[s:e] = False
        ji[b], _ = _ldsc_fit(lo[mi], ci[mi], n_iter)
        jm[b], _ = _ldsc_fit(lo[mm], cm[mm], n_iter)
    out["n_blocks"] = B
    if not (np.all(np.isfinite(ji)) and np.all(np.isfinite(jm))):
        out["reason"] = "leave-one-block LDSC regression is rank-deficient"
        return out
    se_i = float(np.sqrt((B - 1) / B * np.sum((ji - ji.mean()) ** 2)))
    se_m = float(np.sqrt((B - 1) / B * np.sum((jm - jm.mean()) ** 2)))
    out["intercept_inf_se"] = se_i
    out["intercept_mix_se"] = se_m
    if not (np.all(ji > 0.0) and np.all(jm > 0.0)):
        out["reason"] = "leave-one-block LDSC intercept crossed zero"
        return out
    j_rat = jm / ji
    se_c = float(np.sqrt((B - 1) / B * np.sum((j_rat - j_rat.mean()) ** 2)))
    c = float(a_mix / a_inf)
    out["calibration_se"] = se_c
    if not (np.isfinite(c) and c > 0.0 and np.isfinite(se_c)):
        out["reason"] = "non-finite or non-positive LDSC calibration ratio"
        return out
    if a_inf <= min_intercept_z * se_i or a_mix <= min_intercept_z * se_m:
        z_i = a_inf / se_i if se_i > 0 else float("inf")
        z_m = a_mix / se_m if se_m > 0 else float("inf")
        out["reason"] = (f"LDSC intercept not reliably positive "
                         f"(z_inf={z_i:.2f}, z_mix={z_m:.2f} < {min_intercept_z:g})")
        return out
    if se_c > max_ratio_rel_se * c:
        out["reason"] = (f"LDSC calibration ratio unstable "
                         f"(se/c={se_c / c:.2f} > {max_ratio_rel_se:g})")
        return out
    out.update({"usable": True, "reason": "ok", "calibration": c})
    return out
