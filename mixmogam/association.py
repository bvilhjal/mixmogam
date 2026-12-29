"""Genome-wide association scans with leave-one-chromosome-out by default.

:func:`gwas` is the recommended entry point. Every method tests each SNP
against a polygenic model built without its own chromosome (LOCO), which
avoids proximal contamination: with the tested SNP inside the kinship,
the exact EMMAX scan was deflated (lambda_GC 0.85 at n = 10,000 in the
2026-10-03 simulation study) and lost power.

Methods
-------
``"exact"``
    EMMAX with the kinship from all other groups and REML variance
    components refitted per LOCO group, through Cholesky factorizations of
    K_{-g} + delta I rather than an eigendecomposition; F tests on
    triangular-solve whitened SNPs. The gold standard for n up to a few
    thousand.
``"bolt-inf"``, ``"bolt"``, ``"hratt"``
    The two-step K-free statistics of :mod:`mixmogam.twostep`.
``"auto"``
    ``"exact"`` up to n = 5,000 and ``"hratt"`` above, or ``"bolt-inf"``
    above for several traits or ``denominator="spectral"``, and without
    Numba unless ``rust=True``.
"""

from __future__ import annotations

from functools import partial
from typing import Optional

import numpy as np

from scipy import linalg
from scipy.linalg.blas import dsyrk

from mixmogam._chol import BandREML, CholeskyREML, TridiagonalREML
from mixmogam._loco import loco_groups
from mixmogam._fast import HAS_NUMBA, standardize_block
from mixmogam.kinship import _mirror_upper
from mixmogam.lmm import _as_1d_float, _whitened_scan
from mixmogam.results import GwasResult

__all__ = ["gwas", "gwas_by_group", "loco_groups", "EXACT_N_AUTO"]

EXACT_N_AUTO = 5000


def _auto_method(n: int, inf: bool = False, rust: bool = False) -> str:
    """``method="auto"`` for ``n`` samples. ``inf`` marks a call with several
    traits or an option of BOLT-style inf. HRATT's sweeps need compiled code:
    without Numba (or ``rust``) they were 68 times slower on 1,000 x 20,000
    panels, against 5 for BOLT-style inf."""
    if n <= EXACT_N_AUTO:
        return "exact"
    return "hratt" if (HAS_NUMBA or rust) and not inf else "bolt-inf"


def _inf_options(kwargs) -> bool:
    """Options that BOLT-style inf applies to every scan. HRATT has no trait
    batches and uses the spectral denominator only under strong structure."""
    return "trait_batch_size" in kwargs or kwargs.get("denominator") == "spectral"


def _grm_sum(gt, idx: np.ndarray, block: int, dtype, n_threads: int = 1) -> np.ndarray:
    """sum_j z_j z_j' over sorted variants ``idx`` (called-only
    standardization, the convention of
    :func:`mixmogam.kinship.realized_relationship`), standardized by one
    fused kernel per block rather than float64 NumPy temporaries."""
    n = gt.n_samples
    S = np.zeros((n, n))
    for i in range(0, idx.size, block):
        take = idx[i : i + block]
        contiguous = take[-1] - take[0] + 1 == take.size
        g = gt.G[:, take[0] : take[-1] + 1] if contiguous else gt.G[:, take]
        Z = standardize_block(np.asarray(g), dtype, n_threads)
        S += Z @ Z.T
    return S


def _grm_direct(gt, idx: np.ndarray, n_threads: int = 1, block: int = 1024) -> np.ndarray:
    """:func:`_grm_sum` in float64 throughout: standardized float64 tiles of
    ``block`` variants, accumulated by symmetric rank-k updates (Fortran
    order), so no full float64 copy of the calls is held."""
    n = gt.n_samples
    S = np.zeros((n, n), order="F")
    for i in range(0, idx.size, block):
        take = idx[i : i + block]
        contiguous = take[-1] - take[0] + 1 == take.size
        g = gt.G[:, take[0] : take[-1] + 1] if contiguous else gt.G[:, take]
        S = dsyrk(1.0, standardize_block(np.asarray(g), np.float64, n_threads), beta=1.0, c=S,
                  lower=0, overwrite_c=1)
    return _mirror_upper(S)


class _Subset:
    """Variant subset view exposing ``iter_snp_blocks`` for LMM.scan."""

    def __init__(self, gt, idx, n_threads: int = 1):
        self.gt, self.idx, self.n_threads = gt, idx, n_threads

    def iter_snp_blocks(self, block=2048, dtype=np.float32, impute="mean"):
        return self.gt.iter_snp_blocks(block, dtype, impute, variant_indices=self.idx,
                                       n_threads=self.n_threads)


def _scale_k_inplace(K: np.ndarray) -> np.ndarray:
    """:func:`mixmogam.kinship.scale_k` without its two n x n temporaries."""
    n = K.shape[0]
    if not np.isfinite(K).all():
        raise ValueError("K must be a finite square matrix with at least two samples")
    K -= (K.sum() - np.trace(K)) / (n * (n - 1))
    dmean = np.trace(K) / n
    if dmean <= 0:
        raise ValueError("K has no positive variation to scale; check genotype polymorphism")
    K /= dmean
    return K


def _cholesky_scan_factors(reml, L: np.ndarray, dtype) -> dict:
    """:meth:`LMM._scan_factors` with W = L^-1, L L' = K + delta I."""
    if reml.n - reml.q - 1 <= 0:
        raise ValueError("association tests require positive residual degrees of freedom")
    W = linalg.solve_triangular(L, np.column_stack([reml.Q, reml.y0]), lower=True,
                                check_finite=False)
    Xt, yt = W[:, : reml.q].astype(dtype), W[:, reml.q].astype(dtype)
    Q = linalg.qr(Xt, mode="economic", check_finite=False)[0].astype(dtype, copy=False)
    r = yt - Q @ (Q.T @ yt)
    rss0 = float(r @ r)
    if rss0 <= np.finfo(dtype).tiny:
        raise ValueError("phenotype has no residual variation after covariate adjustment")
    return {"Q": Q, "r": r, "rss0": rss0, "df": reml.n - reml.q - 1}


def _gwas_exact(y, gt, X, loco: bool, max_loco_groups: int, block: int,
                dtype, kin_block: int = 4096, n_threads: int = 1,
                variance_solver: str = "cholesky") -> GwasResult:
    """Exact EMMAX with a REML refit per LOCO group, through Cholesky
    factorizations of K_{-g} + delta I (:mod:`mixmogam._chol`) rather than
    one eigendecomposition per group."""
    solver = {"cholesky": CholeskyREML, "tridiagonal": TridiagonalREML, "band": BandREML}[variance_solver]
    n, m = gt.n_samples, gt.n_variants
    groups, labels = (loco_groups(gt.chromosome, max_loco_groups) if loco
                      else (np.zeros(m, dtype=np.int64), [tuple(np.unique(gt.chromosome))]))
    all_idx = np.arange(m)
    if loco and len(labels) < 2:
        raise ValueError("LOCO needs variants on at least two chromosomes/groups")
    # Subtracting a group holding most markers from the total cancels nearly
    # all of it and can leave a complement that is not PSD. Such a complement,
    # like each of two groups' complements, is the sum over the other markers.
    sizes = np.bincount(groups, minlength=len(labels))
    direct = np.zeros(len(labels), dtype=bool)
    if loco:
        direct = (len(labels) == 2) | (2 * sizes > m)
    S_all = None if direct.all() else _grm_sum(gt, all_idx, kin_block, dtype, n_threads)
    p = np.full(m, np.nan)
    f = np.full(m, np.nan)
    beta = np.full(m, np.nan)
    se = np.full(m, np.nan)
    h2, delta, evaluations, multimodal = [], [], [], []
    for g in range(len(labels)):
        idx = np.nonzero(groups == g)[0]
        if direct[g]:
            K = _grm_direct(gt, np.nonzero(groups != g)[0], n_threads)
            K /= m - idx.size
        elif loco:
            K = S_all - _grm_sum(gt, idx, kin_block, dtype, n_threads)
            K /= m - idx.size
        else:
            K = S_all / m
        reml = solver(_scale_k_inplace(K), y, X)
        # Each fixed group gets the same search regardless of traversal order.
        fit = reml.fit()
        h2.append(fit["pseudo_heritability"])
        delta.append(fit["delta"])
        evaluations.append(fit["evaluations"])
        multimodal.append(fit["multimodal"])
        L = reml.factor()
        fac = _cholesky_scan_factors(reml, L, dtype)
        Ld = L if np.dtype(dtype) == np.float64 else L.astype(dtype, order="F")
        whiten = partial(linalg.solve_triangular, Ld, lower=True, check_finite=False)
        scan = _whitened_scan(whiten, fac, n, _Subset(gt, idx, n_threads), block, dtype,
                              with_betas=True)
        p[idx], f[idx] = scan["ps"], scan["f_stats"]
        beta[idx], se[idx] = scan["betas"], scan["ses"]
        del K, reml, L, Ld, whiten
    res = GwasResult(chromosome=np.asarray(gt.chromosome), position=np.asarray(gt.position),
                     p=p, variant_ids=np.asarray(gt.variant_ids), f_stat=f,
                     beta=beta, se=se, af=gt.allele_freqs(),
                     effect_allele=gt.allele1, other_allele=gt.allele2, n=n)
    res.extra.update({"method": "exact", "statistic": "F", "loco": loco, "n": n,
                      "n_loco_groups": len(labels), "loco_groups": labels,
                      "pseudo_heritability": np.array(h2), "delta": np.array(delta),
                      "variance_solver": variance_solver,
                      "reml_factorizations": np.array(evaluations),
                      "multimodal": np.array(multimodal)})
    return res


# Methods whose variational sweeps the Rust backend runs (rust=True).
_RUST_METHODS = ("hratt", "bolt")


def gwas(
    y,
    gt,
    X: Optional[np.ndarray] = None,
    method: str = "auto",
    loco: bool = True,
    max_loco_groups: int = 25,
    block: int = 2048,
    dtype=None,
    genome_build: Optional[str] = None,
    transform: Optional[str] = None,
    **kwargs,
) -> GwasResult | list[GwasResult]:
    """Mixed-model GWAS of phenotype ``y`` on genotypes ``gt``.

    Parameters
    ----------
    y : (n,) complete phenotype, or (n, traits) for BOLT-style inf. Multiple
        traits return one result per column and share genotype and REML work.
        ``trait_batch_size`` limits simultaneous trait vectors (default 8).
    gt : Genotypes (variants need chromosome labels for LOCO)
    X : covariates (an intercept is always included)
    method : "auto", "exact", "bolt-inf", "bolt" or "hratt" (module docstring)
    loco : leave-one-chromosome-out (only ``"exact"`` can switch it off)
    max_loco_groups : chromosomes beyond this are merged into contiguous
        groups of balanced size (BOLT-LMM's genome segments)
    genome_build : optional declared coordinate assembly (e.g. GRCh38 or
        TAIR10), preserved in the result and CSV; no coordinate conversion
    transform : ``"rank-normal"`` replaces a quantitative trait by rank-based
        normal scores adjusted for X (:func:`mixmogam.phenotypes.rank_normal`)
        before the scan, for every method. Extreme trait values then cannot
        carry the test of a low-count variant. Effects are in SD units of
        the transformed trait. Default None, with a warning when an extreme
        value could matter for the variants tested
    kwargs : passed to the two-step method (see :mod:`mixmogam.twostep`).
        Explicit ``method="bolt-inf", denominator="retrospective"`` enables
        experimental score calibration with optional external ``relatedness``
        pairs. ``denominator="marker"`` (``"bolt-inf"`` or ``"hratt"``) also
        needs ``variance_groups`` or ``variance_axis`` to estimate marker
        variance within strata.
        Include the group contrasts or continuous axis in X.
        See :func:`mixmogam.twostep.bolt_inf` for assumptions.
        ``n_threads`` is supported by ``"exact"`` and ``"hratt"``. For
        ``"exact"`` it decodes genotype blocks in parallel (Numba) with
        unchanged values (default 1). The only other ``"exact"`` option is
        ``variance_solver``: ``"cholesky"`` (default) factorizes
        K_{-g} + delta I densely at every likelihood evaluation of the REML
        search. ``"band"`` and ``"tridiagonal"`` reduce each group's kinship
        to band or tridiagonal form once and evaluate the same likelihoods by banded
        Cholesky factorizations, refactorizing densely only at the optimum
        for the scan. Likelihoods agree to about 1e-9. The faster solver
        depends on the panel and linear algebra library.
        ``extra["variance_solver"]`` records the choice. Binary
        (case-control) outcomes, ``trait="binary"``, sampling weights,
        ``sample_weights=w``, and the stage-1 predictor, ``stage1=``
        (see :mod:`mixmogam.stage1`), are HRATT options
        (``method="hratt"``). ``model_snps=`` (``"hm3"``, ``"auto"``, indices,
        a mask or variant IDs), ``model_snps_options=``, ``model_snps_include=``
        and ``model_snps_h2_check=`` fit HRATT's stage 1 on a variant subset
        (``model_snps_stream=`` keeps it on disk instead of in RAM)
        and test every variant (see :func:`mixmogam.twostep.hratt`). For
        human data with HapMap3 coverage use ``model_snps="hm3"`` (falls back
        to ``"auto"`` when the panel matches too few HapMap3 variants);
        with ``model_snps="hm3"``, a ``genome_build`` naming GRCh37/hg19 or
        GRCh38/hg38 sets the matching build unless the options give one.
        ``rust=True`` runs the variational sweeps of ``"hratt"`` and
        ``"bolt"`` in the optional Rust backend (:mod:`mixmogam._rust`); the
        result's ``extra["sweep_backend"]`` records the backend used during
        fitting, including model selection, or None if no sweep ran.
    """
    from mixmogam.results import _genome_build
    genome_build = _genome_build(genome_build)
    y = np.asarray(y, dtype=np.float64)
    if y.ndim not in (1, 2) or y.shape[0] != gt.n_samples or y.size == 0:
        raise ValueError("y and genotypes disagree on the sample count or are empty")
    many = y.ndim == 2 and y.shape[1] > 1
    if y.ndim == 2 and not many:
        y = y[:, 0]
    if gt.n_variants == 0:
        raise ValueError("GWAS requires at least one variant after filtering")
    if not isinstance(block, (int, np.integer)) or block <= 0:
        raise ValueError("block must be a positive integer")
    if not np.isfinite(y).all():
        raise ValueError("y contains NaN or infinite values; drop those samples first")
    denominator = kwargs.get("denominator")
    retro = denominator in ("retrospective", "marker")
    if denominator != "marker" and {"variance_axis", "variance_groups"} & kwargs.keys():
        raise ValueError("variance_axis and variance_groups require denominator='marker'")
    if denominator == "marker" and method not in ("bolt-inf", "hratt"):
        raise ValueError("denominator='marker' requires explicit method='hratt' or 'bolt-inf'")
    if denominator == "retrospective" and method != "bolt-inf":
        raise ValueError("denominator='retrospective' requires explicit method='bolt-inf'")
    hratt_only = sorted({"trait", "sample_weights", "spa_threshold", "spa_two_sided", "loco_folds",
                         "stage1", "stage1_kwargs", "model_snps", "model_snps_options",
                         "model_snps_include", "model_snps_h2_check", "model_snps_stream",
                         "relatedness_correction",
                         "relatedness_options"}
                        & set(kwargs))
    if not retro and method != "hratt" and {"relatedness", "relatedness_threshold"} & kwargs.keys():
        raise TypeError("relatedness requires method='hratt' or method='bolt-inf' "
                        "with denominator='retrospective' or 'marker'")
    if hratt_only and method != "hratt":
        raise TypeError(f"{', '.join(hratt_only)}: options of method='hratt' only "
                        f"(binary outcomes, sampling weights, stage-1 options "
                        f"and relatedness), not of method={method!r}")
    rust = kwargs.pop("rust", False)
    if not isinstance(rust, (bool, np.bool_)):
        raise TypeError("rust must be True or False")
    if method == "auto":
        method = _auto_method(gt.n_samples, many or _inf_options(kwargs), rust)
    if method in ("bolt-inf", "bolt") and "n_threads" in kwargs:
        raise TypeError(f"n_threads applies to method='exact' and method='hratt'; got method={method!r}")
    if rust and method not in _RUST_METHODS:
        raise ValueError(f"rust=True runs the variational sweeps of method='hratt' and "
                         f"method='bolt'; method={method!r} has none")
    if many and method != "bolt-inf":
        raise ValueError("multiple phenotype columns require method=bolt-inf")
    if transform is not None:
        from mixmogam.phenotypes import _transformed
        y = _transformed(y, X, transform, kwargs)

    def finish(result):
        for k, res in enumerate(result if many else [result]):
            res.genome_build = genome_build
            if transform is not None:
                res.extra["transform"] = transform
            elif kwargs.get("trait") != "binary" and kwargs.get("sample_weights") is None:
                from mixmogam.phenotypes import _warn_extreme_value
                _warn_extreme_value(y[:, k] if many else y, X, res.af, stacklevel=4)
        return result

    if method == "exact":
        n_threads = kwargs.pop("n_threads", 1)
        variance_solver = kwargs.pop("variance_solver", "cholesky")
        if kwargs:
            raise TypeError(f"unexpected options for method='exact': {', '.join(sorted(kwargs))}")
        if not (isinstance(n_threads, (int, np.integer)) and not isinstance(n_threads, bool)
                and n_threads == 1):
            from mixmogam._vb import _validate_n_threads
            n_threads = _validate_n_threads(n_threads)
        if variance_solver not in ("cholesky", "tridiagonal", "band"):
            raise ValueError(f"variance_solver must be 'cholesky', 'tridiagonal' or 'band', got {variance_solver!r}")
        dtype = np.float32 if dtype is None else dtype
        if np.dtype(dtype) not in (np.dtype(np.float32), np.dtype(np.float64)):
            raise ValueError("dtype must be float32 or float64")
        gt = gt.variant_major()
        return finish(_gwas_exact(y, gt, X, loco, max_loco_groups, block, dtype, n_threads=int(n_threads),
                                  variance_solver=variance_solver))
    if dtype is not None:
        raise TypeError("dtype is an exact-scan option; two-step methods decode their stored calls to float32")
    if "variance_solver" in kwargs:
        raise TypeError(f"variance_solver is an option of method='exact', not of method={method!r}")
    if not loco:
        raise ValueError(f"method {method!r} is LOCO by construction")
    from mixmogam import twostep

    fn = {"bolt-inf": twostep.bolt_inf, "bolt": twostep.bolt, "hratt": twostep.hratt}.get(method)
    if fn is None:
        raise ValueError(f"unknown method {method!r}")
    # One layout conversion is cheaper than striding through a sample-major
    # array on every genotype pass; the caller's container is not mutated.
    gt = gt.variant_major()
    if (isinstance(kwargs.get("model_snps"), str) and kwargs["model_snps"] == "hm3"
            and genome_build is not None):
        from mixmogam._hm3 import _BUILD_ALIAS
        b = _BUILD_ALIAS.get(genome_build.lower().replace("_", ""))
        opts = dict(kwargs.get("model_snps_options") or {})
        if b is not None and "build" not in opts:
            opts["build"] = b
            kwargs["model_snps_options"] = opts
    if method in _RUST_METHODS:
        kwargs["rust"] = bool(rust)
    return finish(fn(y, gt, X, max_loco_groups=max_loco_groups, block=block, **kwargs))


def _full_panel_pairs(spec, n: int):
    """Full-panel ``(i, j, r)`` arrays of an in-memory relatedness spec, or
    None for specs resolved per group (``"auto"``, file paths, None)."""
    from mixmogam._relatedness import Relatedness

    if isinstance(spec, Relatedness):
        if spec.n != n:
            raise ValueError(f"relatedness is for {spec.n} samples, the panel has {n}")
        u = spec.upper.tocoo()
        return u.row.astype(np.int64), u.col.astype(np.int64), u.data.copy()
    if isinstance(spec, (tuple, list)) and len(spec) == 3:
        i = np.asarray(spec[0], dtype=np.int64).ravel()
        j = np.asarray(spec[1], dtype=np.int64).ravel()
        r = np.asarray(spec[2], dtype=np.float64).ravel()
        if not (i.size == j.size == r.size):
            raise ValueError("relatedness pairs: i, j and r differ in length")
        if i.size and (min(i.min(), j.min()) < 0 or max(i.max(), j.max()) >= n):
            raise ValueError("relatedness pairs index samples outside 0..n-1")
        return i, j, r
    return None


def gwas_by_group(y, gt, groups, X: Optional[np.ndarray] = None, method: str = "auto",
                  **kwargs) -> dict:
    """Separate GWAS in two non-overlapping groups and a test of their difference.

    :func:`gwas` runs in each group with its own variance components, so the
    groups may differ in heritability and residual variance; the pooled
    interaction model of :func:`mixmogam.scan.scan_gxe` shares them. The
    per-group effects b0 and b1 show how an interaction arises: the same
    sign with different sizes, or opposite signs. The difference test
    z = (b1 - b0) / sqrt(se0^2 + se1^2) treats the two estimates as
    independent, which needs no relatives split across the groups. The
    difference inherits any bias the two estimates do not share: binary
    HRATT's one-step log odds ratios overstate larger effects more at low
    prevalence (design notes), so two groups of different prevalence differ
    even when the odds ratio does not (analytically about -0.10 in log odds
    at odds ratio 2, a 5% allele and prevalence 5% against 20%).

    Covariate columns constant within a group (such as the group indicator
    itself) are dropped in that group, where the intercept absorbs them.
    ``method="auto"`` is resolved once, from the larger group, so both groups
    use the same method. ``sample_weights`` (HRATT) are split with the
    samples. In-memory relatedness (a :class:`~mixmogam._relatedness.Relatedness`
    or ``(i, j, r)`` pairs in full-panel indices) is re-indexed into each
    group, dropping pairs with either sample outside it; ``relatedness="auto"``
    and pair-file paths are resolved within each group. Other options are
    passed to :func:`gwas` unchanged, except for ``variance_axis`` and
    ``variance_groups``, which are subset to the samples in each group.
    ``transform`` works within each group, so effects and their difference
    are then in each group's own SD units.

    Returns a dict with ``groups`` (the two labels, sorted), ``results``
    (one GwasResult per group, in that order) and ``difference``, a
    GwasResult with beta = b1 - b0, its standard error and the two-sided
    normal p-value. SNPs monomorphic in either group get NaN.
    """
    from scipy import stats

    y = _as_1d_float(y, "y")
    groups = np.asarray(groups)
    if groups.ndim == 2 and groups.shape[1] == 1:
        groups = groups[:, 0]
    if groups.ndim != 1:
        raise ValueError("groups must have one label per sample")
    if groups.size != y.size or y.size != gt.n_samples:
        raise ValueError("y, groups and genotypes disagree on the sample count")
    labels = np.unique(groups)
    if labels.size != 2:
        raise ValueError(f"groups must have exactly two levels, got {labels.size}")
    if X is not None:
        X = np.asarray(X, dtype=np.float64)
        X = X.reshape(-1, 1) if X.ndim == 1 else X
        if X.ndim != 2 or X.shape[0] != y.size:
            raise ValueError("X must be 1-D or 2-D with one row per sample")
        if not np.isfinite(X).all():
            raise ValueError("covariates X must be finite")
    members = [np.flatnonzero(groups == label) for label in labels]
    if method == "auto":
        if kwargs.get("denominator") == "marker":
            raise ValueError("denominator='marker' requires explicit method='hratt' or 'bolt-inf'")
        method = _auto_method(max(idx.size for idx in members), _inf_options(kwargs), bool(kwargs.get("rust")))
    weights = kwargs.pop("sample_weights", None)
    if weights is not None:
        weights = np.asarray(weights)
        if weights.shape != (gt.n_samples,):
            raise ValueError("sample_weights must hold one weight per sample")
    variance = {}
    for key in ("variance_groups", "variance_axis"):
        if kwargs.get(key) is not None:
            variance[key] = np.asarray(kwargs[key])
            if variance[key].shape != (gt.n_samples,):
                raise ValueError(f"{key} must have one value per sample")
    rel_pairs = _full_panel_pairs(kwargs.get("relatedness"), gt.n_samples)
    results = []
    for idx in members:
        Xg = None
        if X is not None:
            Xg = X[idx][:, np.ptp(X[idx], axis=0) > 0]
            Xg = Xg if Xg.shape[1] else None
        if weights is not None:
            kwargs["sample_weights"] = weights[idx]
        for key, values in variance.items():
            kwargs[key] = values[idx]
        if rel_pairs is not None:
            i, j, r = rel_pairs
            pos = np.full(gt.n_samples, -1, dtype=np.int64)
            pos[idx] = np.arange(idx.size)
            a, b = pos[i], pos[j]
            keep = (a >= 0) & (b >= 0)
            kwargs["relatedness"] = (a[keep], b[keep], r[keep])
        results.append(gwas(y[idx], gt.filter_samples(idx), X=Xg, method=method, **kwargs))
    r0, r1 = results
    beta = r1.beta - r0.beta
    se = np.hypot(r0.se, r1.se)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = 2 * stats.norm.sf(np.abs(beta / se))
    n = r0.n + r1.n if r0.n is not None and r1.n is not None else None
    diff_extra = {"groups": tuple(labels), "test": "wald, independent group effects"}
    if any(r.extra.get("effect_method") == "one-step-logistic" for r in (r0, r1)):
        diff_extra["effect_method"] = "one-step-logistic"
    if any(r.extra.get("trait") == "binary" for r in (r0, r1)):
        diff_extra["trait"] = "binary"
    if weights is not None or any(not r._export_headcount() for r in (r0, r1)):
        diff_extra["omit_headcount"] = True
    difference = GwasResult(
        chromosome=r0.chromosome, position=r0.position, p=p, variant_ids=r0.variant_ids,
        beta=beta, se=se, af=gt.allele_freqs(), effect_allele=r0.effect_allele,
        other_allele=r0.other_allele, n=n, genome_build=r0.genome_build,
        extra=diff_extra,
    )
    return {"groups": tuple(labels), "results": tuple(results), "difference": difference}
