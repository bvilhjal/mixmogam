"""Regression tests for the 14 December 2026 methods and code reviews."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy import linalg, optimize, stats

from mixmogam import Dosages, Genotypes, LMM, gwas
from mixmogam.association import gwas_by_group
from mixmogam.ldscore import ldsc_intercept
from mixmogam.results import GwasResult
from mixmogam.scan import fit_two_kinships, permutation_min_p, scan_gxe
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2
from mixmogam.stepwise import mlmm


def _m1_stress_panel(seed: int, n: int, blocks: int, h: float):
    rng = np.random.default_rng(seed)
    sizes = np.resize([4, 8], blocks)
    ix = np.repeat(np.arange(blocks), sizes)
    m = len(ix)
    G = np.zeros((n, m), np.int8)
    for _ in range(2):
        H = rng.binomial(1, 0.35, (n, blocks)).astype(np.int8)
        G += np.where(rng.random((n, m)) < 0.8, H[:, ix], (rng.random((n, m)) < 0.35).astype(np.int8))
    c = 1 + ix // (blocks // 3)
    gt = Genotypes(G, chromosome=c, position=np.arange(m) * 500)
    idx = np.cumsum(sizes)[1:16:2] - 1
    score = G[:, idx] @ rng.choice([-1.0, 1.0], len(idx))
    y = np.sqrt(h) * score / score.std() + np.sqrt(1.0 - h) * rng.normal(size=n)
    return gt, y, c > 1


@pytest.mark.numba
def test_m1_bolt_mixture_calibration_rejects_unstable_intercepts():
    # Rank-deficient / empty LDSC regression must not fabricate a finite intercept.
    degenerate = ldsc_intercept(np.array([1.0, 2.0, 3.0]), np.array([1.0, 1.0, 1.0]), 500)
    assert not np.isfinite(degenerate["intercept"])
    assert not degenerate["usable"]

    # Both negative-intercept (n=1200, seed=48) and positive-but-unstable (n=600, seed=48)
    # panels must warn and fall back to bolt-inf rather than emit negative chi2 or false hits.
    for n, blocks, seed in [(1200, 180, 48), (600, 90, 48)]:
        gt, y, neutral = _m1_stress_panel(seed, n, blocks, 0.13)
        inf = gwas(y, gt, method="bolt-inf")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = gwas(y, gt, method="bolt")
        assert np.all(res.f_stat[np.isfinite(res.f_stat)] >= 0.0)
        assert not res.extra["use_mixture"]
        assert any("LDSC" in str(w.message) or "calibration" in str(w.message) for w in caught)
        np.testing.assert_array_equal(res.f_stat, inf.f_stat)
        np.testing.assert_array_equal(res.p, inf.p)
        assert int((res.p[neutral] < 5e-8).sum()) == 0


def test_bolt_jackknife_uses_chromosome_positions_even_when_loco_merges_groups():
    gt, y, _ = _m1_stress_panel(6, 600, 90, 0.13)
    # Moving the origin on each chromosome preserves every within-chromosome
    # distance. Sorting on merged LOCO labels would interleave chromosomes 2 and 3.
    reset = Genotypes(gt.G, chromosome=gt.chromosome, position=gt.position % 90_000)
    with pytest.warns(RuntimeWarning, match="calibration rejected"):
        a = gwas(y, gt, method="bolt", max_loco_groups=2)
    with pytest.warns(RuntimeWarning, match="calibration rejected"):
        b = gwas(y, reset, method="bolt", max_loco_groups=2)
    assert a.extra["calibration_se"] > 0
    assert b.extra["calibration_se"] == pytest.approx(a.extra["calibration_se"])


def _m2_oracle(G, y, on):
    n = len(y)
    U = linalg.null_space(np.ones((1, n)))
    S = G[:, ~on]
    Z = (S - S.mean(0)) / np.maximum(S.std(0), 1e-10)
    Z = U.T @ Z
    K = Z @ Z.T
    K *= (n - 1) / np.trace(K)
    lam, eig = np.linalg.eigh(K)
    yy = eig.T @ U.T @ y
    g = eig.T @ U.T @ G[:, on]

    def ll(x):
        a = lam + np.exp(x)
        return -0.5 * (np.log(a).sum() + (n - 1) * (1 + np.log(2 * np.pi * np.sum(yy**2 / a) / (n - 1))))

    grid = np.linspace(-10, 10, 2001)
    vals = np.array([ll(x) for x in grid])
    loc = np.flatnonzero((vals[1:-1] > vals[:-2]) & (vals[1:-1] > vals[2:])) + 1
    opts = [-10.0, 10.0] + [
        optimize.minimize_scalar(lambda x: -ll(x), bounds=(grid[j - 1], grid[j + 1]),
                                 method="bounded", options={"xatol": 1e-10}).x
        for j in loc
    ]
    x = max(opts, key=ll)
    w = 1.0 / (lam + np.exp(x))
    red = ((w * yy) @ g) ** 2 / (w @ (g * g))
    p = stats.f.sf((n - 2) * red / (w @ (yy * yy) - red), 1, n - 2)
    return x, p


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_m2_exact_loco_is_invariant_to_chromosome_relabeling_and_matches_oracle(dtype):
    rng = np.random.default_rng(12)
    n, m_g = 60, 80
    labels = rng.choice([-1, 1], (n, 1))
    G = rng.binomial(2, 0.5 + 0.3 * labels, (n, 2 * m_g)).astype(np.int8)
    y = rng.standard_normal(n)
    c = np.repeat([1, 2], m_g)
    r = gwas(y, Genotypes(G, chromosome=c), method="exact", dtype=dtype)
    s = gwas(y, Genotypes(G, chromosome=3 - c), method="exact", dtype=dtype)
    # Independent per-group search: relabeling produces identical results.
    np.testing.assert_array_equal(r.p, s.p)
    np.testing.assert_array_equal(r.extra["delta"], s.extra["delta"][::-1])
    x_opt, p_opt = _m2_oracle(G, y, c == 1)
    assert np.log(r.extra["delta"][0]) == pytest.approx(x_opt, abs=1e-4)
    np.testing.assert_allclose(np.log10(r.p[c == 1]), np.log10(p_opt), atol=1e-4 if dtype is np.float64 else 1e-3)


def test_m3_constant_imputed_dosage_with_missing_is_untestable():
    rng = np.random.default_rng(7)
    n, m = 200, 120
    G = rng.binomial(2, 0.3, (n, m)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2], m // 2))
    y = rng.standard_normal(n)
    step1 = hratt_step1(y, gt, heritability_method="he")
    # Constant non-dyadic observed dosages with informative missingness on the top 10 outcomes.
    top = np.argsort(y)[-10:]
    vals = np.array([k / 255.0 * 2.0 for k in (1, 3, 7, 13, 37, 85, 127, 170, 211, 254)], dtype=np.float64)
    D = np.broadcast_to(vals[None, :], (n, vals.size)).copy()
    D[top, :] = np.nan
    # Also include an all-missing column, a single-called column, and a variable control with 1/65535.
    extra = np.full((n, 3), np.nan)
    extra[0, 1] = 0.5
    extra[:, 2] = 0.0
    extra[0, 2] = 1.0 / 65535.0
    D_all = np.column_stack([D, extra])
    dos = Dosages(D_all, sample_ids=gt.sample_ids, chromosome=np.ones(D_all.shape[1], dtype=int))
    res = hratt_step2(step1, dos)
    # First 12 columns (10 constant + 1 all-missing + 1 single-call) must be untestable.
    assert np.isnan(res.p[:12]).all()
    assert np.isnan(res.beta[:12]).all()
    assert np.isnan(res.se[:12]).all()
    assert np.isnan(res.f_stat[:12]).all()
    # Non-constant control must remain testable and finite.
    assert np.isfinite(res.p[12]) and np.isfinite(res.beta[12]) and np.isfinite(res.se[12])


def test_m4_gwas_by_group_rejects_nonfinite_and_invalid_dim_covariates():
    rng = np.random.default_rng(4)
    n, m = 80, 40
    gt = Genotypes(rng.binomial(2, 0.3, (n, m)).astype(np.int8),
                   chromosome=np.repeat([1, 2], m // 2))
    y = rng.normal(size=n)
    groups = np.repeat([0, 1], n // 2)
    X_nan = rng.normal(size=(n, 2))
    X_nan[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        gwas_by_group(y, gt, groups, X=X_nan, method="exact")
    X_inf = rng.normal(size=(n, 2))
    X_inf[-1, 1] = np.inf
    with pytest.raises(ValueError, match="finite"):
        gwas_by_group(y, gt, groups, X=X_inf, method="exact")
    with pytest.raises(ValueError):
        gwas_by_group(y, gt, groups, X=np.zeros((n, 2, 1)), method="exact")


def test_m6_spectral_bulk_uses_residual_dimension_and_handles_exhausted_tail():
    from mixmogam import twostep
    from scipy.linalg import hadamard

    # Paley order-20 x Hadamard(4) -> 80 orthogonal +/-1 columns.
    p = 19
    i = np.arange(p)
    a = (i[:, None] - i) % p
    H = np.ones((p + 1, p + 1), dtype=int)
    H[1:, 1:] = np.where(np.isin(a, (i[1:] ** 2) % p), 1, -1)
    H = np.kron(H, hadamard(4))
    n, k = H.shape[0], 64
    X = H[:, 1:11].astype(float)
    d = n - 11  # 69 residual dimensions (10 covariates + intercept)
    Z = np.column_stack([H[:, 11:], H[:, 11:11 + k]])
    m = Z.shape[1]
    gt = Genotypes((np.tile(Z, (1, 2)) + 1).astype(np.int8), chromosome=np.repeat([1, 2], m))
    st = twostep._setup(np.random.default_rng(16).normal(size=n), gt, X, 25, 4096)
    bases = twostep._loco_eigh(st, k)
    # Every tail eigenvalue equals n / m exactly in the d-dimensional residual space.
    assert bases[0][2] == pytest.approx(n / m, rel=1e-6)
    # Exact quadratic form at delta = 1 must match across both leading and tail directions.
    delta = 1.0
    K = Z @ Z.T / m
    q_exact = np.sum(Z * np.linalg.solve(K + delta * np.eye(n), Z), axis=0)
    q_spec = twostep._spectral_quadform(st, bases, delta)[:m]
    np.testing.assert_allclose(q_spec, q_exact, rtol=1e-6)
    # Exhausted tail (k >= d): capped to d, lam_bar == 0, still finite and exact.
    full_bases = twostep._loco_eigh(st, d + 5)
    assert full_bases[0][0].size == d
    assert full_bases[0][2] == 0.0
    np.testing.assert_allclose(twostep._spectral_quadform(st, full_bases, delta)[:m], q_exact, rtol=1e-5)


def test_m9_scan_gxe_masks_unidentifiable_interaction_when_g_times_e_in_covariate_span():
    rng = np.random.default_rng(9)
    n = 100
    E = (np.arange(n) >= n // 2).astype(float)
    # SNP 0 has g = 1 wherever E = 1, so g * E == E (in span of [1, E]): unidentifiable!
    g_bad = np.where(E == 1.0, 1, rng.binomial(2, 0.3, n)).astype(np.int8)
    # SNP 1 is polymorphic in both strata: identifiable control.
    g_ok = rng.binomial(2, 0.4, n).astype(np.int8)
    G = np.column_stack([g_bad, g_ok])
    gt = Genotypes(G, chromosome=np.array([1, 1]))
    y = 0.5 * E + 0.3 * g_ok + rng.normal(size=n)
    lmm = LMM(y, X=E[:, None])
    res = scan_gxe(lmm, gt, E)
    assert np.isnan(res["ps"][0]) and np.isnan(res["betas"][0]) and np.isnan(res["ses"][0])
    assert np.isfinite(res["ps"][1]) and np.isfinite(res["betas"][1]) and np.isfinite(res["ses"][1])
    # Joint 2-df test must also mask the rank-deficient interaction column.
    res_j = scan_gxe(lmm, gt, E, joint=True)
    assert np.isnan(res_j["ps"][0]) and np.isfinite(res_j["ps"][1])


def test_m5_gwas_by_group_difference_preserves_binary_and_weighted_safeguards(tmp_path):
    rng = np.random.default_rng(5)
    n, m = 240, 80
    gt = Genotypes(rng.binomial(2, 0.35, (n, m)).astype(np.int8),
                   chromosome=np.repeat([1, 2], m // 2))
    groups = np.repeat([0, 1], n // 2)
    # Binary contrast must export one-step columns, omit headcount n, and reject PPA directly and on reload.
    yb = (rng.normal(size=n) > 0.4).astype(float)
    bin_out = gwas_by_group(yb, gt, groups, method="hratt", trait="binary", heritability_method="he")
    diff_b = bin_out["difference"]
    with pytest.raises(ValueError, match="one-step logistic"):
        diff_b.posterior_probabilities(0.01, prior_variance=0.04)
    p_bin = tmp_path / "diff_bin.csv"
    diff_b.write_csv(str(p_bin))
    header_b = p_bin.read_text().splitlines()[0].split(",")
    assert "n" not in header_b
    assert "beta_one_step" in header_b and "se_null_score" in header_b
    reloaded_b = GwasResult.read_csv(str(p_bin))
    with pytest.raises(ValueError, match="one-step logistic"):
        reloaded_b.posterior_probabilities(0.01, prior_variance=0.04)

    # Weighted contrast must omit headcount n on export without fabricating a single Kish size.
    yq = rng.normal(size=n)
    w = rng.uniform(0.5, 2.0, size=n)
    w_out = gwas_by_group(yq, gt, groups, method="hratt", sample_weights=w, heritability_method="he")
    diff_w = w_out["difference"]
    p_w = tmp_path / "diff_w.csv"
    diff_w.write_csv(str(p_w))
    header_w = p_w.read_text().splitlines()[0].split(",")
    assert "n" not in header_w
    assert "kish_n" not in diff_w.extra


def test_m10_fit_two_kinships_rejects_component_absorbed_by_fixed_effects():
    rng = np.random.default_rng(10)
    n = 48
    x = rng.normal(size=n)
    K1 = np.outer(x, x)  # lies completely in span([1, x])
    Z = rng.normal(size=(n, 80))
    K2 = Z @ Z.T / 80.0
    y = rng.normal(size=n)
    with pytest.raises(ValueError, match="identifiable"):
        fit_two_kinships(y, K1, K2, X=x[:, None])
    # Swapped order must also be rejected.
    with pytest.raises(ValueError, match="identifiable"):
        fit_two_kinships(y, K2, K1, X=x[:, None])


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_m11_permutation_min_p_excludes_untestable_variants_and_flags_empty_panel(dtype):
    from mixmogam.kinship import realized_relationship

    rng = np.random.default_rng(11)
    n, m = 80, 12
    G = rng.binomial(2, 0.35, (n, m)).astype(np.int8)
    x = rng.binomial(2, 0.35, n).astype(np.int8)
    y = rng.normal(size=n)
    K = realized_relationship(Genotypes(G), dtype=np.float64)
    lmm = LMM(y, X=x[:, None].astype(float), K=K).fit()
    base = permutation_min_p(lmm, Genotypes(G), n_perm=512, dtype=dtype, seed=11)
    # Adding a variant identical to covariate x must not alter the permutation distribution.
    with_collinear = permutation_min_p(lmm, Genotypes(np.column_stack([G, x])),
                                       n_perm=512, dtype=dtype, seed=11)
    # The extra column can change the GEMM kernel, so compare to rounding
    # (2e-15 seen in float64 on Linux CI).
    rtol = 1e-12 if dtype == np.float64 else 1e-5
    np.testing.assert_allclose(with_collinear["max_fs"], base["max_fs"], rtol=rtol, atol=0)
    assert with_collinear["threshold_05"] == pytest.approx(base["threshold_05"], rel=rtol)
    # An entirely untestable panel must raise ValueError.
    with pytest.raises(ValueError, match="testable"):
        permutation_min_p(lmm, Genotypes(np.column_stack([x, np.ones(n, dtype=np.int8)])),
                          n_perm=32, dtype=dtype, seed=11)


def test_c1_cli_stage1_enet_selects_hratt_and_rejects_incompatible_method(tmp_path):
    from mixmogam.cli import main
    from mixmogam.io.plink import write_plink

    rng = np.random.default_rng(101)
    n, m = 120, 100
    gt = Genotypes(rng.binomial(2, 0.35, (n, m)).astype(np.int8),
                   chromosome=np.repeat([1, 2], m // 2),
                   position=np.tile(np.arange(m // 2) * 1000, 2))
    y = rng.normal(size=n)
    geno = tmp_path / "g"
    write_plink(gt, str(geno))
    pheno = tmp_path / "y.tsv"
    pheno.write_text("sample_id\ty\n" + "".join(f"{s}\t{v:.17g}\n" for s, v in zip(gt.sample_ids, y)))

    out_implicit = tmp_path / "implicit.csv"
    out_explicit = tmp_path / "explicit.csv"
    out_default = tmp_path / "default.csv"
    out_bad = tmp_path / "bad.csv"
    assert main(["gwas", "--geno", str(geno), "--pheno", str(pheno), "--out", str(out_implicit),
                 "--stage1", "enet"]) == 0
    assert main(["gwas", "--geno", str(geno), "--pheno", str(pheno), "--out", str(out_explicit),
                 "--method", "hratt", "--stage1", "enet"]) == 0
    assert main(["gwas", "--geno", str(geno), "--pheno", str(pheno), "--out", str(out_default)]) == 0
    # Explicit --stage1 enet must match --method hratt --stage1 enet byte-for-byte, not exact.
    assert out_implicit.read_bytes() == out_explicit.read_bytes()
    assert out_implicit.read_bytes() != out_default.read_bytes()
    # Combining --stage1 enet with an incompatible method must fail.
    assert main(["gwas", "--geno", str(geno), "--pheno", str(pheno), "--out", str(out_bad),
                 "--method", "exact", "--stage1", "enet"]) == 2


def test_c2_ambiguous_chromosome_aliases_are_rejected_in_loco_and_old_fits():
    from mixmogam._loco import loco_groups

    rng = np.random.default_rng(102)
    n = 120
    G = rng.binomial(2, 0.35, (n, 90)).astype(np.int8)
    y = rng.normal(size=n)
    # Within-panel collision ('1' and 'chr1') must be rejected before fitting.
    with pytest.raises(ValueError, match="ambiguous chromosome"):
        loco_groups(np.repeat(["1", "chr1", "2"], 30))
    # Unambiguous cross-file alias ('1' in step 1, 'chr1' in step 2) must still work.
    gt1 = Genotypes(G, chromosome=np.repeat(["1", "2", "3"], 30))
    fit = hratt_step1(y, gt1, heritability_method="he")
    gt2 = Genotypes(G, chromosome=np.repeat(["chr1", "chr2", "chr3"], 30))
    r1 = hratt_step2(fit, gt1)
    r2 = hratt_step2(fit, gt2)
    np.testing.assert_allclose(r2.p, r1.p, rtol=1e-12)
    # Old saved fit containing distinct colliding LOCO groups must also be rejected in step 2.
    bad_fit = HrattStep1(fit._state, fit._setup, {**fit._panel, "labels": [("1",), ("chr1",), ("2",)]})
    with pytest.raises(ValueError, match="collide"):
        hratt_step2(bad_fit, gt1)


def test_c4_dosages_validation_uses_bounded_memory_and_checks_all_bounds():
    import tracemalloc

    n, m = 4000, 1000
    x = np.full((n, m), 0.25, dtype=np.float64, order="F")  # ~30.5 MiB
    x[::17, ::3] = np.nan
    sids = np.arange(n)
    chrom = np.ones(m, dtype=int)
    tracemalloc.start()
    d = Dosages(x, sample_ids=sids, chromosome=chrom)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert np.shares_memory(d.values, x)
    # Peak temporary allocation must stay bounded (well below full panel copy ~30 MiB).
    assert peak < 10 * 1024**2
    for bad in (-1e-3, 2.01, np.inf, -np.inf):
        x[-1, -1] = bad
        with pytest.raises(ValueError, match="dosages"):
            Dosages(x, sample_ids=sids, chromosome=chrom)
    x[:] = np.nan
    Dosages(x, sample_ids=sids, chromosome=chrom)


def test_c3_streamed_step2_rejects_duplicate_destinations_and_schema_changes(tmp_path):
    rng = np.random.default_rng(103)
    n = 160
    G = rng.binomial(2, 0.35, (n, 80)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2], 40))
    a = hratt_step1(rng.normal(size=n), gt, heritability_method="he")
    b = hratt_step1(rng.normal(size=n), gt, heritability_method="he")
    x = Genotypes(G[:, :1], chromosome=[1], position=[10], variant_ids=["rs1"],
                  allele1=["A"], allele2=["C"])
    y = Genotypes(G[:, 1:2], chromosome=[1], position=[20], variant_ids=["rs2"],
                  allele1=["G"], allele2=["T"])

    # Duplicate destinations (including alias via ./out.tsv) must be rejected before writing.
    dest = tmp_path / "shared.tsv"
    alias = tmp_path / "." / "shared.tsv"
    with pytest.raises(ValueError, match="distinct"):
        hratt_step2([a, b], [x, y], out=[dest, alias])
    assert not dest.exists()

    # Incompatible column sets across streamed blocks (equal width, allele1 vs allele2) must fail.
    x_a1 = Genotypes(G[:, :1], chromosome=[1], position=[10], variant_ids=["rs1"], allele1=["A"])
    y_a2 = Genotypes(G[:, 1:2], chromosome=[1], position=[20], variant_ids=["rs2"], allele2=["T"])
    out_swap = tmp_path / "swap.tsv"
    with pytest.raises(ValueError, match="columns"):
        hratt_step2(a, [x_a1, y_a2], out=out_swap)

    # Unequal column counts across streamed blocks must also fail.
    y_none = Genotypes(G[:, 1:2], chromosome=[1], position=[20], variant_ids=["rs2"])
    out_width = tmp_path / "width.tsv"
    with pytest.raises(ValueError, match="columns"):
        hratt_step2(a, [x, y_none], out=out_width)


def test_m12_null_logistic_rejects_quasi_separation_before_false_ll_stop():
    from mixmogam._binary import null_logistic

    n = 256
    X = np.column_stack([np.ones(n), (np.arange(n) < 32).astype(float)])
    # 0 cases in the indicator=1 stratum of size 32, 45/224 cases elsewhere: quasi-separated.
    yb = ((np.arange(n) >= 32) & (np.arange(n) % 5 == 0)).astype(float)
    with pytest.raises(ValueError, match="separated"):
        null_logistic(yb, X)
    # Well-separated finite MLE control still converges cleanly.
    yb_ok = yb.copy()
    yb_ok[0] = 1.0
    fit = null_logistic(yb_ok, X)
    assert fit["converged"]
    assert np.all(np.isfinite(fit["gamma"]))


def test_m13_zero_score_polymorphic_variant_keeps_finite_null_se():
    from mixmogam import twostep

    n, m = 256, 480
    y = np.resize([-1.0, 0.0, 1.0, 0.0], n)
    rng = np.random.default_rng(0)
    G = rng.binomial(2, 0.25, (n, m)).astype(np.int8)
    G[:, 0] = np.resize([0, 2, 0, 2], n)  # orthogonal to y (exact zero score)
    gt = Genotypes(G, chromosome=1 + np.arange(m) // 160, position=np.arange(m))
    res = twostep.hratt(y, gt, heritability_method="he")
    # If h2 == 0, SNP 0 has exact zero score and exact closed-form null SE.
    assert res.f_stat[0] == 0.0
    assert res.beta[0] == 0.0
    assert res.p[0] == 1.0
    expected_se = np.sqrt(np.sum((y - y.mean()) ** 2) / (n - 1)
                          / np.sum((G[:, 0] - G[:, 0].mean()) ** 2) * res.extra["lambda"])
    assert res.se[0] == pytest.approx(expected_se, rel=1e-12)
    # Dosage path must agree on the same zero-score column.
    step1 = hratt_step1(y, gt, heritability_method="he")
    dos = Dosages(G[:, :2].astype(float), sample_ids=gt.sample_ids, chromosome=gt.chromosome[:2])
    dres = hratt_step2(step1, dos)
    assert dres.se[0] == pytest.approx(expected_se, rel=1e-12)
    assert dres.p[0] == 1.0


def test_m14_mlmm_cofactor_pvalues_are_invariant_to_large_covariate_offset():
    rng = np.random.default_rng(3)
    n = 48
    x = rng.normal(size=n)
    A = rng.normal(size=(n, 20))
    K = A @ A.T / 20.0
    gt = Genotypes(rng.binomial(2, 0.3, (n, 24)).astype(np.int8))
    y = rng.normal(size=n) + 0.7 * gt.G[:, 0] + 0.5 * x
    ref = mlmm(y, gt, K=K, X=x, max_steps=1, dtype=np.float64)
    shifted = mlmm(y, gt, K=K, X=x + 1e8, max_steps=1, dtype=np.float64)
    assert shifted["steps"][1]["cofactors"] == ref["steps"][1]["cofactors"]
    assert shifted["selected"]["mbonf"] == ref["selected"]["mbonf"]
    assert shifted["steps"][1]["max_cof_p"] == pytest.approx(ref["steps"][1]["max_cof_p"], rel=1e-6)


def test_m16_calibration_spread_warning_states_correct_quintile_direction():
    from mixmogam.twostep import _warn_calibration_spread

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _warn_calibration_spread(0.15, "constant", "bolt-inf")
    msg = " ".join(str(w.message) for w in caught)
    assert "low-loading" in msg and "inflated" in msg
    assert "high-loading" in msg and "deflated" in msg
    assert "variants aligned with the leading kinship eigenvectors read inflated" not in msg
