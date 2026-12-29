"""Orchestration regressions for the December 27 review."""

import json
import os
import warnings

import numpy as np
import pytest
from scipy.special import chdtrc

from mixmogam import _ld8, cli, stage1, twostep as tw
from mixmogam.association import gwas, gwas_by_group
from mixmogam.genotypes import Dosages, Genotypes
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2


@pytest.fixture
def panel():
    rng = np.random.default_rng(1284)
    G = rng.binomial(2, .3, (120, 60)).astype("i1")
    y = G[:, :6] @ rng.normal(size=6) + rng.normal(size=len(G))
    return Genotypes(G, chromosome=np.repeat([1, 2, 10], 20)), y


@pytest.mark.external
@pytest.mark.parametrize("refit", [False, True])
def test_penalty_follows_model_marker(panel, refit):
    pytest.importorskip("ldpred3")
    gt, y = panel
    pf = np.where(np.arange(60) < 6, .05, 12.)

    def score(order):
        st = tw._setup(y, Genotypes(gt.G[:, order], chromosome=gt.chromosome[order], packed=True),
                       None, 25, 16)
        return stage1.ldpred3_stage1_scores(
            st, st.y_p / st.y_p.std(), .6, np.arange(120) % 3, np.arange(15),
            method="ldpred3-lassosum2", refit=refit, keep_prediction=True,
            penalty_factors=pf[order], n_lambda=6, block_size=20)

    a, b = score(np.arange(60)), score(np.arange(60).reshape(3, -1).T.ravel())
    for key in ("prediction", "mse", "resid"):
        np.testing.assert_allclose(a[key], b[key], atol=2e-13, rtol=2e-13)


@pytest.mark.parametrize("kw", [
    {"penalty_factors": np.ones(59)}, {"penalty_factors": np.ones((60, 1))},
    {"penalty_factors": np.full(60, np.nan)}, {"penalty_factors": np.zeros(60)},
    {"lfdr": np.ones(60)}, {"validation_beta": np.ones(60)}, {"s_seq": []},
])
def test_lassosum_options_checked_even_for_null_fit(panel, kw):
    gt, y = panel
    st = tw._setup(y, gt, None, 25, 16)
    with pytest.raises(ValueError, match=next(iter(kw))):
        stage1.ldpred3_stage1_scores(st, st.y_p, 0., np.arange(120) % 3, np.arange(15),
                                    method="ldpred3-lassosum2", **kw)


@pytest.mark.external
def test_forced_inf_keeps_per_marker_prior_and_fold_projection(panel, monkeypatch):
    pytest.importorskip("ldpred3")
    gt, y = panel
    st = tw._setup(y, gt, np.random.default_rng(51).normal(size=(120, 10)), 25, 16)
    args = (st, st.y_p / st.y_p.std(), .65, np.arange(120) % 3, np.arange(10))
    kw = dict(method="ldpred3-inf", keep_prediction=True, ld_split="train")
    ref = stage1.ldpred3_stage1_scores(*args, **kw)
    gathered = st.lg.gathered_tiles
    cells = []

    def count(idx, rows, *args, **kwargs):
        cells.append(idx.size * rows.size)
        yield from gathered(idx, rows, *args, **kwargs)

    monkeypatch.setattr(st.lg, "gathered_tiles", count)
    got = stage1.ldpred3_stage1_scores(*args, **kw, refit=True)
    assert sum(cells) == 120 * 60 * 2
    np.testing.assert_allclose(got["prediction"], ref["prediction"], atol=2e-12, rtol=2e-12)


@pytest.mark.parametrize("packed", [False, True])
@pytest.mark.parametrize("eps", [0., 5e-6])
def test_ld_covariate_rank(packed, eps):
    x, y = np.tile([[-1, 1, -1, 1], [-1, -1, 1, 1]], 64)
    G = 1 + np.column_stack([x, y, x*y, -x*y]).astype("i1")
    gt = Genotypes(G, chromosome=[1, 1, 2, 2], packed=packed)
    st = tw._setup(y, gt, x + eps*y, 25, 2)
    folds, held = np.arange(256) // 4 % 4, np.arange(256) // 4 % 5 == 0
    marg = stage1.fold_marginals(st.lg, st.y_p, folds, held)
    if not eps:
        assert marg.scale[0] == 0 and not marg.beta[0].any()
    split = _ld8.split_parts(256, folds, held)
    for kind in _ld8.LD_KINDS:
        whole = _ld8.build_blocks(st.lg, np.arange(4), marg.scale, 2, kind)
        train = _ld8.build_split_blocks(st.lg, np.arange(4), 2, kind, *split, tile=37)
        for cover in [whole, *train]:
            expected = (-127 if kind.startswith("d8") else -1.) if eps else 0
            assert cover[0][0][0, 1] == pytest.approx(expected)


def test_cohort_cache_distinguishes_sparse_tags_and_changed_calls(tmp_path, panel):
    gt, y = panel
    G = np.zeros_like(gt.G)
    G[:4] = 1
    def setup(calls, prefix):
        g = Genotypes(calls, [f"{prefix}{j}" for j in range(len(y))], gt.chromosome)
        return tw._setup(y, g, None, 25, 20).lg

    lg = setup(G, "a")
    cache = _ld8.LDCache(tmp_path)
    cache.put("x", [(np.eye(2), np.arange(2))], _ld8.cover_meta(lg))
    _, meta = _ld8.LDCache(tmp_path).get("x")
    assert _ld8.reuse_check(lg, meta)["exact"]
    assert _ld8.reuse_check(setup(G, "b"), meta)["overlap"] == 0
    changed = G.copy()
    j = np.setdiff1d(np.arange(60), np.linspace(0, 59, 32).round())[0]
    changed[:, j] = G[::-1, j]
    assert not _ld8.reuse_check(setup(changed, "a"), meta)["exact"]


@pytest.mark.parametrize("d8", [True, False])
def test_margin_after_rounding(d8):
    R = np.ones((2, 2), np.float32)
    R = _ld8.quantize_d8(R) if d8 else R
    out, c, after = _ld8.ridge_block_d8(R, _ld8.block_lambda_min(R), margin=.001)
    assert _ld8.block_lambda_min(out) == after >= .001 and c > 0
    cover = stage1._psd_cover([(R, np.arange(2))], "ridge", {}, "ldpred3-inf", None)
    np.testing.assert_array_equal(cover[0][0], out)


@pytest.mark.parametrize("packed", [True, False])
def test_weighted_rank_uses_original_calls(panel, packed):
    gt, y = panel
    rng = np.random.default_rng(451)
    calls = rng.binomial(2, .31, len(y)).astype("i1")
    fit = hratt_step1(y, gt, calls + 1e-8*y, sample_weights=np.exp(.35*rng.normal(size=len(y))),
                      spa_threshold=np.inf)
    got = hratt_step2(fit, Genotypes(calls[:, None], chromosome=[1], packed=packed))
    st, state, Q = fit._setup, fit._state, fit._panel["Q"]
    w = state["resid"][:, 0]
    a = st.s * (w - Q @ (Q.T @ w))
    z = (calls - calls.mean()) / calls.std()
    raw = z - st.Q_raw @ (st.Q_raw.T @ z)
    scaled = st.s*z - Q @ (Q.T @ (st.s*z))
    f = np.clip((z-raw) * calls.std()/2 + calls.mean()/2, .5/len(y), 1-.5/len(y))
    pi = f*(1-f)
    u, v = raw @ a, (raw @ raw)/st.n_eff * ((a*a) @ pi)/pi.mean()
    lam = state["lam"]
    expected = np.array([chdtrc(1, lam*u*u/v), lam*u, np.sqrt(lam*v)])
    expected[1:] *= np.float64(state["sy"] / (scaled @ scaled) / calls.std())
    np.testing.assert_allclose([got.p[0], got.beta[0], got.se[0]], expected, rtol=2e-5)


@pytest.mark.parametrize("kw", [
    {"cv_fraction": 1.}, {"cv_fraction": -.2}, {"cv_fraction": .999},
    {"grid": []}, {"grid": [(-.1, .2)]}, {"grid": [(.2, 1.)]}, {"grid": [(0., .1)]},
    {"cv_tol": np.nan}, {"vb_tol": np.inf}, {"vb_max_iter": 0}, {"slq_tol": np.nan},
    {"stage1_kwargs": {"surprise": 3}}, {"alphas": []},
])
def test_bad_tuning_rejected_before_setup(panel, monkeypatch, kw):
    gt, y = panel
    monkeypatch.setattr(tw, "_setup", lambda *a, **k: pytest.fail("entered fitting"))
    with pytest.raises(ValueError, match=next(iter(kw))):
        hratt_step1(y, gt, **kw)


def test_spectral_basis_shared_only_within_call(panel, monkeypatch):
    gt, y = panel
    Y = np.column_stack((y, y[::-1]))
    eigh, calls = tw._loco_eigh, []

    def count(*args, **kw):
        calls.append(args[1])
        return eigh(*args, **kw)

    monkeypatch.setattr(tw, "_loco_eigh", count)
    kwargs = dict(denominator="spectral", n_spectral=8, n_calibration=8)
    batch = tw.bolt_inf(Y, gt, **kwargs)
    assert calls == [8]
    # Keep batched REML unchanged. Only undo the sharing for the control.
    denominator = tw._spectral_denominator
    def unshared(*args, **kw):
        kw.pop("shared_bases")
        return denominator(*args, **kw)
    monkeypatch.setattr(tw, "_spectral_denominator", unshared)
    for result, ref in zip(batch, tw.bolt_inf(Y, gt, **kwargs)):
        np.testing.assert_array_equal(result.p, ref.p)
        assert result.extra["expected_null_scale"] == 1/result.extra["calibration_constant"]
    assert calls == [8] * 4


@pytest.mark.parametrize("correction", ["kappa", "gls", "gamma"])
def test_diagnostics_cannot_change_fit(panel, correction):
    gt, y = panel
    i = np.arange(0, 40, 2)
    fit = hratt_step1(y, gt, relatedness=(i, i+1, np.full(i.size, .5)),
                      relatedness_correction="gls" if correction == "gamma" else correction,
                      relatedness_options={"denominator": "gamma"} if correction == "gamma" else {})
    first = hratt_step2(fit, gt)
    if correction == "gamma":
        first.extra["relatedness"]["gamma"][:] = .25
    for extra in (first.extra, fit.extra):
        for key in (["kappa"] if correction == "kappa" else ["s_f", "s_e"]):
            extra["relatedness"][key][:] = .25
    repeat = hratt_step2(fit, gt)
    for name in ("p", "beta", "se"):
        np.testing.assert_array_equal(getattr(first, name), getattr(repeat, name))


@pytest.mark.parametrize("option", [{"n_threads": 0}, {"chunk_bytes": -1}, {"chunk_bytes": np.inf}])
def test_step2_checks_options_on_fitting_panel(panel, option):
    gt, y = panel
    fit = hratt_step1(y, gt)
    with pytest.raises(ValueError, match=next(iter(option))):
        hratt_step2(fit, gt, **option)


def test_batch_uses_string_identity(panel):
    gt, y = panel
    ids = np.arange(len(y))
    fits = [hratt_step1(y, Genotypes(gt.G, samples, gt.chromosome)) for samples in (ids, ids*1.)]
    src = Genotypes(np.vstack((gt.G, gt.G[::-1])), np.r_[ids.astype(str), (ids*1.).astype(str)],
                    gt.chromosome)
    for batch in (fits, fits[::-1]):
        for fit, got in zip(batch, hratt_step2(batch, src)):
            np.testing.assert_array_equal(got.p, hratt_step2(fit, src).p)
        with pytest.raises(KeyError, match="absent"):
            hratt_step2(batch, Genotypes(gt.G, ids, gt.chromosome))
    src.sample_ids = src.sample_ids.astype(object)
    src.sample_ids[-1] = 0  # collides with the string "0"
    with pytest.raises(ValueError, match="unique"):
        hratt_step2(fits, src)
    gt.sample_ids = np.array([0, "0", *ids[2:]], dtype=object)
    with pytest.raises(ValueError, match="unique"):
        hratt_step1(y, gt)


@pytest.mark.parametrize("dosage", [False, True])
def test_refilled_metadata(panel, dosage):
    gt, y = panel
    fit = hratt_step1(y, gt)
    cls, g = (Dosages, gt.G.astype(float)) if dosage else (Genotypes, gt.G)
    src = cls(g[:, :1], gt.sample_ids, np.array([1]), np.array([101]), np.array(["rs0"]),
              np.array(["A"]), np.array(["C"]))
    def stream():
        yield src
        src.chromosome[:], src.position[:], src.variant_ids[:] = 2, 102, "rs1"
        src.allele1[:], src.allele2[:] = "G", "T"
        yield src
    r = hratt_step2(fit, stream())
    assert list(zip(r.chromosome, r.position, r.variant_ids, r.effect_allele, r.other_allele)) == [
        (1, 101, "rs0", "A", "C"), (2, 102, "rs1", "G", "T")]


def test_atomic_writes_preserve_existing_results(panel, tmp_path, monkeypatch):
    gt, y = panel
    fit = hratt_step1(y, gt)
    path = tmp_path / "out.tsv.gz"
    path.write_bytes(b"old")
    with pytest.raises(ValueError, match="no LOCO group"):
        hratt_step2(fit, iter([gt, Genotypes(gt.G[:, :1], chromosome=[99])]), out=path)
    assert path.read_bytes() == b"old"
    def warning_source():
        yield gt
        warnings.warn("failed integrity check", UserWarning)
    with warnings.catch_warnings(), pytest.raises(UserWarning, match="integrity"):
        warnings.simplefilter("error")
        hratt_step2(fit, warning_source(), out=path)
    assert path.read_bytes() == b"old"
    def fail(fh, **kw):
        fh.write(b"partial")
        raise OSError("injected")
    monkeypatch.setattr(np, "savez", fail)
    with pytest.raises(OSError, match="injected"):
        fit.save(path)
    assert path.read_bytes() == b"old" and list(tmp_path.iterdir()) == [path]


def test_simple_archive_and_legacy_setup(panel, tmp_path):
    gt, y = panel
    fit = hratt_step1(y, gt, gt.G[:, 0])
    path = tmp_path / "fit.npz"
    fit.save(path)
    with np.load(path, allow_pickle=False) as data:
        arrays = dict(data)
    rec = json.loads(arrays.pop("__record__").tobytes())
    assert all(rec["setup"].get(key) is None for key in ("y", "y_p", "X", "y_raw", "X_raw", "Q_raw"))
    rec["setup"]["n_struct"] = 20
    np.savez(path, **arrays, __record__=np.frombuffer(json.dumps(rec).encode(), np.uint8))
    np.testing.assert_array_equal(hratt_step2(HrattStep1.load(path), gt).p, hratt_step2(fit, gt).p)


def test_group_weights_checked_before_subsetting(panel):
    gt, y = panel
    for n in (119, 121):
        with pytest.raises(ValueError, match="sample_weights"):
            gwas_by_group(y, gt, np.arange(120) % 2, method="hratt", sample_weights=np.ones(n))


def test_exact_solver_diagnostics(panel):
    gt, y = panel
    ref = gwas(y, gt, method="exact", dtype=np.float64)
    assert ref.extra["multimodal"].shape == (3,) and ref.extra["multimodal"].dtype == bool
    band = gwas(y, gt, method="exact", dtype=np.float64, variance_solver="band")
    np.testing.assert_allclose(ref.p, band.p, atol=1e-8)


@pytest.mark.parametrize("target", ["model", "include", "relatedness", "hm3", "build", "plot"])
def test_cli_protects_auxiliary_inputs(tmp_path, capsys, target):
    base = tmp_path / "panel"
    for suffix in (".bed", ".bim", ".fam"):
        base.with_suffix(suffix).touch()
    src = tmp_path / "source"
    src.write_bytes(b"keep")
    alias = tmp_path / ("figure_qq.png" if target == "plot" else "alias.npz")
    os.link(src, alias)
    common = ["gwas", "--geno", base, "--pheno", base.with_suffix(".fam")]
    commands = {
        "model": [*common, "--model-snps", src, "--save-step1", alias],
        "include": [*common, "--model-snps", "auto", "--model-snps-include", src, "--out", alias],
        "relatedness": [*common, "--relatedness", src, "--out", alias],
        "hm3": ["hm3", "match", "--geno", base, "--map", src, "--out", alias],
        "build": ["hm3", "build", "--input", src, "--out", alias.with_suffix("")],
        "plot": ["plot", "--in", src, "--out-prefix", tmp_path / "figure"],
    }
    assert cli.main(list(map(str, commands[target]))) == 2
    assert "distinct" in capsys.readouterr().err and src.read_bytes() == b"keep"
    assert not (tmp_path / "figure_manhattan.png").exists()


def test_bad_archive_and_command_help(tmp_path, capsys):
    path = tmp_path / "broken.npz"
    path.write_bytes(b"PK\x03\x04broken")
    assert cli.main(["step2", "--geno", str(path), "--geno-format", "vcf",
                     "--step1", str(path), "--out", str(tmp_path / "out")]) == 2
    assert "error" in capsys.readouterr().err
    assert "`" not in cli._parser().format_help()


def test_only_oversized_family_is_split(monkeypatch):
    n, big = 5000, 504
    rng = np.random.default_rng(42)
    gt = Genotypes(rng.binomial(2, .3, (n, 20)).astype("i1"), chromosome=np.repeat([1, 2], 10))
    i = np.r_[np.arange(big - 1), np.arange(big, n).reshape(-1, 4)[:, :-1].ravel()]
    leak = tw._crossfit_leak
    observed = []

    def capture(rel, folds, threshold):
        observed.append(folds.copy())
        return leak(rel, folds, threshold)

    monkeypatch.setattr(tw, "_crossfit_leak", capture)
    with pytest.warns(RuntimeWarning, match="cannot balance"):
        fit = hratt_step1(rng.normal(size=n), gt, relatedness=(i, i+1, np.full(i.size, .25)),
                          heritability_method="he", he_probes=4, grid=[(0., 1.)])
    folds, = observed
    assert np.unique(folds[:big]).size == 10
    assert not np.ptp(folds[big:].reshape(-1, 4), axis=1).any()
    assert fit.extra["relatedness"]["family_folds"]["randomized_samples"] == big


@pytest.mark.parametrize("method", ["bolt", "hratt"])
def test_covariate_alias_has_no_variational_effect(panel, method, monkeypatch):
    gt, y = panel
    fit = tw.VBEngine.fit
    seen = []

    def check(self, *args, **kw):
        assert kw["snp_scale"][0] == 0
        result = fit(self, *args, **kw)
        assert not result["beta"][0].any()
        seen.append(True)
        return result

    monkeypatch.setattr(tw.VBEngine, "fit", check)
    gwas(y, gt, X=gt.G[:, 0], method=method, grid=[(.5, .5)])
    assert seen


def test_chunked_marginals_match_projected_regression():
    rng = np.random.default_rng(109)
    n, m = 60, 4101
    gt = Genotypes(rng.binomial(2, .35, (n, m)).astype("i1"), chromosome=np.arange(m) % 2)
    st = tw._setup(rng.normal(size=n), gt, None, 25, 1000)
    folds = np.arange(n) % 3
    got = stage1.fold_marginals(st.lg, st.y_p, folds, np.arange(10))
    idx = np.array([0, 4095, 4096, 4100])
    z = st.lg.rows(idx)[:, folds != 1]
    y = st.y_p[folds != 1]
    ss = np.sum(z*z, axis=1)
    beta = (z @ y) / ss
    se = np.sqrt(np.sum((y - beta[:, None]*z)**2, axis=1)/(len(y)-2)/ss)
    np.testing.assert_allclose(got.beta[idx, 1], beta, rtol=2e-13)
    np.testing.assert_allclose(got.se[idx, 1], se, rtol=2e-13)


def test_cli_rejects_nonfinite_window(panel, tmp_path, capsys):
    from mixmogam.io.plink import write_plink
    gt, y = panel
    write_plink(gt, str(tmp_path / "panel"))
    pheno = tmp_path / "y.txt"
    pheno.write_text("sample_id y\n" + "".join(f"{s} {v}\n" for s, v in zip(gt.sample_ids, y)))
    assert cli.main(["gwas", "--geno", str(tmp_path / "panel"), "--pheno", str(pheno),
                     "--model-snps", "auto", "--thin-window-kb", "inf",
                     "--out", str(tmp_path / "out.tsv")]) == 2
    assert "--thin-window-kb" in capsys.readouterr().err


def test_pgen_external_index_is_an_input(tmp_path, capsys):
    for suffix in (".PGEN", ".PGEN.pgi", ".pvar", ".psam"):
        (tmp_path / ("panel" + suffix)).touch()
    assert cli.main(["pca", "--geno", str(tmp_path / "panel.PGEN"),
                     "--out", str(tmp_path / "panel.PGEN.pgi")]) == 2
    assert "distinct" in capsys.readouterr().err


def test_ld8_training_fold_constant_markers_stay_uncorrelated():
    from mixmogam import _ld8
    rng = np.random.default_rng(99818)
    G = rng.binomial(2, .32, (120, 24)).astype("i1")
    G[:, :2] = 0
    G[0, 0] = 1
    G[3, 1] = 1
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], 8), packed=True)
    st = tw._setup(rng.normal(size=120), gt, None, 25, 1000)
    order = np.arange(24, dtype=np.int64)
    folds = np.arange(120, dtype=np.int64) % 3
    excluded = [(0,), (1,), (2,)]
    split_f32 = _ld8.build_split_blocks(st.lg, order, 8, "f32", folds, 3, excluded)
    split_hc = _ld8.build_split_blocks(st.lg, order, 8, "f32-hardcall", folds, 3, excluded)
    # In training folds excluding fold 0 (which contains rows 0 and 3), markers 0 and 1 are constant.
    assert split_f32[0][0][0][0, 1] == 0.0
    assert split_hc[0][0][0][0, 1] == 0.0


def test_mutating_returned_structure_diagnostic_preserves_step1_fit():
    from mixmogam import steps
    rng = np.random.default_rng(550)
    y = rng.permutation(np.arange(300) < 20).astype(float)
    G = rng.binomial(2, .29, (300, 150)).astype("i1")
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], 50))
    fit = steps.hratt_step1(y, gt, trait="binary", random_state=0)
    M = np.zeros((300, 2), dtype="i1")
    M[np.flatnonzero(y == 1)[:2], 0] = 1
    M[np.flatnonzero(y == 0)[:2], 0] = 1
    M[np.flatnonzero(y == 1)[:3], 1] = 1
    M[np.flatnonzero(y == 0)[:3], 1] = 1
    marker = Genotypes(M, chromosome=[1, 2])
    r1 = steps.hratt_step2(fit, marker)
    r1.extra["structure"]["z"] = 9.9
    r2 = steps.hratt_step2(fit, marker)
    assert r1.extra["n_exact"] == r2.extra["n_exact"]
    np.testing.assert_array_equal(r1.p, r2.p)
