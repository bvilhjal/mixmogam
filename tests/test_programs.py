"""The comparison with official programs: panels, files, run records and estimates (benchmarks/programs*.py)."""
import json

import numpy as np
import pytest
from scipy import stats

from benchmarks import program_panels as panels, program_summary as summary, programs


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    d, rng = tmp_path_factory.mktemp("reference"), np.random.default_rng(11)
    common = rng.uniform(.1, .5, (96, 1, 64))
    low = rng.uniform(.002, .008, (96, 1, 64))
    h, g = (rng.random((96, k, 64)) < common for k in (200, 160))
    a, b = (rng.random((96, k, 64)) < low for k in (200, 160))
    a[:, 0] = True  # every low-frequency site occurs in the first group
    np.savez(d / "common.npz", h=h.astype(np.uint8), positions=np.tile(np.arange(64)*6000 + 1, (96, 1)))
    np.save(d / "common_other.npy", g.astype(np.uint8))
    np.savez(d / "low.npz", h=a.astype(np.uint8), positions=np.tile(np.arange(64)*6000 + 7, (96, 1)))
    np.save(d / "low_other.npy", b.astype(np.uint8))
    return d


def test_reference_merges_both_site_sets_in_position_order(reference):
    ref = panels.reference(reference)
    assert len(ref) == 96
    for r in ref:
        assert np.all(np.diff(r["position"]) > 0) and r["common"].sum() == 64
        assert r["eur"].shape[1] == r["other"].shape[1] == len(r["position"]) <= 128
        low = ~r["common"]
        assert low.any() and np.all((r["eur"][:, low].mean(0) + r["other"][:, low].mean(0))/2 <= .01)


@pytest.mark.parametrize("design", panels.DESIGNS)
def test_panels_and_traits(reference, design):
    ref = panels.reference(reference)
    p, q = (panels.panel(ref, design, 3, n=1200) for _ in range(2))
    np.testing.assert_array_equal(p["G"], q["G"])
    G, w = p["G"].astype(float), p["window"]
    assert set(np.unique(p["chromosome"])) == set(range(1, 23)) and G.min() == 0 and G.max() == 2
    assert np.all(np.diff(p["position"])[np.diff(p["chromosome"]) == 0] > 0)
    assert 0 < p["maf"].min() and p["maf"].max() <= .5
    assert np.unique(w).size == 384 and np.array_equal(p["null"], w % 4 == 0)
    assert np.all(p["null"][p["maf"] < .02])  # low-frequency sites sit in the windows without effects
    Z = G[:, p["maf"] > .1]
    Z = (Z - Z.mean(0))/Z.std(0)
    K = Z @ Z.T/Z.shape[1]
    if design == "siblings":
        assert len(p["i"]) == 300 and K[p["i"], p["j"]].mean() == pytest.approx(.5, abs=.02)
        assert abs(K[:600, :600][np.triu_indices(600, 1)].mean()) < .01
    else:
        assert len(p["i"]) == 0
    assert (np.unique(p["ancestry"]).size, p["ancestry"].any()) == {
        "unrelated": (1, False), "siblings": (1, False), "groups": (2, True)}.get(design, (1200, True))
    traits, x = panels.traits(p)
    assert set(traits) == {"groups": {"unequal", "heavy"}, "neutral": {"polygenic"}}.get(
        design, {"polygenic", "sparse", "cases10", "cases2"})
    for name, t in traits.items():
        assert not p["null"][t["causal"]].any() and t["g"].var() == pytest.approx(.4)
        assert np.linalg.matrix_rank(np.column_stack([t["y"], x])) == 2
    if design not in ("groups", "neutral"):
        assert len(np.unique(w[traits["sparse"]["causal"]])) == len(traits["sparse"]["causal"]) == 288
        assert traits["cases10"]["y"].sum() == 120 and traits["cases2"]["y"].sum() == 24
        assert np.all(traits["cases2"]["y"] <= traits["cases10"]["y"])
    elif design == "groups":
        e = traits["unequal"]["y"] - traits["unequal"]["g"] - .3*x - .8*(p["ancestry"] - .5)
        ratio = e[p["ancestry"] == 0].var()/e[p["ancestry"] == 1].var()
        assert 3 < ratio < 5.2


def test_neutral_trait_only_lacks_the_ancestry_mean(reference):
    ref = panels.reference(reference)
    p, q = (panels.panel(ref, design, 4, n=800) for design in ("admixed", "neutral"))
    np.testing.assert_array_equal(p["G"], q["G"])
    (a, x), (b, z) = panels.traits(p), panels.traits(q)
    np.testing.assert_array_equal(x, z)
    np.testing.assert_allclose(a["polygenic"]["y"] - b["polygenic"]["y"], .8*(p["ancestry"] - .5), atol=1e-12)
    r = np.array([np.corrcoef(p["ancestry"], p["G"][:, j])[0, 1]**2 for j in (0, 2000, 7000)])
    np.testing.assert_allclose(panels.loading(p["G"], p["ancestry"])[[0, 2000, 7000]], r, rtol=1e-3, atol=1e-7)


def test_components_follow_ancestry_and_not_ld(reference):
    p = panels.panel(panels.reference(reference), "admixed", 6, n=800)
    block = np.flatnonzero((p["window"] == 5) & (p["maf"] >= .05))
    p["G"][:, block] = p["G"][:, block[:1]]  # one window in perfect LD
    p["maf"][block] = p["maf"][block[0]]
    Q = np.linalg.qr(np.column_stack([np.ones(800), panels.ancestry_pcs(p)]))[0][:, 1:]

    def explained(v):
        v = v - v.mean()
        return ((Q.T @ v)**2).sum()/(v @ v)
    assert explained(p["ancestry"]) > .7
    assert explained(p["G"][:, block[0]].astype(float)) < .3


def test_copies_of_a_window_have_independent_donors(reference):
    p = panels.panel(panels.reference(reference), "unrelated", 0, n=2000)
    Z = p["G"][:, p["maf"] > .1].astype(float)
    Z = (Z - Z.mean(0))/Z.std(0)
    w = p["window"][p["maf"] > .1]
    r = Z[:, w == 1].T @ Z[:, w == 3]/2000  # the same sites of the same reference window
    assert np.sqrt((r**2).mean()) == pytest.approx(1/np.sqrt(2000), rel=.1)


def test_rank_scores_are_normal_and_keep_the_order():
    y = np.random.default_rng(2).standard_t(3, 1001)
    z = panels.rank_scores(y)
    np.testing.assert_array_equal(np.argsort(z), np.argsort(y))
    assert abs(z.mean()) < 1e-12 and z.std() == pytest.approx(1, abs=.01) and z.max() < 3.4


def test_export_and_read(tmp_path, reference):
    from mixmogam.io.plink import read_plink
    p = panels.panel(panels.reference(reference), "siblings", 1, n=400)
    traits, x = panels.traits(p)
    pcs = np.random.default_rng(0).normal(size=(400, 4))
    programs.export(p, traits, x, pcs, tmp_path)
    np.testing.assert_array_equal(np.asarray(read_plink(str(tmp_path / "geno")).G), p["G"])
    model = np.flatnonzero(p["maf"] >= programs.COMMON)
    assert (tmp_path / "model.snps").read_text().split() == [f"v{k}" for k in model]
    head, *rows = (tmp_path / "saige.txt").read_text().splitlines()
    assert head.split() == ["FID", "IID", *traits, "x", "PC1", "PC2", "PC3", "PC4"]
    np.testing.assert_allclose([float(r.split()[2]) for r in rows], traits["polygenic"]["y"], rtol=1e-7)
    entries = np.loadtxt(tmp_path / "pairs.grm.sp")
    assert len(entries) == 400 + 100 and np.all(entries[:, 0] >= entries[:, 1])
    off = entries[entries[:, 0] > entries[:, 1]]
    np.testing.assert_array_equal(off[:, :2], np.column_stack([p["j"], p["i"]]))

    table = tmp_path / "out.txt"
    table.write_text("ID P X B\nv2 0.01 9 0.5\nv0 NA NA NA\nv1 1e-300 1377 -2\n")
    value, effect = programs.read(table, "ID", "P", "B", 4)
    np.testing.assert_allclose(value, [np.nan, 300, 2, np.nan])
    np.testing.assert_allclose(effect, [np.nan, -2, .5, np.nan])
    value, _ = programs.read(table, "ID", "X", "B", 4, chi2=True)
    np.testing.assert_allclose(value[1:3], [-(stats.norm.logsf(np.sqrt(1377)) + np.log(2))/np.log(10), -np.log10(stats.chi2.sf(9, 1))])
    table.write_text("ID P B\nv1 0.1 1\nv1 0.2 1\n")
    with pytest.raises(ValueError, match="duplicated"):
        programs.read(table, "ID", "P", "B", 3)


def test_gcta_variances_and_dense_check():
    from benchmarks import gcta_anchor
    text = "".join(f"Iter.\tlogL\tV(G)\tV(e)\t\n1\t-9.1\t0.9\t0.9\t\n2\t-9.0\t{g}\t{e}\t\nLog-likelihood ratio converged.\n\n"
                   for g, e in ((.25, .75), (.3, .6)))
    np.testing.assert_allclose(gcta_anchor.gcta_variances(text), [[.25, .3], [.75, .6]])
    rng = np.random.default_rng(1)
    G, chromosome = rng.binomial(2, .3, (80, 60)).astype(np.int8), np.repeat([1, 2, 3], 20)
    X, y = np.column_stack([np.ones(80), rng.normal(size=80)]), rng.normal(size=80)
    beta, f = gcta_anchor.dense(G, chromosome, X, y, 2, 1.5, np.array([25]))
    Z = G[:, chromosome != 2] - G[:, chromosome != 2].mean(0)
    Z /= Z.std(0)
    V = np.linalg.inv(Z @ Z.T/40 + 1.5*np.eye(80))
    W = np.column_stack([X, G[:, 25]])
    A = np.linalg.inv(W.T @ V @ W)
    b = A @ W.T @ V @ y
    r = y - W @ b
    assert beta[0] == pytest.approx(b[-1]) and f[0] == pytest.approx(b[-1]**2/(A[-1, -1]*(r @ V @ r)/77))


def test_plan_covers_every_program_and_skips_missing_ones(reference):
    tools = dict(ldak=["l"], bolt=["b"], regenie=["r"], gcta=["g"], saige_r=["R"], saige_step1="1", saige_step2="2")
    for design, index, runs in (("siblings", 0, 28), ("siblings", 10, 26), ("unrelated", 10, 20), ("admixed", 0, 21),
                                ("groups", 0, 19), ("neutral", 0, 16), ("neutral", 10, 14)):
        p = panels.panel(panels.reference(reference), design, index, n=400)
        traits, x = panels.traits(p)
        if design == "groups":
            traits.update({f"{t}-ranked": traits[t] for t in list(traits)})
        pcs = np.zeros((400, 4))
        plan = programs.arms(p, traits, x, pcs, None, None, tools, index)
        assert len(plan) == runs, (design, len(plan))
        own = programs.arms(p, traits, x, pcs, None, None, {}, index)
        assert {label for _, label, _, _ in own} <= {"HRATT", "HRATT-REML", "HRATT, no pairs", "HRATT, both options",
                                                     "BOLT-style inf", "BOLT-style mixture", "BOLT-style inf, spectral",
                                                     "Exact LOCO"}
        assert {c for _, _, c, _ in plan} == ({"pcs", "nopcs"} if design in ("admixed", "neutral") else {"pcs"})
        extra = programs.arms(p, traits, x, pcs, None, None, tools, index, explore=True)
        assert {label for _, label, _, _ in extra} == {"HRATT, in-sample", "HRATT, 5 folds"} | (
            {"HRATT, GLS"} if design == "siblings" else set())


def test_one_panel_records_failures_and_resumes(tmp_path, reference, monkeypatch):
    def fake(gt, y, X, name, test, **options):
        if test == "HRATT-REML":
            raise RuntimeError("no fit")
        return {(name, test): np.zeros((2, gt.n_variants))}, "loco_converged" if test == "HRATT" else ""
    monkeypatch.setattr(programs, "local", fake)
    task = (str(reference), {}, str(tmp_path), "admixed", 2, 400, None, False)
    name, note = programs.one(task)
    assert name == "admixed-002" and note["failed"] == 2 and not list(tmp_path.glob("work-*"))
    info = json.loads((tmp_path / "admixed-002.json").read_text())
    status = {(r["traits"], r["run"], r["covariates"]): r["status"] for r in info["rows"]}
    assert status["sparse", "HRATT-REML", "pcs"] == "failed"
    assert status["polygenic", "HRATT", "nopcs"] == "not_converged" and status["sparse", "BOLT-style inf", "pcs"] == "ok"
    with np.load(tmp_path / "admixed-002.npz") as f:
        assert "polygenic|HRATT|nopcs" in f and "sparse|HRATT-REML|pcs" not in f
    assert programs.one(task) == (name, None)


def test_true_slopes_match_a_noise_free_regression(tmp_path, reference, monkeypatch):
    monkeypatch.setattr(programs, "local", lambda gt, *a, **k: ({(a[2], a[3]): np.zeros((2, gt.n_variants))}, ""))
    programs.one((str(reference), {}, str(tmp_path), "admixed", 1, 400, None, False))
    p = panels.panel(panels.reference(reference), "admixed", 1, n=400)
    traits, x = panels.traits(p)
    pcs = panels.ancestry_pcs(p)
    j = traits["sparse"]["causal"][5]
    X = np.column_stack([np.ones(400), x, pcs, p["G"][:, j]])
    with np.load(tmp_path / "admixed-001.npz") as f:
        assert f["causal|sparse"][5] == j
        assert f["slope|sparse"][5] == pytest.approx(np.linalg.lstsq(X, traits["sparse"]["g"], rcond=None)[0][-1], rel=1e-4)


def test_chi2_from_log10p_beyond_underflow():
    x = np.array([.01, 1., 30., 700.])
    np.testing.assert_allclose(summary.chi2_from_log10p(-np.log10(stats.chi2.sf(x[:3], 1))), x[:3], rtol=1e-9)
    assert summary.chi2_from_log10p(-(stats.norm.logsf(50) + np.log(2))/np.log(10)) == pytest.approx(2500, rel=1e-6)


@pytest.fixture(scope="module")
def planted(tmp_path_factory):
    """Ten panels with known inflation, signal and effect bias."""
    d, rng, m = tmp_path_factory.mktemp("run"), np.random.default_rng(5), 6000
    null = np.arange(m) < 4000
    maf = np.where(np.arange(m) < 1000, .002, .25)
    causal = np.arange(4000, m)
    for index in range(10):
        base = rng.normal(size=m)
        slope = rng.normal(size=len(causal))*.05
        for design, trait in (("unrelated", "polygenic"), ("groups", "heavy")):
            arrays = {}
            for program, scale, signal, bias in (("HRATT", 1., 2., 1.), ("LDAK-KVIK", 1.1, 2., .9), ("Linear regression", 1., 1.5, 1.)):
                z = (base + .1*rng.normal(size=m))/np.sqrt(1.01)*np.sqrt(np.where(null, 1., 1 + signal))
                b = np.zeros(m)
                b[causal] = bias*slope + rng.normal(size=len(causal))*.001
                arrays[f"{trait}|{program}|pcs"] = np.array([-stats.chi2.logsf(scale*z**2, 1)/np.log(10), b], np.float32)
            if design == "groups":
                arrays["heavy|HRATT|pcs"][0, 0] = 9.  # one planted false association at a rare site
            np.savez(d / f"{design}-{index:03d}.npz", maf=maf, null=null, window=np.arange(m)//64,
                     private=np.where(np.arange(m) % 2, 1, -1), **arrays,
                     **{f"causal|{trait}": causal, f"slope|{trait}": slope})
            (d / f"{design}-{index:03d}.json").write_text(json.dumps(dict(
                samples=6144, rows=[dict(design=design, panel=index, run="HRATT", status="ok")])))
    return d


def test_estimates_recover_planted_values(planted, tmp_path):
    data, truth, runs = summary.load([planted], 0, 1000)
    assert len(runs) == 20 and len(summary.load([planted, planted], 0, 1000)[1]) == 20
    cells, contrasts, rare = summary.summarize(data, truth)
    cell = {(r["design"], r["program"]): r for r in cells}
    pair = {(r["design"], r["program"], r["reference"]): r for r in contrasts}
    hratt, ldak = cell["unrelated", "HRATT"], cell["unrelated", "LDAK-KVIK"]
    assert hratt["null_chi2_lo"] < 1 < hratt["null_chi2_hi"] and hratt["null_chi2"] == pytest.approx(1, abs=.03)
    assert ldak["null_chi2_lo"] > 1.05 and ldak["null_chi2"]/hratt["null_chi2"] == pytest.approx(1.1, abs=.01)
    assert hratt["slope"] == pytest.approx(1, abs=.01) and ldak["slope"] == pytest.approx(.9, abs=.01)
    # Uniform inflation raises the raw signal and leaves the calibrated one alone.
    r = pair["unrelated", "HRATT", "LDAK-KVIK"]
    assert r["signal_ratio_lo"] < 1 < r["signal_ratio_hi"] and r["signal_ratio"] == pytest.approx(1, abs=.02)
    assert r["effect_chi2_ratio_hi"] < .95
    assert pair["unrelated", "HRATT", "Linear regression"]["signal_ratio_lo"] > 1.2
    assert hratt["detection_matched"] == pytest.approx(cell["unrelated", "LDAK-KVIK"]["detection_matched"], abs=2)
    tail = {(r["program"], r["variants"]): r for r in rare if r["design"] == "groups"}
    assert tail["HRATT", "5-40"]["count_5e-08"] == 10 and tail["LDAK-KVIK", "5-40"]["count_5e-08"] == 0
    assert tail["HRATT", "5-40"]["tests"] == 10_000 == 2*tail["HRATT", "below 1%, European only"]["tests"]
    claims = {(r["claim"], r["cell"]): r["verdict"] for r in summary.criteria(cells, contrasts, rare, [])}
    assert claims["C1", "unrelated, polygenic"] in ("pass", "undecided") and claims["C1", "siblings, sparse"] == "not assessed"
    assert claims["C6", "HRATT, raw"] == "pass" and claims["C6", "LDAK-KVIK, raw"] == "fail"
    for name, rows in (("a", cells), ("b", contrasts), ("c", rare)):
        summary.write(tmp_path / f"{name}.csv", rows)
        assert len((tmp_path / f"{name}.csv").read_text().splitlines()) == len(rows) + 1


def test_loading_gradient_and_its_verdict():
    rng, m = np.random.default_rng(8), 5000
    truth, data = {}, {("neutral", "polygenic", c): {"BOLT-LMM inf": {}} for c in ("pcs", "nopcs")}
    for k in range(20):
        t = truth["neutral", k] = dict(maf=np.full(m, .2), null=np.ones(m, bool), loading=rng.random(m))
        z = rng.normal(size=(2, m))**2
        data["neutral", "polygenic", "pcs"]["BOLT-LMM inf"][k] = (z[0], None)
        data["neutral", "polygenic", "nopcs"]["BOLT-LMM inf"][k] = (z[1]*(1.1 - .25*t["loading"]), None)
    rows = summary.by_loading(data, truth)
    assert [r["fifth"] for r in rows] == [1, 2, 3, 4, 5]*2 and rows[4]["covariates"] == "nopcs"
    assert rows[4]["ratio"] == pytest.approx(.875/1.075, abs=.03) and rows[4]["ratio_lo"] < rows[4]["ratio"] < rows[4]["ratio_hi"]
    assert rows[0]["null_chi2"] == pytest.approx(1.075, abs=.03) and rows[9]["ratio"] == pytest.approx(1, abs=.03)
    verdicts = {r["cell"]: r["verdict"] for r in summary.criteria([], [], [], rows) if r["claim"] == "C8"}
    assert verdicts == {"BOLT-LMM inf, PCs": "pass", "BOLT-LMM inf, no PCs": "pass"}


def test_jackknife_and_verdicts():
    x = np.random.default_rng(3).normal(10, 1, 40)
    value, lo, hi = summary.jackknife(lambda keep: x[keep].mean(), 40)
    half = stats.t.ppf(.975, 39)*x.std(ddof=1)/np.sqrt(40)/x.mean()
    assert value == pytest.approx(x.mean()) and np.log(hi/value) == pytest.approx(half, rel=.05) == np.log(value/lo)
    base = dict(design="unrelated", covariates="pcs", trait="sparse", program="HRATT", panels=25, planned=25)
    for lo, hi, verdict in ((.97, 1.02, "pass"), (.93, .98, "undecided"), (.9, .94, "fail"), (1.06, 1.1, "fail")):
        row = dict(base, null_chi2=(lo + hi)/2, null_chi2_lo=lo, null_chi2_hi=hi, slope=1, slope_lo=.99, slope_hi=1.01)
        out = {(r["claim"], r["cell"]): r["verdict"] for r in summary.criteria([row], [], [], [])}
        assert out["C1", "unrelated, sparse"] == verdict and out["C4", "unrelated, sparse"] == "pass"
    row = dict(row, panels=20)
    assert {r["verdict"] for r in summary.criteria([row], [], [], []) if r["cell"] == "unrelated, sparse"} == {"not assessed"}
