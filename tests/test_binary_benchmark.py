"""Small deterministic checks of the two HRATT calibration drivers."""
import csv
import json
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import stats

import mixmogam
from mixmogam import Genotypes, _binary, twostep
from mixmogam.io import plink
from benchmarks import hratt_followups as followups

hb = followups.hb


def test_binary_reference_uses_primary_ids(tmp_path):
    for name in ("hratt-bin-w", "hratt-linear", "hratt-bin", "logistic"):
        (tmp_path / f"{name}.npz").touch()
    assert hb.hratt_ids_file(tmp_path).name == "hratt-bin.npz"


@pytest.fixture
def case(tmp_path, monkeypatch):
    rng = np.random.default_rng(42)
    n = 200
    gt = Genotypes(rng.binomial(2, 0.3, (n, 16)).astype(np.int8), chromosome=np.repeat([1, 2], 8),
                   variant_ids=np.arange(16).astype(str))
    monkeypatch.setattr(plink, "read_plink", lambda path: gt)
    (tmp_path / "case.json").write_text('{"method_seed": 1}')
    for name, col in (("phenotype", np.arange(n) % 4 == 0), ("weights", rng.uniform(.5, 2., n)),
                      ("covariates", rng.normal(size=n))):
        np.savetxt(tmp_path / f"{name}.txt", np.column_stack([np.zeros(n), np.arange(n), col]))
    return tmp_path


def test_binary_ablation_retains_fitted_null(case, monkeypatch):
    def no_fixed_refit(*args, **kwargs):
        pytest.fail("ablation refitted a fixed offset")

    monkeypatch.setattr(_binary, "group_null_fits", no_fixed_refit)
    original = _binary.score_pass
    expected = []

    def step2(y, gt, X, sample_weights=None, **options):
        st = twostep._setup(y, gt, X, 25, 4096, trait="binary", sample_weights=sample_weights)
        # An anti-predictive score must be dropped rather than forced back into the null.
        pred = np.repeat(-st.y_p[:, None], 2, axis=1)
        res = twostep._hratt_binary_step2(st, gt, pred, 1., 1., np.inf, 1, {"lambda": 1.}, crossfit=True)
        assert res.extra["offsets_dropped"] == 2
        expected.append(res.p)
        return res

    monkeypatch.setattr(mixmogam, "gwas", step2)
    methods = ["hratt-bin", "hratt-bin-w"]
    hb.worker(case, methods)
    assert _binary.score_pass is original
    for i, method in enumerate(methods):
        with np.load(case / f"{method}.npz") as data:
            np.testing.assert_allclose(data["p_normal"], expected[i], rtol=2e-13)
            assert ("p_model" in data) == (i == 0)


def test_pooled_variance_and_tails_both_change_and_restore(case, monkeypatch):
    patched = lambda: (twostep._ancestry_ratio, twostep._allele_probabilities, twostep._genotype_spa,
                       twostep._genotype_tails, twostep._retro_stats, _binary.score_pass)
    original = patched()
    seen = []

    def inspect(y, gt, **options):
        if twostep._ancestry_ratio is not original[0]:
            np.testing.assert_array_equal(twostep._ancestry_ratio(np.empty((4, 1))), np.ones(4))
            seen.append(twostep._allele_probabilities is not original[1])
        else:
            seen.append(False)
        return SimpleNamespace(p=np.ones(16), beta=np.zeros(16), variant_ids=gt.variant_ids, extra={})

    monkeypatch.setattr(mixmogam, "gwas", inspect)
    followups.worker(case, ["hratt-bin-w-pooled", "hratt-bin-w"])
    assert seen == [True, False]
    record = json.loads((case / "local.diagnostics.json").read_text())
    assert "error" not in record["hratt-bin-w-pooled"]
    assert record["hratt-bin-w"] == {"error": "KeyError: 'scores'"}  # the stand-in runs no score test
    assert patched() == original


def test_pooled_rates_use_panel_as_uncertainty_unit():
    counts = [hb.tail_counts(np.r_[np.zeros(k), np.ones(n-k)], np.ones(n), np.ones(n, bool))
              for n, k in ((100, 2), (200, 8), (100, 2))]
    row = hb.pooled_rates(counts)
    assert row["rate_0.01"] == pytest.approx(.03)
    assert row["rate_mcse_0.01"] == pytest.approx(stats.sem([-1., 2., -1.]) / (400/3))
    assert np.isnan(hb.pooled_rates(counts[:1])["rate_mcse_0.01"])


def test_missing_and_nonconverged_results_cannot_pass(tmp_path):
    key = (0., "null", "binary", .05, "S0")
    hb.save_json(tmp_path / "environment.json", {"args": {"null_reps": 30, "mixed_reps": 10,
                                                           "n": 5000, "m": 20000, "population": 40000}})
    case = tmp_path / "fst0_rep01" / hb.case_name(key)
    case.mkdir(parents=True)
    config = dict(zip(("fst", "architecture", "trait", "prevalence", "scenario"), key), rep=1)
    hb.save_json(case / "status.json", {"ok": True})
    hb.save_json(case / "summary.json", {"config": config, "methods": {"hratt-bin": {
        "extra": {"cv_converged": False}}}})
    result = hb.summarize_grid(tmp_path, [key], lambda k: ["hratt-bin"], lambda *_: {"P": {"pass": True}})
    assert not result["P"]["pass"]
    with (tmp_path / "statuses.csv").open() as fh:
        statuses = [r["status"] for r in csv.DictReader(fh)]
    assert statuses == ["not_converged"] + ["failed"] * 29
    assert not hb.paired({"a": [{"rep": 1}], "b": [{"rep": 2}]}, "a", "b")


def test_empty_scenario_is_not_a_completed_protocol(tmp_path):
    import json
    hb.save_json(tmp_path / "environment.json", {"args": {"scenarios": ["absent"]}})
    hb.summarize_grid(tmp_path, [], lambda k: [], lambda *_: {})
    assert not json.loads((tmp_path / "completion.json").read_text())["complete"]
