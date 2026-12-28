"""Cost driver gates on tiny arrays. No timing run or compilation."""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import chi2

from benchmarks import retrospective_cost as study


def test_pairs_and_covariates_only_where_requested(tmp_path):
    path = tmp_path / "panel.npz"
    for layout, columns in (("unrelated", 0), ("siblings", 2)):
        np.savez(path, G=np.eye(4, dtype=np.int8), y=np.arange(4), X=np.ones((4, columns)),
                 chromosome=[1, 1, 2, 2], position=[1, 2, 1, 2], i=[0], j=[1], r=[.5])
        for arm in study.ARMS:
            y, gt, X, options = study.prepare(path, layout, arm)
            assert gt.n_samples == len(y) == 4 and (X is None) == (columns == 0)
            expected = dict(method="bolt-inf")
            if arm == "retrospective":
                expected["denominator"] = arm
                if layout == "siblings":
                    np.testing.assert_array_equal(options.pop("relatedness"), [[0], [1], [.5]])
            assert options == expected


def stats(se=1.):
    beta = np.array([-.25, .6])
    se = np.full(2, se)
    test = (beta/se)**2
    return dict(beta=beta, se=se, chi2=test, p=chi2.sf(test, 1))


@pytest.mark.parametrize("field,bad", [("beta", np.nan), ("se", -1.), ("f_stat", .2),
                                        ("p", .9), ("p", 0.), ("p", 1.01)])
def test_statistic_gate(field, bad):
    gt = SimpleNamespace(n_samples=4, n_variants=2, chromosome=[1, 2], position=[1, 1])
    data = stats()
    result = SimpleNamespace(n=4, chromosome=gt.chromosome, position=gt.position,
                             extra=dict(denominator="constant"), f_stat=data.pop("chi2"), **data)
    study.checked_stats(result, gt, "constant")
    with pytest.raises(ValueError, match="wrong denominator"):
        study.checked_stats(result, gt, "retrospective")
    with pytest.raises(ValueError, match="pair count"):
        study.checked_stats(result, gt, "constant", 1)
    getattr(result, field)[0] = bad
    with pytest.raises(ValueError, match="inconsistent"):
        study.checked_stats(result, gt, "constant")


def test_only_new_inference_can_change_with_equal_effects_and_solves(tmp_path):
    a = dict(layout="siblings", replicate=0, arm="default", input_sha256="hash", source="src",
             status="ok", path="a", warm_s=2., solves=[[32, 12]])
    b = dict(a, arm="retrospective", path="b", warm_s=3.)
    for row, se in ((a, 1.), (b, 1.25)):
        (tmp_path / row["path"]).mkdir()
        np.savez(tmp_path / row["path"] / "stats.npz", **stats(se))
    result = study.pair(tmp_path, a, b)
    assert result["pass"] and result["ratio"] == 1.5
    assert not study.pair(tmp_path, a, dict(b, arm="noise"))["pass"]
    for key in ("status", "input_sha256", "solves", "source", "replicate"):
        assert not study.pair(tmp_path, a, {**b, key: "changed"})["pass"]
    np.savez(tmp_path / "b/stats.npz", **dict(stats(), beta=-stats()["beta"]))
    assert not study.pair(tmp_path, a, b)["pass"]


def test_noise_gate_requires_five_complete_pairs():
    rows = [dict(arm=arm, status="ok", prep_s=.1, first_s=.5, warm_s=.2, wall_seconds=1.,
                 peak_rss_bytes=100+rep) for arm in study.ARMS for rep in range(5)]
    pairs = [{"arm": arm, "replicate": rep, "pass": True, "ratio": rate}
             for arm, rate in [("retrospective", 1.1), ("noise", 1.)] for rep in range(5)]

    def summary():
        return study.summarize("siblings", rows, pairs)

    result = summary()
    assert result["verdict"] == "slower" and result["noise_factor"] == 1.05
    assert result["default_peak_rss_bytes_median"] == 102 and result["default_peak_rss_bytes_max"] == 104
    pairs[-1]["ratio"] = .9
    assert summary()["verdict"] == "not distinguished"
    for pair in pairs[:5]:
        pair["ratio"] = .75
    assert summary()["verdict"] == "faster"
    for pair in pairs[:2]:
        pair["ratio"] = 1.1
    assert summary()["verdict"] == "not distinguished"
    pairs[-1]["pass"] = False
    assert summary()["verdict"] == "invalid"
    pairs.pop()
    assert summary()["verdict"] == "invalid"
