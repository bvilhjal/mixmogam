"""Pairing and decision rules on tiny data, without benchmarking in CI."""
import csv
import json
from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks import marker_cost as study


def panel(path, layout):
    q = np.array([0, 0, 1, 1]) if layout == "discrete" else np.array([.1, .1, .5, .9])
    data = dict(G=np.eye(4, dtype=np.int8), y=np.arange(4), X=np.column_stack((q, np.arange(4))),
                chromosome=[1, 1, 2, 2], position=[1, 2, 1, 2], i=[0], j=[1], r=[.5], ancestry=q)
    np.savez(path, **data)
    return data


@pytest.mark.parametrize("layout,keyword", [("discrete", "variance_groups"), ("continuous", "variance_axis")])
def test_inputs_and_duplicate_arm(tmp_path, layout, keyword):
    path = tmp_path / "panel.npz"
    data = panel(path, layout)
    for arm in study.ARMS:
        y, gt, X, options = study.prepare(path, layout, arm)
        assert gt.n_samples == len(y) == 4 and np.array_equal(data["X"], X)
        expected = dict(method="bolt-inf")
        if arm != "default":
            np.testing.assert_array_equal(options.pop("relatedness"), [[0], [1], [.5]])
            expected["denominator"] = "marker" if arm == "marker" else "retrospective"
        if arm == "marker":
            np.testing.assert_array_equal(options.pop(keyword), data["ancestry"])
        assert options == expected
    with pytest.raises(ValueError, match="ancestry vector"):
        study.prepare(path, "continuous" if layout == "discrete" else "discrete", "marker")
    np.savez(path, **dict(data, X=np.ones((4, 1))))
    with pytest.raises(ValueError, match="appear in X"):
        study.prepare(path, layout, "default")


def test_paired_cost_and_failures(tmp_path):
    group = {}
    for arm, warm_s, rss in zip(study.ARMS, (1., 1.1, 1.32, 1.1), (80, 90, 110, 93)):
        group[arm] = dict(layout="discrete", replicate=0, arm=arm, status="ok", path=arm,
                          source="src", input_sha256="hash", solves=[[3, 10]], prep_s=.1,
                          first_s=2., wall_seconds=4., warm_s=warm_s, peak_rss_bytes=rss)
        (tmp_path / arm).mkdir()
        np.savez(tmp_path / arm / "stats.npz", beta=[.5], se=[1.2 if arm == "marker" else 1.])
    comparisons = list(study.compare(tmp_path, group))
    rows = [dict(r, replicate=i) for r in group.values() for i in range(5)]
    pairs = [dict(p, replicate=i) for p in comparisons for i in range(5)]

    def summary():
        return study.summarize("discrete", rows, pairs)

    result = summary()
    assert result["valid"] and result["noise_factor"] == 1.05
    assert result["noise_max_abs_rss_delta_bytes"] == 3
    assert result["marker_peak_rss_bytes_median"] == result["marker_peak_rss_bytes_max"] == 110
    assert result["marker_vs_retrospective_rss_delta_bytes_median"] == 20
    assert result["marker_vs_default_ratio_median"] == 1.32
    assert result["marker_vs_retrospective_ratio_median"] == pytest.approx(1.2)
    assert result["marker_vs_retrospective_verdict"] == "slower"
    pairs[0]["ratio"] = .8
    assert summary()["marker_vs_retrospective_verdict"] == "not distinguished"
    assert summary()["marker_vs_default_verdict"] == "slower"
    pairs[-1]["replicate"] = 0
    assert not summary()["valid"]
    group["marker"]["solves"] = [[3, 11]]
    np.savez(tmp_path / "noise/stats.npz", beta=[.5], se=[1.01])
    assert not any(p["pass"] for p in study.compare(tmp_path, group))


def test_rotated_schedule_and_archive(tmp_path, monkeypatch):
    # Standalone snapshot, as on replay. No local power guard or process launch.
    (tmp_path / "mixmogam").mkdir()
    (tmp_path / "mixmogam/__init__.py").touch()
    driver = tmp_path / "marker_cost.py"
    driver.touch()
    driver.with_name("marker_cost_plan.md").write_text("plan")
    monkeypatch.setattr(study, "__file__", str(driver))
    monkeypatch.setattr(study.H, "power_state", dict)
    monkeypatch.setattr(study.H, "environment_manifest", dict)
    out = tmp_path / "study"
    args = SimpleNamespace(out=out, discrete=tmp_path / "d.npz", continuous=tmp_path / "c.npz")
    calls = []

    def measure(out, cache, layout, rep, arm, path, expected, max_load, *, driver):
        assert max_load is None and driver == "marker_cost.py"
        assert path == getattr(args, layout) and expected == study.H.digest(path)
        calls.append((layout, rep, arm))
        name = f"{layout}-{rep}-{arm}"
        (out / name).mkdir()
        np.savez(out / name / "stats.npz", beta=[.5])
        return dict(layout=layout, replicate=rep, arm=arm, status="ok", path=name,
                    source="src", input_sha256=expected, solves=[[3, 10]], prep_s=.1,
                    first_s=2., wall_seconds=4., warm_s=1., peak_rss_bytes=100)

    monkeypatch.setattr(study.base, "measure", measure)
    for layout in study.LAYOUTS:
        panel(getattr(args, layout), layout)
    assert study.run(args, tmp_path) == 0
    for layout in study.LAYOUTS:
        assert calls.pop(0) == (layout, "prime", "marker")
        for rep in range(5):
            for idx in range(4):
                assert calls.pop(0) == (layout, rep, study.ARMS[(rep+idx) % 4])
    assert not calls
    completion = json.loads((out / "completion.json").read_text())
    assert completion["requested"] == completion["ok"] == 40
    assert completion["passed"] == completion["comparisons"] == 30
    assert len(list(csv.DictReader((out / "measurements.csv").read_text().splitlines()))) == 40
    for name, digest in json.loads((out / "hashes.json").read_text()).items():
        assert study.H.digest(out / name) == digest
