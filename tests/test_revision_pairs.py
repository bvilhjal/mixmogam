"""Small gate tests for paired cost comparisons. No benchmark or JIT required."""
import json

import numpy as np
import pytest

from benchmarks import revision_pairs as study


def test_reproducible_panel():
    a, b = study.panel(192, 256, 4), study.panel(192, 256, 4)
    for k in a:
        np.testing.assert_array_equal(a[k], b[k])
    present = a["missing"] >= 0
    assert present.any() and not present.all()
    np.testing.assert_array_equal(a["missing"][present], a["complete"][present])
    np.testing.assert_array_equal(a["traits"][:, 0], a["y"])
    np.testing.assert_array_equal(a["binary"], a["y"] >= np.sort(a["y"])[-19])


def test_agreement_rejects_changed_significance_even_within_tolerance():
    a = dict(p=np.array([.05/100]), beta=np.array([1.]), se=np.array([.2]))
    b = dict(a, p=a["p"] * .999999)
    result = study.compare(a, b, 100)
    assert result["max_log10p"] < 1e-4 and result["call_changes"] == 1
    assert not result["pass"]
    c = dict(a, se=a["se"] + 1e-8)
    assert study.compare(a, c, 100)["pass"]
    assert not study.compare(a, c, 100, strict=True)["pass"]


@pytest.mark.parametrize("p", [np.nan, -1., 0., 1.01, np.inf])
def test_bad_value_in_both_runs_never_counts_as_agreement(p):
    data = dict(p=np.array([p]), beta=np.ones(1))
    assert not study.compare(data, data, 100)["pass"]


def test_failed_fits_and_input_or_diagnostic_mismatches(tmp_path):
    a = dict(status="ok", cell="test", replicate=0, arm="before", packed_sha256="g",
             input_sha256="hash", modes="[]")
    for field in ("status", "input_sha256", "packed_sha256", "modes"):
        b = dict(a, arm="after")
        b[field] = "not_converged" if field == "status" else "changed"
        assert not study.pair(tmp_path, a, b)["pass"]


def test_decision_requires_complete_pairs_above_noise_in_both_directions():
    pairs = [{"candidate": arm, "replicate": rep, "pass": True, "ratio": rate, "max_log10p": 0.}
             for arm, rate in [("after", 2.), ("noise", 1.1)] for rep in range(5)]
    def verdict():
        return study.summarize("test", pairs, [], "after")["verdict"]
    assert verdict() == "faster"
    pairs[-1]["ratio"] = .4
    assert verdict() == "not distinguished"
    pairs[-1]["ratio"] = 1.
    for p in pairs[:5]:
        p["ratio"] = 0.5
    assert verdict() == "slower"
    pairs[-1]["pass"] = False
    assert verdict() == "invalid"
    pairs.pop()
    assert verdict() == "invalid"


def test_failed_worker_preserves_costs_and_continues(tmp_path, monkeypatch):
    def failed(cmd, directory, env, max_load):
        assert all(env[key] == "1" for key in study.H.THREAD_VARS)
        assert env["PYTHONPATH"] == str(tmp_path / "before")
        directory.mkdir(parents=True)
        record = dict(wall_seconds=3, user_seconds=2, system_seconds=1, exit_code=1,
                      peak_rss_bytes=1000, load_wait_seconds=0, load_average_before=[2, 1, 1])
        (directory / "worker.json").write_text(json.dumps(record))
        raise RuntimeError("deliberate worker failure")
    monkeypatch.setattr(study.H, "measure", failed)
    row = study.measure(tmp_path, tmp_path, "binary", 0, "before", "input", "", 5)
    assert row["status"] == "failed" and row["wall_seconds"] == 3 and row["exit_code"] == 1
    assert "warm_s" not in row
