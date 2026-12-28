"""Small analytical arm B examples. No simulation or model fitting."""
import csv
import json
from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks import scale_report, scale_study as study


def test_independent_panels_count_equally_and_missing_panels_are_visible():
    common = dict(cell="B1-null", method="exact", reference_set="genetic null", status="ok",
                  n_variants=100, n_untested=0, n_qtl=0, rejection_01=0, rejection_001=0)
    rows = [dict(common, n_reference=100, rejection_05=10, lambda_gc=1.),
            dict(common, n_reference=50, rejection_05=20, lambda_gc=2., effect_slope=.8),
            dict(common, status="not_converged"), dict(common, status="failed")]
    result = study._calibration_summary(rows)
    assert (result["replicates"], result["ok"], result["not_converged"], result["failed"]) == (4, 2, 1, 1)
    assert result["rejection_05_rate"] == pytest.approx(.25)
    assert result["rejection_05_mcse"] == pytest.approx(.15)
    assert result["lambda_gc_mcse"] == pytest.approx(.5)
    assert result["effect_slope_panels"] == 1 and result["effect_slope_mcse"] is None
    assert result["power_05m_panels"] == 0 and result["power_05m_rate"] is None
    failed = study._calibration_summary(rows[2:])
    assert failed["lambda_gc_mean"] is None and failed["rejection_05_rate"] is None


def test_untested_middle_qtl_and_missing_effect_keep_truth_aligned(tmp_path, monkeypatch):
    # Synthetic worker files, including one nonconverged fit and one exited child.
    def fake_measure(command, directory, **kwargs):
        rep = json.loads((directory / "job.json").read_text())["replicate"]
        measured = dict(wall_seconds=1, peak_rss_bytes=800, user_seconds=.8, system_seconds=.1,
                        load_average_before=[2, 2, 1], exit_code=1 if rep == 3 else 0)
        if rep == 3:
            study.save_json(directory / "worker.json", measured)
            raise RuntimeError("deliberate worker failure")
        study.save_json(directory / "diagnostics.json", dict(
            fit_seconds=.2, panel_seconds=.1, warnings=[], has_numba=True,
            extra=dict(cv_converged=[True, rep == 1], loco_converged=True)))
        null = directory.name.startswith(("B1", "B3"))
        qtl = np.array([] if null else [0, 1, 2, 4, 5], dtype=int)
        effects = np.array([] if null else [1., -50., 2., 3., 20.])
        np.save(directory / "qtl.npy", qtl)
        np.save(directory / "true_effects.npy", effects)
        np.save(directory / "null_variants.npy", ~np.isin(np.arange(6), qtl))
        np.savez(directory / "result.npz", p=[.1, np.nan, .1, .01, .1, .1],
                 beta=[2., -100., 4., 0., 6., np.nan])
        return measured

    monkeypatch.setattr(study, "METHODS", ["hratt-he"])
    monkeypatch.setattr(study, "measure", fake_measure)
    args = SimpleNamespace(reps=3, max_load=None)
    rows = study.arm_calibration(tmp_path, args)
    study.write_summary(tmp_path, rows, args)
    path = tmp_path / "B-calibration"
    with (path / "summary.csv").open() as f:
        summary = list(csv.DictReader(f))
    assert summary[0]["reference_set"] == "genetic null"
    mixed = summary[1]
    assert mixed["reference_set"] == "noncausal" and "fpr_05_rate" not in mixed
    assert (mixed["n_qtl"], mixed["n_reference"]) == ("4", "1")
    assert float(mixed["effect_slope_mean"]) == pytest.approx(2.)
    assert (mixed["ok"], mixed["not_converged"], mixed["failed"]) == ("1", "1", "1")
    assert "1 / 1 / 1" in "\n".join(scale_report.calibration_section(tmp_path))


def test_legacy_arm_b_report_does_not_promote_marker_intervals(tmp_path):
    arm = tmp_path / "B-calibration"
    arm.mkdir()
    study.write_csv(arm / "summary.csv", [dict(cell="B2-mixed", method="bolt", fpr_05_rate=.08,
                    fpr_05_ci_low=.079, fpr_05_ci_high=.081, effect_slope_mean=.9)])
    text = "\n".join(scale_report.calibration_section(tmp_path))
    assert "noncausal" in text and "0.0800" in text and "0.079" not in text and "unknown" in text
    for i, status in enumerate(("ok", "not_converged", "failed"), 1):
        directory = arm / f"B2-mixed__bolt__rep{i:02d}"
        directory.mkdir()
        if status == "failed":
            study.save_json(directory / "measurement.json", {"exit_code": 1})
        else:
            study.save_json(directory / "diagnostics.json", {"extra": {"cv_converged": status == "ok"}})
    assert "1 / 1 / 1" in "\n".join(scale_report.calibration_section(tmp_path))


def test_unmeasured_guard_refusal_stops_arm(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise RuntimeError("benchmarks require AC power")
    monkeypatch.setattr(study, "measure", refuse)
    with pytest.raises(RuntimeError, match="require AC power"):
        study.arm_calibration(tmp_path, SimpleNamespace(reps=1, max_load=None))
