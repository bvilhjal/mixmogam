"""Benchmark harness/portability fixes and test-helper deduplication.

Covers the 2026-12-27 review items M19 (harness), m26, m27 and m30:
snapshot-by-reference on a clean tree, recorded child thread
environments, the scaling-ladder default output directory, five-variable
thread pinning, deterministic HRATT result selection, the int8 driver's
RSS units and atomic JSON, and the centralised test helpers.
"""

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
TESTS = Path(__file__).resolve().parent


def _load(name):
    spec = importlib.util.spec_from_file_location(name, BENCH / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


harness = _load("_harness")


def _git(repo, *args):
    subprocess.run(["git", "-C", str(repo), *args], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


@pytest.fixture
def source_repo(tmp_path):
    """A one-commit mixmogam-shaped git repository."""
    if shutil.which("git") is None:
        pytest.skip("requires git")
    repo = tmp_path / "repo"
    (repo / "mixmogam").mkdir(parents=True)
    (repo / "mixmogam" / "__init__.py").write_text("__version__ = '0'\n")
    (repo / "mixmogam" / "a.py").write_text("x = 1\n")
    _git(repo, "init", "-q")
    _git(repo, "add", "mixmogam")
    _git(repo, "-c", "user.email=t@t", "-c", "user.name=t", "commit", "-qm", "one")
    return repo


def test_snapshot_references_a_clean_tree(source_repo, tmp_path):
    extra = tmp_path / "driver.txt"
    extra.write_text("driver\n")
    dest = tmp_path / "archive" / "src"
    manifest = harness.snapshot(source_repo, dest, extra_files=(extra,))
    head = subprocess.check_output(
        ["git", "-C", str(source_repo), "rev-parse", "HEAD"], text=True).strip()
    assert manifest["mode"] == "reference" and manifest["commit"] == head
    assert manifest["snapshot"] == str(source_repo.resolve())
    assert manifest["snapshot_dir"] == str(dest)
    assert not list(dest.rglob("*.py"))  # no duplicated package files
    assert (dest / "driver.txt").read_text() == "driver\n"  # extras still copied
    recorded = json.loads((dest / "snapshot.json").read_text())
    assert recorded["mode"] == "reference" and recorded["commit"] == head
    for rel in ("mixmogam/__init__.py", "mixmogam/a.py"):
        assert manifest["sha256"][rel] == harness.digest(source_repo / rel)


@pytest.mark.parametrize("dirty", ["modified", "untracked"])
def test_snapshot_copies_a_dirty_tree(source_repo, tmp_path, dirty):
    if dirty == "modified":
        (source_repo / "mixmogam" / "a.py").write_text("x = 2\n")
    else:
        (source_repo / "mixmogam" / "b.py").write_text("y = 1\n")
    dest = tmp_path / "archive" / "src"
    manifest = harness.snapshot(source_repo, dest)
    assert manifest["mode"] == "copy" and manifest["snapshot"] == str(dest)
    assert (dest / "mixmogam" / "a.py").exists()
    if dirty == "modified":
        assert (dest / "mixmogam" / "a.py").read_text() == "x = 2\n"
    else:
        assert (dest / "mixmogam" / "b.py").read_text() == "y = 1\n"


def test_snapshot_copy_files_forces_a_copy(source_repo, tmp_path):
    dest = tmp_path / "archive" / "src"
    manifest = harness.snapshot(source_repo, dest, copy_files=True)
    assert manifest["mode"] == "copy" and manifest["snapshot"] == str(dest)
    assert (dest / "mixmogam" / "__init__.py").exists()
    assert json.loads((dest / "snapshot.json").read_text())["mode"] == "copy"


def test_snapshot_copies_a_non_git_tree(tmp_path):
    root = tmp_path / "plain"
    (root / "mixmogam").mkdir(parents=True)
    (root / "mixmogam" / "__init__.py").write_text("__version__ = '0'\n")
    dest = tmp_path / "archive" / "src"
    manifest = harness.snapshot(root, dest)
    assert manifest["mode"] == "copy" and manifest["commit"] is None
    assert (dest / "mixmogam" / "__init__.py").exists()


def test_measure_records_the_child_thread_environment(tmp_path, monkeypatch):
    monkeypatch.setattr(harness, "power_state", lambda: {"guard": "test"})
    env = harness.child_environment(3, blas_threads=1)
    result = harness.measure([sys.executable, "-c", ""], tmp_path / "pinned", env=env)
    assert result["thread_environment"]["OPENBLAS_NUM_THREADS"] == "1"
    assert result["thread_environment"]["VECLIB_MAXIMUM_THREADS"] == "1"
    assert result["thread_environment"]["NUMBA_NUM_THREADS"] == "3"
    recorded = json.loads((tmp_path / "pinned" / "worker.json").read_text())
    assert recorded["thread_environment"] == result["thread_environment"]
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "7")
    inherited = harness.measure([sys.executable, "-c", ""], tmp_path / "inherited")
    assert inherited["thread_environment"]["OPENBLAS_NUM_THREADS"] == "7"


def test_scaling_ladder_default_output_dir(tmp_path, monkeypatch):
    ladder = _load("scaling_ladder")
    monkeypatch.setattr(ladder, "ROOT", tmp_path)
    default = ladder.output_dir(None)  # archive_dir created it; must not raise
    assert default.is_dir() and default.name.endswith("-scaling-ladder")
    requested = ladder.output_dir(tmp_path / "chosen")
    assert requested == (tmp_path / "chosen").resolve() and requested.is_dir()
    with pytest.raises(FileExistsError):
        ladder.output_dir(tmp_path / "chosen")


def test_run_benchmarks_thread_env_pins_all_five():
    driver = _load("run_benchmarks")
    env = driver.thread_env(2, base={})
    assert {key: env[key] for key in harness.THREAD_VARS} == {key: "2" for key in harness.THREAD_VARS}


def test_efficiency_paired_thread_pinning_and_recording(tmp_path, monkeypatch):
    paired = _load("efficiency_paired")
    base = paired.worker_thread_env()
    assert base == {key: "1" for key in harness.THREAD_VARS}
    four = paired.worker_thread_env("hratt-he-4t")
    assert four["NUMBA_NUM_THREADS"] == "4" and four["VECLIB_MAXIMUM_THREADS"] == "1"
    assert paired.worker_thread_env("exact")["NUMBA_NUM_THREADS"] == "1"
    monkeypatch.setattr(paired, "power_state", lambda: {"guard": "test"})
    command = [sys.executable, "-c",
               "import json; json.dump({'fit_seconds': 0.0}, open('diagnostics.json', 'w'))"]
    result = paired.measured(command, tmp_path / "worker",
                             dict(os.environ, **four))
    assert result["thread_environment"]["NUMBA_NUM_THREADS"] == "4"
    assert result["thread_environment"]["OPENBLAS_NUM_THREADS"] == "1"
    assert json.loads((tmp_path / "worker" / "measurement.json").read_text())["thread_environment"] == result["thread_environment"]


def test_hratt_ids_file_is_deterministic(tmp_path):
    hratt = _load("hratt_weights_binary")
    with pytest.raises(ValueError, match="expected one hratt"):
        hratt.hratt_ids_file(tmp_path)
    (tmp_path / "hratt-he.npz").touch()
    assert hratt.hratt_ids_file(tmp_path).name == "hratt-he.npz"
    (tmp_path / "hratt-reml.npz").touch()
    with pytest.raises(ValueError, match="expected one hratt"):
        hratt.hratt_ids_file(tmp_path)
    (tmp_path / "hratt.npz").touch()
    assert hratt.hratt_ids_file(tmp_path).name == "hratt.npz"  # canonical name wins


def test_int8_driver_rss_units_threads_and_atomic_json(tmp_path, monkeypatch):
    bench = _load("bench_ldpred3_int8")
    monkeypatch.setattr(bench.sys, "platform", "darwin")
    assert bench._peak_rss_mb(2 * 2**20) == pytest.approx(2.0)  # bytes
    monkeypatch.setattr(bench.sys, "platform", "linux")
    assert bench._peak_rss_mb(2048) == pytest.approx(2.0)  # KiB
    assert bench._peak_rss_mb() > 0
    env = bench._thread_env(3, base={})
    assert {key: env[key] for key in bench.THREAD_VARS} == {key: "3" for key in bench.THREAD_VARS}
    assert set(bench.THREAD_VARS) == set(harness.THREAD_VARS)
    out = tmp_path / "run-x.json"
    bench._write_json_atomic(str(out), {"a": 1})
    bench._write_json_atomic(str(out), {"a": 2})
    assert json.loads(out.read_text()) == {"a": 2}
    assert not Path(f"{out}.tmp").exists()


def test_test_helpers_are_centralised():
    from tests import _helpers
    from tests.conftest import require_numba_threads as via_conftest
    from tests.test_stage1_subset import ld_panel as via_subset

    assert via_conftest is _helpers.require_numba_threads
    assert via_subset is _helpers.ld_panel  # older cross-test imports still resolve
    pytest.importorskip("numba")
    assert _helpers.require_numba_threads(1) == 1
    G1, gt = _helpers.ld_panel(30, 40, n_chrom=2, seed=5)
    G2, _ = _helpers.ld_panel(30, 40, n_chrom=2, seed=5)
    np.testing.assert_array_equal(G1, G2)
    assert gt.n_samples == 30 and gt.n_variants == 40
    assert not _helpers._std(np.ones((3, 2))).any()  # zero-variance columns stay finite
    for name in ("test_decode_and_whitening.py", "test_loco_parallel.py", "test_spa.py",
                 "test_stage1_stream.py", "test_vb_parallel.py"):
        text = (TESTS / name).read_text()
        assert "def _require" not in text and "def require_threads" not in text, name
    for name in ("test_stage1_hm3.py", "test_stage1_stream.py"):
        assert "test_stage1_subset import" not in (TESTS / name).read_text(), name
