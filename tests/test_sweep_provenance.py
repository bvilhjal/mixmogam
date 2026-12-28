"""Fit records follow the dispatched sweep, including candidates in model selection."""

from types import SimpleNamespace

import numpy as np
import pytest

from mixmogam import _rust, _vb, gwas, twostep
from mixmogam._loco import LocoGenotypes
from mixmogam.genotypes import Genotypes
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2
from .conftest import require_numba_threads


@pytest.fixture
def calls(monkeypatch):
    """Record the actual native boundary on any CPU, then evaluate the reference."""
    workers = []

    def sweep(*args):
        workers.append(args[-1])
        _vb._sweep_block(*args[:-1])

    monkeypatch.setattr(_rust, "require", lambda: SimpleNamespace(sweep_block=sweep))
    return workers


@pytest.fixture
def panel():
    rng = np.random.default_rng(82)
    G = rng.binomial(2, 0.3, size=(120, 60)).astype(np.int8)
    gt = Genotypes(G, chromosome=np.repeat([1, 2, 3], 20)).variant_major()
    return G[:, 0] + rng.normal(size=120), gt


@pytest.mark.parametrize("stage1,h2,backend", [
    ("enet", 0.0, None), ("enet", 0.3, "rust"),
    ("ldpred3-inf", 0.3, None), ("auto", 0.3, "rust"),
])
def test_hratt_sweep_dispatch_and_saved_fit(panel, calls, monkeypatch, tmp_path, stage1, h2, backend):
    y, gt = panel
    variance = twostep._hratt_variance
    monkeypatch.setattr(twostep, "_hratt_variance", lambda *a, **kw: {**variance(*a, **kw), "h2": h2})
    monkeypatch.setattr(twostep, "structure_test", lambda *a, **kw: {"strong": False})
    # Force the alternative to win when both candidates are evaluated.
    alternative = twostep.ldpred3_stage1_scores

    def winner(st, ys, h2, folds, held, **kw):
        out = alternative(st, ys, 0.0, folds, held, **kw)
        out["mse"][:] = 0.0
        return out

    monkeypatch.setattr(twostep, "ldpred3_stage1_scores", winner)
    opts = dict(stage1=stage1, rust=True, alphas=(-0.25,), grid=[(0.5, 0.5)],
                heritability_method="he", loco_folds=2)
    fit = hratt_step1(y, gt, **opts)
    assert bool(calls) == (backend == "rust")
    assert fit.extra["sweep_backend"] == backend
    if stage1 == "auto":
        assert fit.extra["stage1_selection"]["chosen"] == "ldpred3-inf"
    fit.save(tmp_path / "s1.npz")
    calls.clear()
    loaded = HrattStep1.load(tmp_path / "s1.npz")
    assert hratt_step2(loaded, gt, chunk_bytes=500).extra["sweep_backend"] == backend
    assert not calls
    assert gwas(y, gt, method="hratt", **opts).extra["sweep_backend"] == backend
    assert bool(calls) == (backend == "rust")


@pytest.mark.parametrize("iterations,backend", [(0, None), (1, "rust")])
@pytest.mark.filterwarnings("ignore:variational fit did not converge")
def test_direct_bolt_records_cv_sweeps_when_returning_inf(panel, calls, iterations, backend):
    y, gt = panel
    result = twostep.bolt(y, gt, rust=True, grid=[(0.5, 0.5)], n_folds=2, vb_max_iter=iterations)
    assert not result.extra["use_mixture"]
    assert result.extra["sweep_backend"] == backend
    assert bool(calls) == (backend == "rust")


def test_threaded_matrix_products_keep_the_requested_sweep_workers(panel, calls, monkeypatch):
    require_numba_threads(5)
    pytest.importorskip("threadpoolctl")
    monkeypatch.setattr(_vb, "_GEMM_MIN_SAMPLES", 1)
    y, gt = panel
    lg = LocoGenotypes(gt, gt.chromosome - 1, None)
    eng = _vb.VBEngine(lg, rust=True, n_threads=5)
    p = 65  # five 16-column chunks
    eng.fit(np.repeat(y[:, None], p, axis=1), np.full(p, -1), np.full(p, -1),
            _vb.PRIOR_ENET, np.tile([0.5, 1.0, 0.01], (p, 1)), np.ones(p), max_iter=1)
    assert set(calls) == {5}


@pytest.mark.parametrize("has_numba", [False, True])
def test_hratt_rust_threads_independent_of_numba(panel, calls, monkeypatch, has_numba):
    y, gt = panel
    monkeypatch.setattr(_vb, "HAS_NUMBA", has_numba)
    monkeypatch.setattr(_vb, "config", SimpleNamespace(NUMBA_NUM_THREADS=1), raising=False)
    monkeypatch.setattr(_vb, "_blocktime", False)  # do not ask Numba, which may be absent, for its OpenMP runtime
    variance = twostep._hratt_variance
    monkeypatch.setattr(twostep, "_hratt_variance", lambda *a, **kw: {**variance(*a, **kw), "h2": 0.3})
    opts = dict(method="hratt", rust=True, alphas=(-0.25,), grid=[(0.5, 0.5)],
                heritability_method="he", loco_folds=2)
    serial = gwas(y, gt, **opts)
    calls.clear()
    threaded = gwas(y, gt, n_threads=2, **opts)
    assert set(calls) == {2}
    assert threaded.extra["sweep_backend"] == "rust"
    np.testing.assert_array_equal(threaded.p, serial.p)
