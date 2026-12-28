"""Known-ancestry synthetic references for the paired LOCO simulations."""

import numpy as np
import pytest

from benchmarks import marker_panels as study


@pytest.fixture
def reference(tmp_path, monkeypatch):
    # The first site in every window records the exact source of the strand.
    monkeypatch.setattr(study.panels, "_N", 256)
    rng = np.random.default_rng(128)
    a, b = rng.integers(2, size=(2, 96, 48, 64), dtype=np.uint8)
    a[:, :, 0] = 0
    b[:, :, 0] = 1
    eur, other = tmp_path / "a.npz", tmp_path / "b.npy"
    np.savez(eur, h=a, positions=np.tile(np.arange(1, 65)*6000, (96, 1)))
    np.save(other, b)
    return eur, other


@pytest.mark.parametrize("cell", ["discrete", "continuous"])
def test_marker_layout_and_pedigree_after_concatenation(reference, cell):
    d = study.simulate(*reference, cell, 17, n=512)
    repeat = study.simulate(*reference, cell, 17, n=512)
    for k in d:
        np.testing.assert_array_equal(d[k], repeat[k])
    G, q, i, j = (d[k] for k in ("G", "ancestry", "i", "j"))
    assert G.shape == (512, 6144) and G.dtype == np.int8 and G.flags.f_contiguous
    assert np.unique(d["chromosome"]).size == 22
    assert len(i) == 128 and np.unique(np.r_[i, j]).size == 256
    assert (i < j).all() and (i//256 == j//256).all() and (d["r"] == .5).all()
    np.testing.assert_array_equal(q[i], q[j])
    np.testing.assert_array_equal(q, d["X"][:, 1])
    local = G[:, ::64] / 2
    if cell == "discrete":
        assert q.sum() == 256 and q[i].sum() == 64
        assert np.all(local == q[:, None])
    else:
        assert np.unique(q).size == 384 and np.all((0 < q) & (q < 1))
        assert np.corrcoef(local.mean(1), q)[0, 1] > .98
        # An independently assigned ancestry to either sibling would give
        # covariance near zero instead of half a diploid's conditional variance.
        residual = local - q[:, None]
        assert (residual[i]*residual[j]).mean() / (residual**2).mean() == pytest.approx(.5, abs=.05)
    assert d["target"].shape == (32,) and len(np.unique(d["target"] // 64)) == 32
    assert d["null"].sum() == 2048 and not d["null"][d["target"]].any()
    assert not np.diff(d["null"].reshape(96, 64), axis=1).any()


def test_source_persistence_resets_between_chromosomes(reference):
    d = study.simulate(*reference, "continuous", 41, n=256, persistence=1.)
    singletons = np.setdiff1d(np.arange(256), np.r_[d["i"], d["j"]])
    sources = d["G"][singletons, ::64]
    same = np.diff(d["chromosome"][::64]) == 0
    changes = np.diff(sources, axis=1) != 0
    assert not changes[:, same].any()
    assert changes[:, ~same].mean() > .3


def test_paired_phenotypes_have_the_same_signal_at_all_variance_ratios(reference):
    d = study.simulate(*reference, "continuous", 11, n=256)
    X, Y, q = (d[k] for k in ("X", "Y", "ancestry"))
    assert X.shape == (256, 2) and Y.shape == (256, 6)
    scales = np.sqrt(np.column_stack([np.ones(len(q)), 1.6-1.2*q, .4+1.2*q]))
    offset = .5*X[:, 0] + .6*(1-2*q)
    np.testing.assert_allclose(Y[:, :3]-offset[:, None], (Y[:, :1]-offset[:, None])*scales)
    # Recover the mixed trait's common mean by eliminating its paired noise.
    diff = scales[:, 1]-scales[:, 2]
    error = (Y[:, 4]-Y[:, 5]) / diff
    implied = Y[:, 3:]-error[:, None]*scales
    np.testing.assert_allclose(implied, np.broadcast_to(implied[:, :1], implied.shape), atol=1e-10)
    assert (implied[:, 0]-offset).std() > .3
    assert abs(np.corrcoef(error, Y[:, 0]-offset)[0, 1]) < .2


def test_marker_rejects_bad_design_before_loading_inputs():
    with pytest.raises(ValueError, match="discrete or continuous"):
        study.simulate(None, None, "unknown", 0)
    with pytest.raises(ValueError, match="multiple"):
        study.simulate(None, None, "discrete", 0, n=2049)
    with pytest.raises(ValueError, match="persistence"):
        study.simulate(None, None, "continuous", 0, persistence=1.1)
