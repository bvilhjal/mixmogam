"""Check marker layout, transmissions and panel summaries independently."""
import numpy as np
import pytest

from benchmarks import retrospective_panels as panels


def test_linked_strands_persist_within_but_reset_between_chromosomes(monkeypatch):
    # Each father has strands 0 and 1, each mother two copies of 0. The child's
    # dosage directly identifies the paternal strand at every observed marker.
    monkeypatch.setattr(panels, "_SITES", 1)
    H = np.zeros((96, 4096, 1), np.int8)
    H[:, 1::4] = 1
    pos = np.ones((96, 1), int)
    independent = panels.assemble_panel(H, pos, 4, True, 134)
    linked = panels.assemble_panel(H, pos, 4, True, 134, linked=True)
    i, j = linked["i"], linked["j"]
    assert np.unique(np.r_[i, j]).size == 1024 and np.all(i < j)
    assert np.all(linked["r"] == .5)
    sibs = linked["G"][np.r_[i, j]]
    flips = np.diff(sibs) != 0
    assert np.mean(sibs[:512] != sibs[512:]) == pytest.approx(.5, abs=.015)
    assert flips[:, [47, 71, 87]].mean() == pytest.approx(.5, abs=.04)
    for start, count, length in [(0, 48, 3), (48, 24, 1.5), (72, 16, 1), (88, 8, 1)]:
        expected = (1 - np.exp(-2 * length / (count-1))) / 2
        assert flips[:, start:start+count-1].mean() == pytest.approx(expected, abs=.015)
    assert (np.diff(independent["G"][np.r_[i, j]]) != 0).mean() == pytest.approx(.5, abs=.015)


def test_layouts_share_founders_and_keep_positions_separate(monkeypatch):
    monkeypatch.setattr(panels, "_N", 16)
    H = np.random.default_rng(16).integers(2, size=(96, 32, 64), dtype=np.int8)
    pos = np.tile(np.arange(1, 65) * 6000, (96, 1))
    for groups in (2, 4, 22):
        data = panels.assemble_panel(H, pos, groups, False, 798)
        assert data["G"].dtype == np.int8 and data["G"].flags.f_contiguous
        assert data["i"].size == data["j"].size == data["r"].size == 0
        expected = H[:, ::2] + H[:, 1::2]
        order = np.random.default_rng(798).permutation(16)
        np.testing.assert_array_equal(data["G"][order], expected.transpose(1, 0, 2).reshape(16, -1))
        assert np.unique(data["chromosome"]).size == groups
        same = np.diff(data["chromosome"]) == 0
        assert np.all(np.diff(data["position"])[same] > 0)
        assert np.all(np.diff(data["position"])[same & (np.diff(data["window"]) > 0)] > 1e6)
    assert panels.diagnostics(data)["grm_related"] is None
    pos[0, 1] = pos[0, 0]
    with pytest.raises(ValueError, match="strictly"):
        panels.assemble_panel(H, pos, 2, False, 798)


def test_diagnostics_against_dense_reference():
    G = np.random.default_rng(15).binomial(2, .4, (30, 12))
    w = np.repeat([0, 1], 6)
    pos = np.tile([1, 5000, 10001, 50001, 100001, 250001], 2)
    i, j = np.array([3, 5]), np.array([29, 21])
    d = panels.diagnostics(dict(G=G, window=w, position=pos, i=i, j=j))
    Z = (G - G.mean(axis=0)) / G.std(axis=0)
    K = Z @ Z.T / G.shape[1]
    unrelated = np.triu(np.ones_like(K, bool), 1)
    unrelated[i, j] = False
    assert d["grm_related"] == pytest.approx(K[i, j].mean())
    assert d["grm_unrelated"] == pytest.approx(K[unrelated].mean())
    r2 = np.corrcoef(G.T)**2
    distance = pos[None, :] - pos[:, None]
    same = w[:, None] == w[None, :]
    for name, lo, hi in (("ld_short", 1, 10000), ("ld_medium", 10000, 50000),
                         ("ld_long", 100000, 250000)):
        assert d[name] == pytest.approx(r2[same & (distance >= lo) & (distance < hi)].mean())


def test_coalescent_windows_replay_and_realize_sibship(monkeypatch):
    pytest.importorskip("msprime")
    monkeypatch.setattr(panels, "_WINDOWS", 4)
    monkeypatch.setattr(panels, "_LAYOUTS", {2: (2, 2)})
    data = panels.make_panel(2, True, 192)
    repeat = panels.make_panel(2, True, 192)
    for key in data:
        np.testing.assert_array_equal(data[key], repeat[key])
    assert data["G"].shape == (2048, 256)
    d = panels.diagnostics(data)
    assert .45 < d["grm_related"] < .55
    assert abs(d["grm_unrelated"]) < .005
    assert d["ld_short"] > d["ld_long"]
