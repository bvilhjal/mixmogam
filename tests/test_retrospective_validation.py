"""Small independent checks on the validation design and matched rejection."""
import numpy as np
import pytest

from benchmarks.retrospective_summary import matched, resampling
from benchmarks.retrospective_validation import arms, simulate


def test_repeated_cutoff_refit_and_strict_ties():
    # Deliberately unequal numbers of tail observations and duplicate values.
    tails = [np.array(x)*.0001 for x in ([4, 7, 7], [3, 5, 6, 9], [1, 2, 8], [2, 6, 7])]
    targets = np.array([[3, 6], [1, 5], [2, 4], [6, 7]]) * .0001
    weights = resampling(4)[:20]
    actual = matched(tails, targets, 1000, weights)
    expected = []
    for w in weights:
        null = power = 0
        for k in (0, 1):
            fold = np.repeat(np.arange(k, 4, 2), w[k::2])
            cut = np.sort(np.concatenate([tails[i] for i in fold]))[2]
            for i in np.repeat(np.arange(1-k, 4, 2), w[1-k::2]):
                null += (tails[i] < cut).sum()
                power += (targets[i] < cut).sum()
        expected.append([null / 4000, power / 8])
    np.testing.assert_allclose(actual, expected)
    with pytest.raises(ValueError, match="cutoff"):
        matched([np.array([])]*4, targets, 1000, weights)


def test_same_panel_and_nested_pairs(tmp_path):
    ref = tmp_path / "small.npz"
    h = np.random.default_rng(59).integers(0, 2, size=(96, 20, 64), dtype=np.int8)
    np.savez(ref, h=h, positions=np.tile(np.arange(1, 65), (96, 1)))
    panel = simulate(ref, "eur4", 1)
    windows = panel["window"]
    assert not np.isin(windows[panel["target"]], windows[panel["null"]]).any()
    assert len(np.unique(windows[panel["target"]])) == 32
    assert panel["null"].sum() == 2048
    for name, options in arms("eur4", panel):
        if name in ("default", "unrelated"):
            assert "relatedness" not in options
        else:
            step = 1 if name == "complete" else 2
            for key, a in zip(("i", "j", "r"), options["relatedness"]):
                np.testing.assert_array_equal(a, panel[key][::step])
