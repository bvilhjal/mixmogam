"""Small checks of the panel as the unit of analysis."""

import numpy as np
import pytest

from benchmarks import marker_summary as study


def test_conditional_counts_and_tied_targets():
    p = np.r_[np.full(30, .0005), np.full(10, .002), np.full(20, .5)]
    strata = np.resize([1, 0, -1], len(p))
    target = np.arange(32)
    null = np.arange(len(p)) >= 32
    global_null = study.compress(p, strata, null, target, False)
    assert global_null["n"] == [20]*3
    assert global_null["hits"] == [[14, 13, 13], [10]*3, [0]*3]
    mixed = study.compress(p, strata, null, target, True)
    assert mixed["hits"] == [[3, 2, 3], [0]*3, [0]*3]
    assert mixed["tail"] == [.002]*8
    assert mixed["top"] == 30.4
    with pytest.raises(ValueError, match="p-values"):
        study.compress(p*0, strata, null, target, True)


def test_weights_are_equal_per_panel():
    rows = [dict(n=[size]*3, hits=[[1]*3, [0]*3, [0]*3]) for size in (10, 100)]
    rates = list(study.calibration(rows, {}))
    for r in rates[:4]:
        assert r["rate"] == pytest.approx(.055)
        assert r["se"] == pytest.approx(.045)
    assert rates[3]["tests"] == 330
    assert rates[3]["hits"] == 6


def test_pc_panels_are_paired_once():
    cells = dict(continuous=2, pc=1)
    rows = [dict(cell=c, rep=i, arms=study.ARMS, input_sha256=str(i))
            for c, n in cells.items() for i in range(n)]
    study.verify(rows, cells)
    with pytest.raises(ValueError, match="duplicated"):
        study.verify(rows*2, cells)
    with pytest.raises(ValueError, match="incomplete"):
        study.verify(rows[:-1], cells)
    with pytest.raises(ValueError, match="unpaired"):
        study.verify([*rows[:-1], dict(rows[-1], input_sha256="different")], cells)
    with pytest.raises(ValueError, match="reused"):
        study.verify([rows[0], dict(rows[1], input_sha256="0"), rows[2]], cells)
