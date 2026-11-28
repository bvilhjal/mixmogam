"""Decoded genotype slices keep their 256-row floor at small n and yield to
a byte cap at biobank sample sizes."""

import numpy as np

from mixmogam import _loco
from mixmogam._loco import LocoGenotypes
from mixmogam.genotypes import Genotypes


def test_decode_slices_are_capped_by_bytes(monkeypatch):
    rng = np.random.default_rng(31)
    G = rng.integers(0, 3, (211, 240)).astype(np.int8)
    lg = LocoGenotypes(Genotypes(G, chromosome=np.arange(240) % 4), np.arange(240) % 4, None)
    assert lg._slice_rows() >= 256  # small n: the row floor holds
    monkeypatch.setattr(_loco, "_SLICE_BYTES", 1)
    monkeypatch.setattr(_loco, "_MIN_SLICE_BYTES_CAP", 40 * 211 * 4)
    assert lg._slice_rows() == 40  # the cap binds: 40 float32 rows of 211 samples
    monkeypatch.setattr(_loco, "_MIN_SLICE_BYTES_CAP", 1)
    assert lg._slice_rows() == 1  # never below one row
