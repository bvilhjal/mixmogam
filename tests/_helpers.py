"""Shared test helpers: the Numba thread gate and an LD panel builder.

One home for helpers that test files used to copy or import from each
other, so a fix lands once. ``conftest`` re-exports
``require_numba_threads`` for its existing callers.
"""

import numpy as np
import pytest
from scipy.stats import norm

from mixmogam._packed import PackedCalls
from mixmogam.genotypes import Genotypes


def require_numba_threads(n=2):
    """Skip when the process was started with fewer than ``n`` Numba threads."""
    numba = pytest.importorskip("numba")
    if numba.config.NUMBA_NUM_THREADS < n:
        pytest.skip(f"requires NUMBA_NUM_THREADS >= {n} before Python starts")
    return n


def ld_panel(n, m, n_chrom=4, rho=0.9, seed=0, packed=False, spacing=2000):
    """Diploid calls (n, m) with LD: per-haplotype AR(1) latent Gaussians
    along each chromosome, thresholded at the allele frequency."""
    rng = np.random.default_rng(seed)
    per = m // n_chrom
    f = rng.uniform(0.002, 0.5, m)
    G = np.empty((n, m), dtype=np.int8)
    for c in range(n_chrom):
        h = np.empty((2 * n, per))
        h[:, 0] = rng.standard_normal(2 * n)
        e = rng.standard_normal((2 * n, per))
        for j in range(1, per):
            h[:, j] = rho * h[:, j - 1] + np.sqrt(1 - rho**2) * e[:, j]
        a = (h < norm.ppf(f[c * per:(c + 1) * per])).astype(np.int8)
        G[:, c * per:(c + 1) * per] = a[:n] + a[n:]
    chrom = np.repeat(np.arange(1, n_chrom + 1), per)
    pos = np.tile(np.arange(per) * spacing + 1, n_chrom)
    ids = np.array([f"rs{j}" for j in range(m)])
    calls = PackedCalls.pack(np.ascontiguousarray(G)) if packed else G.copy()
    return G, Genotypes(calls, chromosome=chrom, position=pos, variant_ids=ids)


def _std(G):
    sd = G.std(0)
    return (G - G.mean(0)) / np.where(sd > 0, sd, 1)
