"""Empirical two-source panels for the marker-specific LOCO comparison.

The reference files hold the same 96 windows of 64 biallelic variants in
the same order and allele coding. A supplies the coordinates and the EUR
haplotypes, B the YRI and ESN haplotypes. Only simulated people enter a scan.
"""
from __future__ import annotations

import numpy as np

if __package__:
    from . import retrospective_panels as panels
else:
    import retrospective_panels as panels


def _block(sources, positions, cell, seed, persistence):
    """Draw one block of singletons and sibling pairs in random sample order."""
    ancestry, local, donor, transmission = seed.spawn(4)
    n = panels._N
    if cell == "discrete":
        singles = np.repeat([0., 1.], n // 4)
        families = np.repeat([0., 1.], n // 8)
    else:
        rng = np.random.default_rng(ancestry)
        singles, families = rng.random(n // 2), rng.random(n // 4)

    # The first half of the founders enter the scan. Adjacent parents in
    # the second half share one ancestry parameter and produce two children.
    q = np.r_[singles.repeat(2), families.repeat(4)]
    rng = np.random.default_rng(local)
    use_b = rng.random((96, 2*n)) < q
    if persistence:
        start = 0
        for count in panels._LAYOUTS[22]:
            for w in range(start+1, start+count):
                np.copyto(use_b[w], use_b[w-1], where=rng.random(2*n) < persistence)
            start += count

    rng = np.random.default_rng(donor)
    founders = np.empty((96, 2*n, 64), np.uint8)
    for w, b in enumerate(use_b):
        for ref, take in zip(sources, (~b, b)):
            founders[w, take] = ref[w, rng.integers(ref.shape[1], size=take.sum())]
    data = panels.assemble_panel(founders, positions, 22, True, transmission, linked=True)
    # Reconstruct the singleton permutation used at the start of assemble_panel.
    order = np.random.default_rng(transmission).permutation(n)
    fraction = np.empty(n)
    fraction[order[:n//2]] = singles
    fraction[data["i"]] = fraction[data["j"]] = families
    return dict(**data, ancestry=fraction)


def _errors(seed, n, i, j, independent):
    rng = np.random.default_rng(seed)
    shared = rng.normal(size=n)
    shared[j] = shared[i]
    return np.sqrt(.2)*shared + np.sqrt(independent)*rng.normal(size=n)


def simulate(eur, other, cell, rep, *, n=2048, persistence=0.):
    """Generate a genotype panel and six outcomes for one paired comparison.

    In each 2,048-person block the 1,024 singletons and 512 sibling families
    have B proportions split evenly between 0 and 1 (discrete) or drawn
    independently from Uniform(0, 1) (continuous). This is the generating
    proportion, not a realized fraction. Each founder homologue selects B
    with that probability per window. Optional persistence copies the source
    from the preceding window with the specified probability, resetting on
    each chromosome. Use persistence > 0 for global nulls only, since ancestry
    tracts can link a noncausal window to a causal one.

    Y columns 0–2 are global nulls and 3–5 share a genetic component. Each
    triplet uses one noise draw under equal variance, higher variance in A
    and higher variance in B. X holds a normal covariate and B proportion.
    The null mask designates windows without causal variants for mixed traits.
    """
    cells = ("discrete", "continuous")
    if cell not in cells:
        raise ValueError("cell must be discrete or continuous")
    if not isinstance(n, (int, np.integer)) or n <= 0 or n % panels._N:
        raise ValueError(f"n must be a positive multiple of {panels._N}")
    if not 0 <= persistence <= 1:
        raise ValueError("persistence must be in [0, 1]")
    with np.load(eur) as data:
        a, positions = data["h"], data["positions"]
    b = np.load(other)
    for h in (a, b):
        if (h.ndim != 3 or h.shape[::2] != (96, 64) or not h.shape[1]
                or h.dtype.kind not in "biu" or h.min() < 0 or h.max() > 1):
            raise ValueError("expected binary reference haplotypes (96, strands, 64)")

    root = np.random.SeedSequence([20261228, 81291, cells.index(cell), rep, n])
    founder, covariate, null_noise, mixed_noise, effects = root.spawn(5)
    blocks = [_block((a, b), positions, cell, seed, persistence)
              for seed in founder.spawn(n // panels._N)]
    panel = blocks[0]
    if len(blocks) > 1:
        for key in ("G", "r", "ancestry"):
            panel[key] = np.concatenate([block[key] for block in blocks])
        for key in ("i", "j"):
            panel[key] = np.concatenate([block[key] + k*panels._N for k, block in enumerate(blocks)])
    G, i, j, q = (panel[k] for k in ("G", "i", "j", "ancestry"))
    x = np.random.default_rng(covariate).normal(size=n)
    offset = .5*x + .6*(1-2*q)

    rng = np.random.default_rng(effects)
    tw, bw, nw = np.split(rng.permutation(96), 3)
    target = tw*64 + rng.integers(64, size=32)
    background = np.concatenate([w*64 + rng.choice(64, 8, replace=False) for w in bw])
    genetic = np.zeros(n)
    for sites, variance in ((target, .16), (background, .34)):
        Z = G[:, sites].astype(float)
        Z -= Z.mean(axis=0)
        sd = Z.std(axis=0)
        if np.any(sd == 0):
            raise ValueError("monomorphic causal marker")
        Z /= sd
        genetic += Z @ rng.choice([-1., 1.], size=len(sites)) * np.sqrt(variance / len(sites))

    scales = np.column_stack((np.ones(n), np.sqrt(1.6-1.2*q), np.sqrt(.4+1.2*q)))
    null = offset[:, None] + scales * _errors(null_noise, n, i, j, .8)[:, None]
    mixed = (offset+genetic)[:, None] + scales * _errors(mixed_noise, n, i, j, .3)[:, None]
    return dict(**panel, X=np.column_stack((x, q)), Y=np.column_stack((null, mixed)),
                target=target, null=np.isin(panel["window"], nw))
