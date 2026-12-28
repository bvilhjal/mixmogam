"""Linked markers and full siblings for the retrospective LOCO benchmark.

Each synthetic window has its own genealogy. LOCO groups partition these
windows into pseudochromosomes. By default independent assortment between
windows keeps the same genotypes and pedigree across layouts. Linked meiosis
can instead preserve identity by descent across adjacent founder windows.
"""
from __future__ import annotations

import numpy as np


_LAYOUTS = {
    2: (48, 48),
    4: (48, 24, 16, 8),
    22: (8, 8, 7, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3, 2, 2, 2, 2),
}
_WINDOWS, _N, _SITES = 96, 2048, 64
_BP = 384_000


def _founders(ms, demography, rng):
    """Draw one window with two 6 kb hotspots and mean rate 1 cM/Mb."""
    starts = rng.integers([1, _BP // 2], [_BP // 2 - 6000, _BP - 6000])
    a, b = starts
    rate = ms.RateMap(position=[0, a, a+6000, b, b+6000, _BP],
                      rate=[6e-9, 134e-9, 6e-9, 134e-9, 6e-9])
    ancestry_seed, mutation_seed = rng.integers(1, 2**32, 2)
    trees = ms.sim_ancestry(samples=_N, demography=demography,
                            recombination_rate=rate, random_seed=int(ancestry_seed))
    trees = ms.sim_mutations(trees, rate=1.25e-8, model=ms.BinaryMutationModel(),
                             discrete_genome=False, random_seed=int(mutation_seed))

    # Per-site diversity counts discordant pairs. Screen at founder MAF 7.5%
    # before materializing haplotypes, allowing some drift during transmission.
    h = trees.diversity(windows="sites", span_normalise=False)
    common = np.flatnonzero(h >= 2*.075*.925 * (2*_N)/(2*_N-1))
    pos = trees.sites_position[common].astype(np.int64) + 1
    pos, first = np.unique(pos, return_index=True)
    if len(pos) < _SITES:
        raise ValueError("Too few common sites in the simulated window")

    # Nearest distinct site to each grid point, leaving one for every
    # remaining target even in a stretch with few common polymorphisms.
    targets = (np.arange(_SITES) + .5) * (_BP / _SITES)
    nearest = np.searchsorted((pos[1:] + pos[:-1]) / 2, targets)
    for k in range(_SITES):
        lower = nearest[k-1] + 1 if k else 0
        nearest[k] = min(max(nearest[k], lower), len(pos) - _SITES + k)
    drop = np.ones(trees.num_sites, bool)
    drop[common[first[nearest]]] = False
    haplotypes = trees.delete_sites(np.flatnonzero(drop)).genotype_matrix().T
    bp = pos[nearest]
    return haplotypes, bp, rate.get_cumulative_mass(bp)


def _offspring(parents, morgans, rng, previous=None):
    """Two independent gametes per parent, one per sib. Adjacent parents mate."""
    # An odd number of crossovers switches homologues. An infinite gap
    # initializes an independent fair strand at the start of a chromosome.
    start = -np.inf if previous is None else previous[0]
    switch = -.5 * np.expm1(-2 * np.diff(morgans, prepend=start))
    draws = rng.random((2, len(parents), len(morgans))) < switch
    if previous is not None:
        draws[:, :, 0] ^= previous[1].astype(bool)
    strand = np.bitwise_xor.accumulate(draws, axis=-1, dtype=np.uint8)
    gametes = parents[np.arange(len(parents))[None, :, None], strand,
                      np.arange(len(morgans))]
    return gametes[:, ::2] + gametes[:, 1::2], (morgans[-1], strand[:, :, -1].copy())


def assemble_panel(haplotypes, positions, groups, siblings, seed, *, morgans=None, linked=False):
    """Use phased (96, 4096, 64) binary founders, consecutive strands paired.

    Positions are 1-based bp within each window, shape (96, 64). Optionally
    supply a same-shaped map in Morgans. The default is 1 cM/Mb. With siblings,
    retain the first 1,024 founders and replace the rest by 512 full-sib pairs.

    With linked=True, maintain strand identity on a model genetic map while
    preserving local recombination. Window starts are equidistant within a
    group spanning max(1, window count / 16) Morgans. This gives large groups
    more crossovers and small groups at least one expected crossover. The
    physical gaps in the output mark window boundaries, not empirical map gaps.
    """
    H, pos = np.asarray(haplotypes), np.asarray(positions)
    if groups not in _LAYOUTS:
        raise ValueError("groups must be 2, 4 or 22")
    if H.shape != (_WINDOWS, 2*_N, _SITES) or H.dtype.kind not in "biu" or H.min() < 0 or H.max() > 1:
        raise ValueError("Expected 96 x 4096 x 64 phased binary haplotypes")
    if pos.shape != (_WINDOWS, _SITES) or pos.dtype.kind not in "iu" or pos.min() < 1:
        raise ValueError("Expected 96 x 64 positive integer positions")
    pos = pos.astype(np.int64)
    if np.any(np.diff(pos) <= 0):
        raise ValueError("Within-window positions must increase strictly")
    maps = pos * 1e-8 if morgans is None else np.asarray(morgans, float)
    if (maps.shape != pos.shape or not np.isfinite(maps).all()
            or maps.min() < 0 or np.any(np.diff(maps) < 0)):
        raise ValueError("Expected a finite nondecreasing map for each window")

    counts = _LAYOUTS[groups]
    chrom = np.repeat(np.arange(1, groups+1), counts)
    starts = np.cumsum(counts) - counts
    if linked:
        maps = maps.copy()
        for start, count in zip(starts, counts):
            part = maps[start:start+count]
            stride = (max(1., count/16) - part[-1, -1]) / (count-1)
            part += np.arange(count)[:, None] * stride
            if np.any(np.diff(part.ravel()) < 0):
                raise ValueError("Window maps overlap on the linked chromosome")

    rng = np.random.default_rng(seed)
    order = rng.permutation(_N)
    keep = _N//2 if siblings else _N
    i, j = np.sort(order[keep:].reshape(2, -1), axis=0)
    G = np.empty((_N, _WINDOWS * _SITES), np.int8, order="F")
    previous = None
    for w in range(_WINDOWS):
        block = G[:, w*_SITES:(w+1)*_SITES]
        founders = H[w].astype(np.int8, copy=False).reshape(_N, 2, _SITES)
        block[order[:keep]] = founders[:keep, 0] + founders[:keep, 1]
        if siblings:
            if not linked or (w and chrom[w] != chrom[w-1]):
                previous = None
            children, previous = _offspring(founders[keep:], maps[w], rng, previous)
            block[i], block[j] = children
    offsets = (np.arange(_WINDOWS) - starts[chrom-1]) * (pos.max() + 1_000_000)
    return dict(G=G, chromosome=chrom.repeat(_SITES), position=(pos + offsets[:, None]).ravel(),
                window=np.arange(_WINDOWS).repeat(_SITES), i=i, j=j, r=np.full(len(i), .5))


def make_panel(groups: int, siblings: bool, seed: int) -> dict:
    """Simulate 96 independent 384 kb windows, 2,048 people and 6,144 SNPs.

    Diploid effective size is 10,000 until 200 generations ago, then grows
    exponentially to 100,000. These are model parameters, not a population fit.
    """
    import msprime as ms

    ancestry, transmission = np.random.SeedSequence(seed).spawn(2)
    rng = np.random.default_rng(ancestry)
    demography = ms.Demography()
    demography.add_population(initial_size=100_000, growth_rate=np.log(10)/200)
    demography.add_population_parameters_change(time=200, population=0, growth_rate=0)
    H = np.empty((_WINDOWS, 2*_N, _SITES), np.int8)
    positions = np.empty((_WINDOWS, _SITES), np.int64)
    morgans = np.empty_like(positions, dtype=float)
    for w in range(_WINDOWS):
        H[w], positions[w], morgans[w] = _founders(ms, demography, rng)
    return assemble_panel(H, positions, groups, siblings, transmission, morgans=morgans)


def diagnostics(panel) -> dict:
    """Mean within-window dosage r² by distance and off-diagonal GRM by kinship."""
    G, pos = panel["G"], panel["position"]
    i, j = panel["i"], panel["j"]
    n, m = G.shape
    sums, counts = np.zeros(3), np.zeros(3, dtype=int)
    sib_sum = 0.
    for w in np.unique(panel["window"]):
        idx = np.flatnonzero(panel["window"] == w)
        Z = G[:, idx].astype(float)
        Z -= Z.mean(axis=0)
        sd = Z.std(axis=0)
        if np.any(sd == 0):
            raise ValueError("Monomorphic marker in panel")
        Z /= sd
        sib_sum += np.sum(Z[i] * Z[j])
        a, b = np.triu_indices(len(idx), 1)
        distance = pos[idx[b]] - pos[idx[a]]
        r2 = ((Z.T @ Z)[a, b] / n)**2
        for k, (lo, hi) in enumerate(((0, 10_000), (10_000, 50_000), (100_000, 250_000))):
            take = (distance >= lo) & (distance < hi)
            sums[k] += r2[take].sum()
            counts[k] += take.sum()
    # Each standardized marker sums to zero and has squared norm n.
    # Its products over all unordered pairs therefore sum to -n/2.
    sib_sum /= m
    return dict(ld_short=float(sums[0]/counts[0]), ld_medium=float(sums[1]/counts[1]),
                ld_long=float(sums[2]/counts[2]),
                grm_related=float(sib_sum/len(i)) if len(i) else None,
                grm_unrelated=float((-n/2 - sib_sum)/(n*(n-1)/2 - len(i))))
