"""Simulated panels for the comparison with official programs (programs_plan.md).

People are mosaics of 1000 Genomes haplotypes in 96 windows of 384 kb. Each
window enters four times with independent donors, so the genome has 384
unlinked windows with the reference's local LD on 22 pseudochromosomes. One
copy carries no effects. It has all 64 common sites and the low-frequency
sites. The other three have every second common site and the causal variants.
Haplotypes are real, people and traits are simulated.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

DESIGNS = ("unrelated", "siblings", "admixed", "groups", "neutral")
WINDOWS_PER_CHROMOSOME = (8, 8, 7, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3, 2, 2, 2, 2)
COPIES = 4  # copy 0 is free of effects
WINDOW_BP = 1_400_000
RECOMBINATION = 0.07  # between neighbouring windows in a sibling's meiosis
H2, SHARED = 0.4, 0.1


def reference(directory):
    """Haplotypes of the EUR and the YRI/ESN donors and positions, per window.

    ``common.npz`` and ``common_other.npy`` come from marker_reference.py,
    ``low.npz`` and ``low_other.npy`` from the rank transform study's
    rare_reference.py. Its sites above 1% are dropped.
    """
    d = Path(directory)
    with np.load(d / "common.npz") as f:
        eur, pos = f["h"], f["positions"]
    with np.load(d / "low.npz") as f:
        eur_low, pos_low = f["h"], f["positions"]
    other, other_low = np.load(d / "common_other.npy"), np.load(d / "low_other.npy")
    windows = []
    for w in range(len(eur)):
        low = ((eur_low[w].mean(0) + other_low[w].mean(0)) / 2 <= .01) & ~np.isin(pos_low[w], pos[w])
        at = np.r_[pos[w], pos_low[w][low]]
        order = np.argsort(at, kind="stable")
        windows.append(dict(
            eur=np.concatenate([eur[w], eur_low[w][:, low]], 1)[:, order].astype(np.int8),
            other=np.concatenate([other[w], other_low[w][:, low]], 1)[:, order].astype(np.int8),
            position=at[order], common=(np.arange(len(at)) < pos.shape[1])[order]))
    return windows


def panel(ref, design, index, n=6144):
    """One genotype panel. ``siblings`` puts half the sample in full-sib pairs.

    ``admixed`` draws each person's West African proportion from U(0, 1),
    ``groups`` sets it to 0 or 1. ``neutral`` has the genotypes of the admixed
    panel with the same index. The other designs use European donors only.
    """
    if design not in DESIGNS or n % 4:
        raise ValueError("unknown design or sample size not divisible by four")
    ancestry, donors, meiosis, rest = (np.random.default_rng(s) for s in np.random.SeedSequence(
        [20261228, 4177, DESIGNS.index("admixed" if design == "neutral" else design), index]).spawn(4))
    pairs = n // 4 if design == "siblings" else 0
    single = n - 2*pairs
    strands = 2*(single + 2*pairs)
    q = (ancestry.random(n) if design in ("admixed", "neutral") else
         np.repeat([0., 1.], n // 2) if design == "groups" else np.zeros(n))
    chromosome = np.repeat(np.arange(1, 23), WINDOWS_PER_CHROMOSOME)
    first = np.searchsorted(chromosome, chromosome)
    G, position, window = [], [], []
    for w, r in enumerate(ref):
        for copy in range(COPIES):
            sites = np.arange(len(r["position"])) if copy == 0 else np.flatnonzero(r["common"])[copy % 2::2]
            other = donors.random(strands) < np.repeat(q[:single], 2) if q.any() else np.zeros(strands, bool)
            h = np.empty((strands, len(sites)), np.int8)
            for name, take in (("eur", ~other), ("other", other)):
                h[take] = r[name][np.ix_(donors.integers(len(r[name]), size=take.sum()), sites)]
            g = np.empty((n, len(sites)), np.int8)
            g[:single] = h[:2*single:2] + h[1:2*single:2]
            if pairs:
                parents = h[2*single:].reshape(pairs, 2, 2, -1)  # couple, parent, strand, site
                if copy == 0 and first[w] == w:
                    strand = meiosis.integers(2, size=(2, pairs, 2))  # child, couple, parent
                else:
                    strand ^= meiosis.random((2, pairs, 2)) < RECOMBINATION
                for child in range(2):
                    g[single + child*pairs:single + (child+1)*pairs] = sum(
                        parents[np.arange(pairs), k, strand[child, :, k]] for k in range(2))
            G.append(g)
            position.append(r["position"][sites] + WINDOW_BP*(COPIES*(w - first[w]) + copy))
            window.append(np.full(len(sites), COPIES*w + copy))
    G, position, window = np.concatenate(G, 1), np.concatenate(position), np.concatenate(window)
    count = G.sum(0, dtype=np.int64)
    keep = (count > 0) & (count < 2*n)
    G, position, window, maf = G[:, keep], position[keep], window[keep], count[keep] / (2*n)
    i = np.arange(single, single + pairs)
    return dict(G=np.asfortranarray(G), chromosome=chromosome[window // COPIES], position=position, window=window,
                maf=np.minimum(maf, 1 - maf), null=window % COPIES == 0, ancestry=q, i=i, j=i + pairs, rng=rest,
                design=design)


def traits(p):
    """Traits of one panel, each with its genetic values and causal sites, and a covariate.

    ``polygenic``: every common site outside the effect-free copy, with effect
    variance per allele proportional to [f(1-f)]^-0.25. ``sparse``: one site
    per window, equal expected contributions. Both have h2 = 0.4 in the
    sample. Siblings also share a tenth of the variance.
    ``groups`` replaces the residual of the polygenic trait by one whose
    variance differs fourfold (``unequal``) or by t5 noise (``heavy``).
    ``neutral`` is the admixed polygenic trait without its ancestry mean.
    """
    G, rng, n, q = p["G"], p["rng"], len(p["G"]), p["ancestry"]
    common = np.flatnonzero((p["maf"] >= .05) & ~p["null"])
    windows = p["window"][common]
    one = np.array([rng.choice(common[windows == w]) for w in np.unique(windows)])
    f = p["maf"][common]

    def genetic(sites, sd):
        Z = G[:, sites].astype(np.float32)
        Z -= Z.mean(0)
        Z /= Z.std(0)
        g = (Z @ (rng.normal(size=len(sites))*sd).astype(np.float32)).astype(float)
        return g * np.sqrt(H2 / g.var())

    def noise(draw=None):
        shared = rng.normal(size=n)
        shared[p["j"]] = shared[p["i"]]
        c2 = SHARED if len(p["i"]) else 0.
        return np.sqrt(c2)*shared + np.sqrt(1 - H2 - c2)*(rng.normal(size=n) if draw is None else draw)

    x = rng.normal(size=n)
    mean = .3*x + .8*(q - .5)*(p["design"] in ("admixed", "groups"))
    polygenic, sparse = genetic(common, (f*(1-f))**.375), genetic(one, np.ones(len(one)))
    if p["design"] == "groups":
        return {"unequal": dict(y=mean + polygenic + np.sqrt(1.6 - 1.2*q)*noise(), g=polygenic, causal=common),
                "heavy": dict(y=mean + polygenic + noise(rng.standard_t(5, size=n)*np.sqrt(.6)), g=polygenic,
                              causal=common)}, x
    out = {"polygenic": dict(y=mean + polygenic + noise(), g=polygenic, causal=common)}
    if p["design"] == "neutral":
        return out, x
    out["sparse"] = dict(y=mean + sparse + noise(), g=sparse, causal=one)
    for prevalence in (.1, .02):  # the liability is the polygenic trait
        y = out["polygenic"]["y"]
        out[f"cases{100*prevalence:.0f}"] = dict(y=(y > np.quantile(y, 1 - prevalence)).astype(float),
                                                 g=polygenic, causal=common)
    return out, x


def ancestry_pcs(p, k=4, r2=.1):
    """Principal components of common variants pruned within windows, so that they follow ancestry and not LD."""
    from mixmogam.pca import principal_components
    keep = []
    for w in range(p["window"].max() + 1):
        at = np.flatnonzero((p["window"] == w) & (p["maf"] >= .05))
        R = np.corrcoef(p["G"][:, at], rowvar=False)**2
        chosen = []
        for j in range(len(at)):
            if not chosen or R[j, chosen].max() < r2:
                chosen.append(j)
        keep.append(at[chosen])
    return principal_components(p["G"][:, np.concatenate(keep)], k=k, n_markers=None, solver="randomized", random_state=1)


def loading(G, q):
    """Squared correlation of every variant with the ancestry proportion."""
    q = (q - q.mean()).astype(np.float32)
    out = []
    for k in range(0, G.shape[1], 2000):
        Z = G[:, k:k + 2000].astype(np.float32)
        Z -= Z.mean(0)
        out.append((q @ Z)**2/((q @ q)*(Z*Z).sum(0)))
    return np.concatenate(out)


def rank_scores(y):
    """The usual rank-based inverse normal transform of a trait (Blom)."""
    from scipy.stats import norm, rankdata
    return norm.ppf((rankdata(y) - .375) / (len(y) + .25))
