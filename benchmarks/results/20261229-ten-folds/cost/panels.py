"""The simulated panels of runs.csv, and one timed fit per process. Every fit had one thread.

    python panels.py build DIR
    python panels.py fit DIR siblings hratt --folds 5
    python panels.py fit DIR populations bolt-inf --pcs 2
"""
import argparse
import json
from pathlib import Path
import resource
import time
import warnings

import numpy as np
from scipy.stats import norm

from mixmogam import Genotypes, gwas
from mixmogam.pca import principal_components
from mixmogam.simulate import simulate_genotypes


def trait(G, rng, causal):
    """Heritability 0.5 from ``causal`` variants with normal effects."""
    n, m = G.shape
    c = rng.choice(m, causal, replace=False)
    effects = rng.standard_normal(causal).astype(np.float32)
    if m in (30000, 160000):  # drawn before the variants were sorted
        effects = effects[np.argsort(c)]
    g = G[:, np.sort(c)].astype(np.float32) @ effects
    return (g - g.mean())/g.std()*.5**.5 + rng.standard_normal(n)*.5**.5


def correlated(rng, n=4000, m=160000, b=40):
    """Unrelated people, LD inside blocks of 40 variants."""
    f = np.repeat(rng.uniform(.05, .5, m//b), b)
    G = np.empty((n, m), np.int8, order="F")
    for s in range(0, m, 8000):
        hap = np.zeros((2*n, 8000), np.int8)
        z = rng.standard_normal((2*n, 8000//b)).astype(np.float32)
        cut = norm.ppf(f[s:s + 8000]).astype(np.float32)
        for j in range(b):
            z = .9*z + np.float32(np.sqrt(1 - .81))*rng.standard_normal((2*n, 8000//b)).astype(np.float32)
            hap[:, j::b] = z < cut[j::b]
        G[:, s:s + 8000] = hap[:n] + hap[n:]
    return G


def build(out, n=8000, m=40000):
    def save(name, G, rng, causal):
        np.save(out/f"{name}.npy", G)
        np.save(out/f"{name}.y.npy", trait(G, rng, causal))

    rng = np.random.default_rng(5)
    f = rng.uniform(.05, .5, m)
    G = np.asfortranarray((rng.random((n, m), np.float32) < f).astype(np.int8) + (rng.random((n, m), np.float32) < f).astype(np.int8))
    save("unrelated", G, rng, 400)
    # half the people in pairs of siblings, who draw one of each parent's two haplotypes in every quarter of a chromosome
    parents = [(rng.random((n//4, m), np.float32) < f).astype(np.int8) for _ in range(4)]
    quarter = np.repeat(np.arange(88), -(-m//88))[:m]
    for s in range(2):
        a, b = (np.take(rng.integers(0, 2, (n//4, 88), np.int8), quarter, axis=1) for _ in range(2))
        G[s*(n//4):(s + 1)*(n//4)] = np.where(a, parents[0], parents[1]) + np.where(b, parents[2], parents[3])
    save("siblings", G, rng, 400)
    save("populations", np.asfortranarray(simulate_genotypes(n=n, m=m, n_pop=3, pop_fst=.05, seed=3).T.astype(np.int8)), rng, 400)
    save("distant", np.asfortranarray(simulate_genotypes(n=3000, m=30000, n_pop=3, pop_fst=.1, seed=3).T), np.random.default_rng(7), 300)
    rng = np.random.default_rng(7)
    G = correlated(rng)
    save("ld160", G, rng, 1600)
    save("ld40", np.asfortranarray(G[:, :40000]), np.random.default_rng(11), 400)


def fit(args):
    warnings.simplefilter("ignore")
    G, y = np.load(args.dir/f"{args.panel}.npy"), np.load(args.dir/f"{args.panel}.y.npy")
    n, m = G.shape
    gt = Genotypes(G, chromosome=np.repeat(np.arange(1, 23), -(-m//22))[:m], position=np.arange(m)*1000)
    options = {}
    if args.method == "hratt":
        options = dict(loco_folds=args.folds, gram_cache_bytes=args.cache, heritability_method="he" if args.he else "auto")
        gwas(y[:500], gt.filter_samples(np.arange(500)).variant_mask(np.arange(0, m, 20)), method="hratt", **options)  # compile
    if args.pairs:
        i = np.arange(n//4)
        options["relatedness"] = i, i + n//4, np.full(n//4, .5)
    X = principal_components(gt, k=args.pcs) if args.pcs else None
    wall, cpu = time.perf_counter(), time.process_time()
    r = gwas(y, gt, X, method=args.method, **options)
    print(json.dumps(dict(
        panel=args.panel, people=n, variants=m, method=args.method, fit_seconds=round(time.perf_counter() - wall, 2),
        cpu_seconds=round(time.process_time() - cpu, 2), refit=r.extra.get("loco_refit"), lambda_gc=round(float(r.genomic_control()), 3),
        peak_gib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**3, 2))))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("task", choices=("build", "fit"))
    ap.add_argument("dir", type=Path)
    ap.add_argument("panel", nargs="?", choices=("unrelated", "siblings", "populations", "distant", "ld160", "ld40"))
    ap.add_argument("method", nargs="?", choices=("hratt", "bolt-inf"))
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--cache", type=float, default=1e9, help="bytes for Gram matrices")
    ap.add_argument("--he", action="store_true", help="Haseman-Elston in place of REML")
    ap.add_argument("--pairs", action="store_true", help="declare the sibling pairs")
    ap.add_argument("--pcs", type=int, default=0)
    args = ap.parse_args()
    build(args.dir) if args.task == "build" else fit(args)
