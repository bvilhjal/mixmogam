"""Component breakdown of HRATT (Numba path) on simulated data. Usage: breakdown_sim.py N M"""
import os, sys, time, collections, warnings
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from mixmogam import _vb, _loco, gwas, Genotypes
from mixmogam.simulate import simulate_genotypes, simulate_traits
warnings.simplefilter("ignore")
T = collections.defaultdict(float)
def wrap(mod, name):
    f = getattr(mod, name)
    def w(*a, **k):
        t = time.perf_counter()
        try: return f(*a, **k)
        finally: T[name] += time.perf_counter() - t
    setattr(mod, name, w)
for nm in ("_sweep_block", "_refresh_residual"): wrap(_vb, nm)
for nm in ("_gram", "fit", "predict"): wrap(_vb.VBEngine, nm)
for nm in ("_products", "_decode", "_prepare"): wrap(_loco.LocoGenotypes, nm)
n, m = int(sys.argv[1]), int(sys.argv[2])
G = simulate_genotypes(n, m, seed=7); y = simulate_traits(G, h2=0.4, n_causal=20, seed=8)["y"]
gt = Genotypes(G.T, chromosome=np.repeat(np.arange(1, 6), m // 5), position=np.tile(np.arange(m // 5) * 1000 + 1, 5))
t = time.perf_counter(); gwas(y, gt, method="hratt"); total = time.perf_counter() - t
print(f"n={n} m={m} total {total:.1f}s")
for k in sorted(T, key=T.get, reverse=True): print(f"  {k:18s} {T[k]:7.2f}s  {T[k]/total:5.0%}")
