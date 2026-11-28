"""Save HRATT p-values, effects and key extras for a simulated panel (before/after comparisons).
Usage: hratt_reference.py N M OUT.npz [packed] [binary] [weighted]"""
import os, sys, time, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from mixmogam import Genotypes, gwas
from mixmogam.simulate import simulate_genotypes, simulate_traits
warnings.simplefilter("ignore")
n, m, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
flags = set(sys.argv[4:])
G = np.empty((n, m), dtype=np.int8, order="F")
for s in range(0, m, 1000):
    G[:, s:s + 1000] = simulate_genotypes(n, min(1000, m - s), n_pop=2, pop_fst=0.05, seed=s).T
y = simulate_traits(G[:, :min(m, 2000)].T, h2=0.3, n_causal=20, seed=1)["y"]
kw = {"heritability_method": "he"}
if "binary" in flags:
    y = (y > np.quantile(y, 0.7)).astype(float); kw["trait"] = "binary"
if "weighted" in flags:
    kw["sample_weights"] = np.exp(np.random.default_rng(3).normal(0, 0.3, n))
gt = Genotypes(G, chromosome=np.repeat(np.arange(1, 11), m // 10),
               position=np.tile(np.arange(m // 10) * 1000 + 1, 10), packed="packed" in flags)
del G
t = time.perf_counter(); r = gwas(y, gt, method="hratt", **kw); dt = time.perf_counter() - t
np.savez(out, p=np.asarray(r.p, float), beta=np.asarray(r.beta, float), lam=r.extra["lambda"],
         h2=r.extra["h2"], excess=r.extra["structure"]["excess"], seconds=dt)
print(f"saved {out}: {dt:.0f}s lambda={r.extra['lambda']:.6f} h2={r.extra['h2']:.6f} structure excess={r.extra['structure']['excess']:.6f}")
