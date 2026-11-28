"""HRATT on simulated data: Numba sweep vs Rust sweep. Usage: compare_sim.py N M [THREADS]"""
import os, sys, time, warnings
threads = sys.argv[3] if len(sys.argv) > 3 else "1"
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
os.environ.setdefault("NUMBA_NUM_THREADS", threads)
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from mixmogam import _vb, gwas, Genotypes
from mixmogam.simulate import simulate_genotypes, simulate_traits
warnings.simplefilter("ignore")
n, m = int(sys.argv[1]), int(sys.argv[2])
G = simulate_genotypes(n, m, seed=7)
y = simulate_traits(G, h2=0.4, n_causal=20, seed=8)["y"]
gt = Genotypes(G.T, chromosome=np.repeat(np.arange(1, 6), m // 5), position=np.tile(np.arange(m // 5) * 1000 + 1, 5))
del G
T = {"sweep": 0.0}
def timed(f):
    def w(*a):
        t = time.perf_counter(); f(*a); T["sweep"] += time.perf_counter() - t
    return w
_vb._sweep_block = timed(_vb._sweep_block)
out = {}
for name in ("numba", "rust"):
    T["sweep"] = 0.0
    t = time.perf_counter(); r = gwas(y, gt, method="hratt", rust=name == "rust"); total = time.perf_counter() - t
    out[name] = (r, total, T["sweep"])
(a, ta, sa), (b, tb, sb) = out["numba"], out["rust"]
pa, pb = np.asarray(a.p, float), np.asarray(b.p, float)
d = np.abs(np.log10(pa) - np.log10(pb))
print(f"sim n={n} m={m} threads={threads}")
print(f"  total  numba {ta:7.1f}s  rust {tb:7.1f}s  ({ta/tb:.2f}x)")
print(f"  numba sweeps {sa:7.1f}s ({sa/ta:.0%} of its total); rust=True fuses sweeps into one native step per sub-block")
print(f"  max |dlog10 p| {d.max():.2e}  median {np.median(d):.2e}  min p {pa.min():.3e} vs {pb.min():.3e}")
for key in ("cv_converged", "loco_converged"):
    if key in a.extra: print(f"  {key}: numba {np.all(a.extra[key])} rust {np.all(b.extra[key])}")
