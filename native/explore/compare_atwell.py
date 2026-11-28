"""HRATT on Atwell traits: Numba sweep vs Rust sweep. Usage: compare_atwell.py PID [PID...]"""
import os, sys, time, warnings
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import _vb, gwas
warnings.simplefilter("ignore")
T = {"sweep": 0.0}
def timed(f):
    def w(*a):
        t = time.perf_counter(); f(*a); T["sweep"] += time.perf_counter() - t
    return w
_vb._sweep_block = timed(_vb._sweep_block)
for pid in sys.argv[1:]:
    gt_t, y = L.trait(pid)
    out = {}
    for name in ("numba", "rust"):
        T["sweep"] = 0.0
        t = time.perf_counter(); r = gwas(y, gt_t, method="hratt", rust=name == "rust"); total = time.perf_counter() - t
        out[name] = (r, total, T["sweep"])
    (a, ta, sa), (b, tb, sb) = out["numba"], out["rust"]
    pa, pb = np.asarray(a.p, float), np.asarray(b.p, float)
    d = np.abs(np.log10(pa) - np.log10(pb))
    top_a, top_b = np.argsort(pa)[:20], np.argsort(pb)[:20]
    print(f"trait {pid}: n={gt_t.n_samples} m={gt_t.n_variants}")
    print(f"  total  numba {ta:7.1f}s  rust {tb:7.1f}s  ({ta/tb:.2f}x)")
    print(f"  numba sweeps {sa:7.1f}s ({sa/ta:.0%} of its total); rust=True fuses sweeps into one native step per sub-block")
    print(f"  max |dlog10 p| {d.max():.2e}  median {np.median(d):.2e}  top-20 overlap {len(set(top_a) & set(top_b))}/20  min p {pa.min():.3e} vs {pb.min():.3e}")
    for key in ("cv_converged", "loco_converged"):
        if key in a.extra: print(f"  {key}: numba {np.all(a.extra[key])} rust {np.all(b.extra[key])}")
