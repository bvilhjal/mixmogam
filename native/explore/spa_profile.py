"""Where binary/weighted HRATT spends its time, SPA in particular.
Usage: spa_profile.py PID [weights]   (Atwell avr* traits are 0/1)."""
import os, sys, time, collections, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import _spa, _vb, _loco, twostep, gwas
warnings.simplefilter("ignore")
T = collections.defaultdict(float); N = collections.Counter(); SIZES = []
def wrap(mod, name):
    f = getattr(mod, name)
    def w(*a, **k):
        t = time.perf_counter()
        try: return f(*a, **k)
        finally: T[name] += time.perf_counter() - t; N[name] += 1
    setattr(mod, name, w)
for nm in ("spa_pvalue",): wrap(_spa, nm)
for nm in ("_genotype_spa", "_hratt_fit_scores", "structure_test", "_hratt_variance"): wrap(twostep, nm)
for nm in ("fit",): wrap(_vb.VBEngine, nm)
for nm in ("_products",): wrap(_loco.LocoGenotypes, nm)
orig = twostep._genotype_spa
def gs(st, A, idx, *a, **k):
    SIZES.append(int(np.size(idx))); return orig(st, A, idx, *a, **k)
twostep._genotype_spa = gs
gt_t, y = L.trait(sys.argv[1])
kw = {"trait": "binary"}
if len(sys.argv) > 2:
    kw["sample_weights"] = np.exp(np.random.default_rng(0).normal(0, 0.3, y.size))
t = time.perf_counter(); r = gwas(y, gt_t, method="hratt", **kw); total = time.perf_counter() - t
print(f"trait {sys.argv[1]} {kw.keys()} n={gt_t.n_samples} m={gt_t.n_variants} total {total:.1f}s")
for k in sorted(T, key=T.get, reverse=True): print(f"  {k:20s} {T[k]:7.2f}s  {T[k]/total:5.0%}  calls {N[k]}")
print("  variants sent to SPA:", sum(SIZES), "of", gt_t.n_variants)
