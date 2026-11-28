"""Wall-time breakdown of HRATT on an Atwell trait: sweep kernel, residual refresh,
Gram builds, decode, and products; plus fit shapes. Usage: breakdown.py PID"""
import os, sys, time, collections
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import _vb, _loco, gwas
T = collections.defaultdict(float); N = collections.Counter(); SHAPES = collections.Counter()
def wrap(mod, name, key=None):
    f = getattr(mod, name)
    def w(*a, **k):
        t = time.perf_counter()
        try: return f(*a, **k)
        finally: T[key or name] += time.perf_counter() - t; N[key or name] += 1
    setattr(mod, name, w)
for nm in ("_sweep_block", "_sweep_block_parallel", "_refresh_residual"): wrap(_vb, nm)
wrap(_vb.VBEngine, "_gram"); wrap(_vb.VBEngine, "fit"); wrap(_vb.VBEngine, "predict")
wrap(_loco.LocoGenotypes, "_products"); wrap(_loco.LocoGenotypes, "_decode")
orig = _vb.VBEngine.fit
def fit(self, Y, col_fold, *a, **k):
    out = orig(self, Y, col_fold, *a, **k)
    SHAPES[(Y.shape, self.sub_block, out["iterations"], out["converged"])] += 1
    return out
_vb.VBEngine.fit = fit
gt_t, y = L.trait(sys.argv[1])
t = time.perf_counter(); gwas(y, gt_t, method="hratt"); total = time.perf_counter() - t
print(f"n={gt_t.n_samples} m={gt_t.n_variants} total {total:.2f}s")
for k in sorted(T, key=T.get, reverse=True): print(f"  {k:22s} {T[k]:8.2f}s  calls {N[k]}")
for s, c in SHAPES.items(): print("  fit (Y shape, sub_block, iterations, converged):", s, "x", c)
