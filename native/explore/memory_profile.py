"""Peak memory by phase and top live allocations of HRATT at large n.
Usage: memory_profile.py N M [packed]"""
import os, sys, time, tracemalloc, warnings, functools
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from mixmogam import Genotypes, gwas, twostep, _vb
from mixmogam.simulate import simulate_genotypes, simulate_traits
warnings.simplefilter("ignore")
n, m = int(sys.argv[1]), int(sys.argv[2]); packed = len(sys.argv) > 3
rng = np.random.default_rng(0)
G = np.empty((n, m), dtype=np.int8, order="F")
for s in range(0, m, 1000):
    G[:, s:s + 1000] = simulate_genotypes(n, min(1000, m - s), seed=s).T
y = simulate_traits(G[:, :2000].T, h2=0.3, n_causal=20, seed=1)["y"]
gt = Genotypes(G, chromosome=np.repeat(np.arange(1, 11), m // 10), position=np.tile(np.arange(m // 10) * 1000 + 1, 10), packed=packed)
del G
PHASES = []
def phase(mod, name):
    f = getattr(mod, name)
    @functools.wraps(f)
    def w(*a, **k):
        base, _ = tracemalloc.get_traced_memory(); tracemalloc.reset_peak()
        try: return f(*a, **k)
        finally:
            cur, peak = tracemalloc.get_traced_memory()
            PHASES.append((name, (peak - base) / 2**20, base / 2**20))
    setattr(mod, name, w)
for nm in ("_setup", "structure_test", "_hratt_variance", "_hratt_fit_scores", "_retro_stats"):
    phase(twostep, nm)
SNAP = []
fit = _vb.VBEngine.fit
def fit_snap(self, *a, **k):
    self._snap_pending = True
    return fit(self, *a, **k)
predict = _vb.VBEngine.predict
def predict_snap(self, beta):  # called at the end of fit, its arrays alive
    if getattr(self, "_snap_pending", False) and not SNAP:
        SNAP.append(tracemalloc.take_snapshot())
    return predict(self, beta)
_vb.VBEngine.fit = fit_snap; _vb.VBEngine.predict = predict_snap
tracemalloc.start(8)
base0 = tracemalloc.get_traced_memory()[0]
t = time.perf_counter()
gwas(y, gt, method="hratt", heritability_method="he")
cur, peak = tracemalloc.get_traced_memory()
print(f"n={n} m={m} packed={packed}: {time.perf_counter() - t:.0f}s, genotypes {gt.G.nbytes / 2**20:.0f} MiB (before tracing), traced peak {peak / 2**20:.0f} MiB")
for name, extra, base in PHASES:
    print(f"  {name:20s} +{extra:7.0f} MiB above {base:6.0f} MiB")
if SNAP:
    print("  top live allocations inside the first VB fit:")
    for stat in SNAP[0].statistics("lineno")[:12]:
        fr = stat.traceback[0]
        print(f"    {stat.size / 2**20:7.1f} MiB  {os.path.basename(fr.filename)}:{fr.lineno}")
