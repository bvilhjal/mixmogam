"""Whole-HRATT wall time, default against rust=True, on Atwell traits.
Usage: compare_total.py PID[:binary] ..."""
import os, sys, time, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import gwas
warnings.simplefilter("ignore")
for spec in sys.argv[1:]:
    pid, _, kind = spec.partition(":")
    gt_t, y = L.trait(pid)
    kw = {"trait": "binary"} if kind == "binary" else {}
    res = {}
    for rust in (False, True):
        t = time.perf_counter(); r = gwas(y, gt_t, method="hratt", rust=rust, **kw); res[rust] = (r, time.perf_counter() - t)
    (a, ta), (b, tb) = res[False], res[True]
    d = np.abs(np.log10(np.asarray(a.p, float)) - np.log10(np.asarray(b.p, float)))
    top = len(set(np.argsort(a.p)[:20]) & set(np.argsort(b.p)[:20]))
    conv = [(np.all(a.extra[k]), np.all(b.extra[k])) for k in ("cv_converged", "loco_converged")]
    print(f"{spec:10s} n={gt_t.n_samples} default {ta:6.1f}s  rust {tb:6.1f}s  ({ta/tb:.2f}x)  "
          f"max|dlog10 p| {d.max():.1e}  top20 {top}/20  converged(default,rust) {conv}", flush=True)
