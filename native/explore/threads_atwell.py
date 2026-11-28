"""HRATT wall time on an Atwell trait: default vs rust=True at several thread counts.
Usage: threads_atwell.py PID THREADS... (NUMBA_NUM_THREADS must cover the largest)."""
import os, sys, time, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
os.environ.setdefault("NUMBA_NUM_THREADS", str(max(int(t) for t in sys.argv[2:])))
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import gwas
warnings.simplefilter("ignore")
gt_t, y = L.trait(sys.argv[1])
ref = None
for threads in map(int, sys.argv[2:]):
    for rust in (False, True):
        t = time.perf_counter(); r = gwas(y, gt_t, method="hratt", n_threads=threads, rust=rust); dt = time.perf_counter() - t
        p = np.asarray(r.p, float); ref = p if ref is None else ref
        print(f"threads={threads} {'rust ' if rust else 'numba'} {dt:7.1f}s  max|dlog10 p| vs first {np.abs(np.log10(p) - np.log10(ref)).max():.1e}", flush=True)
