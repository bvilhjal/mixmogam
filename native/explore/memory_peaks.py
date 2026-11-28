"""Allocation sites at each HRATT phase's memory peak.

A sampler thread watches tracemalloc's current total and snapshots each new
high (5 MiB steps), so every phase reports what was live at its peak.
Usage: memory_peaks.py N M [packed] [--rust]
"""
import functools
import os
import sys
import threading
import time
import tracemalloc
import warnings

for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np  # noqa: E402
from mixmogam import Genotypes, gwas, twostep  # noqa: E402
from mixmogam.simulate import simulate_genotypes, simulate_traits  # noqa: E402

warnings.simplefilter("ignore")
n, m = int(sys.argv[1]), int(sys.argv[2])
packed = "packed" in sys.argv[3:]
G = np.empty((n, m), dtype=np.int8, order="F")
for s in range(0, m, 1000):
    G[:, s:s + 1000] = simulate_genotypes(n, min(1000, m - s), seed=s).T
y = simulate_traits(G[:, :min(m, 2000)].T, h2=0.3, n_causal=20, seed=1)["y"]
gt = Genotypes(G, chromosome=np.repeat(np.arange(1, 11), m // 10),
               position=np.tile(np.arange(m // 10) * 1000 + 1, 10), packed=packed)
del G

state = {"phase": "other", "base": 0}
peaks = {}  # phase -> (bytes above base, snapshot)


def sampler(stop):
    while not stop.is_set():
        cur, _ = tracemalloc.get_traced_memory()
        ph = state["phase"]
        best = peaks.get(ph, (0, None))[0]
        if cur - state["base"] > best + 5 * 2**20:
            peaks[ph] = (cur - state["base"], tracemalloc.take_snapshot())
        time.sleep(0.01)


def phase(name):
    f = getattr(twostep, name)

    @functools.wraps(f)
    def w(*a, **k):
        prev = dict(state)
        state.update(phase=name, base=tracemalloc.get_traced_memory()[0])
        try:
            return f(*a, **k)
        finally:
            state.update(prev)
    setattr(twostep, name, w)


for nm in ("structure_test", "_hratt_variance", "_hratt_fit_scores", "_retro_stats"):
    phase(nm)
tracemalloc.start(6)
stop = threading.Event()
th = threading.Thread(target=sampler, args=(stop,), daemon=True)
th.start()
t = time.perf_counter()
gwas(y, gt, method="hratt", heritability_method="he", rust="--rust" in sys.argv)
stop.set(); th.join()
_, peak = tracemalloc.get_traced_memory()
print(f"n={n} m={m} packed={packed}: {time.perf_counter() - t:.0f}s, genotypes {gt.G.nbytes / 2**20:.0f} MiB, "
      f"traced peak {peak / 2**20:.0f} MiB ({peak / n:.0f} bytes per sample)")
for name, (extra, snap) in sorted(peaks.items(), key=lambda kv: -kv[1][0]):
    print(f"  {name}: +{extra / 2**20:.0f} MiB at its peak; largest live allocations:")
    for stat in snap.statistics("lineno")[:6]:
        fr = stat.traceback[0]
        print(f"      {stat.size / 2**20:7.1f} MiB  {os.path.basename(fr.filename)}:{fr.lineno}")
