"""Time of HRATT's step 2 with the default and the marker variance: ``python cost.py cost.csv``.

50,000 people and 8,000 simulated variants in memory, 16 strata, pairs of runs in alternating order.
"""
import csv
import sys
import time

import numpy as np

from mixmogam import Genotypes
from mixmogam.phenotypes import rank_normal
from mixmogam.steps import hratt_step1, hratt_step2

N, M, REPEATS = 50_000, 8_000, 11

if __name__ == "__main__":
    rng = np.random.default_rng(1)
    axis = rng.uniform(size=N)
    G = np.stack([rng.binomial(2, .05 + .4*rng.random()*axis).astype(np.int8) for _ in range(M)])
    y, X, chromosome = rng.normal(size=N), np.column_stack([axis, rng.normal(size=(N, 10))]), 1 + np.arange(M) * 4 // M
    model = Genotypes(G[::20].T, chromosome=chromosome[::20])
    fits = [hratt_step1(y, model, X, heritability_method="he", **options)
            for options in ({}, dict(denominator="marker", variance_axis=axis))]
    rows = []
    for storage in ("int8", "two-bit"):
        gt = Genotypes(G.T, chromosome=chromosome, packed=storage == "two-bit")
        for threads in (1, 4):
            for fit in fits:  # compile and warm up
                hratt_step2(fit, gt, n_threads=threads)
            for repeat in range(REPEATS):
                seconds = {}
                for k in (0, 1) if repeat % 2 else (1, 0):
                    start = time.perf_counter()
                    hratt_step2(fits[k], gt, n_threads=threads)
                    seconds[k] = time.perf_counter() - start
                rows.append(dict(storage=storage, threads=threads, repeat=repeat, default=round(seconds[0], 4), marker=round(seconds[1], 4)))
            a = np.array([[r["default"], r["marker"]] for r in rows[-REPEATS:]])
            print(storage, threads, "threads: median %.2f and %.2f s, paired ratio %.2f (IQR %.2f-%.2f)"
                  % (*np.median(a, axis=0), *np.quantile(a[:, 1] / a[:, 0], [.5, .25, .75])), flush=True)
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    X, y = rng.normal(size=(500_000, 12)), rng.normal(size=500_000)
    times = []
    for _ in range(5):
        start = time.perf_counter()
        rank_normal(y, X)
        times.append(time.perf_counter() - start)
    print("rank_normal, 500,000 people and 12 covariates: median %.2f s" % np.median(times))
