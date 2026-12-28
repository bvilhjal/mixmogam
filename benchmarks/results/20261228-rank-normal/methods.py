"""``exact`` and ``bolt`` on the null t5 trait: ``python methods.py REFERENCE_DIR methods.csv [JOBS]``.

The first three panels of each design in which the default ``bolt-inf`` has a rare variant below 5e-8.
"""
import csv
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
from panels import draw  # noqa: E402

from mixmogam import Genotypes, gwas  # noqa: E402

warnings.simplefilter("ignore")


def fit(task):
    root, layout, index, method, transform = task
    p = draw(root, layout, index)
    gt = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    X, rare = np.column_stack([p["x"], p["ancestry"]]), (p["mac"] > 0) & (p["mac"] <= 40)
    pv = gwas(p["Y"][:, 3], gt, X, method=method, transform=transform or None).p[rare]
    return layout, index, method, transform, pv.size, int((pv < 1e-2).sum()), int((pv < 1e-4).sum()), int((pv < 5e-8).sum())


if __name__ == "__main__":
    root, jobs = Path(sys.argv[1]), int(sys.argv[3]) if len(sys.argv) > 3 else 4
    with ProcessPoolExecutor(jobs) as pool, open(sys.argv[2], "w", newline="") as f:
        first = list(pool.map(fit, [(root, d, i, "bolt-inf", "") for d in ("continuous", "discrete") for i in range(16)]))
        pick = [r[:2] for d in ("continuous", "discrete") for r in [r for r in first if r[0] == d and r[-1]][:3]]
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["design", "panel", "method", "transform", "tests", "p<0.01", "p<0.0001", "p<5e-08"])
        for r in pool.map(fit, [(root, *k, m, t) for m in ("bolt-inf", "bolt", "exact") for t in ("", "rank-normal") for k in pick]):
            w.writerow(r)
            print(*r, flush=True)
