"""Rates with 95% t intervals over panels from the per-panel counts: ``python tables.py counts.csv.gz rates.csv``."""
import csv
import gzip
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import t as student

KEYS, CUTS = ("design", "trait", "test", "transform", "variants", "role"), ("p<0.01", "p<0.001", "p<0.0001", "p<5e-08")


def rates(path):
    cells = defaultdict(list)
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.DictReader(f):
            cells[tuple(r[k] for k in KEYS)].append([int(r["tests"]), *(int(r[c]) for c in CUTS)])
    rows = []
    for key, v in cells.items():
        a = np.array(v, float)
        a = a[a[:, 0] > 0]
        r = a[:, 1:] / a[:, :1]
        half = student.ppf(.975, len(r) - 1) * r.std(axis=0, ddof=1) / np.sqrt(len(r))
        rows.append(dict(zip(KEYS, key), panels=len(a), tests=int(a[:, 0].sum()),
                         **{f"{c} count": int(a[:, k + 1].sum()) for k, c in enumerate(CUTS)},
                         **{f"{c} percent": f"{100 * r[:, k].mean():.4f}" for k, c in enumerate(CUTS)},
                         **{f"{c} half": f"{100 * half[k]:.4f}" for k, c in enumerate(CUTS)}))
    return rows


if __name__ == "__main__":
    rows = rates(sys.argv[1])
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    cell = {tuple(r[k] for k in KEYS): r for r in rows}

    def show(design, trait, arm, variants, role, cut):
        r = cell[(design, trait, *arm, variants, role)]
        return f"{float(r[cut + ' percent']):.2f} ± {float(r[cut + ' half']):.2f}"

    for arm in dict.fromkeys((r["test"], r["transform"]) for r in rows):
        hits = sum(cell[(d, "t5", *arm, "MAC 1-40", "null")]["p<5e-08 count"] for d in ("continuous", "discrete"))
        tests = sum(cell[(d, "t5", *arm, "MAC 1-40", "null")]["tests"] for d in ("continuous", "discrete"))
        print("|".join(["", *arm, f"{hits} of {tests:,}"]
                       + [show(d, "polygenic gaussian", arm, v, "null", "p<0.01") for d in ("discrete", "continuous")
                          for v in ("rare, A only", "rare, B only")]
                       + [show(d, t, arm, "MAC 21-40", "target", "p<5e-08") for d in ("discrete", "continuous")
                          for t in ("polygenic gaussian", "polygenic t5")]))
