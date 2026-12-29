"""HRATT's tests of 20261228-rank-normal again, with its present defaults: ``python rank_scan.py REFERENCE_DIR rank/counts.csv.gz [JOBS]``.

Same panels, traits, tests and variant groups as scan.py there, which also ran BOLT-style inf. REFERENCE_DIR holds
ref.npz and other.npy. ``tables.py`` of that archive turns the counts into rates.
"""
import csv
import gzip
import io
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "20261228-rank-normal"), str(HERE.parents[1])]
import scan  # noqa: E402

from mixmogam import Genotypes, gwas  # noqa: E402


def one(task):
    root, layout, index = task
    p = scan.draw(root, layout, index)
    gt = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    X, Y = np.column_stack([p["x"], p["ancestry"]]), scan.traits(p, layout, index)
    pairs = dict(relatedness=(p["i"], p["j"], p["r"]))
    marker = dict(denominator="marker", **pairs, **{"variance_axis" if layout == "continuous" else "variance_groups": p["ancestry"]})
    target, rows, used = np.isin(np.arange(len(p["mac"])), p["targets"]), [], []
    for test, options in (("hratt", pairs), ("hratt marker", marker)):
        for transform in ("", "rank-normal"):
            for trait, y in zip(scan.TRAITS, Y.T):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    fit = gwas(y, gt, X, method="hratt", transform=transform or None, **options)
                used.append(fit.extra["heritability_method"])
                polygenic = trait.startswith("polygenic")
                for name, use in scan.groups(p).items():
                    for role, mask in (("null", use & p["null"] if polygenic else use), ("target", use & target)):
                        if role == "target" and not (polygenic and name in ("MAC 21-40", "common")):
                            continue
                        pv = fit.p[mask]
                        rows.append((layout, index, trait, test, transform, name, role, pv.size, *(int((pv < c).sum()) for c in scan.CUTS)))
    return rows, used


if __name__ == "__main__":
    root, out, jobs = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 4
    tasks, start, used = [(root, layout, i) for layout in ("continuous", "discrete") for i in range(64)], time.monotonic(), []
    out.parent.mkdir(exist_ok=True)
    with ProcessPoolExecutor(jobs) as pool, gzip.GzipFile(out, "wb", mtime=0) as raw, io.TextIOWrapper(raw, newline="") as text:
        w = csv.writer(text, lineterminator="\n")
        w.writerow(scan.FIELDS)
        for k, (rows, methods) in enumerate(pool.map(one, tasks), 1):
            w.writerows(rows)
            used += methods
            if k % 16 == 0:
                print(k, "of", len(tasks), f"{time.monotonic() - start:.0f} s", flush=True)
    print({m: used.count(m) for m in sorted(set(used))}, "fits by estimator of the heritability")
