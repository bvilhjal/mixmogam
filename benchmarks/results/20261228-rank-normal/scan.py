"""Raw and transformed traits through the public API: ``python scan.py REFERENCE_DIR counts.csv.gz [PANELS] [JOBS]``.

REFERENCE_DIR holds ref.npz and other.npy (inputs/rare_reference.py). Each row of the output counts
p-values for one panel, trait, test and group of variants.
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

sys.path.append(str(Path(__file__).resolve().parents[2]))
from panels import draw  # noqa: E402

from mixmogam import Genotypes, gwas  # noqa: E402

CUTS = (1e-2, 1e-3, 1e-4, 5e-8)
FIELDS = ("design", "panel", "trait", "test", "transform", "variants", "role", "tests", *(f"p<{c:g}" for c in CUTS))
# equal: same Gaussian variance everywhere. gaussian, t5: variance 1.6 in source A and 0.4 in B.
# The polygenic traits add 40 targets and 96 background effects outside 32 null windows.
TRAITS = ("equal", "gaussian", "t5", "polygenic gaussian", "polygenic t5")


def traits(p, layout, index):
    """The archived traits, and the polygenic one again with t5 errors."""
    n, q, i, j = len(p["x"]), p["ancestry"], p["i"], p["j"]
    rng = np.random.default_rng(np.random.SeedSequence(
        [20261228, 93274, ("continuous", "discrete").index(layout), index, 77]))
    shared = rng.normal(size=n)
    shared[j] = shared[i]
    e = np.sqrt(.2) * shared + np.sqrt(.8) * rng.standard_t(5, size=n) * np.sqrt(.6)
    heavy = .5 * p["x"] + .6 * (1 - 2*q) + p["signal"] + np.sqrt(.6) * np.sqrt(1.6 - 1.2*q) * e
    return np.column_stack([p["Y"][:, [0, 1, 3, 4]], heavy])


def groups(p):
    mac, bins, contrast = p["mac"], p["bins"], p["contrast"]
    rare, common = (mac > 0) & (mac <= 40), bins == 5
    return {"MAC 1": bins == 0, "MAC 2-5": bins == 1, "MAC 6-20": bins == 2, "MAC 21-40": bins == 3,
            "MAC 1-40": rare, "common": common, "rare, A only": rare & (contrast == 1),
            "rare, B only": rare & (contrast == -1), "common, more variable in A": common & (contrast >= .3),
            "common, more variable in B": common & (contrast <= -.3)}


def scan(task):
    root, layout, index = task
    p = draw(root, layout, index)
    gt = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    X, Y = np.column_stack([p["x"], p["ancestry"]]), traits(p, layout, index)
    pairs = dict(relatedness=(p["i"], p["j"], p["r"]))
    marker = dict(denominator="marker", **pairs,
                  **{"variance_axis" if layout == "continuous" else "variance_groups": p["ancestry"]})
    arms = [("bolt-inf", "", {}), ("bolt-inf marker", "", marker),
            ("bolt-inf pooled", "rank-normal", dict(denominator="retrospective", **pairs)),
            ("bolt-inf marker", "rank-normal", marker),
            *((f"hratt{name}", transform, options) for name, options in (("", pairs), (" marker", marker))
              for transform in ("", "rank-normal"))]
    target = np.isin(np.arange(len(p["mac"])), p["targets"])
    rows = []
    for test, transform, options in arms:
        method = test.split()[0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = [Y] if method == "bolt-inf" else Y.T
            fits = [gwas(y, gt, X, method=method, transform=transform or None, **options) for y in run]
        for trait, fit in zip(TRAITS, fits[0] if method == "bolt-inf" else fits):
            polygenic = trait.startswith("polygenic")
            for name, use in groups(p).items():
                for role, mask in (("null", use & p["null"] if polygenic else use), ("target", use & target)):
                    if role == "target" and not (polygenic and name in ("MAC 21-40", "common")):
                        continue
                    pv = fit.p[mask]
                    rows.append((layout, index, trait, test, transform, name, role, pv.size,
                                 *(int((pv < c).sum()) for c in CUTS)))
    return rows


if __name__ == "__main__":
    root, out = Path(sys.argv[1]), sys.argv[2]
    panels, jobs = (int(sys.argv[k]) if len(sys.argv) > k else d for k, d in ((3, 64), (4, 4)))
    tasks, start = [(root, layout, i) for layout in ("continuous", "discrete") for i in range(panels)], time.monotonic()
    with ProcessPoolExecutor(jobs) as pool, gzip.GzipFile(out, "wb", mtime=0) as raw, \
            io.TextIOWrapper(raw, newline="") as text:
        w = csv.writer(text, lineterminator="\n")
        w.writerow(FIELDS)
        for k, rows in enumerate(pool.map(scan, tasks), 1):
            w.writerows(rows)
            if k % 16 == 0 or k == len(tasks):
                print(k, "of", len(tasks), f"{time.monotonic() - start:.0f} s", flush=True)
