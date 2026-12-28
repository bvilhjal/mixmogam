"""Null rejection down to 5e-8: ``python tail.py REFERENCE_DIR tail.csv [JOBS]``.

256 null traits per panel and error shape on 128 continuous and 64 discrete panels. There is no polygenic signal,
so the score uses the covariate residual itself and no mixed model is fitted.
"""
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.append(str(Path(__file__).resolve().parents[2]))
from panels import draw  # noqa: E402

from mixmogam import Genotypes  # noqa: E402
from mixmogam import _marker, twostep  # noqa: E402
from mixmogam.phenotypes import rank_normal  # noqa: E402

CUTS, TRAITS = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 5e-8), 256
SHAPES = ("gaussian", "t5", "lognormal", "gaussian, equal variance")
VARIANTS, CUT = ("MAC 1", "MAC 2-5", "MAC 6-20", "MAC 21-40", "common"), chi2.isf(CUTS, 1)


def count(task):
    root, layout, index = task
    p = draw(root, layout, index)
    q, i, j, n = p["ancestry"], p["i"], p["j"], len(p["x"])
    gt, X = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"]), np.column_stack([p["x"], q])
    st = twostep._setup(p["Y"][:, 0], gt, X, 25, 4096)
    rel, info = twostep._retrospective_pairs(st, gt, (i, j, p["r"]), None)
    strata = _marker.MarkerVariance.prepare(st.Q_raw, rel, *((None, q) if layout == "continuous" else (q, None)))
    sd = _marker._marker_sd(st.lg, strata.codes, strata.size, strata.df)
    Q, G, zz = st.Q_raw, p["G"].astype(np.float32), st.lg.zz * st.lg.sd**2
    masks = np.stack([p["bins"] == k for k in (0, 1, 2, 3, 5)]) & (st.lg.zz > 0)
    rng = np.random.default_rng(np.random.SeedSequence([20261228, 555, layout == "discrete", index]))
    out = np.zeros((len(SHAPES), 2, 2, len(VARIANTS), len(CUTS)), np.int64)
    for a, shape in enumerate(SHAPES):
        shared = rng.normal(size=(n, TRAITS))
        shared[j] = shared[i]
        e = rng.standard_t(5, size=(n, TRAITS)) * np.sqrt(.6) if shape == "t5" else rng.normal(size=(n, TRAITS))
        if shape == "lognormal":
            s = .75
            e = (np.exp(s*e) - np.exp(s*s/2)) / np.sqrt((np.exp(s*s) - 1) * np.exp(s*s))
        Y = np.sqrt(.2) * shared + np.sqrt(.8) * e
        if shape != "gaussian, equal variance":
            Y *= np.sqrt(1.6 - 1.2*q)[:, None]
        for b, W in enumerate((Y - Q @ (Q.T @ Y), rank_normal(Y, X))):
            score2 = (G.T @ W.astype(np.float32)).astype(float)**2
            w2 = np.einsum("ij,ij->j", W, W)
            kappa = (1 + 2 * np.einsum("i,ij,ij->j", p["r"], W[i], W[j]) / w2) * info["c_X"]
            energy = strata.state(W)["energy"]
            marker = np.stack([np.einsum("ij,ij->i", sd @ E, sd) for E in energy], axis=1)
            with np.errstate(all="ignore"):
                for c, stat in enumerate((score2 / (zz[:, None] / st.n_eff * w2 * kappa), score2 / marker)):
                    for k, cut in enumerate(CUT):
                        out[a, b, c, :, k] = masks @ (stat > cut).sum(axis=1)
    return layout, masks.sum(axis=1) * TRAITS, out


if __name__ == "__main__":
    root, jobs, start = Path(sys.argv[1]), int(sys.argv[3]) if len(sys.argv) > 3 else 4, time.monotonic()
    tasks = [(root, "continuous", i) for i in range(128)] + [(root, "discrete", i) for i in range(64)]
    tests = {k: 0 for k in ("continuous", "discrete")}
    hits = dict(tests)
    with ProcessPoolExecutor(jobs) as pool:
        for layout, size, found in pool.map(count, tasks):
            tests[layout], hits[layout] = tests[layout] + size, hits[layout] + found
    print(f"{time.monotonic() - start:.0f} s")
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["design", "errors", "transform", "variance", "variants", "tests", *(f"p<{c:g}" for c in CUTS)])
        for layout in tests:
            for a, shape in enumerate(SHAPES):
                for b, transform in enumerate(("", "rank-normal")):
                    for c, variance in enumerate(("pooled", "marker")):
                        for g, name in enumerate(VARIANTS):
                            w.writerow([layout, shape, transform, variance, name, tests[layout][g], *hits[layout][a, b, c, g]])
