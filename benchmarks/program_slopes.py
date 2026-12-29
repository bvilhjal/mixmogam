"""Slopes of the estimated effects in finished panels of programs.py, against two targets.

    python benchmarks/program_slopes.py --reference REF --out slopes.csv RUN [RUN ...] [--panels 0 25] [--jobs 3]

``all`` is the marginal effect that the true genetic values imply in the sample, the target of the protocol.
It includes chance correlation between a variant and effects on other chromosomes, which every test that
leaves a chromosome out removes. ``own`` uses the genetic values of the variant's chromosome only. It was
added after an interim look (programs_plan.md). Both concern the causal sites of the sparse trait.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import program_panels as panels  # noqa: E402
import program_summary as summary  # noqa: E402

DESIGNS = ("unrelated", "siblings", "admixed")


def one(task):
    reference, runs, design, index = task
    p = panels.panel(panels.reference(reference), design, index)
    traits, x = panels.traits(p)
    Q = np.linalg.qr(np.column_stack([np.ones_like(x), x, panels.ancestry_pcs(p)]))[0]
    causal, g, maf = traits["sparse"]["causal"], traits["sparse"]["g"], p["maf"]
    G, chromosome = p["G"][:, causal].astype(float), p["chromosome"][causal]
    Z = G - Q @ (Q.T @ G)
    centred = G - G.mean(0)
    effect = np.linalg.lstsq(centred, g - g.mean(), rcond=None)[0]
    if not np.allclose(centred @ effect, g - g.mean(), rtol=0, atol=1e-4*g.std()):
        raise ValueError(f"the causal sites do not reproduce the genetic values of {design}-{index:03d}")
    implied = lambda value: Z.T @ (value - Q @ (Q.T @ value))/(Z*Z).sum(0)
    target = {"all": implied(g), "own": np.empty(len(causal))}
    for c in np.unique(chromosome):
        at = chromosome == c
        target["own"][at] = implied(centred[:, at] @ effect[at])[at]
    weight, out = 2*maf[causal]*(1 - maf[causal]), []
    for run in runs:
        path = Path(run) / f"{design}-{index:03d}.npz"
        if not path.exists():  # an arm that ran in some of the designs only
            continue
        with np.load(path) as f:
            if not np.allclose(target["all"], f["slope|sparse"], rtol=1e-3, atol=1e-6):
                raise ValueError(f"another panel than {design}-{index:03d} in {run}")
            for key in f.files:
                if key.startswith("sparse|") and key.endswith("|pcs"):
                    b = f[key][1][causal]
                    out += [(design, key.split("|")[1], name, np.sum(weight*b*t)/np.sum(weight*t*t)) for name, t in target.items()]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--panels", type=int, nargs=2, default=(0, 25), metavar=("FIRST", "LAST"))
    ap.add_argument("--jobs", type=int, default=3)
    args = ap.parse_args()
    tasks = [(args.reference, args.runs, d, i) for d in DESIGNS for i in range(*args.panels)]
    with ProcessPoolExecutor(args.jobs) as pool:
        found = {}
        for rows in pool.map(one, tasks):
            for design, program, name, slope in rows:
                found.setdefault((design, program, name), []).append(slope)
    summary.write(args.out, [dict(design=d, program=p, target=t, panels=len(v), **dict(zip(("slope", "slope_lo", "slope_hi"), summary.interval(v))))
                             for (d, p, t), v in found.items()])


if __name__ == "__main__":
    main()
