"""Generate paired quantitative LOCO scans under marker_plan.md."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import warnings

if __package__:
    from . import _harness as H, marker_panels as panels
    from .retrospective_cost import checked_stats
else:
    import _harness as H
    import marker_panels as panels
    from retrospective_cost import checked_stats

if __name__ == "__main__":
    os.environ.update(H.thread_environment(1))

import numpy as np

CELLS = {"discrete": 96, "continuous": 96, "pc": 32, "persistent": 32}
ARMS = ("constant", "retrospective", "marker")


def strata(eur, other):
    """Fixed reference variance contrasts, independent of the test sample."""
    with np.load(eur) as data:
        p = data["h"].mean(axis=1).ravel()
    q = np.load(other).mean(axis=1).ravel()
    a, b = p*(1-p), q*(1-q)
    contrast = (a-b)/(a+b)
    return np.select([contrast >= .3, contrast <= -.3], [1, -1], default=0)


def panel_for(eur, other, cell, rep):
    kind = "discrete" if cell == "discrete" else "continuous"
    persistent = cell == "persistent"
    return panels.simulate(eur, other, kind, rep + 1000*persistent, persistence=.7 if persistent else 0.)


def fit_panel(panel, cell, row):
    import mixmogam
    from mixmogam.pca import principal_components

    gt = mixmogam.Genotypes(panel["G"], chromosome=panel["chromosome"], position=panel["position"])
    pairs = tuple(panel[k] for k in ("i", "j", "r"))
    X = panel["X"].copy()
    if cell == "pc":
        X[:, 1] = principal_components(gt, k=1, solver="randomized")[:, 0]
        row["axis_r2"] = float(np.corrcoef(panel["ancestry"], X[:, 1])[0, 1]**2)
    Y = panel["Y"][:, :3] if cell in ("persistent", "pc") else panel["Y"]
    z = panel["G"][:, ::32].astype(float)
    design = np.column_stack((np.ones(len(z)), panel["ancestry"]))
    z -= design @ np.linalg.lstsq(design, z, rcond=None)[0]
    row["sib_corr"] = float(np.corrcoef(z[pairs[0]].ravel(), z[pairs[1]].ravel())[0, 1])
    out = dict(null=panel["null"], target=panel["target"])
    row["arms"] = {}
    for arm in ARMS:
        opts = dict(denominator=arm)
        if arm != "constant":
            opts.update(relatedness=pairs)
        if arm == "marker":
            opts["variance_groups" if cell == "discrete" else "variance_axis"] = X[:, 1]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fits = mixmogam.gwas(Y, gt, X, method="bolt-inf", **opts)
        if len(fits) != Y.shape[1]:
            raise ValueError("missing trait")
        for f in fits:
            checked_stats(f, gt, arm, 0 if arm == "constant" else len(pairs[0]))
        if arm == "constant":
            baseline = fits
            row["cg"] = [f.extra["cg_iterations"] for f in fits]
        elif any(not np.array_equal(f.beta, b.beta) or f.extra["cg_iterations"] != b.extra["cg_iterations"]
                 for f, b in zip(fits, baseline)):
            raise ValueError(f"{arm} changed effects or solver iterations")
        if arm == "marker":
            row["sizes"] = fits[0].extra["variance_stratum_sizes"].tolist()
        row["arms"][arm] = [str(w.message) for w in caught]
        out[arm] = np.stack([f.p for f in fits])
    return out


def scan(task):
    import traceback
    cell, rep, eur, other, out = task
    import mixmogam
    if Path(mixmogam.__file__).resolve().parents[1] != out / "src":
        raise RuntimeError("expected the frozen package")
    H.power_state()
    start = time.process_time()
    row = dict(cell=cell, rep=rep)
    try:
        panel = panel_for(eur, other, cell, rep)
        digest = hashlib.sha256()
        for a in panel.values():
            digest.update(a.tobytes())
        row["input_sha256"] = digest.hexdigest()
        result = fit_panel(panel, cell, row)
        path = out / "runs" / f"{cell}-{rep:03d}.npz"
        np.savez(path, **result)
        row["output_sha256"] = H.digest(path)
    except Exception:
        row["error"] = traceback.format_exc()
    row["cpu_s"] = time.process_time()-start
    return row


def inputs(args):
    return dict(eur=H.digest(args.eur), other=H.digest(args.other))


def run(args):
    out = args.out.resolve()
    (out / "runs").mkdir(parents=True)
    folder = Path(__file__).resolve().parent
    files = [folder / f for f in ("marker_panels.py", "marker_plan.md", "marker_validation.py",
             "retrospective_panels.py", "retrospective_cost.py", "_harness.py")]
    source = H.snapshot(folder.parent, out / "src", copy_files=True, extra_files=files)
    np.save(out / "strata.npy", strata(args.eur, args.other))
    H.save_json(out / "manifest.json", H.environment_manifest(dict(source=source, power=H.power_state(),
                command=sys.argv, reference=inputs(args), strata=H.digest(out / "strata.npy"))))
    cmd = [sys.executable, str(out / "src" / Path(__file__).name), *sys.argv[1:], "--frozen"]
    subprocess.run(cmd, check=True, env=H.child_environment(1, extra={"PYTHONPATH": str(out / "src"),
                   "NUMBA_CACHE_DIR": os.environ.get("NUMBA_CACHE_DIR", str(out / "cache")),
                   "PYTHONDONTWRITEBYTECODE": "1"}))


def frozen(args):
    out = args.out.resolve()
    tasks = [(cell, rep, args.eur, args.other, out) for rep in range(max(CELLS.values()))
             for cell, count in CELLS.items() if rep < count]
    start = time.monotonic()
    failures = 0
    with ProcessPoolExecutor(args.jobs) as pool, (out / "ledger.jsonl").open("x") as ledger:
        for i, row in enumerate(pool.map(scan, tasks), 1):
            print(json.dumps(row), file=ledger, flush=True)
            if "error" in row:
                failures += 1
                print(row["cell"], row["rep"], row["error"], flush=True)
            if i % 8 == 0:
                print(i, "of", len(tasks), failures, "failed", round(time.monotonic()-start, 1), "s", flush=True)
    if inputs(args) != json.loads((out / "manifest.json").read_text())["reference"] or failures:
        raise RuntimeError("changed reference or failed scans, see ledger")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--eur", type=Path, required=True)
    parser.add_argument("--other", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=5)
    parser.add_argument("--frozen", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    (frozen if args.frozen else run)(args)
