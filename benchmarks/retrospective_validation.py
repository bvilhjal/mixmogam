"""Generate paired quantitative LOCO scans under retrospective_plan.md."""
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
    from . import _harness as H, retrospective_panels as panels
    from .retrospective_cost import checked_stats
else:
    import _harness as H
    import retrospective_panels as panels
    from retrospective_cost import checked_stats

if __name__ == "__main__":
    os.environ.update(H.thread_environment(1))

import numpy as np

CELLS = {"eur2": (2, 96), "eur4": (4, 96), "eur22": (22, 96),
         "null22": (22, 64), "coal4": (4, 48)}


def simulate(reference, cell, rep):
    groups, _ = CELLS[cell]
    streams = np.random.SeedSequence([20261228, list(CELLS).index(cell), rep]).spawn(5)
    founder, transmission, effects, covariate, noise = streams
    if cell == "coal4":
        panel = panels.make_panel(groups, True, int(founder.generate_state(1)[0]))
    else:
        rng = np.random.default_rng(founder)
        with np.load(reference) as data:
            h, positions = data["h"], data["positions"]
        donors = rng.integers(h.shape[1], size=(96, 4096))
        H = h[np.arange(96)[:, None], donors]
        panel = panels.assemble_panel(H, positions, groups, cell != "eur2", transmission, linked=True)
    G, i, j = panel["G"], panel["i"], panel["j"]
    n, m = G.shape
    x = np.random.default_rng(covariate).standard_normal(n)
    rng = np.random.default_rng(noise)
    shared = rng.standard_normal(n)
    shared[j] = shared[i]
    err = rng.standard_normal(n)
    y = .5 * x + np.sqrt(.2) * shared
    null = np.ones(m, dtype=bool)
    target = np.empty(0, dtype=int)
    if cell == "null22":
        y += np.sqrt(.8) * err
    else:
        rng = np.random.default_rng(effects)
        tw, bw, nw = np.split(rng.permutation(96), 3)
        target = tw * 64 + rng.integers(64, size=32)
        background = np.concatenate([w * 64 + rng.choice(64, 8, replace=False) for w in bw])
        null = np.isin(panel["window"], nw)
        y += np.sqrt(.3) * err
        for sites, variance in ((target, .16), (background, .34)):
            Z = G[:, sites].astype(float)
            Z -= Z.mean(axis=0)
            Z /= Z.std(axis=0)
            y += Z @ rng.choice([-1., 1.], size=len(sites)) * np.sqrt(variance/len(sites))
    return dict(**panel, X=x[:, None], y=y, target=target, null=null)


def arms(cell, panel):
    yield "default", {}
    pairs = tuple(panel[k] for k in ("i", "j", "r"))
    opts = dict(denominator="retrospective")
    if len(pairs[0]):
        yield "complete", dict(opts, relatedness=pairs)
    if cell in ("eur4", "eur22"):
        yield "half", dict(opts, relatedness=tuple(a[::2] for a in pairs))
    if cell in ("eur2", "eur4", "eur22"):
        yield "unrelated", opts


def scan(task):
    cell, rep, reference, out = task
    import mixmogam
    if Path(mixmogam.__file__).resolve().parents[1] != out / "src":
        raise RuntimeError("expected the frozen package")
    H.power_state()
    start = time.process_time()
    panel = simulate(reference, cell, rep)
    digest = hashlib.sha256()
    for a in panel.values():
        digest.update(a.tobytes())
    row = dict(cell=cell, rep=rep, input_sha256=digest.hexdigest(), **panels.diagnostics(panel))
    if rep == 0 and cell in ("eur2", "eur22"):
        np.savez(out / f"{cell}.npz", **panel)
    gt = mixmogam.Genotypes(panel["G"], chromosome=panel["chromosome"], position=panel["position"])
    results = dict(null=panel["null"], target=panel["target"])
    for arm, kwargs in arms(cell, panel):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fit = mixmogam.gwas(panel["y"], gt, panel["X"], method="bolt-inf", **kwargs)
        mode = kwargs.get("denominator", "constant")
        expected = len(kwargs["relatedness"][0]) if "relatedness" in kwargs else 0
        checked_stats(fit, gt, mode, n_pairs=expected)
        e = fit.extra
        if arm == "default":
            beta = fit.beta
            row.update(c=e["calibration_constant"], cg=e["cg_iterations"],
                       warnings=[str(w.message) for w in caught])
        else:
            if not np.array_equal(beta, fit.beta) or e["cg_iterations"] != row["cg"]:
                raise ValueError(f"{cell} {rep} {arm}: effect or iteration change")
            row[arm + "_scale"] = float(np.mean(e["calibration_by_group"]))
            row[arm + "_warnings"] = [str(w.message) for w in caught]
        results[arm] = fit.p
    path = out / "runs" / f"{cell}-{rep:03d}.npz"
    np.savez(path, **results)
    row.update(output_sha256=H.digest(path), cpu_s=time.process_time()-start)
    return row


def run(args):
    import msprime
    out = args.out.resolve()
    (out / "runs").mkdir(parents=True)
    folder = Path(__file__).resolve().parent
    files = [*folder.glob("retrospective_*.py"), folder / "retrospective_plan.md", Path(H.__file__)]
    source = H.snapshot(folder.parent, out / "src", copy_files=True, extra_files=files)
    H.save_json(out / "manifest.json", H.environment_manifest(dict(source=source, power=H.power_state(),
                command=sys.argv, reference=H.digest(args.reference), msprime=msprime.__version__)))
    cmd = [sys.executable, str(out / "src" / Path(__file__).name), *sys.argv[1:], "--frozen"]
    subprocess.run(cmd, check=True, env=H.child_environment(1, extra={"PYTHONPATH": str(out / "src"),
                   "NUMBA_CACHE_DIR": str(out / "cache"), "PYTHONDONTWRITEBYTECODE": "1"}))


def frozen(args):
    out = args.out.resolve()
    tasks = [(cell, rep, args.reference, out) for rep in range(max(n for _, n in CELLS.values()))
             for cell, (_, count) in CELLS.items() if rep < count]
    start = time.monotonic()
    with ProcessPoolExecutor(args.jobs) as pool, (out / "ledger.jsonl").open("x") as ledger:
        for i, row in enumerate(pool.map(scan, tasks), 1):
            print(json.dumps(row), file=ledger, flush=True)
            if i % 10 == 0:
                print(i, "of", len(tasks), round(time.monotonic()-start, 1), "s", flush=True)
    if H.digest(args.reference) != json.loads((out / "manifest.json").read_text())["reference"]:
        raise RuntimeError("reference changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--frozen", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    (frozen if args.frozen else run)(args)
