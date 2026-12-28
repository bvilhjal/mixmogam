"""Paired cost of BOLT-style inf calibration. See retrospective_cost_plan.md."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import platform
import sys
import tempfile
import time

if __package__:
    from . import _harness as H
else:
    import _harness as H

if __name__ == "__main__":
    os.environ.update(H.thread_environment(1))

import numpy as np


LAYOUTS = ("unrelated", "siblings")
ARMS = ("default", "retrospective", "noise")
REPEATS = 5


def prepare(path, layout, arm):
    from mixmogam import Genotypes

    with np.load(path) as panel:
        G, y, X = panel["G"], panel["y"], panel["X"]
        if G.dtype != np.int8 or G.ndim != 2 or y.shape != (len(G),) or X.ndim != 2 or len(X) != len(G):
            raise ValueError("expected int8 calls (n, m), phenotype (n,) and covariates (n, k)")
        gt = Genotypes(G, chromosome=panel["chromosome"], position=panel["position"])
        pairs = tuple(panel[k] for k in ("i", "j", "r")) if layout == "siblings" else None
        if pairs is not None and not pairs[0].size:
            raise ValueError("missing sibling pairs")
    options = dict(method="bolt-inf")
    if arm == "retrospective":
        options["denominator"] = arm
        if pairs is not None:
            options["relatedness"] = pairs
    return y, gt, X if X.shape[1] else None, options


def checked_stats(result, gt, denominator, n_pairs=0):
    from scipy.stats import chi2

    if (result.extra["denominator"] != denominator or result.n != gt.n_samples
            or result.extra.get("relatedness", {}).get("n_pairs", 0) != n_pairs
            or not np.array_equal(result.chromosome, gt.chromosome)
            or not np.array_equal(result.position, gt.position)):
        raise ValueError("wrong denominator, pair count, sample count or marker order")
    arrays = dict(beta=result.beta, se=result.se, chi2=result.f_stat, p=result.p)
    if (any(v.shape != (gt.n_variants,) or not np.isfinite(v).all() for v in arrays.values())
            or np.any(result.se <= 0) or np.any((result.p <= 0) | (result.p > 1))
            or not np.allclose((result.beta / result.se)**2, result.f_stat, atol=0, rtol=1e-10)
            or not np.allclose(chi2.sf(result.f_stat, 1), result.p, atol=0, rtol=1e-10)):
        raise ValueError("incomplete or inconsistent statistics")
    return arrays


def worker(layout, arm, path, source, *, prepare_fn=prepare):
    import mixmogam
    from mixmogam import twostep
    from threadpoolctl import threadpool_info

    if Path(mixmogam.__file__).resolve().parents[1] != source:
        raise RuntimeError(f"wrong import: {mixmogam.__file__}")
    start = time.perf_counter()
    y, gt, X, options = prepare_fn(path, layout, arm)
    prep = time.perf_counter() - start

    # Count every LOCO solve, including any extra calibration draws.
    solve = twostep._loco_solve
    calls = []

    def counted(st, delta, rhs, *args, **kwargs):
        x, info = solve(st, delta, rhs, *args, **kwargs)
        calls.append((rhs.shape[1], info["iterations"]))
        return x, info

    twostep._loco_solve = counted
    try:
        start = time.perf_counter()
        first = mixmogam.gwas(y, gt, X, **options)
        first_s = time.perf_counter() - start
        split = len(calls)
        start = time.perf_counter()
        warm = mixmogam.gwas(y, gt, X, **options)
        warm_s = time.perf_counter() - start
    finally:
        twostep._loco_solve = solve

    denominator = options.get("denominator", "constant")
    n_pairs = len(options["relatedness"][0]) if "relatedness" in options else 0
    a, b = (checked_stats(res, gt, denominator, n_pairs) for res in (first, warm))
    if not split or calls[:split] != calls[split:] or any(not np.array_equal(a[k], b[k]) for k in a):
        raise ValueError("first and warm results or solves differ")
    pools = threadpool_info()
    if any(pool["num_threads"] > 1 for pool in pools):
        raise RuntimeError("native thread limit exceeded")
    np.savez("stats.npz", **b)
    H.save_json("fit.json", dict(n=gt.n_samples, m=gt.n_variants, n_pairs=n_pairs, denominator=denominator,
                solves=calls[:split], pools=pools, source=mixmogam.__file__, version=mixmogam.__version__,
                input_sha256=H.digest(path), output_sha256=H.digest("stats.npz"),
                prep_s=prep, first_s=first_s, warm_s=warm_s))


def measure(out, cache, layout, rep, arm, path, expected, max_load, *, driver="retrospective_cost.py"):
    source = out / "src"
    directory = out / "runs" / f"{layout}-{rep}-{arm}"
    cmd = [sys.executable, str(source / driver), "--worker", layout, arm, str(path)]
    env = H.child_environment(1, extra={"PYTHONPATH": source, "NUMBA_CACHE_DIR": cache,
                                       "PYTHONDONTWRITEBYTECODE": 1})
    row = dict(layout=layout, replicate=rep, arm=arm, path=str(directory.relative_to(out)),
               status="failed", utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    try:
        resources = H.measure(cmd, directory, env, max_load=max_load)
    except RuntimeError as error:
        if not (directory / "worker.json").exists():  # e.g. power guard
            raise
        resources = json.loads((directory / "worker.json").read_text())
        row["error"] = str(error)
    else:
        fit = json.loads((directory / "fit.json").read_text())
        fit.pop("pools")
        row.update(fit)
        if row["input_sha256"] != expected:
            row["error"] = "changed panel"
        else:
            row["status"] = "ok"
    row.update({k: resources[k] for k in ("wall_seconds", "peak_rss_bytes", "user_seconds",
                                         "system_seconds", "exit_code", "load_wait_seconds")})
    row["load1"] = resources["load_average_before"][0]
    return row


def pair(out, left, right):
    info = {"layout": left["layout"], "replicate": left["replicate"], "arm": right["arm"], "pass": False}
    if left["status"] != "ok" or right["status"] != "ok":
        return dict(info, reason="worker failed")
    for key in ("layout", "replicate", "source", "input_sha256", "solves"):
        if left[key] != right[key]:
            return dict(info, reason=f"different {key}")
    with np.load(out / left["path"] / "stats.npz") as a, np.load(out / right["path"] / "stats.npz") as b:
        info["max_abs_beta_change"] = float(np.max(np.abs(a["beta"] - b["beta"])))
        info["pass"] = (all(np.array_equal(a[k], b[k]) for k in a) if right["arm"] == "noise"
                        else bool(np.allclose(a["beta"], b["beta"], rtol=1e-12, atol=0)))
    info["ratio"] = right["warm_s"] / left["warm_s"]
    return info


def summarize(layout, rows, pairs):
    result = dict(layout=layout, verdict="invalid", passed=sum(p["pass"] for p in pairs))
    for arm in ARMS:
        valid = [r for r in rows if r["arm"] == arm and r["status"] == "ok"]
        if len(valid) != REPEATS:
            return result
        for field in ("prep_s", "first_s", "warm_s", "wall_seconds", "peak_rss_bytes"):
            values = [r[field] for r in valid]
            result[f"{arm}_{field}_median"] = float(np.median(values))
            if field == "peak_rss_bytes":
                result[f"{arm}_{field}_max"] = max(values)
    if (len(pairs) != 2 * REPEATS or {(p["arm"], p["replicate"]) for p in pairs if p["pass"]}
            != {(arm, rep) for arm in ARMS[1:] for rep in range(REPEATS)}):
        return result
    noise = [p["ratio"] for p in pairs if p["arm"] == "noise"]
    bound = max(1.05, *(max(r, 1/r) for r in noise))
    ratios = np.array([p["ratio"] for p in pairs if p["arm"] == "retrospective"])
    q1, median, q3 = np.quantile(ratios, [.25, .5, .75])
    verdict = "not distinguished"
    if median > bound and np.sum(ratios > 1) >= 4:
        verdict = "slower"
    if median < 1/bound and np.sum(ratios < 1) >= 4:
        verdict = "faster"
    return dict(result, noise_factor=bound, ratio_q1=q1, ratio_median=median, ratio_q3=q3, verdict=verdict)


def run(args, cache):
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    driver = Path(__file__).resolve()
    root = driver.parent if (driver.parent / "mixmogam").is_dir() else driver.parents[1]
    plan = driver.with_name("retrospective_cost_plan.md")
    source = H.snapshot(root, out / "src", copy_files=True, extra_files=(driver, H.__file__, plan))
    inputs = {k: getattr(args, k).resolve() for k in LAYOUTS}
    hashes = {k: H.digest(path) for k, path in inputs.items()}
    manifest = H.environment_manifest(dict(command=sys.argv, source=source, inputs=inputs, input_sha256=hashes,
                host=platform.node(), cores=os.cpu_count(), power=H.power_state(), repeats=REPEATS,
                plan_sha256=source["sha256"][plan.name], max_load=args.max_load))
    H.save_json(out / "manifest.json", manifest)
    rows, pairs, summaries = [], [], []
    for layout, path in inputs.items():
        results, comparisons = [], []
        for rep in range(REPEATS):
            group = {}
            offset = rep % len(ARMS)
            for arm in ARMS[offset:] + ARMS[:offset]:
                row = measure(out, cache, layout, rep, arm, path, hashes[layout], args.max_load)
                print(layout, rep, arm, row["status"], row.get("warm_s"), flush=True)
                rows.append(row)
                results.append(row)
                group[arm] = row
                H.write_csv(out / "measurements.csv", rows)
            for arm in ARMS[1:]:
                comparison = pair(out, group["default"], group[arm])
                pairs.append(comparison)
                comparisons.append(comparison)
            H.write_csv(out / "comparisons.csv", pairs)
        summaries.append(summarize(layout, results, comparisons))
        H.write_csv(out / "summary.csv", summaries)
    H.save_json(out / "completion.json", dict(requested=len(rows), ok=sum(r["status"] == "ok" for r in rows),
                comparisons=len(pairs), passed=sum(p["pass"] for p in pairs),
                core_hours=sum(r["wall_seconds"] for r in rows)/3600))
    H.save_json(out / "hashes.json", {str(f.relative_to(out)): H.digest(f)
                                       for f in sorted(out.rglob("*")) if f.is_file()})
    return int(any(s["verdict"] == "invalid" for s in summaries))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2], sys.argv[3], Path(sys.argv[4]), Path(__file__).resolve().parent)
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        for name in (*LAYOUTS, "out"):
            parser.add_argument("--" + name, type=Path, required=True)
        parser.add_argument("--max-load", type=float, default=5)
        args = parser.parse_args()
        if not (np.isfinite(args.max_load) and args.max_load > 0):
            parser.error("--max-load must be finite and positive")
        H.power_state()
        with tempfile.TemporaryDirectory(prefix="mixmogam-retrospective-") as tmp:
            sys.exit(run(args, Path(tmp)))
