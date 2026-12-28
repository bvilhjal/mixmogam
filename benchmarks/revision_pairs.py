"""Time frozen MixMoGAM sources on the same panels. See revision_pairs_plan.md."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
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


CELLS = {"binary": (512, 4096, 8), "complete": (512, 4096, 8),
         "hratt-he": (1024, 4096, 8), "packed": (2048, 8192, 8),
         "spectral": (512, 4096, 8),
         **{f"exact-{n}": (n, 2048, 4) for n in (384, 768, 1536)}}
REPEATS = 5
FLAGS = ("cv_converged", "loco_converged", "null_converged")
MODES = ("method", "effect_method", "cv_best", "n_spa", "n_exact", "n_sparse_approx", "spectral_k")


def panel(n, m, groups):
    """Match the 27 December pilot, including the 128-column mask draw order."""
    rng, effects, env, mask = map(np.random.default_rng,
                                  np.random.SeedSequence([20261227, n, m, groups]).spawn(4))
    G = np.zeros((n, m), np.int8, order="F")
    for start in range(0, m, 64):
        p = rng.uniform(.10, .45)
        for _ in range(2):
            h = rng.random(n) < p
            for j in range(start, start + 64):
                if j > start:
                    h = rng.random(n) < .8*h + .2*p
                G[:, j] += h
    loci = effects.choice(m, max(8, m//512), replace=False)
    A = G[:, loci].astype(float)
    g = ((A - A.mean(0))/A.std(0)) @ effects.normal(size=loci.size)
    X = env.standard_normal((n, 4))
    e = env.standard_normal(n)
    y = ((g - g.mean())/g.std() + (e - e.mean())/e.std()) * np.sqrt(.5) + X @ [.15, -.1, .08, .04]
    binary = np.zeros(n)
    binary[np.argsort(y)[-round(.1*n):]] = 1
    missing = G.copy(order="F")
    for start in range(0, m, 128):
        part = missing[:, start:start+128]
        part[mask.random(part.shape) < .01] = -1
    return dict(complete=G, missing=missing, X=X, y=y, binary=binary, loci=loci,
                traits=np.column_stack((y, y[:, None] + env.normal(size=(n, 3)))),
                chrom=1 + np.arange(m)*groups//m, position=(np.arange(m)+1)*1000)


def fit_function(cell, arm, gt, X, y):
    from mixmogam import gwas
    if cell == "packed":
        from mixmogam.lmm import LMM
        model = LMM(y, X=X)
        return lambda: model.scan(gt, with_betas=True)
    if cell == "spectral":
        return lambda: gwas(y, gt, X, method="bolt-inf", denominator="spectral", n_spectral=64)
    if cell.startswith("exact"):
        options = {"variance_solver": "band"} if arm == "band" else {}
        return lambda: gwas(y, gt, X, method="exact", **options)
    if cell == "hratt-he":
        return lambda: gwas(y, gt, X, method="hratt", heritability_method="he")
    return lambda: gwas(y, gt, X, method="hratt", trait="binary")


def worker(cell, arm, source, data):
    import mixmogam
    from mixmogam._packed import PackedCalls
    from threadpoolctl import threadpool_info

    if Path(mixmogam.__file__).resolve().parents[1] != source:
        raise RuntimeError(f"wrong import: {mixmogam.__file__}")
    n, m, _ = CELLS[cell]
    start = time.perf_counter()
    with np.load(data) as f:
        calls = PackedCalls.pack(f["complete" if cell == "complete" else "missing"])
        gt = mixmogam.Genotypes(calls, chromosome=f["chrom"], position=f["position"])
        key = "binary" if cell in ("binary", "complete") else "traits" if cell == "spectral" else "y"
        fit = fit_function(cell, arm, gt, f["X"], f[key])
    setup = time.perf_counter() - start
    packed_hash = hashlib.sha256(calls.data).hexdigest()
    start = time.perf_counter()
    fit()
    first = time.perf_counter() - start
    start = time.perf_counter()
    result = fit()
    warm = time.perf_counter() - start
    if isinstance(result, dict):
        arrays = dict(p=result["ps"], beta=result["betas"], se=result["ses"])
        extras = []
    else:
        fits = result if isinstance(result, list) else [result]
        arrays = {k: np.stack([getattr(r, k) for r in fits]) for k in ("p", "beta", "se")}
        arrays["h2"] = np.array([r.extra.get("h2", r.extra.get("pseudo_heritability")) for r in fits])
        keys = FLAGS + MODES + ("cg_iterations", "loco_iterations", "reml_factorizations",
                                "variance_solver", "sweep_backend", "calibration_cv")
        extras = [{k: r.extra[k] for k in keys if k in r.extra} for r in fits]
    if arrays["p"].size != m * (4 if cell == "spectral" else 1):
        raise ValueError("incomplete scan")
    converged = all(np.all(d.get(k, True)) for d in extras for k in FLAGS)
    np.savez("stats.npz", **arrays)
    H.save_json("fit.json", dict(status="ok" if converged else "not_converged",
                source=mixmogam.__file__, version=mixmogam.__version__, input_sha256=H.digest(data),
                packed_sha256=packed_hash, output_sha256=H.digest("stats.npz"), diagnostics=extras,
                setup_s=setup, first_s=first, warm_s=warm, pools=threadpool_info()))


def compare(left, right, m, *, strict=False):
    """A positive timing result cannot compensate for a changed inference."""
    if left.keys() != right.keys() or any(
        a.shape != right[k].shape or not np.isfinite(a).all() or not np.isfinite(right[k]).all()
        for k, a in left.items()
    ):
        return {"pass": False, "reason": "shape or finite values"}
    p, q = left["p"], right["p"]
    if any(np.any((v <= 0) | (v > 1)) for v in (p, q)):
        return {"pass": False, "reason": "invalid p"}
    errors = {f"max_{k}": float(np.max(np.abs(v - right[k]))) for k, v in left.items() if k != "p"}
    logp = float(np.max(np.abs(np.log10(p) - np.log10(q))))
    changes = sum(int(np.sum((p < t) != (q < t))) for t in (.05/m, 5e-8))
    identical = all(a.dtype == right[k].dtype and a.tobytes() == right[k].tobytes() for k, a in left.items())
    ok = not changes and logp <= 1e-4 and max(errors.values()) <= 1e-5 and (identical or not strict)
    return {"pass": ok, "identical": identical, "max_log10p": logp, "call_changes": changes, **errors}


def pair(out, left, right):
    info = {"cell": left["cell"], "replicate": left["replicate"], "reference": left["arm"],
            "candidate": right["arm"], "pass": False}
    for row in (left, right):
        if row["status"] != "ok":
            return dict(info, reason=row["status"])
    if any(left[k] != right[k] for k in ("input_sha256", "packed_sha256", "modes")):
        return dict(info, reason="input or fitted mode mismatch")
    with np.load(out / left["path"] / "stats.npz") as a, np.load(out / right["path"] / "stats.npz") as b:
        info.update(compare(dict(a), dict(b), left["m"], strict=left["cell"] == "packed" or right["arm"] == "noise"))
    info["ratio"] = left["warm_s"] / right["warm_s"]
    return info


def summarize(cell, pairs, rows, arm):
    """Match by repeat before taking ratios. All repeats and controls must pass."""
    reference = "after" if arm == "band" else "before"
    summary = dict(cell=cell, reference=reference, candidate=arm, verdict="invalid")
    contrasts = [p for p in pairs if p["candidate"] == arm]
    noise = [p for p in pairs if p["candidate"] == "noise"]
    summary["passed"] = sum(p["pass"] for p in contrasts)
    for key in (reference, arm):
        valid = [r for r in rows if r["arm"] == key and r["status"] == "ok"]
        if valid:
            for field in ("warm_s", "wall_seconds", "peak_rss_bytes"):
                values = [r[field] for r in valid]
                for label, q in (("q1", .25), ("median", .5), ("q3", .75), ("max", 1.)):
                    summary[f"{key}_{field}_{label}"] = float(np.quantile(values, q))
    if any(len(part) != REPEATS or {p["replicate"] for p in part if p["pass"]} != set(range(REPEATS))
           for part in (contrasts, noise)):
        return summary
    bound = max(1.05, *(max(p["ratio"], 1/p["ratio"]) for p in noise))
    ratios = np.array([p["ratio"] for p in contrasts])
    q1, median, q3 = np.quantile(ratios, [.25, .5, .75])
    verdict = "not distinguished"
    if median > bound and np.sum(ratios > 1) >= 4:
        verdict = "faster"
    if median < 1/bound and np.sum(ratios < 1) >= 4:
        verdict = "slower"
    summary.update(noise_factor=bound, ratio_q1=q1, ratio_median=median, ratio_q3=q3, verdict=verdict,
                   max_log10p=max(p["max_log10p"] for p in contrasts))
    return summary


def measure(out, cache, cell, rep, arm, data, expected, max_load):
    source = out / ("before" if arm == "before" else "after")
    directory = out / "runs" / f"{cell}-{rep}-{arm}"
    cmd = [sys.executable, str(out / "revision_pairs.py"), "--worker", cell, arm, str(source), str(data)]
    env = H.child_environment(1, extra={"PYTHONPATH": source, "NUMBA_CACHE_DIR": cache / source.name,
                                       "PYTHONDONTWRITEBYTECODE": 1})
    n, m, _ = CELLS[cell]
    row = dict(cell=cell, replicate=rep, arm=arm, n=n, m=m, path=str(directory.relative_to(out)),
               status="failed", utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    try:
        H.measure(cmd, directory, env, max_load=max_load)
    except RuntimeError as error:
        if not (directory / "worker.json").exists():  # e.g. power guard
            raise
        row["error"] = str(error)
    else:
        fit = json.loads((directory / "fit.json").read_text())
        modes = [{k: d.get(k) for k in MODES} for d in fit.pop("diagnostics")]
        fit.pop("pools")
        row.update(fit, modes=json.dumps(modes, sort_keys=True))
        if row["input_sha256"] != expected:
            row.update(status="failed", error="changed input")
    resources = json.loads((directory / "worker.json").read_text())
    row.update({k: resources[k] for k in ("wall_seconds", "peak_rss_bytes", "user_seconds",
                                          "system_seconds", "exit_code", "load_wait_seconds")})
    row["load1"] = resources["load_average_before"][0]
    return row


def run(args, cache):
    from scipy.stats import linregress

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    sources = {key: H.snapshot(getattr(args, key), out / key, copy_files=True) for key in ("before", "after")}
    for path in (Path(__file__), Path(H.__file__), Path(__file__).with_name("revision_pairs_plan.md")):
        shutil.copy2(path, out / path.name)
    files = {}
    for shape in dict.fromkeys(CELLS.values()):
        data = out / ("panel-%d-%d-%d.npz" % shape)
        np.savez(data, **panel(*shape))
        files[data.name] = H.digest(data)
    manifest = H.environment_manifest(dict(command=sys.argv, sources=sources, cells=CELLS, inputs=files,
                    host=platform.node(), cores=os.cpu_count(), power=H.power_state(), repeats=REPEATS,
                    plan_sha256=H.digest(out / "revision_pairs_plan.md")))
    H.save_json(out / "manifest.json", manifest)
    rows, pairs, summaries = [], [], []
    for cell, shape in CELLS.items():
        data = out / ("panel-%d-%d-%d.npz" % shape)
        arms = ["before", "after", "noise"] + (["band"] if cell.startswith("exact") else [])
        results, comparisons = [], []
        for rep in range(REPEATS):
            # Reverse which revision comes first on successive repeats.
            order = arms.copy()
            if rep % 2:
                order.reverse()
            if rep in (2, 3):
                order = [k for k in order if k != "noise"]
                order.insert(0 if rep == 2 else len(order), "noise")
            group = {}
            for arm in order:
                row = measure(out, cache, cell, rep, arm, data, files[data.name], args.max_load)
                print(cell, rep, arm, row["status"], row.get("warm_s"), flush=True)
                rows.append(row)
                results.append(row)
                group[arm] = row
                H.write_csv(out / "measurements.csv", rows)
            for arm in arms[1:]:
                baseline = "before" if arm == "after" else "after"
                comparisons.append(pair(out, group[baseline], group[arm]))
        pairs.extend(comparisons)
        summaries.extend(summarize(cell, comparisons, results, arm) for arm in arms[1:] if arm != "noise")
        H.write_csv(out / "comparisons.csv", pairs)
        H.write_csv(out / "summary.csv", summaries)
    scaling = {}
    exact = [s for s in summaries if s["cell"].startswith("exact")]
    if all(s["verdict"] != "invalid" for s in exact):
        for arm in ("before", "after", "band"):
            cells = [s for s in exact if s["candidate"] == ("band" if arm == "band" else "after")]
            fit = linregress(np.log([CELLS[s["cell"]][0] for s in cells]),
                             np.log([s[f"{arm}_warm_s_median"] for s in cells]))
            scaling[arm] = dict(exponent=fit.slope, se=fit.stderr)
    H.save_json(out / "completion.json", dict(requested=len(rows), ok=sum(r["status"] == "ok" for r in rows),
                comparisons=len(pairs), passed=sum(p["pass"] for p in pairs), exact_scaling=scaling,
                core_hours=sum(r["wall_seconds"] for r in rows)/3600))
    H.save_json(out / "hashes.json", {str(f.relative_to(out)): H.digest(f)
                                       for f in sorted(out.rglob("*")) if f.is_file()})
    return int(any(s["verdict"] == "invalid" for s in summaries))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2], sys.argv[3], Path(sys.argv[4]), Path(sys.argv[5]))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        for name in ("before", "after", "out"):
            parser.add_argument("--" + name, type=Path, required=True)
        parser.add_argument("--max-load", type=float)
        args = parser.parse_args()
        H.power_state()
        with tempfile.TemporaryDirectory(prefix="mixmogam-pairs-") as tmp:
            sys.exit(run(args, Path(tmp)))
