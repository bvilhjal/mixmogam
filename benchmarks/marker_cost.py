"""Paired cost of marker-specific calibration. See marker_cost_plan.md."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import platform
import sys
import tempfile

if __package__:
    from . import _harness as H
else:
    import _harness as H

if __name__ == "__main__":
    os.environ.update(H.thread_environment(1))

import numpy as np

if __package__:
    from . import retrospective_cost as base
else:
    import retrospective_cost as base


LAYOUTS = {"discrete": "variance_groups", "continuous": "variance_axis"}
ARMS = ("default", "retrospective", "marker", "noise")
PAIRS = (("retrospective", "noise"), ("retrospective", "marker"), ("default", "marker"))
REPEATS = 5


def prepare(path, layout, arm):
    """Load identical data for all arms, including the known sibling pairs."""
    if layout not in LAYOUTS or arm not in ARMS:
        raise ValueError("unknown layout or arm")
    y, gt, X, options = base.prepare(path, "siblings", "retrospective")
    with np.load(path) as panel:
        q = panel["ancestry"]
    if (q.shape != y.shape or q.dtype.kind not in "iuf" or not np.isfinite(q).all()
            or q.min() < 0 or q.max() > 1 or q.min() == q.max()
            or (layout == "discrete") != np.all((q == 0) | (q == 1))):
        raise ValueError(f"invalid {layout} ancestry vector")
    if X is None or not np.any(np.all(X == q[:, None], axis=0)):
        raise ValueError("ancestry must appear in X")
    if arm == "default":
        options = dict(method="bolt-inf")
    elif arm == "marker":
        options.update(denominator="marker", **{LAYOUTS[layout]: q})
    return y, gt, X, options


def compare(out, group):
    for reference, arm in PAIRS:
        left, right = group[reference], group[arm]
        pair = base.pair(out, left, right)
        if pair["pass"]:
            pair["rss_delta_bytes"] = right["peak_rss_bytes"] - left["peak_rss_bytes"]
        yield dict(pair, reference=reference)


def summarize(layout, rows, pairs):
    result = dict(layout=layout, valid=False, passed=sum(p["pass"] for p in pairs))
    expected = {(ref, arm, rep) for ref, arm in PAIRS for rep in range(REPEATS)}
    if (len(rows) != len(ARMS)*REPEATS or len(pairs) != len(expected)
            or {(p["reference"], p["arm"], p["replicate"]) for p in pairs if p["pass"]} != expected):
        return result
    for arm in ARMS:
        valid = [r for r in rows if r["arm"] == arm and r["status"] == "ok"]
        if {r["replicate"] for r in valid} != set(range(REPEATS)):
            return result
        for field in ("prep_s", "first_s", "warm_s", "wall_seconds", "peak_rss_bytes"):
            values = [r[field] for r in valid]
            result[f"{arm}_{field}_median"] = float(np.median(values))
        result[f"{arm}_peak_rss_bytes_max"] = max(r["peak_rss_bytes"] for r in valid)
    noise = [p for p in pairs if p["arm"] == "noise"]
    bound = max(1.05, *(max(p["ratio"], 1/p["ratio"]) for p in noise))
    result["noise_factor"] = bound
    result["noise_max_abs_rss_delta_bytes"] = max(abs(p["rss_delta_bytes"]) for p in noise)
    for ref, arm in PAIRS:
        selected = [p for p in pairs if p["reference"] == ref and p["arm"] == arm]
        ratios = np.array([p["ratio"] for p in selected])
        prefix = f"{arm}_vs_{ref}_"
        for name, value in zip(("q1", "median", "q3"), np.quantile(ratios, [.25, .5, .75])):
            result[prefix + "ratio_" + name] = float(value)
        result[prefix + "rss_delta_bytes_median"] = float(np.median([p["rss_delta_bytes"] for p in selected]))
        if arm == "marker":
            verdict = "not distinguished"
            median = result[prefix + "ratio_median"]
            if median > bound and np.sum(ratios > 1) >= 4:
                verdict = "slower"
            if median < 1/bound and np.sum(ratios < 1) >= 4:
                verdict = "faster"
            result[prefix + "verdict"] = verdict
    return dict(result, valid=True)


def run(args, cache):
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    driver = Path(__file__).resolve()
    root = driver.parent if (driver.parent / "mixmogam").is_dir() else driver.parents[1]
    plan = driver.with_name("marker_cost_plan.md")
    source = H.snapshot(root, out / "src", copy_files=True, extra_files=(driver, base.__file__, H.__file__, plan))
    inputs = {name: getattr(args, name).resolve() for name in LAYOUTS}
    hashes = {name: H.digest(path) for name, path in inputs.items()}
    manifest = H.environment_manifest(dict(command=sys.argv, source=source, inputs=inputs, input_sha256=hashes,
                host=platform.node(), cores=os.cpu_count(), power=H.power_state(), repeats=REPEATS,
                arms=ARMS, comparisons=PAIRS, plan_sha256=source["sha256"][plan.name], max_load=None))
    H.save_json(out / "manifest.json", manifest)
    primers, rows, pairs, summaries = [], [], [], []
    for layout, path in inputs.items():
        def measure(rep, arm):
            row = base.measure(out, cache, layout, rep, arm, path, hashes[layout], max_load=None,
                               driver=driver.name)
            print(layout, rep, arm, row["status"], row.get("warm_s"), flush=True)
            return row

        primers.append(measure("prime", "marker"))
        H.write_csv(out / "primers.csv", primers)
        if primers[-1]["status"] != "ok":
            raise RuntimeError(f"failed to prime {layout}: {primers[-1]['error']}")
        for rep in range(REPEATS):
            group = {}
            offset = rep % len(ARMS)
            for arm in ARMS[offset:] + ARMS[:offset]:
                group[arm] = measure(rep, arm)
                rows.append(group[arm])
                H.write_csv(out / "measurements.csv", rows)
            pairs.extend(compare(out, group))
            H.write_csv(out / "comparisons.csv", pairs)
        summaries.append(summarize(layout, [r for r in rows if r["layout"] == layout],
                                   [p for p in pairs if p["layout"] == layout]))
        H.write_csv(out / "summary.csv", summaries)
    if any(H.digest(out / "src" / name) != digest for name, digest in source["sha256"].items()):
        raise RuntimeError("source changed during measurement")
    valid = all(s["valid"] for s in summaries)
    H.save_json(out / "completion.json", dict(requested=len(LAYOUTS)*REPEATS*len(ARMS),
                ok=sum(r["status"] == "ok" for r in rows), primers=len(primers), valid=valid,
                comparisons=len(pairs), passed=sum(p["pass"] for p in pairs),
                core_hours=sum(r["wall_seconds"] for r in primers + rows)/3600))
    H.save_json(out / "hashes.json", {str(f.relative_to(out)): H.digest(f)
                                       for f in sorted(out.rglob("*")) if f.is_file()})
    return int(not valid)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        base.worker(sys.argv[2], sys.argv[3], Path(sys.argv[4]), Path(__file__).resolve().parent,
                    prepare_fn=prepare)
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        for name in (*LAYOUTS, "out"):
            parser.add_argument("--" + name, type=Path, required=True)
        args = parser.parse_args()
        H.power_state()
        with tempfile.TemporaryDirectory(prefix="mixmogam-marker-") as tmp:
            sys.exit(run(args, Path(tmp)))
