"""The tables of this archive: HRATT with ten folds beside the five-fold runs of 20261228-benchmark-suite.

    python compare.py --five SUITE --ten TEN

SUITE and TEN hold the per-panel files of benchmarks/programs.py, which are too large for Git: main/ and explore/ of
the suite, and main/ and gls/ of the repeats. TEN/followups is the output of benchmarks/hratt_followups.py. Its cases
are compared with followups/cases.json.gz of the suite. Names that end in ", five" are the suite's runs.
"""
import argparse
from collections import defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import program_summary as summary  # noqa: E402

REFERENCES = ("LDAK-KVIK", "BOLT-LMM", "BOLT-LMM inf", "REGENIE", "REGENIE Firth", "Linear regression", "BOLT-style inf")
FIELDS = ("fst", "architecture", "trait", "prevalence", "scenario", "covariates")
FLAGS = ("cv_converged", "loco_converged", "null_converged", "lambda_converged")


def programs(five, ten):
    data, truth, rows = summary.load([ten / "main", ten / "gls"], 0, 25)
    old, _, _ = summary.load([five / "main", five / "explore"], 0, 25)
    for key in data:  # HRATT ranks the raw trait itself, so it has no runs on the ranked ones
        for name, panels in old[key].items():
            if name.startswith("HRATT") and name not in ("HRATT, 10 folds", "HRATT, in-sample"):
                data[key][f"{name}, five"] = panels
            elif name in REFERENCES:
                data[key][name] = panels
    for key, tests in data.items():  # the ten-fold arms of the suite are the same fits
        arm = old[key].get("HRATT, 10 folds")
        for panel, values in (arm or {}).items():
            np.testing.assert_array_equal(values, tests["HRATT"][panel])
    cells, contrasts, rare = summary.summarize(data, truth)
    loading = summary.by_loading(data, truth)
    ours = lambda r: r["program"].startswith("HRATT")
    today = lambda r: ours(r) and not r["program"].endswith(", five")
    out = HERE / "programs"
    out.mkdir(exist_ok=True)
    pairs = [r for r in contrasts if today(r) and (r["reference"] in (*REFERENCES, r["program"] + ", five") or (
        r["reference"] == "HRATT" and r["program"] in ("HRATT, GLS", "HRATT, no pairs")))]
    judged = [r for r in summary.criteria(cells, contrasts, rare, loading) if "five" not in r["cell"]
              and (r["claim"] in ("C1", "C2", "C4", "C7") or "HRATT" in r["cell"])]
    for name, table in (("cells", list(filter(ours, cells))), ("contrasts", pairs), ("rare", list(filter(ours, rare))),
                        ("loading", list(filter(ours, loading))), ("criteria", judged),
                        ("runs", [{k: v for k, v in r.items() if k != "seconds"} for r in rows])):
        summary.write(out / f"{name}.csv", table)


def converged(entry):
    return all(np.all(entry["extra"].get(k, True)) for k in FLAGS)


def side(entries, target):
    """Rejection relative to nominal, lambda_GC and the relative bias at the QTL over converged fits."""
    out = {"used": len(entries)}
    for stratum, name in (("maf>=0.05", "common"), ("maf<0.05", "low")):
        counts = [e["variants"]["p"][stratum] for e in entries]
        tests = sum(c["n"] for c in counts)
        for alpha in (1e-3, 1e-4):
            out[f"rate_{alpha:g}_{name}"] = sum(c[f"two_{alpha:g}"] for c in counts)/tests/alpha if tests else np.nan
    out["lambda_gc"] = np.mean([e["variants"]["p"]["maf>=0.05"]["median_chi2"] for e in entries])/stats.chi2.ppf(.5, 1)
    if "qtl" in entries[0]:
        bias = [np.dot(e["qtl"]["beta"], e["qtl"][target])/np.dot(e["qtl"][target], e["qtl"][target]) - 1 for e in entries]
        out["bias"], out["bias_se"] = np.mean(bias), np.std(bias, ddof=1)/np.sqrt(len(bias))
    return out


def followups(ten):
    five = json.loads(gzip.decompress((HERE.parent / "20261228-benchmark-suite/followups/cases.json.gz").read_bytes()))
    cells, states = defaultdict(list), []
    for path in sorted((ten / "followups").glob("*/*/summary.json")):
        name = f"{path.parent.parent.name}/{path.parent.name}"
        new, old = json.loads(path.read_text()), five[name]
        if any(new["config"][k] != v for k, v in old["config"].items()):
            raise ValueError(f"{name} is another case")
        for method, entry in new["methods"].items():
            if method.startswith("hratt") and "insample" not in method:
                cells[(*(new["config"][k] for k in FIELDS), method)].append((old["methods"].get(method), entry))
        states += [dict(case=name, method=m, status="failed", error=e) for m, e in new["failed_methods"].items()]
        states += [dict(case=name, method=m, status="ok" if converged(e) else "not_converged", error="")
                   for m, e in new["methods"].items()]
    rows = []
    for key, pairs in sorted(cells.items(), key=lambda kv: tuple(map(str, kv[0]))):
        use = [(a, b) for a, b in pairs if a and converged(a) and converged(b)]
        target = "population_log_or" if key[2] == "binary" else "within_slopes" if key[0] else "population_slopes"
        a, b = (side([p[i] for p in use], target) for i in (0, 1))
        row = dict(zip((*FIELDS, "method"), key), cases=len(pairs), used=b.pop("used"))
        a.pop("used")
        row |= {f"{k}_{label}": v for k in b for label, v in (("five", a[k]), ("ten", b[k]))}
        if "bias" in b:
            ratio = [np.mean(y["qtl"]["chi2"])/np.mean(x["qtl"]["chi2"]) for x, y in use]
            row["qtl_chi2_ratio"], row["qtl_chi2_ratio_se"] = np.mean(ratio), np.std(ratio, ddof=1)/np.sqrt(len(ratio))
        rows.append(row)
    out = HERE / "followups"
    out.mkdir(exist_ok=True)
    summary.write(out / "paired.csv", rows)
    with open(out / "statuses.csv", "w", newline="") as f:
        table = csv.DictWriter(f, ("case", "method", "status", "error"), lineterminator="\n")
        table.writeheader()
        table.writerows(states)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--five", type=Path, required=True)
    ap.add_argument("--ten", type=Path, required=True)
    ap.add_argument("--only", choices=("programs", "followups"))
    args = ap.parse_args()
    if args.only != "followups":
        programs(args.five, args.ten)
    if args.only != "programs":
        followups(args.ten)
