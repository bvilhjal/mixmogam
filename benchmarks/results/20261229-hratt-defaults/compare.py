"""The tables of this archive: HRATT with its present defaults, ten folds and HE, beside the runs it replaces.

    python compare.py --suite SUITE --reml TEN --he HE --now NOW [--only programs|cases]
    python compare.py --slopes HE.csv REML.csv

The per-panel files of benchmarks/programs.py are too large for Git. SUITE has those behind 20261228-benchmark-suite (main/),
TEN those behind 20261229-ten-folds, with REML, and HE the new ones (main/ and gls/), with HE in every run. NOW/arms has HRATT
with in-sample scores and with five folds, NOW/extension the 25 further panels of unrelated people that the protocol added, and
NOW/followups the output of benchmarks/hratt_followups.py.

"HRATT" is the default, which takes the runs of HE or TEN as estimator.csv says. Names that end in ", REML" and ", HE" are one
estimator throughout, and ", HE" is left out where it is the default. Names that end in ", protocol" are the suite's runs, with
the defaults of its protocol, five folds and REML. followups/paired.csv compares the cases with those of the suite. The second
form names the slopes in the same way: HE.csv is the output of benchmarks/program_slopes.py for HE and NOW/arms, REML.csv for TEN.
"""
import argparse
from collections import defaultdict
import csv
import gzip
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import program_summary as summary  # noqa: E402

REFERENCES = ("LDAK-KVIK", "BOLT-LMM", "BOLT-LMM inf", "REGENIE", "REGENIE Firth", "Linear regression", "BOLT-style inf")
ARMS = ("HRATT, in-sample", "HRATT, 5 folds")
FIELDS = ("fst", "architecture", "trait", "prevalence", "scenario", "covariates")
FLAGS = ("cv_converged", "loco_converged", "null_converged", "lambda_converged")


def programs(suite, reml, he, now):
    new, truth, rows = summary.load([he / "main", he / "gls", now / "arms"], 0, 25)
    old, _, earlier = summary.load([reml / "main", reml / "gls"], 0, 25)
    others, _, _ = summary.load([suite / "main"], 0, 25)
    takes = {(r["design"], r["trait"], r["covariates"], r["program"], int(r["panel"])): r["estimator"]
             for r in csv.DictReader(open(HERE / "estimator.csv"))}
    data, same = {}, 0
    for key, tests in new.items():
        for name, before in (("HRATT", old[key].get("HRATT-HE", {})), ("HRATT, 5 folds", others[key].get("HRATT-HE", {}))):
            for panel, values in before.items():  # the suite and its repeat had these arms
                np.testing.assert_array_equal(values, tests[name][panel])
                same += 1
        data[key] = {name: panels for name, panels in others[key].items() if name in REFERENCES}
        data[key] |= {f"{name}, protocol": others[key][name] for name in tests if name in others[key]}
        for name, panels in tests.items():
            if name in ARMS:  # components and pairs given
                data[key][name] = panels
                continue
            source = {k: takes[(*key, name, k)] for k in panels}
            data[key][name] = {k: (panels if source[k] == "he" else old[key][name])[k] for k in panels}
            data[key][f"{name}, REML"] = old[key][name]
            if "reml" in source.values():
                data[key][f"{name}, HE"] = panels
    print(same, "analyses identical to the earlier runs with heritability_method='he'")
    cells, contrasts, rare = summary.summarize(data, truth)
    loading = summary.by_loading(data, truth)
    ours = lambda r: r["program"].startswith("HRATT")
    other = (", REML", ", HE", ", protocol")
    default = lambda r: ours(r) and not r["program"].endswith(other)
    (HERE / "programs").mkdir(exist_ok=True)
    pairs = [r for r in contrasts if (default(r) and (r["reference"] in (
        *REFERENCES, r["program"] + ", REML", r["program"] + ", protocol", "HRATT, in-sample") or (
        r["reference"] == "HRATT" and r["program"] in ("HRATT, GLS", "HRATT, no pairs", "HRATT, 5 folds")))) or (
        r["program"].endswith(", HE") and r["reference"] == r["program"].removesuffix("HE") + "REML")]
    judged = [r for r in summary.criteria(cells, contrasts, rare, loading) if not any(e in r["cell"] for e in other)
              and (r["claim"] in ("C1", "C2", "C4", "C7") or "HRATT" in r["cell"])]
    runs = []  # of the default
    for estimator, some in (("he", rows), ("reml", earlier)):
        for r in some:
            if takes.get((r["design"], r["traits"], r["covariates"], r["run"], r["panel"]), "he") == estimator and (
                    estimator == "he" or r["run"] != "HRATT-HE"):
                runs.append({k: v for k, v in r.items() if k != "seconds"} | {"estimator": estimator})
    for name, table in (("cells", list(filter(ours, cells))), ("contrasts", pairs), ("rare", list(filter(ours, rare))),
                        ("loading", list(filter(ours, loading))), ("criteria", judged), ("runs", runs)):
        summary.write(HERE / "programs" / f"{name}.csv", table)
    extension(suite, now, {k: v for k, v in data.items() if k[0] == "unrelated"}, truth)


def extension(suite, now, first, truth):
    """Fifty panels of unrelated people, the planned 25 in first and the 25 that the protocol added."""
    (more, known, _), (ours, _, _) = (summary.load([run], 25, 50) for run in (suite / "main", now / "extension"))
    truth, data = {k: t for k, t in (truth | known).items() if k[0] == "unrelated"}, {}
    for key, tests in ours.items():
        further = {n: v for n, v in more[key].items() if n in REFERENCES} | {
            "HRATT": tests["HRATT"], "HRATT, protocol": more[key]["HRATT"]}
        data[key] = {name: first[key][name] | panels for name, panels in further.items()}
    cells, contrasts, _ = summary.summarize(data, truth)
    summary.write(HERE / "programs/extended_cells.csv", [r for r in cells if r["program"].startswith("HRATT")])
    summary.write(HERE / "programs/extended_contrasts.csv", [r for r in contrasts if r["program"] == "HRATT"])


def slopes(he, reml):
    missing = "HRATT, no pairs"  # takes REML by default
    rows = [r | {"program": r["program"] + (", HE" if r["program"] == missing else "")} for r in csv.DictReader(open(he))]
    rows += [r | {"program": r["program"] + ("" if r["program"] == missing else ", REML")} for r in csv.DictReader(open(reml))
             if r["program"] != "HRATT-HE"]
    summary.write(HERE / "programs/slopes.csv", rows)


def converged(entry):
    return all(np.all(entry["extra"].get(k, True)) for k in FLAGS)


def side(entries, target):
    """Rejection relative to nominal, lambda_GC and the relative bias at the QTL over converged fits."""
    out = {}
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


def cases(run):
    """The case study as the suite has it, and each HRATT test paired with the suite's on the same case."""
    out = HERE / "followups"
    out.mkdir(exist_ok=True)
    for name in ("aggregate.csv", "criteria.json", "completion.json", "statuses.csv"):
        shutil.copyfile(run / name, out / name)
    now = {f"{p.parent.parent.name}/{p.parent.name}": json.loads(p.read_text()) for p in sorted(run.glob("*/*/summary.json"))}
    old = json.loads(gzip.decompress((HERE.parent / "20261228-benchmark-suite/followups/cases.json.gz").read_bytes()))
    assert now.keys() == old.keys()
    for name, case in now.items():
        case["config"] = {k: case["config"][k] for k in old[name]["config"]}
    with open(out / "cases.json.gz", "wb") as f:
        f.write(gzip.compress(json.dumps(now, separators=(",", ":")).encode(), mtime=0))
    groups, same = defaultdict(list), 0
    for name, case in now.items():
        if case["config"] != old[name]["config"]:
            raise ValueError(f"{name} is another case")
        for method, entry in case["methods"].items():
            before = old[name]["methods"].get(method)
            if method.startswith("hratt"):
                groups[(*(case["config"][k] for k in FIELDS), method)].append((before, entry))
            elif before["variants"] == entry["variants"]:
                same += 1
            else:
                raise ValueError(f"{name}: {method} does not use HRATT's defaults and has changed")
    print(len(now), "cases,", same, "fits of the other methods identical to the suite's")
    rows = []
    for key, pairs in sorted(groups.items(), key=lambda kv: tuple(map(str, kv[0]))):
        use = [(a, b) for a, b in pairs if a and converged(a) and converged(b)]
        if len(use) < 2:
            continue
        target = "population_log_or" if key[2] == "binary" else "within_slopes" if key[0] else "population_slopes"
        a, b = (side([p[i] for p in use], target) for i in (0, 1))
        row = dict(zip((*FIELDS, "method"), key), cases=len(pairs), used=len(use),
                   not_converged_protocol=sum(not a or not converged(a) for a, _ in pairs),
                   not_converged_present=sum(not converged(b) for _, b in pairs))
        row |= {f"{k}_{label}": v for k in b for label, v in (("protocol", a[k]), ("present", b[k]))}
        if "bias" in b:
            ratio = [np.mean(y["qtl"]["chi2"])/np.mean(x["qtl"]["chi2"]) for x, y in use]
            row["qtl_chi2_ratio"], row["qtl_chi2_ratio_se"] = np.mean(ratio), np.std(ratio, ddof=1)/np.sqrt(len(ratio))
        rows.append(row)
    summary.write(out / "paired.csv", rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("suite", "reml", "he", "now"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--only", choices=("programs", "cases"))
    ap.add_argument("--slopes", type=Path, nargs=2, metavar=("HE.csv", "REML.csv"))
    args = ap.parse_args()
    if args.slopes:
        slopes(*args.slopes)
        sys.exit()
    if args.only != "cases":
        programs(args.suite, args.reml, args.he, args.now)
    if args.only != "programs":
        cases(args.now / "followups")
