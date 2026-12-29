"""Estimates for programs_plan.md from the panels written by programs.py.

    python benchmarks/program_summary.py RUN [RUN ...] OUT [--panels 0 25]

Several runs of the same panels, such as the planned and the unplanned arms, are read together.

Writes cells.csv (calibration, signal, detection and effects per program),
contrasts.csv (pairs of programs on the same panels), rare.csv (tail counts by
minor allele count), loading.csv (null variants by their loading on ancestry),
runs.csv (every run with its status) and criteria.csv.
Uncertainty is between panels, except the Poisson intervals of tail counts.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import special, stats

DESIGNS = ("unrelated", "siblings", "admixed", "groups", "neutral")
SIX = [(d, t) for d in DESIGNS[:3] for t in ("polygenic", "sparse")]
MAX_COUNT = 40


def chi2_from_log10p(v):
    """The 1-df chi-square of -log10 p, also where p underflows."""
    return special.ndtri_exp(-np.asarray(v, float)*np.log(10) - np.log(2))**2


def load(runs, first, last):
    """{(design, trait, covariates): {program: {panel: (chi2, effect)}}}, the truth per panel, and run rows."""
    data, truth, rows = {}, {}, []
    for path in (f for run in runs for d in DESIGNS for f in sorted(Path(run).glob(f"{d}-[0-9][0-9][0-9].json"))):
        design, index = path.stem.rsplit("-", 1)
        if not first <= int(index) < last:
            continue
        panel = (design, int(index))
        info = json.loads(path.read_text())
        rows += info["rows"]
        with np.load(path.with_suffix(".npz")) as f:
            known = {k: f[k] for k in f.files if k.count("|") < 2}
            if panel in truth and not all(np.array_equal(v, known[k]) for k, v in truth[panel].items() if k in known):
                raise ValueError(f"the runs differ in panel {panel}")
            truth[panel] = truth.get(panel, {}) | known
            truth[panel]["n"] = info["samples"]
            for key in f.files:
                if key.count("|") == 2:
                    trait, program, covar = key.split("|")
                    value, effect = f[key]
                    data.setdefault((design, trait, covar), {}).setdefault(program, {})[int(index)] = (
                        chi2_from_log10p(value), effect)
    for (design, index), t in truth.items():  # the neutral panels have the genotypes of the admixed ones
        if design == "admixed" and "loading" not in t and ("neutral", index) in truth:
            t["loading"] = truth["neutral", index]["loading"]
    return data, truth, rows


def interval(values):
    """Mean and 95% Student interval over panels."""
    v = np.asarray(values, float)
    half = stats.t.ppf(.975, len(v) - 1)*v.std(ddof=1)/np.sqrt(len(v)) if len(v) > 1 else np.nan
    return v.mean(), v.mean() - half, v.mean() + half


def jackknife(f, k):
    """Estimate and 95% interval of f(kept panels) on the log scale, leaving out one of k panels."""
    everything = np.arange(k)
    estimate = np.log(f(everything))
    if k < 3:
        return np.exp(estimate), np.nan, np.nan
    left = np.array([np.log(f(np.delete(everything, i))) for i in range(k)])
    half = stats.t.ppf(.975, k - 1)*np.sqrt((k - 1)/k*np.sum((left - left.mean())**2))
    return tuple(np.exp([estimate, estimate - half, estimate + half]))


def sites(t, trait):
    base = trait.removesuffix("-ranked")
    causal = t[f"causal|{base}"]
    return t["null"] & (t["maf"] >= .05), causal, t[f"slope|{base}"]


def per_panel(program, truth, design, trait):
    """Means over the null and effect sites of every panel a program finished."""
    out = {}
    for index, (chi2, effect) in sorted(program.items()):
        t = truth[design, index]
        null, causal, slope = sites(t, trait)
        x, e, b = chi2[null], chi2[causal], effect[causal]
        weight = 2*t["maf"][causal]*(1 - t["maf"][causal])
        ok = np.isfinite(b)
        out[index] = dict(null=np.nanmean(x), effect=np.nanmean(e), median=np.nanmedian(x),
                          r1=np.nanmean(x > stats.chi2.isf(.01, 1)), r01=np.nanmean(x > stats.chi2.isf(.001, 1)),
                          hits=np.nanmean(e > stats.chi2.isf(5e-8, 1)), untested=int(np.isnan(x).sum() + np.isnan(e).sum()),
                          slope=np.sum((weight*slope*b)[ok])/np.sum((weight*slope*slope)[ok]),
                          null_values=x[np.isfinite(x)], effect_values=e)
    return out


def signal(rows, keep):
    """Calibrated signal: effect-site over null-site mean chi-square, minus one."""
    return np.mean([rows[k]["effect"] for k in keep])/np.mean([rows[k]["null"] for k in keep]) - 1


def matched_detection(rows):
    """Share of effect sites above each program's own 0.1% null cutoff, trained on the other panels."""
    out = []
    for k in rows:
        cutoff = np.quantile(np.concatenate([rows[j]["null_values"] for j in rows if j != k]), .999)
        out.append(np.mean(rows[k]["effect_values"] > cutoff))
    return out


def summarize(data, truth):
    cells, contrasts, rare = [], [], []
    for (design, trait, covar), programs in sorted(data.items()):
        table = {p: per_panel(v, truth, design, trait) for p, v in sorted(programs.items())}
        planned = sum(d == design for d, _ in truth)
        key = dict(design=design, trait=trait, covariates=covar)
        for p, rows in table.items():
            row = dict(key, program=p, panels=len(rows), planned=planned, untested=sum(r["untested"] for r in rows.values()))
            for name, field, scale in (("null_chi2", "null", 1), ("rejection_1", "r1", 100), ("rejection_01", "r01", 100),
                                       ("effect_chi2", "effect", 1), ("detection", "hits", 100), ("slope", "slope", 1)):
                row[name], row[f"{name}_lo"], row[f"{name}_hi"] = (
                    scale*v for v in interval([r[field] for r in rows.values()]))
            row["lambda_gc"] = np.mean([r["median"] for r in rows.values()])/stats.chi2.ppf(.5, 1)
            if len(rows) > 1:
                row["detection_matched"], row["detection_matched_lo"], row["detection_matched_hi"] = (
                    100*v for v in interval(matched_detection(rows)))
            cells.append(row)
        names = list(table)
        for a in names:
            for b in names:
                shared = sorted(set(table[a]) & set(table[b]))
                if a == b or len(shared) < 2:
                    continue
                A, B = table[a], table[b]
                pick = lambda rows, field, keep: np.mean([rows[shared[i]][field] for i in keep])
                row = dict(key, program=a, reference=b, panels=len(shared))
                for name, f in (("signal", lambda i: signal(A, [shared[j] for j in i])/signal(B, [shared[j] for j in i])),
                                ("effect_chi2", lambda i: pick(A, "effect", i)/pick(B, "effect", i)),
                                ("null_chi2", lambda i: pick(A, "null", i)/pick(B, "null", i))):
                    row[f"{name}_ratio"], row[f"{name}_ratio_lo"], row[f"{name}_ratio_hi"] = jackknife(f, len(shared))
                row["chi2_correlation"] = np.mean([np.corrcoef(np.nan_to_num(np.r_[A[k]["effect_values"]]),
                                                               np.nan_to_num(np.r_[B[k]["effect_values"]]))[0, 1] for k in shared])
                contrasts.append(row)
        for p, values in programs.items():
            for name, use in rare_classes(design).items():
                chi2 = [values[k][0][use(truth[design, k])] for k in sorted(values)]
                x = np.concatenate(chi2)
                x = x[np.isfinite(x)]
                if not len(x):
                    continue
                row = dict(key, program=p, variants=name, panels=len(chi2), tests=len(x))
                row["null_chi2"], row["null_chi2_lo"], row["null_chi2_hi"] = interval([np.nanmean(c) for c in chi2])
                share = interval([100*np.nanmean(c > stats.chi2.isf(.01, 1)) for c in chi2])
                row["rejection_1"], row["rejection_1_lo"], row["rejection_1_hi"] = share
                for alpha in (1e-3, 1e-4, 5e-8):
                    k = int(np.sum(x > stats.chi2.isf(alpha, 1)))
                    row[f"count_{alpha:g}"], row[f"expected_{alpha:g}"] = k, len(x)*alpha
                    row[f"count_{alpha:g}_lo"] = stats.chi2.ppf(.025, 2*k)/2 if k else 0.
                    row[f"count_{alpha:g}_hi"] = stats.chi2.ppf(.975, 2*k + 2)/2
                rare.append(row)
    return cells, contrasts, rare


def rare_classes(design):
    count = lambda t: np.rint(2*t["n"]*t["maf"])
    classes = {"5-40": lambda t: t["null"] & (count(t) >= 5) & (count(t) <= MAX_COUNT),
               "41 to MAF 1%": lambda t: t["null"] & (count(t) > MAX_COUNT) & (t["maf"] < .01),
               "MAF 1-5%": lambda t: t["null"] & (t["maf"] >= .01) & (t["maf"] < .05)}
    if design == "groups":
        rare = lambda t: t["null"] & (count(t) >= 5) & (t["maf"] < .01)
        classes |= {"below 1%, European only": lambda t: rare(t) & (t["private"] == 1),
                    "below 1%, West African only": lambda t: rare(t) & (t["private"] == -1)}
    return classes


def by_loading(data, truth):
    """Common null variants in fifths of their loading on ancestry, and the highest over the lowest fifth."""
    out = []
    for (design, trait, covar), programs in sorted(data.items()):
        if design not in ("admixed", "neutral"):
            continue
        for p, values in sorted(programs.items()):
            chi2, reject = [], []
            for index, (x, _) in sorted(values.items()):
                t = truth[design, index]
                if "loading" not in t:
                    continue
                null = t["null"] & (t["maf"] >= .05) & np.isfinite(x)
                fifth = np.searchsorted(np.quantile(t["loading"][null], (.2, .4, .6, .8)), t["loading"][null])
                chi2.append([x[null][fifth == k].mean() for k in range(5)])
                reject.append([100*np.mean(x[null][fifth == k] > stats.chi2.isf(.01, 1)) for k in range(5)])
            if len(chi2) < 2:
                continue
            chi2, reject = np.array(chi2), np.array(reject)
            ratio = jackknife(lambda i: chi2[i, 4].mean()/chi2[i, 0].mean(), len(chi2))
            for k in range(5):
                row = dict(design=design, trait=trait, covariates=covar, program=p, panels=len(chi2), fifth=k + 1)
                row["null_chi2"], row["null_chi2_lo"], row["null_chi2_hi"] = interval(chi2[:, k])
                row["rejection_1"], row["rejection_1_lo"], row["rejection_1_hi"] = interval(reject[:, k])
                if k == 4:
                    row["ratio"], row["ratio_lo"], row["ratio_hi"] = ratio
                out.append(row)
    return out


def criteria(cells, contrasts, rare, loading):
    """C1 to C8 of the plan. An interval that crosses a bound is undecided, which counts as failed."""
    cell = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in cells}
    pair = {(r["design"], r["trait"], r["covariates"], r["program"], r["reference"]): r for r in contrasts}
    out = []

    def judge(claim, where, r, name, low, high):
        if r is None or r["panels"] < .9*r.get("planned", r["panels"]):
            out.append(dict(claim=claim, cell=where, verdict="not assessed"))
            return
        value, lo, hi = (r[f"{name}{s}"] for s in ("", "_lo", "_hi"))
        verdict = "pass" if lo >= low and hi <= high else "fail" if hi < low or lo > high else "undecided"
        out.append(dict(claim=claim, cell=where, estimate=value, lo=lo, hi=hi, bound=f"{low:g} to {high:g}", verdict=verdict))

    for d, t in SIX:
        where = f"{d}, {t}"
        judge("C1", where, cell.get((d, t, "pcs", "HRATT")), "null_chi2", .95, 1.05)
        judge("C2", where, pair.get((d, t, "pcs", "HRATT", "LDAK-KVIK")), "signal_ratio", .98, np.inf)
        for name in ("effect_chi2", "null_chi2"):
            judge("C3", f"{where}, {name.split('_')[0]} sites", pair.get((d, t, "pcs", "BOLT-style inf", "BOLT-LMM inf")),
                  f"{name}_ratio", .98, 1.02)
        if t == "sparse":
            judge("C4", where, cell.get((d, t, "pcs", "HRATT")), "slope", .98, 1.02)
    mixed = ("LDAK-KVIK", "REGENIE", "BOLT-LMM inf", "BOLT-LMM", "HRATT", "BOLT-style inf")
    a, b = ({p: cell.get(("admixed", "polygenic", c, p)) for p in mixed} for c in ("pcs", "nopcs"))
    if all(a.values()) and all(b.values()):
        spread = np.ptp([r["null_chi2"] for r in a.values()])
        for p in mixed:
            change = abs(b[p]["null_chi2"] - a[p]["null_chi2"])
            out.append(dict(claim="C5", cell=p, estimate=change, bound=f"above {spread:.3f}",
                            verdict="pass" if change > spread else "fail"))
    for r in rare:
        if r["design"] == "groups" and r["variants"] == "5-40" and r["trait"].startswith("heavy"):
            ours = r["program"] in ("HRATT", "BOLT-style inf", "HRATT, both options")
            ranked = r["trait"].endswith("ranked") or r["program"] == "HRATT, both options"
            count, bound = r["count_5e-08"], stats.poisson.ppf(.975, r["expected_5e-08"])
            out.append(dict(claim="C6", cell=f"{r['program']}, {'ranks' if ranked else 'raw'}", estimate=count,
                            bound=f"{'at most' if ranked else 'above'} {bound:g}",
                            verdict="pass" if (count <= bound) == ranked else "fail",
                            note="our own transform" if ours and ranked else ""))
    for d in ("unrelated", "siblings"):
        for t in ("cases10", "cases2"):
            judge("C7", f"{d}, {t}, calibration", cell.get((d, t, "pcs", "HRATT")), "null_chi2", .95, 1.05)
            judge("C7", f"{d}, {t}, signal", pair.get((d, t, "pcs", "HRATT", "REGENIE Firth")), "signal_ratio", .98, np.inf)
    for r in loading:
        if r["design"] == "neutral" and r["fifth"] == 5:
            if r["covariates"] == "pcs":
                judge("C8", f"{r['program']}, PCs", r, "ratio", .9, 1.1)
            elif r["program"] in ("BOLT-LMM inf", "BOLT-style inf"):
                judge("C8", f"{r['program']}, no PCs", r, "ratio", 0, .95)
    return out


def write(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, keys, lineterminator="\n")
        w.writeheader()
        w.writerows({k: f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for k, v in r.items()} for r in rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", type=Path, nargs="+")
    ap.add_argument("out", type=Path)
    ap.add_argument("--panels", type=int, nargs=2, default=(0, 1000), metavar=("FIRST", "LAST"))
    args = ap.parse_args()
    data, truth, runs = load(args.run, *args.panels)
    cells, contrasts, rare = summarize(data, truth)
    loading = by_loading(data, truth)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("cells", cells), ("contrasts", contrasts), ("rare", rare), ("loading", loading), ("runs", runs),
                       ("criteria", criteria(cells, contrasts, rare, loading))):
        write(args.out / f"{name}.csv", rows)
        print(name, len(rows))


if __name__ == "__main__":
    main()
