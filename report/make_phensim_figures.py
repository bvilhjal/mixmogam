#!/usr/bin/env python
"""Render the matched phensim and HAPNEST-model evidence for mixmogam's methods.

Never reruns a scan. The archives are reruns with 2.0.0.dev6, whose HRATT
cross-fits its LOCO scores: mixmogam methods ran again on the original inputs.
Every reused file is checked against the hash recorded at rerun time.
Archives before the method's rename store HRATT as "kvik"; ``read_rows`` maps
that key, or drops it where a rerun added "hratt". The archives also hold
outputs of an external program; only mixmogam's methods are rendered, and
nothing is written back into an archive.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np

from make_figures import EXACT, HRATT, INF, WIDTH, fk, panel, save

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "benchmarks/results/20261006-phensim-kvik-dev6"
HAPNEST = "benchmarks/results/20261006-hapnest-kvik-dev6-n{n}"
OUT = ROOT / "report"
METHODS = ["exact", "bolt-inf", "hratt"]
NAMES = ["Exact LOCO", "BOLT-style inf (mixmogam)", "HRATT"]
MARKS = [EXACT, INF, HRATT]
CELLS = ["unstructured", "structured", "confounded", "confounded-pc"]
LABELS = ["Unstructured", "Structured", "Structured +\nenvironment", "Same trait\n+ 2 PCs"]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_rows(path):
    """CSV rows, with HRATT's earlier archive key ("kvik") mapped to "hratt".

    A rerun of "hratt" on a pre-rename archive also holds the original run's
    "kvik" outputs, linked unchanged; those rows are dropped.
    """
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    if any(r.get("method") == "hratt" for r in rows):
        return [r for r in rows if r.get("method") != "kvik"]
    for r in rows:
        if r.get("method") == "kvik":
            r["method"] = "hratt"
    return rows


def archive_path(path):
    """An archive path relative to the repository, wherever it was recorded."""
    parts = Path(path).parts
    if "benchmarks" in parts:
        return str(Path(*parts[parts.index("benchmarks"):]))
    return str(path)


def verify_rerun(run):
    """Reused inputs still match their rerun-time hashes."""
    record = json.loads((run / "rerun.json").read_text())
    changed = [p for p, digest in record["reused_sha256"].items() if sha256(run / p) != digest]
    if changed:
        raise ValueError(f"{run.name}: reused files changed: {changed[:3]}")
    return {"archive": str(run.relative_to(ROOT)),
            "rerun_from": archive_path(record["rerun_from"]),
            "rerun_methods": record["rerun_methods"], "reused_files_verified": len(record["reused_sha256"])}


def main():
    fk.style()
    rerun = verify_rerun(RUN)
    rows = [r for r in read_rows(RUN / "aggregate.csv") if r["stratum"] == "all"]
    index = {(r["cell"], r["trait"], float(r["rho"]), r["method"]): r for r in rows
             if r["method"] in METHODS}
    if len(index) != 48 or any(int(r["n_replicates"]) != 6 for r in rows):
        raise ValueError("the planned 48 mixmogam cells with six replicates each are required")
    if json.loads((RUN / "completion.json").read_text())["failed_method_runs"]:
        raise ValueError("failed runs must be discussed before making complete-case figures")
    fig, axes = plt.subplots(3, 2, figsize=(WIDTH, 116 / 25.4), sharex=True, sharey="row")
    fig.subplots_adjust(left=.16, right=.985, bottom=.105, top=.885, wspace=.15, hspace=.34)
    panels = {}
    row_maximum = np.zeros(3)
    for col, rho in enumerate([0, .8]):
        for row_num, (trait, metric, ylabel) in enumerate([
            ("null", "rejection_0.01", "Global genetic null\nRejection at 1% (%)"),
            ("mixed", "rejection_0.01", "Mixed trait: null chromosome\nRejection at 1% (%)"),
            ("mixed", "power_bonferroni", "Causal-marker detection\nat 0.05 / m (%)")]):
            ax = axes[row_num, col]
            letter = "abcdef"[2*row_num+col]
            panel(ax, letter)
            records = panels[letter] = []
            for k, (method, name, (color, marker)) in enumerate(zip(METHODS, NAMES, MARKS)):
                rs = [index[cell, trait, rho, method] for cell in CELLS]
                values = np.array([float(r[metric]) for r in rs])*100
                errors = np.array([float(r[metric+"_mcse"]) for r in rs])*100
                x = np.arange(4)+(k-1)*.14
                row_maximum[row_num] = max(row_maximum[row_num], np.max(values+errors))
                ax.errorbar(x, values, yerr=errors, fmt=marker, ms=3, capsize=1.5,
                            lw=.8, color=color, label=name)
                for position, cell, r, value, error in zip(x, CELLS, rs, values, errors):
                    records.append(dict(cell=cell, plot_x=position, method=method, trait=trait,
                                        latent_rho=rho, metric=metric, estimate_percent=value,
                                        mcse_percentage_points=error, replicates=int(r["n_replicates"])))
            if row_num < 2:
                ax.axhline(1, ls="--", color=".4", lw=.9)
            if col == 0:
                ax.set_ylabel(ylabel)
            if row_num == 0:
                ax.set_title("Independent markers" if rho == 0 else "Within-population LD (ρ = 0.8)",
                             pad=10)
            ax.set_xticks(range(4), LABELS)
            ax.set_xlim(-.48, 3.48)
            ax.grid(axis="y")
    for row_num in range(3):
        axes[row_num, 0].set_ylim(0, row_maximum[row_num]*1.12)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(.5, .995))
    outputs = save(fig, "phensim", (
        "Fig. S1 | Matched phensim simulations at 800 samples and 6,000 markers. "
        "a, b, Global genetic null. c, d, Null chromosome in the mixed trait. "
        "e, f, Detection across ten causal markers at 0.05 / m. Left, independent "
        "markers. Right, within-population linkage disequilibrium (latent ρ = 0.8). "
        "Points and error bars show the mean and one Monte Carlo standard error across "
        "six independent panels per cell. Dashed lines mark nominal 1% rejection. "
        "Omitted environmental effects induce associations under the genetic null. "
        "Detection rates in inflated cells include the effect of this inflation. "
        "Each row shares its vertical scale. Runs used mixmogam 2.0.0.dev6."
    ), dict(sorted(panels.items())), f"{RUN.name}/aggregate.csv. Nominal rejection is 1%.", png=True)
    lines = []
    for cell, label in zip(CELLS, LABELS):
        lines.append(r"\multicolumn{5}{@{}l}{\emph{"+label.replace("\n", " ")+r"}} \\")
        for method, name in zip(METHODS, NAMES):
            null = index[cell, "null", .8, method]
            mixed = index[cell, "mixed", .8, method]
            def pm(record, metric):
                return f"${100*float(record[metric]):.2f}\\pm{100*float(record[metric+'_mcse']):.2f}$"
            lines.append(f"{name} & {float(null['lambda_gc']):.3f} & "
                         + pm(null, "rejection_0.01") + " & " + pm(mixed, "rejection_0.01")
                         + " & " + pm(mixed, "power_bonferroni") + r" \\")
        lines.append(r"\addlinespace")
    table = OUT / "tables/phensim.tex"
    table.write_text("\n".join(lines)+"\n")
    # Pool method resource descriptions across the same 96 case/replicate inputs.
    raw = [r for r in read_rows(RUN / "replicates.csv") if r["stratum"] == "all"]
    resource = []
    for method, name in zip(METHODS, NAMES):
        rs = [r for r in raw if r["method"] == method]
        elapsed = np.array([float(r["wall_seconds"]) for r in rs])
        rss = np.array([float(r["peak_rss_bytes"])/(1024**2) for r in rs])
        resource.append(f"{name} & {len(rs)} & {np.median(elapsed):.2f} & "
                        f"{elapsed.min():.2f}--{elapsed.max():.2f} & "
                        f"{np.median(rss):.1f} & {rss.max():.1f}"+r" \\")
    resources = OUT / "tables/phensim_resources.tex"
    resources.write_text("\n".join(resource)+"\n")
    paths = [RUN/"aggregate.csv", RUN/"replicates.csv", RUN/"environment.json",
             RUN/"plan.md", Path(__file__), OUT/"make_figures.py", *outputs, table, resources]
    manifest = {"archive": str(RUN.relative_to(ROOT)), "rerun": rerun,
                "matplotlib_version": matplotlib.__version__,
                "error_bars": "one Monte Carlo standard error across six independent panels",
                "sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}}
    (OUT / "phensim_figure_manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")


def scaling():
    """Observed workload curves; n and m increase together."""
    archives = [RUN, RUN.with_name(RUN.name+"-n2000"), RUN.with_name(RUN.name+"-n4000")]
    reruns = [verify_rerun(archive) for archive in archives]
    raw = []
    for archive in archives:
        if json.loads((archive/"completion.json").read_text())["failed_method_runs"]:
            raise ValueError(f"failed performance runs in {archive}")
        raw.extend(r for r in read_rows(archive/"replicates.csv") if r["stratum"] == "all"
                   and r["trait"] == "mixed" and float(r["rho"]) == .8
                   and r["cell"] in ["unstructured", "confounded-pc"])
    ns = [800, 2000, 4000]
    sizes = ["800 / 6,000", "2,000 / 12,000", "4,000 / 24,000"]
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 81 / 25.4), sharex=True, sharey="row")
    fig.subplots_adjust(left=.14, right=.98, bottom=.22, top=.83, wspace=.15, hspace=.33)
    for ax, ticks in zip(axes[:, 0], ([2, 5, 10, 20, 30], [250, 500, 1000])):
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
        ax.yaxis.set_minor_locator(NullLocator())
    panels = {letter: [] for letter in "abcd"}
    records, table = [], []
    for col, cell in enumerate(["unstructured", "confounded-pc"]):
        title = "Unstructured" if col == 0 else "Structure + environment + 2 PCs"
        table.append(r"\multicolumn{5}{@{}l}{\emph{"+title+r"}} \\")
        for method, name, (color, marker), style in zip(METHODS, NAMES, MARKS, ["-", "--", "-."]):
            groups = [[r for r in raw if int(r["n"]) == n and r["cell"] == cell
                       and r["method"] == method] for n in ns]
            if [len(rs) for rs in groups] != [6, 2, 2]:
                raise ValueError("incomplete timing cells")
            for row_num, metric in enumerate(["wall_seconds", "peak_rss_bytes"]):
                values = [np.array([float(r[metric]) for r in rs]) for rs in groups]
                if row_num:
                    values = [a/(1024**2) for a in values]
                med = np.array([np.median(a) for a in values])
                minimum = np.array([a.min() for a in values])
                maximum = np.array([a.max() for a in values])
                axes[row_num, col].errorbar(range(3), med, yerr=[med-minimum, maximum-med],
                                           marker=marker, linestyle=style, ms=3, capsize=1.5,
                                           lw=.8, color=color, label=name)
                letter = "abcd"[2*row_num+col]
                for x, (n, rs, group, center, low, high) in enumerate(zip(ns, groups, values, med, minimum, maximum)):
                    for r, value in zip(rs, group):
                        panels[letter].append(dict(cell=cell, method=method, n=n, m=int(r["m"]),
                                                   replicate=int(r["rep"]),
                                                   plot_x=x, metric=metric if row_num == 0 else "peak_rss_mib",
                                                   value=value, median=center, minimum=low, maximum=high))
            times = [np.median([float(r["wall_seconds"]) for r in rs]) for rs in groups]
            peak = max(float(r["peak_rss_bytes"]) for r in groups[-1])/(1024**2)
            table.append(name+" & "+" & ".join(f"{v:.2f}" for v in times)+f" & {peak:.0f}"+r" \\")
            for n, rs in zip(ns, groups):
                time_values = [float(r["wall_seconds"]) for r in rs]
                memory_values = [float(r["peak_rss_bytes"])/(1024**2) for r in rs]
                records.append(dict(cell=cell, method=method, n=n, m=int(rs[0]["m"]),
                                    replicates=len(rs), median_seconds=np.median(time_values),
                                    min_seconds=min(time_values), max_seconds=max(time_values),
                                    median_rss_mib=np.median(memory_values), max_rss_mib=max(memory_values)))
        table.append(r"\addlinespace")
        axes[0, col].set_title(title, pad=10)
        for row_num in range(2):
            ax = axes[row_num, col]
            panel(ax, "abcd"[2*row_num+col])
            ax.set_xlim(-.22, 2.22)
            ax.set_xticks(range(3), sizes)
            ax.grid(axis="y")
    for row_num, letters in enumerate(("ab", "cd")):
        values = [r["value"] for letter in letters for r in panels[letter]]
        axes[row_num, 0].set_ylim(.86*min(values), 1.16*max(values))
    fig.supxlabel("Samples / markers", y=.085, fontsize=7)
    axes[0, 0].set_ylabel("Wall time (s)")
    axes[1, 0].set_ylabel("Peak RSS (MiB)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="upper center", bbox_to_anchor=(.5, .995))
    outputs = save(fig, "phensim_scaling", (
        "Fig. S4 | End-to-end resources as sample and marker counts increase together. "
        "a, b, Wall time in seconds. c, d, Process peak resident memory in MiB. "
        "Left, unstructured trait. Right, structure and environment with adjustment "
        "for two principal components. Points are medians and error bars span the observed "
        "range of six replicates at 800 samples and two at 2,000 or 4,000. "
        "Both cost axes are logarithmic. Runs used mixmogam 2.0.0.dev6."
    ), panels, f"{', '.join(a.name for a in archives)}/replicates.csv.", png=True)
    (OUT/"tables/phensim_scaling.tex").write_text("\n".join(table)+"\n")
    with open(OUT/"phensim_scaling_summary.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(records[0]))
        writer.writeheader(); writer.writerows(records)
    paths = [a/"replicates.csv" for a in archives]+[*outputs, OUT/"tables/phensim_scaling.tex",
             OUT/"phensim_scaling_summary.csv", OUT/"make_figures.py", Path(__file__)]
    (OUT/"phensim_scaling_manifest.json").write_text(json.dumps({
        "intervals": "observed minimum to maximum across replicates", "reruns": reruns,
        "matplotlib_version": matplotlib.__version__,
        "sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    }, indent=2)+"\n")


def hapnest():
    """Measured simulator and association extension; keep their scopes separate."""
    sim = ROOT/"benchmarks/results/20261003-hapnest-simulator"
    with open(sim/"resources.csv") as fh:
        raw = list(csv.DictReader(fh))
    groups = {}
    for r in raw:
        groups.setdefault((int(r["n"]),r["backend"],r["mode"]), []).append(r)
    lines = []
    for (n, backend, mode), rows in sorted(groups.items()):
        times = [float(r["wall_seconds"]) for r in rows]
        peak = [float(r["process_peak_rss_bytes"])/2**20 for r in rows]
        lines.append(f"{n:,} & {backend} / {mode} & {np.median(times):.2f} & "
                     f"{min(times):.2f}--{max(times):.2f} & {max(peak):.1f}"+r" \\")
    (OUT/"tables/hapnest_simulator.tex").write_text("\n".join(lines)+"\n")
    lines, paths, reruns = [], [sim/"resources.csv", sim/"environment.json",
                                sim/"preparation_resources.csv", sim/"preparation_validation.json"], []
    for n in (10000, 50000):
        run = ROOT/HAPNEST.format(n=n)
        reruns.append(verify_rerun(run))
        if json.loads((run/"completion.json").read_text())["failed_method_runs"]:
            raise ValueError("report failed large-sample methods explicitly")
        rows = [r for r in read_rows(run/"replicates.csv") if r["stratum"] == "all"]
        for cell, label in [("unstructured", "Unstructured"), ("confounded-pc", "Structure + PCs")]:
            for method in ["hratt"]:
                r, = [r for r in rows if r["cell"] == cell and r["method"] == method]
                lines.append(f"{n:,} & {label} & {float(r['wall_seconds']):.2f} & "
                    f"{float(r['peak_rss_bytes'])/2**20:.0f} & {float(r['lambda_gc']):.3f} & "
                    f"{100*float(r['rejection_0.01']):.2f}"+r" \\")
        paths += [run/"replicates.csv",run/"environment.json",run/"plan.md"]
    (OUT/"tables/hapnest_association.tex").write_text("\n".join(lines)+"\n")
    paths += [OUT/"tables/hapnest_association.tex",OUT/"tables/hapnest_simulator.tex",Path(__file__)]
    (OUT/"hapnest_manifest.json").write_text(json.dumps({
        "simulator_replicates": 3, "association_replicates": 1, "reruns": reruns,
        "sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    }, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true",
                        help="build Figures S1 and S4 without the local HAPNEST table inputs")
    args = parser.parse_args()
    main()
    scaling()
    if not args.figures_only:
        hapnest()
