#!/usr/bin/env python
"""Draw the main paper's data figures at their printed size.

All points and uncertainty intervals are calculated from archived results.
The plotted numbers are written to
``figures/source_data/<figure>.csv``. Figures are 135 mm wide with Arial
lettering at 6-7 pt, so a bare ``\\includegraphics`` keeps that size in print.

When the print-check kit ``figkit`` is importable (``FIGKIT`` names its
directory; by default the sibling ``agent-skills`` checkout), each figure and
its legend are checked and a failed check stops the script. ``PROOFS=<dir>``
also writes print-size, greyscale and colour-blind proofs there.
"""
import csv
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import chi2, t  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "benchmarks/results"
FIG = ROOT / "report/figures"
GEOMETRY = RES / "20261003-manuscript-geometry/summary.csv"
MATCHED = RES / "20261006-phensim-kvik-dev6/aggregate.csv"
WEIGHTS = RES / "20261005-hratt-weights-binary/aggregate.csv"
FOLLOWUP = RES / "20261006-hratt-followups"
RERUN = RES / "20261119-dev5-rerun"
RARE = RES / "20261228-rank-normal"

MM = 1 / 25.4
WIDTH = 135.0
INK, MUTED, GREY = "#1f1f1d", "#6b6a66", "#8c8b86"
BLUE, GREEN, PINK, VERMILLION = "#0072B2", "#009E73", "#CC79A7", "#D55E00"
ORANGE, SKY = "#E69F00", "#56B4E9"
# One colour per method in every figure: exact, BOLT-style inf, HRATT.
EXACT, INF, HRATT = (BLUE, "o"), (GREEN, "s"), (PINK, "D")

sys.path.insert(0, os.environ.get("FIGKIT", str(ROOT.parent / "agent-skills/skills/publication-figure")))
try:
    import figkit as fk
except ImportError:
    fk = None

INPUTS = {}


def rows(path):
    data = path.read_bytes()
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
    return list(csv.DictReader(data.decode().splitlines()))


def style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "legend.fontsize": 6,
        "xtick.labelsize": 6, "ytick.labelsize": 6, "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.major.size": 2.5,
        "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.8,
        "lines.markersize": 3, "legend.frameon": False, "mathtext.fontset": "custom",
        "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42, "savefig.bbox": None})


def letter(ax, text, title=""):
    place = dict(xy=(0, 1), xycoords="axes fraction", textcoords="offset points",
                 ha="left", va="baseline", color=INK)
    ax.annotate(text, xytext=(0, 5), fontsize=8, fontweight="bold", gid="panel-label", **place)
    if title:
        ax.annotate(title, xytext=(10, 5), fontsize=7, **place)


def reference(ax, y=1.0):
    ax.axhline(y, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)


def panel_interval(run, group, cell, method, variant, aggregate):
    """Student interval for the pooled rate, allowing dependence within panels."""
    counts, seeds = [], set()
    for rep in range(1, 31):
        path = run / f"{group}_rep{rep:02d}" / cell / "summary.json"
        data = path.read_bytes()
        INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
        panel = json.loads(data)
        seeds.add(panel["config"]["population_seed"])
        row = panel["methods"][method]["variants"][variant]["maf<0.05"]
        counts.append((row["two_0.001"], row["n"]))
    hits, n = np.asarray(counts).T
    rate = hits.sum() / n.sum()
    if (len(seeds) != 30 or n.sum() != int(aggregate["n_null"])
            or not np.isclose(rate, float(aggregate["rate_0.001"]), rtol=1e-12, atol=0)):
        raise ValueError(f"{cell} {method} {variant}: panel counts disagree with archive")
    # Linearize the ratio of sums. A panel contributes its excess count,
    # so markers within that panel need not be independent.
    se = np.std(hits - rate * n, ddof=1) / (np.sqrt(n.size) * n.mean())
    half = t.ppf(.975, n.size - 1) * se
    return rate - half, rate + half


def finish(destination, fig, stem, legend, header, records):
    """Write the PDF and its source data; run the print checks when figkit is present."""
    pdf = destination / f"{stem}.pdf"
    fig.savefig(pdf, metadata={"CreationDate": None})
    source = destination / "source_data" / f"{stem}.csv"
    source.parent.mkdir(exist_ok=True)
    with source.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)
    if fk is not None:
        findings = fk.figure_report(fig, legend=legend) + fk.pdf_report(pdf)
        for f in findings:
            if f.level in ("FAIL", "WARN"):
                print(f"CHECK {stem}: {f}")
        if any(f.level == "FAIL" for f in findings):
            raise SystemExit(f"{stem}: print check failed")
        if os.environ.get("PROOFS"):
            import pandas as pd
            data = pd.DataFrame(records, columns=header)
            sheets = ({panel: part for panel, part in data.groupby("panel")} if "panel" in data
                      else {"data": data})
            fk.save(fig, Path(os.environ["PROOFS"]) / f"{stem}.pdf", legend=legend, source=sheets)
    plt.close(fig)
    return [pdf, source]


# ------------------------------------------------------------- Figure 2
def geometry(destination=FIG):
    data = rows(GEOMETRY)
    methods = [("exact", "Exact denominator", BLUE, "o"), ("constant", "One constant", GREEN, "s"),
               ("spectral", "Rank 4 and flat bulk", VERMILLION, "^")]
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH * MM, 80 * MM), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.12, right=0.985, top=0.86, bottom=0.115, wspace=0.10, hspace=0.20)
    q = np.arange(1, 6)
    records = []
    for col, theta in enumerate((0.0, 0.05, 0.2)):
        for offset, (method, _, color, marker) in zip((-.19, 0, .19), methods):
            part = [next(r for r in data if float(r["theta"]) == theta and r["method"] == method
                         and r["bin"] == f"q{i}") for i in q]
            at_01 = [100 * float(r["analytic_fpr_01"]) for r in part]
            at_gw = [float(r["analytic_fpr_5e8"]) / 5e-8 for r in part]
            axes[0, col].plot(q + offset, at_01, color=color, marker=marker)
            axes[1, col].plot(q + offset, at_gw, color=color, marker=marker)
            records += [(theta, method, i, f"{a:.6g}", f"{b:.6g}") for i, a, b in zip(q, at_01, at_gw)]
        for row in (0, 1):
            reference(axes[row, col])
        axes[1, col].set_xticks(q)
        axes[0, col].annotate(rf"Frequency dispersion $\theta$ = {theta:g}", xy=(0.5, 1),
                              xycoords="axes fraction", xytext=(0, 5), textcoords="offset points",
                              ha="center", va="baseline", fontsize=7)
    axes[1, 0].set_yscale("log")
    axes[0, 0].set_ylim(0, 2.5)
    axes[1, 0].set_ylim(0.01, 50)
    axes[1, 0].yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1, 10]))
    axes[1, 0].set_yticklabels(["0.01", "0.1", "1", "10"])
    axes[1, 0].yaxis.set_minor_formatter(NullFormatter())
    axes[1, 1].set_xlabel("Quintile of loading on the three leading background eigenvectors")
    axes[0, 0].set_ylabel("Rejection (%)\nat nominal 1%")
    axes[1, 0].set_ylabel("Rejection / nominal\n" + r"at 5 $\times$ 10$^{-8}$")
    fig.legend([Line2D([], [], color=c, marker=m) for _, _, c, m in methods], [n for _, n, _, _ in methods],
               ncol=3, loc="upper center", bbox_to_anchor=(0.545, 1.0), handlelength=2.2, columnspacing=2.0)
    for ax, text in zip(axes[:, 0], "ab"):
        ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(-37, 5), textcoords="offset points",
                    ha="left", va="baseline", fontsize=8, fontweight="bold", gid="panel-label")
    legend = ("Fig. 2 | A constant that is right on average is wrong for individual variants under structure. "
              "a, Analytic rejection probability at a nominal 1% for 970 held-out audit variants in quintiles of "
              "their loading on the three leading background eigenvectors, for frequency dispersion 0, 0.05 and 0.2. "
              "b, The same at a nominal 5e-8, relative to nominal, on a log scale. Blue circles, exact "
              "denominator; green squares, one calibration constant; vermillion triangles, four exact eigenvectors "
              "and a flat bulk. Points are offset within quintiles for visibility. Dashed lines mark nominal calibration. Each column is one fixed panel of 256 samples. "
              "Archive 20261003-manuscript-geometry.")
    return finish(destination, fig, "fig2_geometry", legend,
                  ("theta", "denominator", "loading_quintile", "rejection_percent_at_0.01",
                   "rejection_over_nominal_at_5e-8"), records)


# ------------------------------------------------------------- Figure 3
def matched(destination=FIG):
    data = [r for r in rows(MATCHED) if r["stratum"] == "all" and float(r["rho"]) == 0.8]
    methods = [("exact", "Exact LOCO", *EXACT), ("bolt-inf", "BOLT-style inf", *INF), ("hratt", "HRATT", *HRATT)]
    cells = ["unstructured", "structured", "confounded", "confounded-pc"]
    ticks = ["None", "Structure", "Structure +\nenvironment", "Same trait\n+ 2 PCs"]
    panels = [("null", "rejection_0.01", "Global genetic null"),
              ("mixed", "rejection_0.01", "Null chromosome, mixed trait"),
              ("mixed", "power_bonferroni", "Causal markers detected")]
    index = {(r["cell"], r["trait"], r["method"]): r for r in data if r["method"] in {m[0] for m in methods}}
    if len(index) != 24 or any(int(r["n_replicates"]) != 6 for r in index.values()):
        raise ValueError("expected 24 LD cells with six replicates each")
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH * MM, 62 * MM))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.80, bottom=0.215, wspace=0.30)
    records = []
    for ax, (trait, metric, title), text in zip(axes, panels, "abc"):
        for k, (method, _, color, marker) in enumerate(methods):
            rs = [index[cell, trait, method] for cell in cells]
            value = np.array([float(r[metric]) for r in rs]) * 100
            error = np.array([float(r[metric + "_mcse"]) for r in rs]) * 100
            ax.errorbar(np.arange(4) + (k - 1) * 0.2, value, yerr=error, fmt=marker, color=color,
                        ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
            records += [(title, cell, method, f"{v:.4f}", f"{e:.4f}") for cell, v, e in zip(cells, value, error)]
        ax.set_xticks(range(4), ticks, rotation=38, ha="right", rotation_mode="anchor")
        ax.set_xlim(-0.5, 3.5)
        letter(ax, text, title)
    for ax in axes[:2]:
        reference(ax)
        ax.set_ylim(0.3, 1.6)
    axes[2].set_ylim(20, 60)
    axes[0].set_ylabel("Rejection at nominal 1% (%)")
    axes[2].set_ylabel("Detected at 0.05 / m (%)")
    fig.legend([Line2D([], [], color=c, marker=m, ls="none") for _, _, c, m in methods],
               [n for _, n, _, _ in methods], ncol=3, loc="upper center", bbox_to_anchor=(0.53, 1.0),
               handletextpad=0.3, columnspacing=2.0)
    legend = ("Fig. 3 | An omitted environmental effect of ancestry moves calibration more than the choice of method. "
              "Matched simulations with 800 samples, 6,000 markers and within-population LD. a, Rejection at a "
              "nominal 1% under the global genetic null. b, Rejection on the chromosome without generating effects "
              "for the mixed trait. c, Causal markers detected at 0.05/m among ten per panel. Blue circles, exact "
              "LOCO; green squares, BOLT-style inf; pink diamonds, HRATT. Points are means over six independent "
              "panels and error bars one Monte Carlo standard error. Dashed lines mark the nominal rate. "
              "Archive 20261006-phensim-kvik-dev6.")
    return finish(destination, fig, "fig3_matched", legend, ("panel", "cell", "method", "percent", "mcse_percent"), records)


# ------------------------------------------------------------- Figure 4
def rare(destination=FIG):
    # One colour and marker per version of the test in all three panels.
    arms = [("hratt", "", "Default", GREY, "o"), ("hratt", "rank-normal", "Ranked\ntrait", SKY, "s"),
            ("hratt marker", "", "Marker\nvariance", ORANGE, "^"), ("hratt marker", "rank-normal", "Both", PINK, "D")]
    cells = {tuple(r[k] for k in ("design", "trait", "test", "transform", "variants", "role")): r
             for r in rows(RARE / "rates.csv")}
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH * MM, 57 * MM), gridspec_kw={"width_ratios": [1, 1.12, 1]})
    fig.subplots_adjust(left=0.075, right=0.99, top=0.90, bottom=0.17, wspace=0.37)
    records = []

    def points(ax, panel, series, cut):
        for offset, trait, variants, role, name, filled in series:
            for x, (test, transform, label, color, marker) in enumerate(arms):
                r = cells["discrete", trait, test, transform, variants, role]
                if int(r["panels"]) != 64:
                    raise ValueError("expected 64 two-group panels")
                value, half = float(r[f"{cut} percent"]), float(r[f"{cut} half"])
                ax.errorbar(x + offset, value, yerr=half, fmt=marker, color=color, mfc=color if filled else "white",
                            ms=3.4, capsize=1.5, capthick=0.5, elinewidth=0.6, ls="none")
                records.append((panel, label.replace("\n", " "), name, f"{value:.4f}", f"{value - half:.4f}", f"{value + half:.4f}"))
        ax.set_xticks(range(len(arms)), [a[2] for a in arms])
        ax.set_xlim(-0.55, 3.45)

    ax = axes[0]
    points(ax, "a", [(-.13, "polygenic gaussian", "rare, A only", "null", "only in A", True),
                     (.13, "polygenic gaussian", "rare, B only", "null", "only in B", False)], "p<0.01")
    reference(ax)
    ax.set_ylim(0, 3.2)
    ax.set_ylabel("Rejection at nominal 1% (%)")
    ax.text(0.12, 2.74, "Seen only in the group with\nhigher residual variance", fontsize=6, va="center", linespacing=0.95)
    ax.text(0.35, 0.13, "Only in the other group", fontsize=6, va="center")
    letter(ax, "a", "Null variants of one group")

    ax = axes[1]
    levels = {"p<0.01": 1e-2, "p<0.001": 1e-3, "p<0.0001": 1e-4, "p<1e-05": 1e-5, "p<1e-06": 1e-6, "p<5e-08": 5e-8}
    tail = [r for r in rows(RARE / "tail.csv") if r["errors"] == "t5" and r["variants"].startswith("MAC")]
    x = -np.log10(list(levels.values()))
    for (test, transform, label, color, marker), shift in zip(arms, (0, -.05, 0, .05)):
        part = [r for r in tail if (r["transform"], r["variance"]) == (transform, "marker" if "marker" in test else "pooled")]
        n = sum(int(r["tests"]) for r in part)
        count = np.array([sum(int(r[k]) for r in part) for k in levels])
        if len(part) != 8 or n != 206_087_168:
            raise ValueError("expected four allele-count bands in two designs")
        expected = n * np.array(list(levels.values()))
        ratio, low, high = count / expected, chi2.ppf(.025, 2 * count) / 2 / expected, chi2.ppf(.975, 2 * count + 2) / 2 / expected
        ax.errorbar(x + shift, ratio, yerr=[ratio - low, high - ratio], color=color, marker=marker, ms=3.2, lw=0.9,
                    capsize=1.5, capthick=0.5, elinewidth=0.6)
        records += [("b", label.replace("\n", " "), f"nominal {a:g}", f"{v:.5g}", f"{lo:.5g}", f"{hi:.5g}")
                    for a, v, lo, hi in zip(levels.values(), ratio, low, high)]
    reference(ax)
    ax.set_yscale("log")
    ax.set_ylim(0.04, 2e4)
    ax.yaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100, 1000, 10000]))
    ax.set_yticklabels(["0.1", "1", "10", "100", "1,000", "10,000"])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks(x, ["10$^{-2}$", "10$^{-3}$", "10$^{-4}$", "10$^{-5}$", "10$^{-6}$", r"5$\times$10$^{-8}$"], fontsize=7)
    ax.set_xlim(1.7, 7.75)
    ax.set_xlabel("Nominal threshold")
    ax.set_ylabel("Rejection / nominal", labelpad=1)
    ax.text(4.6, 110, "Default", color=MUTED, fontsize=6, ha="right", va="center")
    ax.text(5.35, 21, "Marker\nvariance", color="#a87300", fontsize=6, ha="left", va="center", linespacing=0.95)
    ax.text(2.0, 0.13, "Ranked trait, with or\nwithout marker variance", fontsize=6, ha="left", va="center", linespacing=0.95)
    letter(ax, "b", "Null tail, $t_5$ residuals")

    ax = axes[2]
    points(ax, "c", [(-.13, "polygenic gaussian", "MAC 21-40", "target", "Gaussian residuals", True),
                     (.13, "polygenic t5", "MAC 21-40", "target", "t5 residuals", False)], "p<5e-08")
    ax.set_ylim(0, 38)
    ax.set_ylabel(r"Detected at 5 $\times$ 10$^{-8}$ (%)")
    ax.text(-0.45, 33.5, "Filled, Gaussian\nOpen, $t_5$ residuals", fontsize=7, ha="left", va="center", linespacing=1.0)
    letter(ax, "c", "Rare targets found")
    legend = ("Fig. 4 | Two options calibrate rare-variant tests and raise their power when residual variance follows ancestry. "
              "Simulated samples of 2,048 people on 1000 Genomes haplotypes. a, HRATT's rejection at a nominal 1% of null "
              "variants with 1-40 minor alleles that occur in one of two ancestry groups. Filled symbols, group with four "
              "times the residual variance; open symbols, the other. b, Rejection relative to nominal in 206 million null "
              "tests of such variants with t5 residuals and no polygenic signal. c, Targets with 21-40 minor alleles that "
              "HRATT detects at 5e-8, for Gaussian (filled) and t5 residuals (open). Grey circles, default; blue squares, "
              "rank transform; orange triangles, marker-specific variance; pink diamonds, both. Error bars show 95% confidence "
              "intervals, Student t over 64 panels in a and c and exact Poisson in b. Dashed lines mark the nominal rate. "
              "Archive 20261228-rank-normal.")
    return finish(destination, fig, "fig4_rare", legend, ("panel", "test", "series", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 5
def extensions(destination=FIG):
    criteria = json.loads((FOLLOWUP / "criteria.json").read_text())
    INPUTS[str((FOLLOWUP / "criteria.json").relative_to(ROOT))] = hashlib.sha256(
        (FOLLOWUP / "criteria.json").read_bytes()).hexdigest()
    bias = {(tuple(r["cell"]), r["method"], r["estimand"]): r for r in criteria["F1"]["all_methods"]}
    q = "quantitative"
    cells = [((0.0, "mixed", q, None, s, "c"), s, "population_slopes") for s in ("S0", "S1", "S2", "S3")]
    cells += [((0.05, "mixed", q, None, "S0", "c"), "S0", "within_slopes"),
              ((0.05, "mixed", q, None, "S0", "c+PCs"), "S0\n+PCs", "within_slopes"),
              ((0.05, "mixed", q, None, "S4", "c+PCs"), "S4\n+PCs", "within_slopes")]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH * MM, 54 * MM), gridspec_kw={"width_ratios": [1.45, 1, 0.85]})
    fig.subplots_adjust(left=0.075, right=0.99, top=0.90, bottom=0.15, wspace=0.34)
    records = []

    ax = axes[0]
    series = [("hratt", "Cross-fitted scores", PINK, "D", PINK), ("hratt-insample", "In-sample scores", GREY, "o", "white")]
    for k, (method, _, color, marker, face) in enumerate(series):
        rs = [bias[cell, method, estimand] for cell, _, estimand in cells]
        if any(r["replicates"] != 10 for r in rs):
            raise ValueError("expected 10 mixed replicates per cell")
        value = np.array([100 * r["relative_bias"] for r in rs])
        half = np.array([196 * r["mcse"] for r in rs])
        ax.errorbar(np.arange(len(cells)) + (k - 0.5) * 0.24, value, yerr=half, fmt=marker, color=color,
                    mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
        records += [("a", "|".join(str(c) for c in cell), method, f"{v:.3f}", f"{v - h:.3f}", f"{v + h:.3f}")
                    for (cell, _, _), v, h in zip(cells, value, half)]
    reference(ax, 0.0)
    ax.axvline(3.5, color=GREY, lw=0.5)
    ax.set_xticks(range(len(cells)), [label for _, label, _ in cells])
    ax.set_xlim(-0.6, len(cells) - 0.4)
    ax.set_ylim(-45, 11)
    ax.set_ylabel("Bias of QTL effects (%)")
    ax.text(1.5, 9.5, "No structure", ha="center", va="top", fontsize=6)
    ax.text(5.0, 9.5, "Structure", ha="center", va="top", fontsize=6)
    ax.text(-0.45, -6.5, "Cross-fitted scores", color="#a4557f", fontsize=6, va="center")
    ax.text(-0.45, -41.5, "In-sample scores", color=MUTED, fontsize=6, va="center")
    letter(ax, "a", "Effect estimates")

    weights = {(float(r["fst"]), r["architecture"], r["trait"], r["scenario"], r["method"], r["variant"], r["stratum"]): r
               for r in rows(WEIGHTS)}
    ax = axes[1]
    tests = [("p", "Retrospective variance,\nsaddlepoint tail", PINK, "D", PINK),
             ("p_normal", "Same variance,\nnormal tail", GREY, "o", "white"),
             ("p_hc0", "Sandwich variance", VERMILLION, "^", VERMILLION)]
    for k, (variant, _, color, marker, face) in enumerate(tests):
        value, low, high = [], [], []
        for scenario in ("S0", "S1", "S2", "S3"):
            r = weights[0.0, "null", q, scenario, "hratt-w", variant, "maf<0.05"]
            if int(r["replicates"]) != 30:
                raise ValueError("expected 30 null replicates")
            n = int(r["n_null"])
            count = float(r["rate_0.001"]) * n
            lo, hi = panel_interval(WEIGHTS.parent, "fst0", f"null_quantitative_{scenario}",
                                    "hratt-w", variant, r)
            value.append(count / n / 1e-3), low.append(lo / 1e-3), high.append(hi / 1e-3)
            records.append(("b", f"{scenario}, FST 0, weighted quantitative", variant,
                            f"{value[-1]:.4f}", f"{low[-1]:.4f}", f"{high[-1]:.4f}"))
        value, low, high = map(np.array, (value, low, high))
        ax.errorbar(np.arange(4) + (k - 1) * 0.22, value, yerr=[value - low, high - value], fmt=marker,
                    color=color, mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
    ax.set_xticks(range(4), ["S0", "S1", "S2", "S3"])
    ax.set_xlim(-0.6, 3.6)
    ax.text(3.33, 16.5, "Sandwich\nvariance", color="#b04e00", fontsize=6, ha="right", va="bottom", linespacing=0.95)
    ax.text(2.55, 3.3, "Normal\ntail", color=MUTED, fontsize=6, ha="right", va="center", linespacing=0.95)
    ax.text(-0.5, 0.52, "Saddlepoint tail", color="#a4557f", fontsize=6, ha="left", va="center")
    letter(ax, "b", "Weighted tests")

    follow = {(float(r["fst"]), r["architecture"], r["trait"], r["scenario"], r["covariates"], r["method"],
               r["variant"], r["stratum"]): r for r in rows(FOLLOWUP / "aggregate.csv")}
    ax = axes[2]
    models = [("c+PCs", "", "Covariate-specific", PINK, "D", PINK),
              ("c+PCs", "-pooled", "Pooled", GREY, "o", "white"),
              ("c", "", "No PCs", GREY, "s", GREY)]
    for k, (covariates, suffix, _, color, marker, face) in enumerate(models):
        value, low, high = [], [], []
        for trait, method in ((q, "hratt-w"), ("binary", "hratt-bin-w")):
            r = follow[0.05, "null", trait, "S4", covariates, method + suffix, "p", "maf<0.05"]
            if int(r["replicates"]) != 30:
                raise ValueError("expected 30 null replicates")
            n = int(r["n_null"])
            count = float(r["rate_0.001"]) * n
            cell = "null_" + ("quantitative" if trait == q else "binary0.05") + "_S4"
            lo, hi = panel_interval(FOLLOWUP, "fst0.05", cell + ("_pcs" if covariates == "c+PCs" else ""),
                                    method + suffix, "p", r)
            value.append(count / n / 1e-3), low.append(lo / 1e-3), high.append(hi / 1e-3)
            records.append(("c", f"S4, FST 0.05, weighted {trait}, {covariates}", method + suffix,
                            f"{value[-1]:.4f}", f"{low[-1]:.4f}", f"{high[-1]:.4f}"))
        value, low, high = map(np.array, (value, low, high))
        ax.errorbar(np.arange(2) + (k - 1) * 0.24, value, yerr=[value - low, high - value], fmt=marker,
                    color=color, mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
    ax.set_xticks(range(2), ["Quantitative", "Binary, 5%"])
    ax.set_xlim(-0.6, 1.6)
    ax.text(-0.5, 0.52, "Covariate-specific", color="#a4557f", fontsize=6, ha="left", va="center")
    ax.text(1.5, 14, "Pooled (open),\nno PCs (filled)", color=MUTED, fontsize=6, ha="right", va="center",
            linespacing=0.95)
    letter(ax, "c", "Weights on ancestry")
    for ax in axes[1:]:
        reference(ax)
        ax.set_yscale("log")
        ax.set_ylim(0.4, 40)
        ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10, 20]))
        ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
        ax.yaxis.set_minor_locator(NullLocator())
    axes[1].set_ylabel("Rejection / nominal at 10$^{-3}$, MAF 1-5%")
    legend = ("Fig. 5 | Cross-fitting reduced effect bias. Selection on the outcome left residual bias. "
              "Samples of about 5,000 from populations of 40,000 with 20,000 independent markers. "
              "a, Relative bias of unweighted HRATT at ten QTL against population slopes without structure "
              "and within-population slopes with structure (FST 0.05). Diamonds show cross-fitted scores "
              "and open circles in-sample scores. Error bars span 1.96 Monte Carlo standard errors on either side "
              "of each mean over ten replicates. S0, random sample. S1, random weights. Selection depended "
              "on a covariate in S2, the outcome in S3 and ancestry in S4. "
              "b, Rejection relative to nominal at 1e-3 for weighted quantitative tests at null markers "
              "with MAF 1-5%. Diamonds and open circles use retrospective variance with saddlepoint and "
              "normal tails, respectively. Triangles use sandwich variance. c, The same ratio under ancestry "
              "selection with covariate-specific (diamonds) or pooled frequencies (open circles) and ten PCs, "
              "or covariate-specific frequencies without PCs (squares). In b and c error bars give approximate 95% "
              "Student t intervals for pooled rates, with 30 independent panels as sampling units. Dashed lines mark zero bias or nominal rates. "
              "Archives 20261005-hratt-weights-binary and 20261006-hratt-followups.")
    return finish(destination, fig, "fig5_extensions", legend, ("panel", "cell", "method", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 6
def cost(destination=FIG):
    manifest = json.loads((RERUN / "manifest.json").read_text())
    names = ("sample-ladder/measurements.csv", "n100k-repeats/measurements.csv")
    for name in names:
        if hashlib.sha256((RERUN / name).read_bytes()).hexdigest() != manifest["files"][name]["sha256"]:
            raise ValueError(f"changed benchmark record: {name}")
    ladder, repeats = (rows(RERUN / name) for name in names)
    sizes = (1_000, 2_500, 5_000, 10_000, 20_000, 50_000, 100_000)
    methods = [("hratt-he", "HRATT-HE", PINK, "D", "-", PINK), ("hratt-reml", "HRATT-REML", PINK, "D", (0, (3, 2)), "white"),
               ("bolt-inf", "BOLT-style inf", GREEN, "s", "-", GREEN), ("exact", "Exact LOCO", BLUE, "o", "-", BLUE)]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH * MM, 58 * MM))
    fig.subplots_adjust(left=0.075, right=0.865, top=0.88, bottom=0.165, wspace=0.61)
    records = []
    for ax, field, text, title in zip(axes, ("wall_seconds", "peak_rss_gib"), "ab",
                                      ("Whole-process time", "Process peak memory")):
        for method, name, color, marker, line, face in methods:
            cells = [r for r in ladder if r["method"] == method]
            if any(r["fit_status"] != "ok" or int(r["m"]) != 20_000 for r in cells):
                raise ValueError(f"invalid ladder fit for {method}")
            value = {int(r["n"]): float(r[field]) for r in cells}
            expected = sizes[:2] if method == "exact" else sizes
            if sorted(value) != list(expected):
                raise ValueError(f"unexpected sample sizes for {method}")
            spread = {}
            again = [float(r[field]) for r in repeats if r["method"] == method]
            if again:
                if len(again) != 3:
                    raise ValueError(f"expected three repeats for {method}")
                value[100_000] = median(again)
                spread[100_000] = (min(again), max(again))
                ax.errorbar(100_000, value[100_000], yerr=[[value[100_000] - min(again)], [max(again) - value[100_000]]],
                            color=color, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
            ax.plot(expected, [value[n] for n in expected], color=color, marker=marker, ls=line, mfc=face, ms=3)
            records += [(title, method, n, f"{value[n]:.4f}", *(f"{x:.4f}" for x in spread.get(n, ("nan", "nan"))
                                                              if not isinstance(x, str)))
                        if n in spread else (title, method, n, f"{value[n]:.4f}", "", "") for n in expected]
            above = method == "exact"   # its line ends inside the plot, among the others
            ax.annotate(name, xy=(expected[-1], value[expected[-1]]), xytext=(0, 5) if above else (4, 0),
                        textcoords="offset points", fontsize=6, ha="center" if above else "left",
                        va="bottom" if above else "center",
                        color={PINK: "#a4557f", GREEN: "#00735a", BLUE: "#005a8c"}[color])
        ax.set_xscale("log")
        ax.set_xticks(sizes, ["1", "2.5", "5", "10", "20", "50", "100"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("Samples (thousands)")
        letter(ax, text, title)
    axes[0].set_yscale("log")
    axes[0].set_ylim(1.5, 150)
    axes[0].yaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50, 100]))
    axes[0].set_yticklabels(["2", "5", "10", "20", "50", "100"])
    axes[0].yaxis.set_minor_locator(NullLocator())
    axes[0].set_ylabel("Wall time (s)")
    axes[1].set_ylim(0, 4)
    axes[1].set_ylabel("Peak resident memory (GiB)")
    legend = ("Fig. 6 | At 20,000 markers the two-step fits scale to 100,000 samples on a 16 GiB workstation. "
              "a, Whole-process wall time against the number of samples, on log scales. b, Process peak resident "
              "memory. Pink diamonds, HRATT with the moment estimator (filled, solid) and with REML (open, dashed); "
              "green squares, BOLT-style inf; blue circles, exact LOCO, run to 2,500 samples. Each point is one fit "
              "in a fresh process with one requested thread, except HRATT-HE and BOLT-style inf at 100,000 samples, "
              "which are medians of three fits with error bars spanning the observed range. Panels of different "
              "sizes are different realizations. Version 2.3.0.dev5, archive 20261119-dev5-rerun.")
    return finish(destination, fig, "fig6_cost", legend, ("panel", "method", "samples", "value", "min_of_three", "max_of_three"),
                  records)


def main():
    style()
    # Validate the complete set before replacing a single paper figure.
    FIG.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=FIG) as tmp:
        stage = Path(tmp)
        files = geometry(stage) + matched(stage) + rare(stage) + extensions(stage) + cost(stage)
        outputs = [FIG / src.relative_to(stage) for src in files]
        for src, dst in zip(files, outputs):
            dst.parent.mkdir(exist_ok=True)
            src.replace(dst)
    generator = Path(__file__).resolve()
    INPUTS[str(generator.relative_to(ROOT))] = hashlib.sha256(generator.read_bytes()).hexdigest()
    manifest = {"purpose": "Render archived evidence only; no simulation or fitting",
                "matplotlib": matplotlib.__version__, "inputs": dict(sorted(INPUTS.items())),
                "outputs": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs}}
    (ROOT / "report/paper_figure_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
