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
from collections import Counter
import csv
import gzip
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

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
SUITE = RES / "20261228-benchmark-suite"
GEOMETRY = SUITE / "geometry/panels.csv"
FOLLOWUP = SUITE / "followups"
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


def cases(run):
    """The per-panel summaries of a validation, by panel and cell."""
    path = run / "cases.json.gz"
    data = path.read_bytes()
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
    return json.loads(gzip.decompress(data))


def panel_interval(panels, group, cell, method, variant, aggregate):
    """Student interval for the pooled rate, allowing dependence within panels."""
    counts, seeds = [], set()
    for rep in range(1, 31):
        panel = panels[f"{group}_rep{rep:02d}/{cell}"]
        seeds.add(panel["config"]["population_seed"])
        row = panel["methods"][method]["variants"][variant]["maf<0.05"]
        counts.append((row["two_0.001"], row["n"]))
    hits, n = np.asarray(counts).T
    rate = hits.sum() / n.sum()
    if (len(seeds) != 30 or n.sum() != int(aggregate["n_null"])
            or not np.isclose(rate, float(aggregate["rate_0.001"]), rtol=1e-6, atol=0)):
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
    """Means over 100 panels with bars from the 5th to the 95th percentile of the panels."""
    cells = {}
    for r in rows(GEOMETRY):
        cells.setdefault((float(r["theta"]), r["method"], r["bin"]), []).append(
            (100 * float(r["analytic_fpr_01"]), float(r["analytic_fpr_5e8"]) / 5e-8))
    methods = [("exact", "Exact denominator", BLUE, "o"), ("constant", "One constant", GREEN, "s"),
               ("spectral", "Rank 4 and flat bulk", VERMILLION, "^")]
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH * MM, 80 * MM), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.12, right=0.985, top=0.86, bottom=0.115, wspace=0.10, hspace=0.20)
    q = np.arange(1, 6)
    records = []
    for col, theta in enumerate((0.0, 0.05, 0.2)):
        for offset, (method, _, color, marker) in zip((-.19, 0, .19), methods):
            if method == "exact":  # nominal by construction
                value = np.ones((3, 5, 2))
            else:
                part = np.array([cells[theta, method, f"q{i}"] for i in q])
                if part.shape[1] != 100:
                    raise ValueError("expected 100 panels per dispersion level")
                value = np.array([part.mean(1), *np.quantile(part, (.05, .95), axis=1)])
            for row in (0, 1):
                mean, low, high = value[:, :, row]
                axes[row, col].errorbar(q + offset, mean, yerr=[mean - low, high - mean], color=color, marker=marker,
                                        capsize=1.5, capthick=0.5, elinewidth=0.6)
                records += [("ab"[row], theta, method, i, *(f"{v:.6g}" for v in x)) for i, *x in zip(q, mean, low, high)]
        for row in (0, 1):
            reference(axes[row, col])
        axes[1, col].set_xticks(q)
        axes[0, col].annotate(rf"Frequency dispersion $\theta$ = {theta:g}", xy=(0.5, 1),
                              xycoords="axes fraction", xytext=(0, 5), textcoords="offset points",
                              ha="center", va="baseline", fontsize=7)
    axes[1, 0].set_yscale("log")
    axes[0, 0].set_ylim(0, 2.6)
    axes[1, 0].set_ylim(0.004, 60)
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
              "a, Analytic rejection probability at a nominal 1% for held-out variants in quintiles of "
              "their loading on the three leading background eigenvectors, for frequency dispersion 0, 0.05 and 0.2. "
              "b, The same at a nominal 5e-8, relative to nominal, on a log scale. Blue circles, exact "
              "denominator; green squares, one calibration constant; vermillion triangles, four exact eigenvectors "
              "and a flat bulk. Points are means over 100 independent panels of 256 samples and error bars span the 5th to the "
              "95th percentile of the panels. Points are offset within quintiles for visibility. Dashed lines mark "
              "nominal calibration. Archive 20261228-benchmark-suite.")
    return finish(destination, fig, "fig2_geometry", legend,
                  ("panel", "theta", "denominator", "loading_quintile", "mean", "p05", "p95"), records)


# ------------------------------------------------------------- Figure 3
def programs(destination=FIG):
    """Null calibration and calibrated signal of official and own programs on the same files."""
    order = [("LDAK-KVIK", SKY), ("BOLT-LMM", ORANGE), ("BOLT-LMM inf", ORANGE), ("REGENIE", VERMILLION),
             ("fastGWA", BLUE), ("Linear regression", GREY), ("HRATT", PINK), ("BOLT-style mixture", GREEN),
             ("BOLT-style inf", GREEN)]
    designs = [("unrelated", "Unrelated"), ("siblings", "Siblings"), ("admixed", "Admixed")]
    traits = [("polygenic", -.17, True), ("sparse", .17, False)]
    cells = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in rows(SUITE / "programs/cells.csv")}
    pairs = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in rows(SUITE / "programs/contrasts.csv")
             if r["reference"] == "LDAK-KVIK"}
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH * MM, 104 * MM), sharey=True, sharex="row")
    fig.subplots_adjust(left=0.185, right=0.985, top=0.905, bottom=0.085, wspace=0.09, hspace=0.36)
    records = []
    for col, (design, title) in enumerate(designs):
        for row, (source, field, panel) in enumerate(((cells, "null_chi2", "a"), (pairs, "signal_ratio", "b"))):
            ax = axes[row, col]
            for y, (name, color) in enumerate(order):
                for trait, shift, filled in traits:
                    if row and name == "LDAK-KVIK":
                        value = low = high = 1.
                    else:
                        r = source.get((design, trait, "pcs", name))
                        if r is None:
                            continue
                        value, low, high = (float(r[field + end]) for end in ("", "_lo", "_hi"))
                    ax.errorbar(value, y + shift, xerr=[[value - low], [high - value]], fmt="o" if y < 6 else "D", ms=3,
                                color=color, mfc=color if filled else "white", capsize=1.2, capthick=0.5, elinewidth=0.6)
                    records.append((panel, design, trait, name, f"{value:.5g}", f"{low:.5g}", f"{high:.5g}"))
            ax.axvline(1, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
            ax.axhline(5.5, color=GREY, lw=0.4, zorder=0)
            if row == 0:
                ax.axvspan(.95, 1.05, color="#eeeeea", lw=0, zorder=-1)
            ax.set_title(title, fontsize=7, pad=3)
    axes[0, 0].set_yticks(range(len(order)), [n for n, _ in order])
    axes[0, 0].set_ylim(len(order) - .45, -.55)
    axes[0, 1].set_xlabel("Mean $\\chi^2$ of null variants")
    axes[1, 1].set_xlabel("Signal relative to LDAK-KVIK")
    for ax, text, title in zip(axes[:, 0], "ab", ("Calibration", "Signal")):
        ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(-66, 5), textcoords="offset points",
                    ha="left", va="baseline", fontsize=8, fontweight="bold", gid="panel-label")
        ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(-56, 5), textcoords="offset points",
                    ha="left", va="baseline", fontsize=7)
    fig.legend([Line2D([], [], color=INK, marker="o", ls="none"), Line2D([], [], color=INK, marker="o", mfc="white", ls="none")],
               ["Polygenic trait", "Sparse trait"], ncol=2, loc="upper center", bbox_to_anchor=(0.585, 1.0),
               handletextpad=0.3, columnspacing=2.0)
    legend = ("Fig. 3 | Calibration and signal of mixmogam and the official programs on the same files. Simulated samples of "
              "6,144 people on 1000 Genomes haplotypes. a, Mean chi-square of common variants in windows without effects. The "
              "shaded band is the prespecified range. b, Calibrated signal, the mean chi-square at sites with effects "
              "divided by that at null sites, minus one, relative to LDAK-KVIK. Circles, official programs; diamonds, mixmogam. "
              "Filled symbols, polygenic trait; open symbols, one causal site per window. Error bars show 95% confidence "
              "intervals over panels, Student t in a and jackknife in b. All tests include four principal components. "
              "Archive 20261228-benchmark-suite.")
    return finish(destination, fig, "fig3_programs", legend,
                  ("panel", "design", "trait", "program", "value", "ci_low", "ci_high"), records)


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
    unconverged = Counter(((float(r["fst"]), r["architecture"], r["trait"], None, r["scenario"], r["covariates"]), r["method"])
                          for r in rows(FOLLOWUP / "statuses.csv") if r["status"] == "not_converged" and r["trait"] == q)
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
        if any(r["replicates"] != 10 - unconverged[cell, method] for (cell, _, _), r in zip(cells, rs)):
            raise ValueError("expected every converged fit of 10 mixed replicates per cell")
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

    follow = {(float(r["fst"]), r["architecture"], r["trait"], r["scenario"], r["covariates"], r["method"],
               r["variant"], r["stratum"]): r for r in rows(FOLLOWUP / "aggregate.csv")}
    followups = cases(FOLLOWUP)
    ax = axes[1]
    tests = [("p", "Retrospective variance,\nsaddlepoint tail", PINK, "D", PINK),
             ("p_normal", "Same variance,\nnormal tail", GREY, "o", "white"),
             ("p_hc0", "Sandwich variance", VERMILLION, "^", VERMILLION)]
    for k, (variant, _, color, marker, face) in enumerate(tests):
        value, low, high = [], [], []
        for scenario in ("S0", "S1", "S2", "S3"):
            r = follow[0.0, "null", q, scenario, "c", "hratt-w", variant, "maf<0.05"]
            if int(r["replicates"]) != 30:
                raise ValueError("expected 30 null replicates")
            n = int(r["n_null"])
            count = float(r["rate_0.001"]) * n
            lo, hi = panel_interval(followups, "fst0", f"null_quantitative_{scenario}",
                                    "hratt-w", variant, r)
            value.append(count / n / 1e-3), low.append(lo / 1e-3), high.append(hi / 1e-3)
            records.append(("b", f"{scenario}, FST 0, weighted quantitative", variant,
                            f"{value[-1]:.4f}", f"{low[-1]:.4f}", f"{high[-1]:.4f}"))
        value, low, high = map(np.array, (value, low, high))
        ax.errorbar(np.arange(4) + (k - 1) * 0.22, value, yerr=[value - low, high - value], fmt=marker,
                    color=color, mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
    ax.set_xticks(range(4), ["S0", "S1", "S2", "S3"])
    ax.set_xlim(-0.6, 3.6)
    ax.text(2.95, 17, "Sandwich\nvariance", color="#b04e00", fontsize=6, ha="right", va="center", linespacing=0.95)
    ax.text(2.7, 4.75, "Normal tail", color=MUTED, fontsize=6, ha="right", va="center")
    ax.text(-0.5, 0.52, "Saddlepoint tail", color="#a4557f", fontsize=6, ha="left", va="center")
    letter(ax, "b", "Weighted tests")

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
            lo, hi = panel_interval(followups, "fst0.05", cell + ("_pcs" if covariates == "c+PCs" else ""),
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
              "of each mean over ten replicates, nine without PCs in the structured sample, where one fit did not converge. S0, random sample. S1, random weights. Selection depended "
              "on a covariate in S2, the outcome in S3 and ancestry in S4. "
              "b, Rejection relative to nominal at 1e-3 for weighted quantitative tests at null markers "
              "with MAF 1-5%. Diamonds and open circles use retrospective variance with saddlepoint and "
              "normal tails, respectively. Triangles use sandwich variance. c, The same ratio under ancestry "
              "selection with covariate-specific (diamonds) or pooled frequencies (open circles) and ten PCs, "
              "or covariate-specific frequencies without PCs (squares). In b and c error bars give approximate 95% "
              "Student t intervals for pooled rates, with 30 independent panels as sampling units. Dashed lines mark zero bias or nominal rates. "
              "Archive 20261228-benchmark-suite.")
    return finish(destination, fig, "fig5_extensions", legend, ("panel", "cell", "method", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 6
def spread_labels(values, gap):
    """Positions as close to the values as a minimum gap allows, in the same order."""
    order = np.argsort(values)
    y = np.array(values, float)[order]
    for _ in range(200):
        close = np.flatnonzero(np.diff(y) < gap - 1e-9)
        if not len(close):
            break
        for k in close:
            shift = (gap - (y[k+1] - y[k]))/2
            y[k], y[k+1] = y[k] - shift, y[k+1] + shift
    out = np.empty(len(y))
    out[order] = y
    return out


def cost(destination=FIG):
    runs = {}
    for r in rows(SUITE / "cost/measurements.csv"):
        runs.setdefault((r["program"].removesuffix(" again"), int(r["samples"])), []).append(
            (float(r["wall_seconds"]), float(r["peak_gib"])))
    sizes = (1_000, 2_500, 5_000, 10_000, 20_000, 50_000, 100_000)
    methods = [("LDAK-KVIK", SKY, "v", "-", SKY, "#1f7fb0"), ("HRATT-HE", PINK, "D", "-", PINK, "#a4557f"),
               ("HRATT-REML", PINK, "D", (0, (3, 2)), "white", "#a4557f"), ("BOLT-style inf", GREEN, "s", "-", GREEN, "#00735a"),
               ("Exact LOCO", BLUE, "o", "-", BLUE, "#005a8c")]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH * MM, 58 * MM))
    fig.subplots_adjust(left=0.075, right=0.865, top=0.88, bottom=0.165, wspace=0.61)
    records = []
    for ax, k, text, title in zip(axes, (0, 1), "ab", ("Whole-process time", "Process peak memory")):
        ends = {}
        for name, color, marker, line, face, dark in methods:
            at = [n for n in sizes if (name, n) in runs]
            if at != list(sizes[:3] if name == "Exact LOCO" else sizes):
                raise ValueError(f"unexpected sample sizes for {name}")
            part = [np.array([r[k] for r in runs[name, n]]) for n in at]
            mid, low, high = (np.array([f(v) for v in part]) for f in (np.median, np.min, np.max))
            ax.errorbar(at, mid, yerr=[mid - low, high - mid], color=color, marker=marker, ls=line, mfc=face, ms=3,
                        capsize=1.5, capthick=0.5, elinewidth=0.5)
            records += [(text, name, n, len(v), f"{m:.4f}", f"{a:.4f}", f"{b:.4f}")
                        for n, v, m, a, b in zip(at, part, mid, low, high)]
            if name == "Exact LOCO":  # its line ends inside the plot: label beside it in a, above it in b
                ax.annotate(name, xy=(at[-1], mid[-1]), xytext=((5, 0), (0, 5))[k], textcoords="offset points",
                            fontsize=6, ha=("left", "center")[k], va=("center", "bottom")[k], color=dark)
            else:
                ends[name] = (mid[-1], dark)
        ax.set_xscale("log")
        ax.set_xticks(sizes, ["1", "2.5", "5", "10", "20", "50", "100"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("Samples (thousands)")
        letter(ax, text, title)
        if k == 0:
            ax.set_yscale("log")
            ax.yaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50, 100, 200, 500]))
            ax.yaxis.set_major_formatter(lambda v, _: f"{v:g}")
            ax.yaxis.set_minor_locator(NullLocator())
            ax.set_ylabel("Wall time (s)")
        else:
            ax.set_ylim(0, None)
            ax.set_ylabel("Peak resident memory (GiB)")
        fig.canvas.draw()
        to_points = lambda v: ax.transData.transform((100_000, v))[1]*72/fig.dpi
        for (name, (value, dark)), y in zip(ends.items(), spread_labels([to_points(v) for v, _ in ends.values()], 7.5)):
            ax.annotate(name, xy=(100_000, value), xytext=(5, y - to_points(value)), textcoords="offset points",
                        fontsize=6, ha="left", va="center", color=dark)
    legend = ("Fig. 6 | Time and memory of whole association scans at 20,000 variants on a 16 GiB workstation. "
              "a, Whole-process wall time against the number of samples, on log scales. b, Process peak resident "
              "memory. Blue triangles, LDAK-KVIK 7.01; pink diamonds, HRATT with the moment estimator (filled, solid) and "
              "with REML (open, dashed); green squares, BOLT-style inf; dark blue circles, exact LOCO, run to 5,000 "
              "samples. Points are medians of three fits in fresh processes with one requested thread, or five at 100,000 "
              "samples, and error bars span the observed range. HRATT-HE has twice as many fits. Panels of different "
              "sizes are different realizations. Archive 20261228-benchmark-suite.")
    return finish(destination, fig, "fig6_cost", legend, ("panel", "program", "samples", "fits", "median", "min", "max"), records)


def main():
    style()
    # Validate the complete set before replacing a single paper figure.
    FIG.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=FIG) as tmp:
        stage = Path(tmp)
        files = geometry(stage) + programs(stage) + rare(stage) + extensions(stage) + cost(stage)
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
