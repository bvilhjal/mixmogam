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
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "benchmarks/results"
FIG = ROOT / "report/figures"
SUITE = RES / "20261228-benchmark-suite"
NOW = RES / "20261229-hratt-defaults"  # HRATT with its present defaults, ten folds and HE
GEOMETRY = SUITE / "geometry/panels.csv"
FOLLOWUP = NOW / "followups"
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


def compared(name):
    """A table of the comparison of programs, HRATT with its present defaults and everything else from the suite."""
    ours = lambda r: r["program"].startswith("HRATT")
    return [r for r in rows(SUITE / f"programs/{name}.csv") if not ours(r)] + list(filter(ours, rows(NOW / f"programs/{name}.csv")))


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


# ------------------------------------------------------------- Figure 1
def overview(destination=FIG):
    """Schematic of HRATT: whose data make a score, how a variant is tested, and what each part is for."""
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
    height = 84
    fig = plt.figure(figsize=(WIDTH * MM, height * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, height)
    ax.axis("off")
    train, held, dark = "#bfe0f5", PINK, "#a4557f"

    def box(x, y, w, h, face, edge="white", lw=0.6, **kw):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=face, edgecolor=edge, linewidth=lw, **kw))

    def arrow(start, end, color=INK, lw=0.8):
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>,head_width=1.6,head_length=2.6", color=color, lw=lw,
                                     shrinkA=0, shrinkB=0))

    def say(x, y, text, size=6, **kw):
        ax.text(x, y, text, fontsize=size, **{"ha": "left", "va": "center", "linespacing": 1.15, **kw})

    for x, text, title in ((1, "a", "Step 1: a score from other people and other chromosomes"),
                           (73, "b", "Step 2: test the variant against the residual")):
        ax.text(x, 80.5, text, fontsize=8, fontweight="bold", gid="panel-label", va="baseline")
        ax.text(x + 4, 80.5, title, fontsize=7, va="baseline")

    # Panel a: folds by chromosomes, the phenotype, and the score each fold receives.
    x0, y0, w, h, folds, chromosomes, left_out, out_fold = 12, 41, 5.4, 2.9, 10, 6, 3, 3
    for f in range(folds):
        for c in range(chromosomes):
            y = y0 + (folds - 1 - f) * h
            if c == left_out:
                box(x0 + c * w, y, w, h, "white", edge="#c9c8c2", lw=0.5, hatch="////")
            else:
                box(x0 + c * w, y, w, h, "#f3d6e6" if f == out_fold else train)
    top = y0 + folds * h
    row = y0 + (folds - 1 - out_fold) * h + h/2
    box(x0 + (left_out + .5) * w - .25, y0, .5, top + 1.4 - y0, VERMILLION, lw=0, zorder=3)
    say(x0 + (left_out + .5) * w, top + 3.2, "tested variant", color="#b04e00", ha="center")
    say(x0 + chromosomes * w/2, y0 - 2.2, "chromosomes", ha="center", color=MUTED)
    ax.text(x0 - 6.6, y0 + folds * h/2, "people, in ten folds", fontsize=6, rotation=90, ha="center", va="center", color=MUTED)
    say(x0 - 1.0, row, "held\nout", color=dark, ha="right", linespacing=0.95)
    px = x0 + chromosomes * w + 2.6
    for f in range(folds):
        y = y0 + (folds - 1 - f) * h
        box(px, y, 3.2, h, "white" if f == out_fold else "#56B4E9", edge=dark if f == out_fold else "white", lw=0.6)
    say(px + 1.6, top + 2.0, "$y$", 7, ha="center")
    sx = 63
    arrow((px + 5.0, row), (sx - 1.6, row), dark)
    say((px + 5.0 + sx - 1.6)/2, row + 3.4, "effects from\nnine folds", ha="center", color="#1f7fb0")
    say((px + 5.0 + sx - 1.6)/2, row - 3.3, "applied to\nthe tenth", ha="center", color=dark)
    for f in range(folds):
        y = y0 + (folds - 1 - f) * h
        box(sx, y, 3.6, h, held if f == out_fold else "#ecc9dc")
    say(sx + 1.8, top + 2.0, "score", ha="center", color=dark)

    # Panel b: residuals and carriers by ancestry group.
    rng = np.random.default_rng(12)
    wide, narrow = 9, 12
    level = np.linspace(top - 1.0, y0 + 1.0, wide + narrow + 1)
    level = np.r_[level[:wide], level[wide + 1:]]
    residual = np.r_[rng.normal(0, 4.2, wide), rng.normal(0, 1.9, narrow)].clip(-8.3, 8.3)
    carriers = {1, 4, 6}
    residual[[1, 4, 6]] = 7.6, -5.2, 6.4
    centre, gx = 90.5, 104
    box(77.5, level[wide - 1] - .9, 29.5, level[0] - level[wide - 1] + 1.8, "#fdf1df", lw=0)
    box(77.5, level[-1] - .9, 29.5, level[wide] - level[-1] + 1.8, "#e9f3ee", lw=0)
    ax.plot([centre] * 2, [y0, top], color=MUTED, lw=0.5)
    for i, (y, r) in enumerate(zip(level, residual)):
        box(min(centre, centre + r), y - .33, abs(r), .66, dark if i in carriers else "#d3aec4", lw=0)
        ax.plot(gx, y, marker="o", ms=3.4 if i in carriers else 1.6, color=VERMILLION if i in carriers else "#c9c8c2", mew=0)
    say(centre, top + 2.0, "phenotype \u2212 score", ha="center", color=dark)
    say(gx, top + 2.0, "carriers", ha="center", color="#b04e00")
    say(75.4, (level[0] + level[wide - 1])/2, "ancestry A", rotation=90, ha="center", color=MUTED)
    say(75.4, (level[wide] + level[-1])/2, "ancestry B", rotation=90, ha="center", color=MUTED)
    say(109.5, 61.5, "All carriers are in\nthe group with large\nresiduals. One variance\nfor everyone is then\ntoo small.")
    say(109.5, 47.5, "HRATT can estimate\nthe variance within\neach group.", color=dark)

    # Lower row: the parts and where their effect is measured.
    parts = [("Unbiased effects", "Cross-fitted scores\ntake the place of a\ncorrection factor.", "Figure 3", PINK),
             ("Rare variants", "Variance per ancestry\ngroup, and the trait\non the scale of ranks.", "Figure 4", ORANGE),
             ("Weights and cases", "Variance of the genotypes\ngiven the residuals, with a\nsaddlepoint tail.", "Figure 5", GREEN),
             ("Relatives", "Families stay in one fold.\nA factor per chromosome\nor least squares by family.", "Figure 2", BLUE)]
    ax.text(1, 32.0, "c", fontsize=8, fontweight="bold", gid="panel-label", va="baseline")
    ax.text(5, 32.0, "What HRATT changes in the LDAK-KVIK design", fontsize=7, va="baseline")
    width = 32.2
    for k, (title, text, where, color) in enumerate(parts):
        x = 1 + k * (width + 1.4)
        ax.add_patch(FancyBboxPatch((x + .4, 3.4), width - .8, 25.2, boxstyle="round,pad=0,rounding_size=1.2", facecolor="#f7f7f4",
                                    edgecolor="none"))
        box(x, 3.4, 1.3, 25.2, color, lw=0)
        ax.text(x + 3.2, 24.6, title, fontsize=7, fontweight="bold", va="center")
        say(x + 3.2, 15.6, text)
        say(x + 3.2, 6.4, where, color=MUTED)
    legend = ("Fig. 1 | HRATT in brief (schematic). a, Step 1 fits a polygenic score. Marker effects come from nine folds of the people and leave out the "
              "chromosome of the tested variant (hatched). They predict the tenth fold (pink), so neither a person's own phenotype nor the tested variant "
              "enters that person's score. b, Step 2 tests the variant against the phenotype minus the score. Bars show made-up residuals of people from two "
              "ancestry groups and red dots the carriers of a rare variant. c, What HRATT changes and the figure that measures the effect of each change.")
    return finish(destination, fig, "fig1_overview", legend, ("panel", "person", "residual", "carrier"),
                  [("b", i + 1, f"{r:.3f}", int(i in carriers)) for i, r in enumerate(residual)])


# ------------------------------------------------------------- Figure 2
def programs(destination=FIG):
    """Null calibration and calibrated signal of official and own programs on the same files."""
    order = [("LDAK-KVIK", SKY), ("BOLT-LMM", ORANGE), ("BOLT-LMM inf", ORANGE), ("REGENIE", VERMILLION),
             ("fastGWA", BLUE), ("Linear regression", GREY), ("HRATT", PINK), ("BOLT-style mixture", GREEN),
             ("BOLT-style inf", GREEN)]
    designs = [("unrelated", "Unrelated"), ("siblings", "Siblings"), ("admixed", "Admixed")]
    traits = [("polygenic", -.17, True), ("sparse", .17, False)]
    cells = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in compared("cells")}
    pairs = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in compared("contrasts")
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
    legend = ("Fig. 2 | Calibration and signal of mixmogam and the official programs on the same files. Simulated samples of "
              "6,144 people on 1000 Genomes haplotypes. a, Mean chi-square of common variants in windows without effects. The "
              "shaded band is the prespecified range. b, Calibrated signal, the mean chi-square at sites with effects "
              "divided by that at null sites, minus one, relative to LDAK-KVIK. Circles, official programs; diamonds, mixmogam. "
              "Filled symbols, polygenic trait; open symbols, one causal site per window. Error bars show 95% confidence "
              "intervals over panels, Student t in a and jackknife in b. All tests include four principal components. "
              "Archives 20261228-benchmark-suite and, for HRATT, 20261229-hratt-defaults.")
    return finish(destination, fig, "fig2_programs", legend,
                  ("panel", "design", "trait", "program", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 3
def effects(destination=FIG):
    """Slope of effects against signal for programs and HRATT's scores, and the bias under selection."""
    pairs = {(r["design"], r["trait"], r["covariates"], r["program"], r["reference"]): float(r["signal_ratio"])
             for r in compared("contrasts")}
    slopes = {(r["design"], r["program"], r["target"]): float(r["slope"]) for r in compared("slopes")}
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH * MM, 62 * MM), gridspec_kw={"width_ratios": [1, 1.12]})
    fig.subplots_adjust(left=0.085, right=0.99, top=0.905, bottom=0.15, wspace=0.24)
    records = []

    ax = axes[0]
    designs = [("unrelated", "o"), ("siblings", "s"), ("admixed", "^")]
    series = [("LDAK-KVIK", SKY, SKY), ("BOLT-LMM", ORANGE, ORANGE), ("REGENIE", VERMILLION, VERMILLION),
              ("HRATT, in-sample", PINK, "white"), ("HRATT, 5 folds", PINK, "#ecc9dc"), ("HRATT", PINK, PINK)]
    at = {}
    for name, color, face in series:
        for design, marker in designs:
            x = slopes[design, name, "own"]
            y = 1. if name == "LDAK-KVIK" else pairs[design, "sparse", "pcs", name, "LDAK-KVIK"]
            at[name, design] = x, y
            ax.plot(x, y, marker=marker, color=color, mfc=face, ms=4, mew=0.8, ls="none", zorder=3)
            records.append(("a", design, name, f"{x:.4f}", f"{y:.4f}", ""))
    for design, _ in designs:  # the same panels with ten folds in place of in-sample scores
        ax.annotate("", xy=at["HRATT", design], xytext=at["HRATT, in-sample", design], zorder=2,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.25", color="#b98ba6", lw=0.6,
                                    shrinkA=3.5, shrinkB=3.5))
    ax.axvline(1, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.axhline(1, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.set_xlim(0.79, 1.075)
    ax.set_ylim(0.735, 1.03)
    ax.set_xticks([0.8, 0.85, 0.9, 0.95, 1.0])
    ax.set_yticks([0.75, 0.8, 0.85, 0.9, 0.95, 1.0])
    ax.set_xlabel("Slope of estimated on true effects")
    ax.set_ylabel("Signal relative to LDAK-KVIK")
    text = dict(fontsize=6, va="center")
    ax.text(1.012, 1.012, "LDAK-KVIK", color="#1f7fb0", ha="left", **text)
    ax.text(0.979, 0.985, "BOLT-LMM", color="#a87300", ha="right", **text)
    ax.text(1.012, 0.968, "HRATT,\nten folds", color="#a4557f", ha="left", linespacing=0.95, **text)
    ax.text(1.012, 0.932, "HRATT,\nfive folds", color="#a4557f", ha="left", linespacing=0.95, **text)
    ax.text(0.797, 0.935, "HRATT,\nin-sample scores", color="#a4557f", ha="left", linespacing=0.95, **text)
    ax.text(1.012, 0.787, "REGENIE", color="#b04e00", ha="left", **text)
    ax.legend([Line2D([], [], color=INK, marker=m, mfc="white", ms=3.6, ls="none") for _, m in designs],
              ["Unrelated", "Siblings", "Admixed"], loc="lower left", handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)
    letter(ax, "a", "Effects and signal, sparse trait")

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
    ax = axes[1]
    for k, (method, _, color, marker, face) in enumerate([("hratt", "Cross-fitted scores", PINK, "D", PINK),
                                                          ("hratt-insample", "In-sample scores", PINK, "D", "white")]):
        rs = [bias[cell, method, estimand] for cell, _, estimand in cells]
        if any(r["replicates"] != 10 - unconverged[cell, method] for (cell, _, _), r in zip(cells, rs)):
            raise ValueError("expected every converged fit of 10 mixed replicates per cell")
        value = np.array([100 * r["relative_bias"] for r in rs])
        half = np.array([196 * r["mcse"] for r in rs])
        ax.errorbar(np.arange(len(cells)) + (k - 0.5) * 0.24, value, yerr=half, fmt=marker, color=color,
                    mfc=face, ms=3.4, capsize=1.5, capthick=0.5, elinewidth=0.6, ls="none")
        records += [("b", "|".join(str(c) for c in cell), method, f"{v:.3f}", f"{v - h:.3f}", f"{v + h:.3f}")
                    for (cell, _, _), v, h in zip(cells, value, half)]
    reference(ax, 0.0)
    ax.axvline(3.5, color=GREY, lw=0.5)
    ax.set_xticks(range(len(cells)), [label for _, label, _ in cells])
    ax.set_xlim(-0.6, len(cells) - 0.4)
    ax.set_ylim(-45, 11)
    ax.set_ylabel("Bias of QTL effects (%)")
    ax.text(1.5, 9.5, "No structure", ha="center", va="top", fontsize=6)
    ax.text(5.0, 9.5, "Structure", ha="center", va="top", fontsize=6)
    ax.text(-0.45, -7.5, "Ten folds", color="#a4557f", fontsize=6, va="center")
    ax.text(-0.45, -41.5, "In-sample scores", color="#a4557f", fontsize=6, va="center")
    letter(ax, "b", "Bias under selection")
    legend = ("Fig. 3 | Cross-fitting removes the bias of HRATT's effects and costs a little signal. a, Slope of estimated on true effects "
              "at the causal sites of the sparse trait, against the signal relative to LDAK-KVIK, means over 25 panels of 6,144 "
              "people. Circles, unrelated people; squares, siblings; triangles, admixed people. Pink, HRATT with in-sample scores "
              "(open), five folds (pale) and ten folds (filled); blue, LDAK-KVIK; orange, BOLT-LMM; vermillion, REGENIE. Arrows lead "
              "from in-sample to ten-fold scores on the same panels. b, Relative bias of unweighted HRATT at ten QTL against "
              "population slopes without structure and within-population slopes with structure (FST 0.05), in samples of about 5,000 "
              "people. Filled diamonds, ten folds; open diamonds, in-sample scores. Error bars span 1.96 Monte Carlo standard errors on "
              "either side of each mean over ten replicates, eight without PCs in the structured sample, where two fits did not converge. "
              "S0, random sample. S1, random weights. Selection depended on a covariate in S2, the outcome in S3 and ancestry in S4. Dashed "
              "lines mark no bias and equal signal. Archives 20261229-hratt-defaults and, for the other programs, 20261228-benchmark-suite.")
    return finish(destination, fig, "fig3_effects", legend, ("panel", "cell", "method", "value", "signal_or_ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 4
def rare(destination=FIG):
    # One colour and marker per version of the test in all three panels.
    arms = [("hratt", "", "Default", GREY, "o"), ("hratt", "rank-normal", "Ranks", SKY, "s"),
            ("hratt marker", "", "Marker\nvariance", ORANGE, "^"), ("hratt marker", "rank-normal", "Both", PINK, "D")]
    cells = {tuple(r[k] for k in ("design", "trait", "test", "transform", "variants", "role")): r
             for r in rows(NOW / "rank/rates.csv")}
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH * MM, 66 * MM), gridspec_kw={"width_ratios": [1.12, 1.08, 1]})
    fig.subplots_adjust(left=0.135, right=0.99, top=0.91, bottom=0.165, wspace=0.40)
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
    group = {(r["trait"], r["program"], r["variants"]): r for r in compared("rare") if r["design"] == "groups"}
    raw = [("LDAK-KVIK", SKY, "o"), ("BOLT-LMM", ORANGE, "o"), ("REGENIE", VERMILLION, "o"), ("Linear regression", GREY, "o"),
           ("HRATT", PINK, "D")]
    lines = [("unequal", *r) for r in raw] + [("unequal-ranked", *r) for r in raw[:4]] + [("unequal", "HRATT, both options", PINK, "D")]
    places = [0, 1, 2, 3, 4, 5.9, 6.9, 7.9, 8.9, 10.8]
    for y, (trait, name, color, marker) in zip(places, lines):
        ends = []
        for variants, filled in (("below 1%, European only", True), ("below 1%, West African only", False)):
            r = group[trait, name, variants]
            if int(r["panels"]) != 25:
                raise ValueError("expected 25 two-group panels")
            value, low, high = (float(r["rejection_1" + end]) for end in ("", "_lo", "_hi"))
            ax.errorbar(value, y, xerr=[[value - low], [high - value]], fmt=marker, color=color, mfc=color if filled else "white",
                        ms=3.4, capsize=1.3, capthick=0.5, elinewidth=0.6, zorder=3)
            ends.append(value)
            records.append(("a", f"{name}, {trait}", variants, f"{value:.4f}", f"{low:.4f}", f"{high:.4f}"))
        ax.plot(ends, [y, y], color=color, lw=0.7, alpha=0.5, zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(0.035, 6)
    ax.set_xticks([0.1, 0.3, 1, 3], ["0.1", "0.3", "1", "3"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylim(11.5, -1.75)
    ax.set_yticks(places, ["LDAK-KVIK", "BOLT-LMM", "REGENIE", "Linear regr.", "HRATT"] + ["LDAK-KVIK", "BOLT-LMM", "REGENIE", "Linear regr."]
                  + ["HRATT"])
    ax.tick_params(axis="y", length=0)
    ax.axvline(1, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.set_xlabel("Rejection at nominal 1% (%)")
    ax.text(0.037, -0.95, "Trait as it is", fontsize=6, ha="left", va="center", fontstyle="italic")
    ax.text(0.037, 4.98, "Ranked trait", fontsize=6, ha="left", va="center", fontstyle="italic")
    ax.text(0.037, 9.88, "Ranked trait, marker variance", fontsize=6, ha="left", va="center", fontstyle="italic")
    ax.text(0.037, 10.95, "Filled, variable\nOpen, other group", fontsize=6, ha="left", va="center", linespacing=1.0)
    letter(ax, "a", "Variants of one group")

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
    ax.set_ylim(0, 43)
    ax.set_ylabel(r"Detected at 5 $\times$ 10$^{-8}$ (%)")
    ax.text(-0.45, 41.0, "Filled, Gaussian", fontsize=7, ha="left", va="center")
    ax.text(-0.45, 37.8, "Open, $t_5$ residuals", fontsize=7, ha="left", va="center")
    letter(ax, "c", "Rare targets found")
    legend = ("Fig. 4 | When residual variance follows ancestry, every program misjudges the variants of one group, and two "
              "options of HRATT repair this. a, Rejection at a nominal 1% of null variants below 1% frequency that occur in one of two "
              "ancestry groups, in 25 panels of 6,144 people. Filled symbols, group with four times the residual variance; open symbols, "
              "the other. Circles, official programs; diamonds, HRATT. b, HRATT's rejection relative to nominal in 206 million null "
              "tests of variants with 1-40 minor alleles, t5 residuals and no polygenic signal. c, Targets with 21-40 minor alleles that "
              "HRATT detects at 5e-8 in samples of 2,048 people, for Gaussian (filled) and t5 residuals (open). In b and c grey circles, default; "
              "blue squares, rank transform; orange triangles, marker-specific variance; pink diamonds, both. Error bars show 95% confidence "
              "intervals, Student t over panels in a and c and exact Poisson in b. Dashed lines mark the nominal rate. "
              "Archives 20261229-hratt-defaults (HRATT in a, and c), 20261228-benchmark-suite (the other programs) and 20261228-rank-normal (b).")
    return finish(destination, fig, "fig4_rare", legend, ("panel", "test", "series", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 5
def weights(destination=FIG):
    q = "quantitative"
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH * MM, 56 * MM), gridspec_kw={"width_ratios": [1.05, 0.9, 1.05]})
    fig.subplots_adjust(left=0.085, right=0.99, top=0.90, bottom=0.155, wspace=0.42)
    records = []

    follow = {(float(r["fst"]), r["architecture"], r["trait"], r["scenario"], r["covariates"], r["method"],
               r["variant"], r["stratum"]): r for r in rows(FOLLOWUP / "aggregate.csv")}
    followups = cases(FOLLOWUP)
    ax = axes[0]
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
            records.append(("a", f"{scenario}, FST 0, weighted quantitative", variant,
                            f"{value[-1]:.4f}", f"{low[-1]:.4f}", f"{high[-1]:.4f}"))
        value, low, high = map(np.array, (value, low, high))
        ax.errorbar(np.arange(4) + (k - 1) * 0.22, value, yerr=[value - low, high - value], fmt=marker,
                    color=color, mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
    ax.set_xticks(range(4), ["S0", "S1", "S2", "S3"])
    ax.set_xlim(-0.6, 3.6)
    ax.text(2.95, 17, "Sandwich\nvariance", color="#b04e00", fontsize=6, ha="right", va="center", linespacing=0.95)
    ax.text(2.7, 4.75, "Normal tail", color=MUTED, fontsize=6, ha="right", va="center")
    ax.text(-0.5, 0.52, "Saddlepoint tail", color="#a4557f", fontsize=6, ha="left", va="center")
    letter(ax, "a", "Weighted tests")

    ax = axes[1]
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
            records.append(("b", f"S4, FST 0.05, weighted {trait}, {covariates}", method + suffix,
                            f"{value[-1]:.4f}", f"{low[-1]:.4f}", f"{high[-1]:.4f}"))
        value, low, high = map(np.array, (value, low, high))
        ax.errorbar(np.arange(2) + (k - 1) * 0.24, value, yerr=[value - low, high - value], fmt=marker,
                    color=color, mfc=face, ms=3, capsize=1.5, capthick=0.5, elinewidth=0.5, ls="none")
    ax.set_xticks(range(2), ["Quantitative", "Binary, 5%"])
    ax.set_xlim(-0.6, 1.6)
    ax.text(-0.5, 0.52, "Covariate-specific", color="#a4557f", fontsize=6, ha="left", va="center")
    ax.text(1.5, 14, "Pooled (open),\nno PCs (filled)", color=MUTED, fontsize=6, ha="right", va="center",
            linespacing=0.95)
    letter(ax, "b", "Weights on ancestry")
    for ax in axes[:2]:
        reference(ax)
        ax.set_yscale("log")
        ax.set_ylim(0.4, 40)
        ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10, 20]))
        ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
        ax.yaxis.set_minor_locator(NullLocator())
    axes[0].set_ylabel("Rejection / nominal at 10$^{-3}$, MAF 1-5%")

    ax = axes[2]
    pairs = {(r["design"], r["trait"], r["program"]): r for r in compared("contrasts")
             if r["reference"] == "REGENIE Firth" and r["covariates"] == "pcs"}
    order = [("LDAK-KVIK", SKY, "o"), ("fastGWA-GLMM", BLUE, "o"), ("SAIGE", ORANGE, "o"), ("HRATT", PINK, "D")]
    for y, (name, color, marker) in enumerate(order):
        for shift, design, trait, filled in ((-.27, "unrelated", "cases10", True), (-.09, "unrelated", "cases2", False),
                                             (.09, "siblings", "cases10", True), (.27, "siblings", "cases2", False)):
            r = pairs.get((design, trait, name))
            if r is None:
                continue
            value, low, high = (float(r["signal_ratio" + end]) for end in ("", "_lo", "_hi"))
            ax.errorbar(value, y + shift, xerr=[[value - low], [high - value]], fmt=marker, color=color,
                        mfc=color if filled else "white", ms=3, capsize=1.2, capthick=0.5, elinewidth=0.6)
            records.append(("c", f"{design}, {trait}", name, f"{value:.4f}", f"{low:.4f}", f"{high:.4f}"))
    ax.axvline(1, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.set_yticks(range(len(order)), ["LDAK-\nKVIK", "fastGWA-\nGLMM", "SAIGE", "HRATT"])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(order) - .45, -.55)
    ax.set_xlim(0.87, 1.27)
    ax.set_xticks([0.9, 1.0, 1.1, 1.2])
    ax.set_xlabel("Signal relative to REGENIE")
    letter(ax, "c", "Case-control traits")
    legend = ("Fig. 5 | Weighted and case-control tests hold where common alternatives fail. a, Rejection relative to nominal at "
              "1e-3 for weighted quantitative tests at null markers with MAF 1-5%, in samples of about 5,000 from populations of 40,000. "
              "Diamonds and open circles use the retrospective variance with saddlepoint and normal tails. Triangles use the sandwich "
              "variance. S0, random sample. S1, random weights. Selection depended on a covariate in S2 and the outcome in S3. b, The same ratio when "
              "selection depended on ancestry (FST 0.05), with covariate-specific (diamonds) or pooled frequencies (open circles) and ten PCs, "
              "or covariate-specific frequencies without PCs (squares). Error bars in a and b give approximate 95% Student t intervals for pooled "
              "rates, with 30 independent panels as sampling units. c, Signal of case-control tests relative to REGENIE with Firth's correction. "
              "Filled symbols, 10% cases; open symbols, 2%. Within each program the upper pair shows unrelated people and the lower pair siblings (fastGWA-GLMM has siblings only). "
              "Error bars show 95% jackknife intervals over 25 panels of 6,144 people, ten for SAIGE. Dashed lines mark nominal rates and equal signal. "
              "Archives 20261229-hratt-defaults and, for the other programs, 20261228-benchmark-suite.")
    return finish(destination, fig, "fig5_weights", legend, ("panel", "cell", "method", "value", "ci_low", "ci_high"), records)


# ------------------------------------------------------------- Figure 6
def constant(destination=FIG):
    """One constant against the known covariance, and in complete scans of the programs."""
    cells = {}
    for r in rows(GEOMETRY):
        cells.setdefault((float(r["theta"]), r["method"], r["bin"]), []).append(float(r["analytic_fpr_5e8"]) / 5e-8)
    methods = [("exact", "Exact denominator", BLUE, "o"), ("constant", "One constant", GREEN, "s"),
               ("spectral", "Rank 4 and flat bulk", VERMILLION, "^")]
    fig = plt.figure(figsize=(WIDTH * MM, 98 * MM))
    upper = fig.add_gridspec(1, 3, left=0.125, right=0.985, top=0.885, bottom=0.605, wspace=0.10)
    lower = fig.add_gridspec(1, 2, left=0.125, right=0.865, top=0.425, bottom=0.10, wspace=0.62)
    top = [fig.add_subplot(upper[0])]
    top += [fig.add_subplot(upper[k], sharey=top[0]) for k in (1, 2)]
    q = np.arange(1, 6)
    records = []
    for ax, theta in zip(top, (0.0, 0.05, 0.2)):
        for offset, (method, _, color, marker) in zip((-.19, 0, .19), methods):
            if method == "exact":  # nominal by construction
                mean, low, high = np.ones((3, 5))
            else:
                part = np.array([cells[theta, method, f"q{i}"] for i in q])
                if part.shape[1] != 100:
                    raise ValueError("expected 100 panels per dispersion level")
                mean, (low, high) = part.mean(1), np.quantile(part, (.05, .95), axis=1)
            ax.errorbar(q + offset, mean, yerr=[mean - low, high - mean], color=color, marker=marker,
                        capsize=1.5, capthick=0.5, elinewidth=0.6)
            records += [("a", f"theta {theta:g}", method, i, *(f"{v:.6g}" for v in x)) for i, *x in zip(q, mean, low, high)]
        reference(ax)
        ax.set_xticks(q)
        ax.annotate(rf"Frequency dispersion $\theta$ = {theta:g}", xy=(0.5, 1), xycoords="axes fraction", xytext=(0, 5),
                    textcoords="offset points", ha="center", va="baseline", fontsize=7)
    for ax in top[1:]:
        ax.tick_params(labelleft=False)
    top[0].set_yscale("log")
    top[0].set_ylim(0.004, 60)
    top[0].yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1, 10]))
    top[0].set_yticklabels(["0.01", "0.1", "1", "10"])
    top[0].yaxis.set_minor_locator(NullLocator())
    top[1].set_xlabel("Quintile of loading on the three leading background eigenvectors")
    top[0].set_ylabel("Rejection / nominal\n" + r"at 5 $\times$ 10$^{-8}$")
    fig.legend([Line2D([], [], color=c, marker=m) for _, _, c, m in methods], [n for _, n, _, _ in methods],
               ncol=3, loc="upper center", bbox_to_anchor=(0.545, 1.0), handlelength=2.2, columnspacing=2.0)

    loading = {(r["covariates"], r["program"], int(r["fifth"])): r for r in compared("loading")
               if (r["design"], r["trait"]) == ("neutral", "polygenic")}
    lines = [("BOLT-LMM inf", "BOLT-LMM inf", ORANGE, "o", "-", "#a87300"), ("LDAK-KVIK", "LDAK-KVIK", SKY, "v", "-", "#1f7fb0"),
             ("HRATT", "HRATT", PINK, "D", "-", "#a4557f"), ("BOLT-style inf, spectral", "BOLT-style inf,\nspectral", GREEN, "s", (0, (3, 2)), "#00735a")]
    bottom = [fig.add_subplot(lower[0])]
    bottom.append(fig.add_subplot(lower[1], sharey=bottom[0]))
    for ax, covariates, title in zip(bottom, ("nopcs", "pcs"), ("Without PCs", "With four PCs")):
        ends = {}
        for k, (name, label, color, marker, dash, dark) in enumerate(lines):
            part = [loading[covariates, name, i] for i in q]
            if any(int(r["panels"]) != 25 for r in part):
                raise ValueError("expected 25 neutral panels")
            mean, low, high = (np.array([float(r["null_chi2" + end]) for r in part]) for end in ("", "_lo", "_hi"))
            ax.errorbar(q + (k - 1.5) * 0.11, mean, yerr=[mean - low, high - mean], color=color, marker=marker, ls=dash,
                        capsize=1.2, capthick=0.5, elinewidth=0.5)
            ends[label] = (mean[-1], dark)
            records += [("b", title, name, i, *(f"{v:.6g}" for v in x)) for i, *x in zip(q, mean, low, high)]
        reference(ax)
        ax.set_xticks(q)
        ax.set_ylim(0.84, 1.13)
        ax.set_yticks([0.85, 0.9, 0.95, 1.0, 1.05, 1.1])
        ax.annotate(title, xy=(0.5, 1), xycoords="axes fraction", xytext=(0, 5), textcoords="offset points",
                    ha="center", va="baseline", fontsize=7)
        ax.set_xlabel("Fifth of squared correlation with ancestry")
        fig.canvas.draw()
        to_points = lambda v: ax.transData.transform((5, v))[1]*72/fig.dpi
        for (label, (value, dark)), y in zip(ends.items(), spread_labels([to_points(v) for v, _ in ends.values()], 8.5)):
            ax.annotate(label, xy=(5.25, value), xytext=(4, y - to_points(value)), textcoords="offset points",
                        fontsize=6, ha="left", va="center", color=dark, linespacing=0.9)
    bottom[0].set_ylabel("Mean $\\chi^2$ of null variants")
    for ax, text in ((top[0], "a"), (bottom[0], "b")):
        ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(-37, 5), textcoords="offset points",
                    ha="left", va="baseline", fontsize=8, fontweight="bold", gid="panel-label")
    legend = ("Fig. 6 | One constant can be right on average and wrong for individual variants under structure. "
              "a, Known covariance: analytic rejection probability at a nominal 5e-8, relative to nominal, for held-out variants in quintiles of "
              "their loading on the three leading background eigenvectors, for frequency dispersion 0, 0.05 and 0.2. Blue circles, exact "
              "denominator; green squares, one calibration constant; vermillion triangles, four exact eigenvectors "
              "and a flat bulk. Points are means over 100 independent panels of 256 samples and error bars span the 5th to the "
              "95th percentile of the panels. b, Complete scans of 6,144 admixed people whose trait does not depend on ancestry: mean chi-square "
              "of common null variants in fifths of their squared correlation with ancestry. Orange circles, BOLT-LMM's infinitesimal test; "
              "light blue triangles, LDAK-KVIK; pink diamonds, HRATT; green squares, BOLT-style inf with the spectral denominator. "
              "Error bars show 95% Student t intervals over 25 panels. Without PCs REGENIE and linear regression reach 1.97 and 11.2 in the highest "
              "fifth, above the axis. Points are offset for visibility. Dashed lines mark nominal calibration. Archives 20261228-benchmark-suite "
              "and, for HRATT, 20261229-hratt-defaults.")
    return finish(destination, fig, "fig6_constant", legend,
                  ("panel", "setting", "method", "fifth", "mean", "low", "high"), records)


# ------------------------------------------------------------- Figure 7
def cost(destination=FIG):
    # Times are from the rounds with HRATT's present defaults. Peaks are from the quiet run: under memory pressure they read too low.
    quiet, runs = rows(SUITE / "cost/measurements.csv"), {}
    for k, column, source in ((0, "wall_seconds", rows(NOW / "cost/measurements.csv") + [r for r in quiet if r["program"] == "Exact LOCO"]),
                              (1, "peak_gib", quiet)):
        for r in source:
            runs.setdefault((k, r["program"].removesuffix(" again"), int(r["samples"])), []).append(float(r[column]))
    sizes = (1_000, 2_500, 5_000, 10_000, 20_000, 50_000, 100_000)
    methods = [("LDAK-KVIK", SKY, "v", "-", SKY, "#1f7fb0"), ("HRATT-HE", PINK, "D", "-", PINK, "#a4557f"),
               ("HRATT-REML", PINK, "D", (0, (3, 2)), "white", "#a4557f"), ("BOLT-style inf", GREEN, "s", "-", GREEN, "#00735a"),
               ("Exact LOCO", BLUE, "o", "-", BLUE, "#005a8c")]
    label = {"HRATT-HE": "HRATT", "HRATT-REML": "HRATT, REML"}
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH * MM, 58 * MM))
    fig.subplots_adjust(left=0.075, right=0.865, top=0.88, bottom=0.165, wspace=0.61)
    records = []
    for ax, k, text, title in zip(axes, (0, 1), "ab", ("Whole-process time", "Process peak memory")):
        ends = {}
        for name, color, marker, line, face, dark in methods:
            at = [n for n in sizes if (k, name, n) in runs]
            if at != list(sizes[:3] if name == "Exact LOCO" else sizes):
                raise ValueError(f"unexpected sample sizes for {name}")
            part = [np.array(runs[k, name, n]) for n in at]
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
            ax.annotate(label.get(name, name), xy=(100_000, value), xytext=(5, y - to_points(value)), textcoords="offset points",
                        fontsize=6, ha="left", va="center", color=dark)
    legend = ("Fig. 7 | Time and memory of whole association scans at 20,000 variants on a 16 GiB workstation. "
              "a, Whole-process wall time against the number of samples, on log scales. b, Process peak resident "
              "memory. Blue triangles, LDAK-KVIK 7.01; pink diamonds, HRATT by default (filled, solid) and "
              "with REML (open, dashed); green squares, BOLT-style inf; dark blue circles, exact LOCO, run to 5,000 "
              "samples. Points are medians of three fits in fresh processes with one requested thread (five for the peaks at 100,000 "
              "samples), and error bars span the observed range. HRATT has twice as many fits by default. Panels of different "
              "sizes are different realizations. The times of HRATT, LDAK-KVIK and BOLT-style inf are from the archive 20261229-hratt-defaults, "
              "the exact scan's and all peaks from 20261228-benchmark-suite, where HRATT had five folds.")
    return finish(destination, fig, "fig7_cost", legend, ("panel", "program", "samples", "fits", "median", "min", "max"), records)


# ------------------------------------------------------------ Figure S2
def kept(x, h2, folds):
    """Signal of k-fold scores over in-sample scores, with x = n h2 / independent segments (Daetwyler et al. 2008)."""
    explained = lambda x: h2 * x / (1 + x)
    return (1 - explained(x)) / (1 - explained(x * (1 - 1 / folds)))


def crossfit(destination=FIG):
    people, segments, h2 = 6_144, 2_650, .4
    here = people * h2 / segments
    observed = {(r["design"], r["trait"], r["program"]): [float(r[f"signal_ratio{e}"]) for e in ("", "_lo", "_hi")]
                for r in rows(NOW / "programs/contrasts.csv")
                if r["covariates"] == "pcs" and r["reference"] == "HRATT, in-sample"}
    fig, ax = plt.subplots(figsize=(WIDTH * MM, 62 * MM))
    fig.subplots_adjust(left=0.095, right=0.82, top=0.95, bottom=0.165)
    grid = np.geomspace(.1, 10, 201)
    records = []
    for h, color, ls in ((h2, PINK, "-"), (.1, GREY, (0, (3, 2)))):
        for folds in (10, 5):
            y = kept(grid, h, folds)
            ax.plot(grid, y, color=color, ls=ls)
            records += [("predicted", f"h2 {h:g}", folds, f"{x:.4f}", f"{v:.5f}", "", "") for x, v in zip(grid[::20], y[::20])]
    for text, y, dark in (("Ten folds, h² = 0.4", kept(10, h2, 10), "#a4557f"), ("Five folds, h² = 0.4", kept(10, h2, 5), "#a4557f"),
                          ("Either, h² = 0.1", (kept(10, .1, 10) + kept(10, .1, 5)) / 2 + .0008, MUTED)):
        ax.annotate(text, (10, y), xytext=(4, 0), textcoords="offset points", va="center", fontsize=6, color=dark)
    designs = (("unrelated", "o"), ("siblings", "s"), ("admixed", "^"))
    for k, (design, marker) in enumerate(designs):
        for j, trait in enumerate(("polygenic", "sparse")):
            for folds, program, face in ((5, "HRATT, 5 folds", "white"), (10, "HRATT", PINK)):
                value, low, high = observed[design, trait, program]
                x = here * 1.09 ** (2 * k + j - 2.5)
                ax.errorbar(x, value, yerr=[[value - low], [high - value]], color=PINK, marker=marker, mfc=face, ms=3.4,
                            mew=0.7, lw=0.5, capsize=1.2, capthick=0.5)
                records.append(("observed", f"{design}, {trait}", folds, f"{here:.4f}", *(f"{v:.4f}" for v in (value, low, high))))
    ax.axvline(3, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.annotate("400,000 people\nwith h² = 0.4", (3, .9412), xytext=(3, 0), textcoords="offset points", fontsize=6, color=MUTED, va="bottom")
    ax.set_xscale("log")
    ax.set_xlim(.1, 10)
    ax.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylim(.94, 1.002)
    ax.set_xlabel("Information per independent segment (people × h² / segments)")
    ax.set_ylabel("Signal relative to in-sample scores")
    ax.legend([Line2D([], [], color=INK, marker=m, mfc="white", ms=3.4, ls="none") for _, m in designs],
              ["Unrelated", "Siblings", "Admixed"], loc="lower left", handletextpad=0.2, borderaxespad=0.2)
    legend = ("Supplementary Fig. 2 | What cross-fitting costs. Signal of cross-fitted relative to in-sample scores against people x h2 / independent segments. "
              "Lines, prediction from the accuracy of a score trained on fewer people, for a heritability of 0.4 (pink, solid) and 0.1 "
              "(grey, dashed). Symbols, HRATT with ten (filled) and five folds (open) on 25 panels of 6,144 people. Circles, unrelated "
              "people; squares, siblings; triangles, admixed people. In each pair the polygenic trait is on the left and the sparse trait "
              "on the right. Error bars show 95% confidence intervals from a jackknife over panels. Symbols are offset around the common value 0.93. "
              "The dashed vertical line marks 400,000 people. Archive 20261229-hratt-defaults.")
    return finish(destination, fig, "figS2_crossfit", legend, ("kind", "setting", "folds", "information", "value", "ci_low", "ci_high"), records)


def main():
    style()
    # Validate the complete set before replacing a single paper figure.
    FIG.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=FIG) as tmp:
        stage = Path(tmp)
        files = [f for draw in (overview, programs, effects, rare, weights, constant, cost, crossfit) for f in draw(stage)]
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
