#!/usr/bin/env python
"""Draw the December rerun from its archived measurements."""
import datetime
import hashlib
import json
import os
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "report"
ARCHIVE = ROOT / "benchmarks/results/20261216-dev11-rerun"
RUN = "20261216T063354Z-dev11-full-rerun"
sys.path.insert(0, os.environ.get(
    "FIGKIT", str(ROOT.parent / "agent-skills/skills/publication-figure")))
import figkit as fk  # noqa: E402


def hashes(paths):
    return {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in paths}


def save(fig, stem, legend, panels):
    path = REPORT / "figures" / f"{stem}.pdf"
    fk.panels(fig, "ab")
    fk.save(fig, path, legend=legend, proofs=False)
    workbook = path.parent / "source_data" / f"{stem}.xlsx"
    with pd.ExcelWriter(workbook, engine="xlsxwriter") as writer:
        writer.book.set_properties({"created": datetime.datetime(2026, 12, 16)})
        for panel, data in panels.items():
            data.to_excel(writer, sheet_name=panel, index=False)
    if os.environ.get("PROOFS"):
        proofs = Path(os.environ["PROOFS"])
        proofs.mkdir(parents=True, exist_ok=True)
        fk.save(fig, proofs / path.name, legend=legend, close=True)
    else:
        import matplotlib.pyplot as plt
        plt.close(fig)
    return [path, path.with_suffix(".legend.md"), workbook]


def cohort(raw):
    methods = (("hratt-he", "HRATT-HE", "#CC79A7", "D"),
               ("ldak-kvik", "LDAK-KVIK", "#D55E00", "^"),
               ("bolt-inf", "BOLT-style inf", "#009E73", "s"))
    fields = (("wall_seconds", "Wall time (s)"), ("peak_rss_gib", "Peak resident memory (GiB)"))
    fig, axes = fk.figure(135, height_mm=56, cols=2, pad_pt=5, wspace=0.16)
    panels = {}
    for letter, ax, (field, label) in zip("ab", axes, fields):
        panel = raw[["case", "method", field]].copy()
        panel["median"] = panel.groupby("method")[field].transform("median")
        panels[letter] = panel
        for position, (key, _, color, marker) in enumerate(methods):
            values = panel.loc[panel.method == key, field].to_numpy()
            ax.plot(position + np.array([-0.16, 0, 0.16]), values, linestyle="none",
                    marker=marker, markersize=3, markerfacecolor="white",
                    markeredgecolor=color, markeredgewidth=0.6)
            median = np.median(values)
            ax.plot([position - 0.25, position + 0.25], [median, median],
                    color=color, linewidth=0.85)
        ax.set_xticks(range(len(methods)), [method[1] for method in methods])
        ax.set_xlim(-0.45, 2.45)
        ax.set_ylabel(label)
    axes[0].set_yscale("log")
    axes[0].set_yticks([40, 80, 160, 320, 640], ["40", "80", "160", "320", "640"])
    axes[0].minorticks_off()
    axes[0].set_ylim(35, 715)
    return save(fig, "dev11_cohort", (
        "Fig. S7 | HRATT-HE had the shortest median wall time and LDAK-KVIK used "
        "the least median memory on one 100,000-sample panel. a, Whole-process "
        "wall time on a log scale. b, Peak resident memory. Open symbols show "
        "three repeats per method and horizontal lines mark medians. "
        f"The archive is {RUN}."), panels)


def solvers(raw):
    keys = ("cholesky", "tridiagonal")
    fields = (("fit_seconds", "Fit time (s)"), ("peak_rss_bytes", "Peak resident memory (GiB)"))
    fig, axes = fk.figure(135, height_mm=56, cols=2, pad_pt=5, wspace=0.16)
    panels = {}
    for letter, ax, (field, label) in zip("ab", axes, fields):
        values = raw[[f"{key}_{field}" for key in keys]].to_numpy()
        if field == "peak_rss_bytes":
            values = values / 2**30
        panels[letter] = pd.DataFrame(values, columns=keys).assign(repeat=raw.rep + 1)
        for offset, row in zip((-0.15, 0, 0.15), values):
            ax.plot(np.arange(2) + offset, row, marker="o", markersize=3,
                    markerfacecolor="white", markeredgecolor="#0072B2",
                    markeredgewidth=0.6, linewidth=0.6, color=fk.MUTED)
        for position, median in enumerate(np.median(values, axis=0)):
            ax.plot([position - 0.24, position + 0.24], [median, median],
                    color="#0072B2", linewidth=0.85)
        ax.set_xlim(-0.4, 1.4)
        ax.set_xticks(range(2), ["Cholesky", "Tridiagonal"])
        ax.set_ylabel(label)
    return save(fig, "dev11_exact", (
        "Fig. S8 | Tridiagonal REML saved time in one of three timing pairs. "
        "a, Time within the GWAS call. b, Whole-process peak resident memory. "
        "Open circles show the timed runs, gray lines connect the pairs and "
        "blue crossbars mark medians. The same 3,000 people and 44,000 variants "
        f"were used throughout. The archive is {RUN}."), panels)


def main():
    fk.style()
    cohort_path = ARCHIVE / "n100k-measurements.csv"
    exact_path = ARCHIVE / "exact-solver-summary.csv"
    pc_path = ARCHIVE / "pca-followup-summary.csv"
    n100k, exact, pcs = (pd.read_csv(path) for path in (cohort_path, exact_path, pc_path))
    assert n100k.groupby("method").case.nunique().to_dict() == {
        "bolt-inf": 3, "hratt-he": 3, "ldak-kvik": 3}
    assert len(n100k) == 9 and n100k.fit_status.eq("ok").all()
    assert n100k.n.eq(100_000).all() and n100k.m.eq(20_000).all()
    assert len(exact) == 3 and exact.rep.is_unique and exact.changed_bonferroni.eq(0).all()
    assert len(pcs) == 6 and pcs.replicates.eq(30).all()
    outputs = cohort(n100k) + solvers(exact)
    table = REPORT / "tables/dev11_pcs.tex"
    table.write_text("".join(
        f"{r.trait} & {r.condition} & {r.mean_lambda_gc:.3f} ({r.lambda_mcse:.3f})"
        f" & {r.low_maf_rejection_ratio:.3f} " + r"\\" + "\n"
        for r in pcs.itertuples(index=False)
    ))
    inputs = [cohort_path, exact_path, pc_path, Path(__file__).resolve()]
    manifest = {"run_id": RUN, "input_sha256": hashes(inputs), "output_sha256": hashes(outputs + [table])}
    (REPORT / "dev11_display_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
