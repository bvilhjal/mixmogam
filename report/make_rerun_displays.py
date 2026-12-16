#!/usr/bin/env python
"""Render the November rerun's PGEN comparison; make_paper_figures.py draws its sample ladder."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

from make_scalability_displays import REPORT, ROOT

RUN = ROOT / "benchmarks/results/20261119-dev5-rerun"
READERS = {"native": "Direct PGEN", "packed": "Packed blocks", "int8": "Int8 blocks"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(name, archive):
    path = RUN / name
    if sha256(path) != archive["files"][name]["sha256"]:
        raise ValueError(f"Changed benchmark record: {name}")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def pgen_table(rss, timing):
    observed = {(r["reader"], int(r["rep"])): int(r["peak_rss_bytes"]) for r in rss}
    expected = {(mode, rep) for mode in READERS for rep in (1, 2, 3)}
    if len(observed) != len(rss) or observed.keys() != expected:
        raise ValueError("Unexpected PGEN memory repetitions")
    timed = [r for r in timing if r["workload"] == "pgen" and r["case"] == "highn-file"]
    if sorted(r["mode"] for r in timed) != sorted(READERS) or any(
        int(r["repetitions"]) != 3 for r in timed
    ):
        raise ValueError("Unexpected PGEN timing repetitions")
    seconds = {r["mode"]: float(r["rerun_median_s"]) for r in timed}
    rows = []
    for mode, label in READERS.items():
        mib = [observed[mode, rep] / 2**20 for rep in (1, 2, 3)]
        rows.append(f"{label} & {seconds[mode]:.3f} & {median(mib):.1f} & "
                    rf"{min(mib):.1f}--{max(mib):.1f} \\")
    path = REPORT / "tables/rerun_pgen_rss.tex"
    path.write_text("\n".join(rows) + "\n")
    return path


def main():
    archive_path = RUN / "manifest.json"
    archive = json.loads(archive_path.read_text())
    inputs = ("memory-rss/pgen-rss.csv", "scalability/timing_comparison.csv")
    rss, timing = (read_csv(name, archive) for name in inputs)
    outputs = [pgen_table(rss, timing)]
    generator = Path(__file__).resolve()
    style_source = generator.with_name("make_scalability_displays.py")
    manifest = {
        "package_version": archive["package_version"],
        "benchmark_code_commit": archive["benchmark_code_commit"],
        "input_sha256": {
            str(path.relative_to(ROOT)): sha256(path)
            for path in (archive_path, generator, style_source, *(RUN / name for name in inputs))
        },
        "output_sha256": {str(path.relative_to(ROOT)): sha256(path) for path in outputs},
    }
    (REPORT / "rerun_display_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
