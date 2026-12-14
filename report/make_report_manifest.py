#!/usr/bin/env python
"""Build the manuscript and record its inputs, or refresh release metadata."""
import argparse
import datetime
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "report"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def update_report(rebuild_pdf, staging, *, unreleased=False):
    source = REPORT / "mixmogam_report.tex"
    tex = source.read_text()
    revision = re.search(r"^\\date\{([^\\}\n]+)", tex, re.MULTILINE).group(1)
    version_text = (ROOT / "mixmogam/__init__.py").read_text()
    version = re.search(r'^__version__ = "([^"]+)"', version_text, re.MULTILINE).group(1)
    changelog = ROOT / "CHANGELOG.md"
    history = changelog.read_text()
    release = re.search(r"^## \[([^\]]+)\] - (\d{4}-\d{2}-\d{2})$", history, re.MULTILINE)
    if unreleased:
        from packaging.version import Version

        dev = Version(version)
        if (not release or not dev.is_devrelease or dev <= Version(release.group(1))
                or "## [Unreleased]" not in history[:release.start()].splitlines()):
            raise SystemExit("Expected an [Unreleased] section and a development version newer than the latest release.")
    elif release is None or release.group(1) != version:
        raise SystemExit(f"The latest release in CHANGELOG.md must match the package version ({version}).")

    sources = [source]
    for path in re.findall(r"\\(?:tabinput|includegraphics(?:\[[^]]*\])?)\{((?:tables|figures)/[^}]+)\}", tex):
        sources.append(REPORT / path)
    inputs = [ROOT / name for name in (
        "CHANGELOG.md", "CITATION.cff", "README.md", "benchmarks/README.md", "benchmarks/DESIGN.md",
        "mixmogam/__init__.py",
        "benchmarks/results/20261029-report-evidence/README.md",
        "benchmarks/results/20261029-report-evidence/manifest.json",
        "benchmarks/results/20261119-scalability/README.md",
        "benchmarks/results/20261119-scalability/measurements.json",
        "benchmarks/results/20261119-scalability/timing_sources.zip",
        "benchmarks/results/20261119-dev5-rerun/README.md",
        "benchmarks/results/20261119-dev5-rerun/manifest.json",
        "report/README.md", "report/references.json",
        "report/report_manifest_20261017.json",
    )]
    inputs += list(REPORT.glob("make_*.py"))
    inputs += [p for p in REPORT.glob("*_manifest.json") if p.name != "report_manifest.json"]
    inputs = sorted(set(inputs + sources))
    if any(not path.is_file() for path in inputs):
        raise FileNotFoundError([str(p) for p in inputs if not p.is_file()])
    hashes = {str(p.relative_to(ROOT)): sha256(p) for p in inputs}
    source_hashes = {str(p.relative_to(ROOT)): hashes[str(p.relative_to(ROOT))] for p in sources}
    source_digest = hashlib.sha256(json.dumps(source_hashes, sort_keys=True).encode()).hexdigest()

    manifest_path = REPORT / "report_manifest.json"
    pdf = REPORT / "mixmogam_report.pdf"
    built_pdf = staging / pdf.name if rebuild_pdf else pdf
    if rebuild_pdf:
        subprocess.run(["tectonic", "--outdir", str(staging), source.name], cwd=REPORT, check=True)
        if any(sha256(ROOT / path) != digest for path, digest in source_hashes.items()):
            raise SystemExit("Manuscript inputs changed during the build. Rebuild the PDF again.")
    pdfinfo = subprocess.check_output(["pdfinfo", str(built_pdf)], text=True)
    pages = int(re.search(r"^Pages:\s+(\d+)", pdfinfo, re.MULTILINE).group(1))
    pdf_record = {
        "path": str(pdf.relative_to(ROOT)),
        "sha256": sha256(built_pdf),
        "pages": pages,
        "source_sha256": source_digest,
    }
    if not rebuild_pdf:
        previous = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
        if previous.get("pdf") != pdf_record:
            raise SystemExit("The PDF or its inputs differ from the last recorded build. Use --rebuild-pdf.")

    parent = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    scalability_path = REPORT / "scalability_display_manifest.json"
    scalability = json.loads(scalability_path.read_text())
    rerun_path = REPORT / "rerun_display_manifest.json"
    rerun = json.loads(rerun_path.read_text())
    manifest = {
        "revision": revision,
        "recorded_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "package_version": version,
        "unreleased": unreleased,
        "parent_commit": parent,
        "release_changelog": {"path": str(changelog.relative_to(ROOT)), "version": release.group(1),
                              "released_on": release.group(2)},
        "benchmark_package_version": "2.0.0.dev8",
        "benchmark_commit": "d550c41212fb4eca72858893d7ef7c6b89d4398a",
        "scalability_benchmark": {
            "implementation_version": scalability["implementation_version"],
            "implementation_commit": scalability["implementation_commit"],
            "manifest": str(scalability_path.relative_to(ROOT)),
        },
        "benchmark_rerun": {
            "package_version": rerun["package_version"],
            "commit": rerun["benchmark_code_commit"],
            "manifest": str(rerun_path.relative_to(ROOT)),
        },
        "pdf": pdf_record,
        "counts": {"figures": len(re.findall(r"\\begin\{figure\}", tex)),
                   "tables": len(re.findall(r"\\begin\{table\}", tex))
                   + len(re.findall(r"\\captionof\{table\}", tex))},
        "historical_manifest": "report/report_manifest_20261017.json",
        "historical_manifest_note": "Retained verbatim; its historical input hashes are not current-tree assertions.",
        "input_sha256": hashes,
    }
    staged_manifest = staging / manifest_path.name
    staged_manifest.write_text(json.dumps(manifest, indent=2) + "\n")
    if rebuild_pdf:
        built_pdf.replace(pdf)
    staged_manifest.replace(manifest_path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild-pdf", action="store_true", help="Compile the manuscript with Tectonic.")
    parser.add_argument("--unreleased", action="store_true", help="Record a development build after the last dated release.")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=REPORT) as staging:
        update_report(args.rebuild_pdf, Path(staging), unreleased=args.unreleased)


if __name__ == "__main__":
    main()
