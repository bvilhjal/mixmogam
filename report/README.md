# Research report

The report is a [paper](mixmogam_report.pdf) of 21 pages and a
[supplement](mixmogam_supplement.pdf) of 36 pages, built from
[mixmogam_report.tex](mixmogam_report.tex) and
[mixmogam_supplement.tex](mixmogam_supplement.tex). The
[design notes](../docs/design.md) describe the methods as implemented and the
[changelog](../CHANGELOG.md) the release history.

The paper asks what one calibration constant does to individual variants,
whether a two-step test can report unbiased effects, and how such a test should
handle sampling weights and case-control outcomes. It compares mixmogam with
LDAK-KVIK, BOLT-LMM, REGENIE, fastGWA and SAIGE on the same files. The
supplement holds the methods in full (S1), three identities (S2), the
evaluation design (S3), the full results (S4), the precedent for each part of
HRATT (S5), open questions (S6) and the evidence table (S7).

**Table 1. Evidence for the displays.** The archives are directories under
`benchmarks/results/`. The first is the
[benchmark suite](../benchmarks/results/20261228-benchmark-suite/README.md) of
28 December 2026, `20261228-benchmark-suite`.

| Display | Shows | Archive |
|---|---|---|
| Figure 1 | The four methods and why the denominator matters | Schematic |
| Figure 2, Table S1 | Rejection by structure loading with a known covariance | Suite, `geometry/` |
| Figure 3, Tables S2–S10 | Calibration, signal, effects and false associations of official and own programs | Suite, `programs/` |
| Figure 4, Section S4.8 | Rare variants with the rank transform and the marker-specific variance | [`20261228-rank-normal`](../benchmarks/results/20261228-rank-normal/README.md) |
| Figure 5, Section S4.4 | Effects with cross-fitted scores, and weighted and case-control tests under selection | Suite, `followups/` |
| Table 2 | Known genes on the RegMap panel | Suite, `atwell/` |
| Figure 6, Section S4.6 | Time and memory from 1,000 to 100,000 people | Suite, `cost/` |
| Section S4.2 | The exact scan against GCTA | Suite, `anchor/` |
| Section S4.3 | Accuracy of the variance estimators | Suite, `estimators/` |
| Section S4.5 | Compressed scores, shared fits and disk-backed products | Suite, `scalability/` |
| Section S4.7 | How much variance a chromosome carries, sparse case-control tests, working memory | [`20261220-dev13-checks`](../benchmarks/results/20261220-dev13-checks/README.md) |

[benchmarks/README.md](../benchmarks/README.md) gives the command behind each
archive. Archives from earlier versions stay in the repository with their
sources, and no number in the report rests on them.

## Rebuild the paper and the supplement

Tectonic and Poppler's `pdfinfo` are needed. The scripts read archived records
and fit nothing. The figures need Matplotlib and Arial, with the tested environment in
[requirements-figures.txt](requirements-figures.txt).

```sh
python report/make_paper_figures.py
python report/make_suite_tables.py
python report/make_report_manifest.py --rebuild-pdf
```

The two documents cite each other by number, so the builder compiles the
paper, the supplement and the paper again, and stops on an undefined
reference. It also stops if a file of an archive differs from the hash in the archive's manifest,
or if the package version differs from the latest dated changelog entry. For a
newer development version, install `packaging` and add `--unreleased`.

`make_paper_figures.py` draws at 135 mm and writes the plotted values to
`figures/source_data/`. With the sibling `agent-skills` checkout, or the
directory named by `FIGKIT`, it refuses a figure that fails its print checks,
and `PROOFS=<dir>` adds greyscale and colour-blind proofs.

After a change that touches neither document nor its displays, run the builder
without `--rebuild-pdf` to refresh `report_manifest.json`, which hashes both
PDFs, their sources and the evidence. `report_manifest_20261017.json` keeps the
hashes of an earlier build. `references.json` holds the bibliographic records
against which the citations were checked.
