# Research report

The report is a [paper](mixmogam_report.pdf) of 21 pages and a
[supplement](mixmogam_supplement.pdf) of 41 pages, built from
[mixmogam_report.tex](mixmogam_report.tex) and
[mixmogam_supplement.tex](mixmogam_supplement.tex). The
[design notes](../docs/design.md) describe the methods as implemented and the
[changelog](../CHANGELOG.md) the release history.

The paper presents HRATT, a two-step test with cross-fitted scores. It asks whether
such a test can report unbiased effects, hold for the individual variant, and
handle sampling weights and case-control outcomes, and what that costs. It compares HRATT with
LDAK-KVIK, BOLT-LMM, REGENIE, fastGWA and SAIGE on the same files. The
supplement holds the methods in full (S1), four identities (S2), the
evaluation design (S3), the full results (S4), the precedent for each part of
HRATT (S5), open questions (S6) and the evidence table (S7).

**Table 1. Evidence for the displays.** The archives are directories under
`benchmarks/results/`. The first is the
[benchmark suite](../benchmarks/results/20261228-benchmark-suite/README.md) of
28 December 2026, `20261228-benchmark-suite`. HRATT's results come from the repeat of its runs with the present defaults,
[`20261229-hratt-defaults`](../benchmarks/results/20261229-hratt-defaults/README.md), which has the same folders.

| Display | Shows | Archive |
|---|---|---|
| Figure 1 | How HRATT works and what it changes | Schematic |
| Figure 2, Tables S2–S5 | Calibration and signal of HRATT and the official programs | Suite, `programs/` |
| Figure 3, Tables S6 and S12 | Effects, and what cross-fitting changes | Suite, `programs/` and `followups/` |
| Figure 4, Table S9, Section S4.8 | Rare variants when variance follows ancestry, and heavy tails | Suite, `programs/`, and [`20261228-rank-normal`](../benchmarks/results/20261228-rank-normal/README.md) |
| Figure 5, Tables S10, S13 and S14 | Weighted and case-control tests | Suite, `followups/` and `programs/` |
| Figure 6, Tables S1 and S8 | What one constant does to variants that follow structure | Suite, `geometry/` and `programs/` |
| Table 2, Section 3.6 | Known genes on the RegMap panel | Suite, `atwell/`, and [`20261017-atwell-controls`](../benchmarks/results/20261017-atwell-controls/README.md) for the scan of log₁₀ values |
| Figure 7, Section S4.6 | Time and memory from 1,000 to 100,000 people | `20261229-hratt-defaults`, `cost/`. The peaks of memory and the exact scan are from the suite, `cost/` |
| Figure S1 | The four tests of the package | Schematic |
| Figure S2, Table S7 | Predicted and observed cost of cross-fitting | Suite, `programs/` |
| Section S4.9, Tables S19 and S20 | HRATT's defaults in the protocols and now, HE against REML | Suite, `20261229-hratt-defaults`, and [`20261229-ten-folds`](../benchmarks/results/20261229-ten-folds/README.md) for REML with ten folds |
| Section S4.2 | The exact scan against GCTA | Suite, `anchor/` |
| Section S4.3 | Accuracy of the variance estimators | Suite, `estimators/` |
| Section S4.5 | Compressed scores, shared fits and disk-backed products | Suite, `scalability/` |
| Section S4.7 | How much variance a chromosome carries, sparse case-control tests, working memory | [`20261220-dev13-checks`](../benchmarks/results/20261220-dev13-checks/README.md) |

[benchmarks/README.md](../benchmarks/README.md) gives the command behind each
archive. Other archives from earlier versions stay in the repository with their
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
