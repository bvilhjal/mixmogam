# Research report

The report is a [paper](mixmogam_report.pdf) of 20 pages and a
[supplement](mixmogam_supplement.pdf) of 56 pages, built from
[mixmogam_report.tex](mixmogam_report.tex) and
[mixmogam_supplement.tex](mixmogam_supplement.tex). The
[design notes](../docs/design.md) describe the methods as implemented and the
[changelog](../CHANGELOG.md) the release history.

Section 3.8 and Supplementary Section S4.17 add
[paired checks with 2.3.0.dev13](../benchmarks/results/20261220-dev13-checks/README.md).
Section 3.3 and Supplementary Sections S1.11 and S4.18 add the
[rank transform and the marker-specific variance](../benchmarks/results/20261228-rank-normal/README.md)
of 2.3.0.dev15, tested on rare variants. The earlier experiments retain their original software versions. Their
binary results predate conditional enumeration and the called-sample refit.
For Figure 5b,c, the pooled rates are unchanged. Approximate
95% intervals now use variation across 30 independent panels. The earlier
Wilson intervals treated variants as independent. Figure 5a shows residual
bias under outcome selection even with cross-fitted scores.

The paper asks three questions about mixed-model association under population
structure: when one calibration constant is enough for an approximate test
denominator, how much of a test's miscalibration comes from an omitted
environmental mean, and whether a two-step test with cross-fitted polygenic
scores (HRATT) stays calibrated with case-control outcomes and sampling
weights. Its sections are Introduction, Methods, Results and Discussion; the
Discussion lists eight limitations and four lines of further work.

**Table 1. Evidence for the main displays**

| Paper display | Shows | Evidence |
|---|---|---|
| Figure 1 | The four methods' predictors, variance fits and test denominators | Schematic |
| Table 1 | The six experiments: data, replication and what was measured | |
| Figure 2, Table S1 | Rejection rates by structure-loading quintile for the exact, one-constant and rank-4 denominators | `20261003-manuscript-geometry` |
| Figure 3 | Calibration and QTL signal on matched panels with LD | `20261006-phensim-kvik-dev6` |
| Figure 4 | Rare variants: null rejection by ancestry, the null tail and detection, with and without the rank transform and the marker-specific variance | `20261228-rank-normal` |
| Figure 5 | HRATT's tails under selection, effect bias with and without cross-fitting, ancestry-specific genotype distributions | `20261005-hratt-weights-binary`, `20261006-hratt-followups` |
| Table 2 | Seven prespecified trait–gene pairs on the RegMap panel, four methods | `20261017-atwell-controls` |
| Figure 6 | Fit time and process peak memory from 1,000 to 100,000 samples | `20261119-dev5-rerun` |

On the RegMap panel exact LOCO, BOLT-style inf, HRATT and OLS with ten PCs
recovered six of seven prespecified trait–gene pairs covering five of six
distinct genes (RPM1 occurs twice). All missed MOT1 on the raw scale. The
abstract keeps the two failed criteria of the follow-up validation. At
100,000 samples and 20,000 variants, three fresh fits gave median peaks of
2.52 GiB for HRATT-HE and 3.68 GiB for BOLT-style inf (mixmogam); the single
HRATT-REML fit peaked at 3.10 GiB ([Figure 6](figures/fig6_cost.pdf);
[rerun evidence](../benchmarks/results/20261119-dev5-rerun/README.md)).

The supplement numbers its sections, figures, tables and equations with the
prefix S. It holds the supplementary methods (S1), three identities (S2), the
evaluation design in full (S3), the supplementary results (S4), the relation
to earlier work (S5), six research priorities (S6) and the evidence table,
software and reproducibility notes (S7). The prespecified validations of
case-control outcomes and sampling weights are in S1.9 and S4.10, and those
of cross-fitted scores and covariate-specific genotype distributions in
S1.10 and S4.11. Section S4.13 reports the 29 October reruns with
`2.0.0.dev8` at commit `d550c412`, in which the confounded calibration fits
and four Atwell HRATT scans had non-converged stages. Their
[evidence bundle](../benchmarks/results/20261029-report-evidence/README.md)
holds the selected raw measurements, per-fit convergence diagnostics and
source and input identities.

Section S4.14 reports the 19 November scalability study of 2.3.0.dev4.
Starting from a saved HRATT fit, the scan of 1,024 variants in 500,000
samples took 0.565 s with direct PGEN scoring and 1.650 s with the faster
dense reader, including TSV output. Table S22 gives the panel sizes and
paired timings, Figure S5 where direct PGEN scoring and Mailman products gain
or lose time, and Figure S6 BOLT operator passes, Gram rebuilds and binary
peak memory. Table S23 (Section S4.15) compares peak RSS across three PGEN
readers for the 500,000-sample scan from a saved fit.
[Repetition records and reproduction commands](../benchmarks/results/20261119-scalability/README.md)

[![Figure S5. Measured speed ratios by PGEN sparsity and Mailman product width.](figures/scalability_products.png)](figures/scalability_products.pdf)

[![Figure S6. Genotype passes, Gram rebuilds and binary scan memory.](figures/scalability_work.png)](figures/scalability_work.pdf)

The [December rerun](../benchmarks/results/20261216-dev11-rerun/README.md)
uses 2.3.0.dev11 and LDAK 6.3. Section S4.16 gives the matched replay,
weighted and binary checks, and exact-solver comparison. Figures S7 and S8
show individual timing and memory repeats. Table S24 reports paired
null calibration with randomized and built-in ancestry PCs.

Table S25 gives the detection and null rejection rates on held-out
panels. At a common target error rate, the adaptive BOLT-style test
detected more targets than HRATT-REML under independence. With LD,
the paired interval included zero. The same section shows how a
correction based on chromosome size can become conservative when
effects cluster, and measures step 2 working allocations separately
from the memory of the whole process.

Each result keeps the package version it ran with. The earlier phensim,
HE/REML and 20,000-variant results are 2.0.0.dev6 reruns on the archived
inputs (the cross-fitted 20,000-variant fits again on 7 October, after their
genotype products were threaded), each timed fit waiting for a one-minute load
average below 5. Timings across days include host-condition differences.
Runs archived before HRATT was named keep its earlier name, so archive IDs
containing `kvik` (for example `20261006-phensim-kvik-dev6`) hold mixmogam's
HRATT runs; any external-program outputs inside them are provenance only.

**Table 2. Evidence by archive and workload** (Table S28 of the supplement groups the evidence by level)

| Evidence | Archive under `benchmarks/results/` | Interpretation |
|---|---|---|
| Known-covariance denominator experiment | `20261003-manuscript-geometry` | New analytic and simulated conditional calibration; separate calibration/audit variants |
| Matched phensim simulations | `20261003-phensim-kvik`; rerun `20261006-phensim-kvik-dev6` | 288 mixmogam method runs; six independent panels per cell, verified inputs, LD and population/environmental structure |
| Moderate workload extension | `20261003-phensim-kvik-n2000`, `-n4000`; reruns `20261006-phensim-kvik-dev6-n2000`, `-n4000` | Two timing replicates per cell; sample and marker counts increase together |
| HAPNEST-model association extension | `20261003-hapnest-kvik-n10000`, `-n50000`; reruns `20261006-hapnest-kvik-dev6-n10000`, `-n50000` | One realization per cell, fixed 12,000 markers; feasibility and resources, not precise calibration |
| Variance fitting and computational efficiency | `20261003-kvik-efficiency`, `20261003-kvik-he-efficiency`; rerun `20261006-kvik-he-dev6` | Paired implementation comparison and a separate HE/REML comparison; changing the estimator is distinct from optimizing it |
| Explicit parallelism and memory | `20261003-kvik-parallel`, `20261003-kvik-cache` | Full 12K fits and numerical audits; optional parallel paths preserve model order but can change rounding |
| Exact 20K workload | `20261003-hapnest-kvik-n50000-m20000`, `20261003-kvik-20k`; reruns `20261006-kvik-20k-dev6`, `20261007-kvik-20k-crossfit-gemm` | Verified 50K-by-20K inputs; three timings per setting, two biological realizations; the reruns add in-sample-score fits, int8 versus two-bit storage fits, and cross-fitted fits with threaded genotype products |
| Superseded reruns and same-day checks | `20261004-*-dev5`, `20261005-*-e4089d8`, `20261004-same-day-dev4-dev5`, `20261005-same-day-dev5-e4089d8`, `20261006-same-day-e4089d8-dev6` | 2.0.0.dev5 and e4089d8 reruns kept as provenance; same-day checks separate code from host conditions |
| Simulator resource experiment | `20261003-hapnest-simulator` | Provenance-labelled summaries from phensim; full snapshots in that sibling repository |
| Initial software review | `20261003-critical-review` | Numerical and input contracts, installed-artifact checks, bounded allocation measurement |
| Work reduction in 2.0.0.dev5 | `20261004-efficiency-paired`, `20261004-slq-defaults` (rerun `20261005-slq-defaults-e4089d8`), `20261004-same-day-dev4-dev5` | Paired dev4/dev5 fits on five workloads, two repetitions on a loaded host; Lanczos steps and probes against dense REML on six panels |
| Genotype streaming without projection | `20261005-efficiency-paired-hratt`; steps `20261004-genotype-streaming`, `20261004-gram-cache`, `20261004-packed-calls` | dev5 against commit d51b4c3 on every path and HRATT-HE at 10K samples and 10K-80K markers, three repetitions gated on host load; the step archives pair each change with its predecessor |
| Case-control outcomes and sampling weights | `20261005-hratt-weights-binary` | Prespecified simulation: 30 null and 10 mixed replicates per cell, six selection scenarios, prevalence 1-20%, Fst 0 and 0.05 |
| Cross-fitted scores and covariate-specific genotype distributions | `20261006-hratt-followups` | Prespecified validation on the same samples plus Fst 0.05 cells with and without 10 PCs; 660 cases |
| Built-in-PC equivalence rerun | `20261008-hratt-followups-builtin-pcs` | The S4 cells re-run with `mixmogam.pca.principal_components`, the exact SVD of the same thinned panels, replacing the driver's randomized iteration; 130 cases, calibration matches within Monte Carlo error |
| Known major genes on real data | `20261017-atwell-controls` | Prespecified positive controls on the bundled RegMap panel and Atwell phenotypes, four methods; A1 failed (MOT1 on raw values), A2 passed; log-scale and HRATT-convergence follow-ups are exploratory |
| Genome-scale suite rework | `20261025T135258Z-scale-study`, map in [`benchmarks/DESIGN.md`](../benchmarks/DESIGN.md) | 308 fits under a prespecified plan: configuration invariance (bitwise), the Gram-cache budget cliff, type-I error/power/effect attenuation with intervals, and the pure NumPy fallbacks' cost; the confounded cells exposed a non-convergence the variational methods hit and the exact and BOLT-style inf (mixmogam) paths do not |
| Panel-cost decomposition | `20261025T190534Z-scaling-ladder`, `-t4` | At fixed variants, ten times more samples took HRATT-HE 7.0 times and BOLT-style inf (mixmogam) 17.3 times as long (iteration counts grow too); short-range LD needed fewer HRATT sweeps (4 against 8-10) than HAPNEST's; early-October timings are not comparable (HRATT-HE 27.2 s now against 43.9 s archived, with older code and other host conditions) |
| Covariates under confounding | `20261025T201718Z-kvik-covariates-small`, `-large` | With three ancestry PCs mixmogam methods converge and agree; without them the variational fits do not converge while exact and BOLT-style inf (mixmogam) stay near calibration |
| Speed branch and its review | `20261026-hratt-speed-review` | Nine changes (Gram packing and joint build, column-major narrow fits, compiled corrections, one-pass preparation, held-out predict, stacked HE-alpha GEMM, adaptive Lanczos `slq_tol`, `cv_tol`, spinning workers): 16-configuration equivalence with no decision changed, full suite green, paired A/B 1.33-1.64x |
| Sample-size scaling | `20261026T161500Z-kvik-sample-scaling` | Fixed m = 20,000, n = 1,000 to 50,000, one run per size: both HRATT paths approximately linear in n (local exponents 0.85 and 0.97) with bounded sweep counts, BOLT-style inf (mixmogam) superlinear (1.21; CG iterations 10 to 22), exact run only to n = 2,500 (2.1 to 9.8 s; its dense factorizations scale as n^3); in that 26 October run (master `798518e5`, before dev8) single runs at n = 50,000 took 13.6 s (HRATT-HE), 24.2 s (HRATT-REML) and 47.0 s (BOLT-style inf (mixmogam)); the dev8 ladder gives 13.25, 22.94 and 45.10 s |
| dev8 package reruns | [`20261029-report-evidence`](../benchmarks/results/20261029-report-evidence/README.md) | Compact copied evidence for the 100K sample ladder and repetitions, paired 50K HRATT fits, scale/calibration and Atwell reruns; full inputs and worker output remain local |
| 2.3.0.dev4 scalability | [`20261119-scalability`](../benchmarks/results/20261119-scalability/README.md) | Paired compute and reader comparisons on warm synthetic panels, binary peak RSS and numerical checks. Cold chromosome scans and genome-wide fits at 500,000 samples remain open. |
| 2.3.0.dev5 benchmark rerun | [`20261119-dev5-rerun`](../benchmarks/results/20261119-dev5-rerun/README.md) | Timings, process peak RSS and numerical checks on the matched synthetic workloads and Atwell panel. Table S23 uses separate fresh-process RSS measurements. |
| 2.3.0.dev11 benchmark rerun | [`20261216-dev11-rerun`](../benchmarks/results/20261216-dev11-rerun/README.md) | Matched LDAK-KVIK replay, exact solver pairs, large-panel timings and sampling-weight and case-control checks on the archived inputs. |
| 2.3.0.dev13 checks | [`20261220-dev13-checks`](../benchmarks/results/20261220-dev13-checks/README.md) | Paired detection, LOCO sensitivity with unequal groups, sparse-test eligibility and step 2 working memory. |
| Rank transform and marker variance in HRATT | [`20261228-rank-normal`](../benchmarks/results/20261228-rank-normal/README.md) | False associations with t₅ residuals, null rejection by ancestry, detection, a deep null tail, expression traits and known *Arabidopsis* genes. Known ancestry, haplotypes from two chromosomes. |
| Development release validation | `20261003-release-dev4`, `20261004-release-dev5` | Test suites, installed package checks and document verification for each release |
| Historical structure scan | `20261003T081812Z-structure-calibration` | Diagnostic patterns from the earlier implementation |
| Historical environmental and LD-block experiments | `20261003T122520Z-sim-study` | QTL-free blocks contain polygenic effects; their detections are not a strict-null false-positive rate |
| Historical timing and large-sample checks | `20261002T200925Z`, `20261003T001500Z-sim-study-large` | Internal comparisons with workload and measurement limitations |

## Reproduce the denominator experiment

The known-covariance experiment isolates the denominator with exact leading
eigenvectors, without production GWAS fitting, randomized spectral
approximation or reference programs. It uses three fixed genotype panels with
2,000 phenotype replicates each; extreme-tail probabilities are analytic and
Monte Carlo uncertainty at 1% is computed across replicates.

From the repository root, with NumPy and SciPy installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python benchmarks/denominator_geometry.py --output /tmp/mixmogam-geometry-rerun
```

The output directory must not already exist. The driver checks direct against
spectral algebra, disjoint calibration/audit sets, and simulated against
analytic rejection probabilities, and records seeds, versions, genotype hashes
and its source snapshot. On macOS it needs AC power with Low Power Mode off.
The archive used `2.0.0.dev1` at commit `729c8532`. (The 20K archive records
its timed code as `2.0.0.dev3` with uncommitted optimizations frozen in full;
its computational modules match `2.0.0.dev4`.)

## Rebuild the paper and the supplement

The paper and supplement retain the version that produced each result.
The December comparison uses the archived LDAK 6.3 binary as a reference.

From the repository root, use Tectonic and Poppler's `pdfinfo` with the
checked-in tables and figures.

```sh
python report/make_report_manifest.py --rebuild-pdf
```

The two documents cite each other by number, so the builder compiles the
paper, the supplement and the paper again, and stops on an undefined
reference in either.

The default checks that the package version matches the latest dated
changelog entry. For a newer development version, install the Python
`packaging` library and add `--unreleased`. That mode also requires an
`[Unreleased]` section.
The manifest records the working version and the last release separately.

To regenerate the paper's Figures 2 to 6 and the November and December
supplementary displays, run these Matplotlib generators before the build.
Figure source data are under `figures/source_data/`. The tested print environment is pinned in
[requirements-figures.txt](requirements-figures.txt) for Python 3.10.
It uses Arial and the publication-figure kit from the sibling `agent-skills`
checkout (tested at `c0b172ea77746854ce1ba7f2abd3b8512ec686cb`) or the
directory named by `FIGKIT`. The supplementary generators require this kit.
Set `PROOFS` to a separate directory for the main paper's print, greyscale
and deuteranopia proofs and Excel source data.

```sh
python report/make_paper_figures.py
python report/make_figures.py
python report/make_phensim_figures.py --figures-only
python report/make_scalability_displays.py
python report/make_rerun_displays.py
python report/make_dev11_displays.py
```

`make_paper_figures.py` draws at 135 mm in Arial and, where the
`agent-skills` checkout is beside this one, refuses to save a figure that
fails its print checks.

To regenerate the other displays from their own archives, use the following
scripts with matplotlib available. The HAPNEST input requirements are
documented below.

```sh
python report/make_phensim_figures.py
python report/make_efficiency_tables.py
python report/make_dev5_tables.py
python report/make_streaming_tables.py
python report/make_weights_binary_tables.py
python report/make_followup_tables.py
python report/make_atwell_table.py
python report/make_dev8_benchmark_tables.py
```

For Table S18, `make_followup_tables.py` reads relative bias and Monte Carlo
SE from F1 for the stated estimand and mean QTL statistics from the 90
mixed-case summaries. It checks all ten replicate identities per cell and
hashes the summaries alongside `criteria.json` and `aggregate.csv`. Table S19
uses the pooled null counts and rates for 30 replicates per cell.

Figures and tables must stay beside the LaTeX source. The figure script reads
the archived CSVs and renders only mixmogam's methods; each `make_*` script
writes a `*_manifest.json` with its input and output hashes. The earlier
association results used mixmogam `2.0.0.dev2` at `db232216`, with phensim
extensions frozen per archive. Large-n BED inputs were kept local and out of
Git, with hashes, generating references and seeds retained. We regenerated
and verified the 50,000-sample HAPNEST panels for the December run.
`make_phensim_figures.py` verifies reused archive files before rendering.
Use `--figures-only` to regenerate Figures S1 and S4 from the checkout.
The full command also rebuilds the HAPNEST tables and needs the BED inputs
at the archived paths. A public checkout requires the panels to be
regenerated for that step.
For the HAPNEST dev6 reruns, read `rerun.json` (`original_args`) and each
panel's `case.json` for the generation settings. The `args` in
`environment.json` record rerun command defaults, including an unused
800-sample panel. The actual panels had 10,000 or 50,000 samples and
12,000 markers.

We rebuilt both HAPNEST tables from the archived records and verified
75 reused inputs at each sample size against `rerun.json`. Both tables
matched the previous versions byte for byte. The primary matched case
was regenerated independently and all mixmogam methods' p-values agreed
exactly.

`report_manifest.json` records the date on the paper, the package
version checked against the changelog, and the versions used for the
archived benchmarks. It hashes both PDFs, their LaTeX sources and displays,
the benchmark manifests, and associated documentation and generators. Use
the same build command without `--rebuild-pdf` to refresh those hashes
after a metadata or documentation change. It checks both PDFs and their
LaTeX inputs against the recorded build. Use `--rebuild-pdf` after editing
either document or its displays.

`report_manifest_20261017.json` preserves the hashes from the earlier
manuscript. `references.json` holds the verified bibliography identities
and lookup URLs.
