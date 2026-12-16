# December rerun with MixMoGAM 2.3.0.dev11

We replayed the archived benchmarks on 16 December 2026 using commit
`c5bf9198c60877d6938ff56980eef2793cb40897` and the archived LDAK 6.3 binary.
The [completion record](completion.json) covers the original rerun.
The [paper](../../../report/mixmogam_report.pdf) and
[supplement](../../../report/mixmogam_supplement.pdf) summarize selected
results from this rerun and the subsequent exact-solver comparison.

| Record | Workload and interpretation |
|---|---|
| [Matched association replay](matched-kvik-completion.json) | LDAK-KVIK reproduced its own p-values in 108 fits. Across 316 MixMoGAM fits, each method retained its own historical finite masks and Bonferroni sets. This compares each method to its archive. |
| [100,000-sample timings](n100k-measurements.csv) | Three fresh fits per method, one frozen quantitative trait and 20,000 markers. LDAK-KVIK wall time includes both steps. The table uses a replacement timing for the interrupted BOLT-style inf fit. |
| [50,000-sample HAPNEST results](hapnest-he-reml.csv) | Two panels, 12,000 markers each. Three timing repeats per method and panel. |
| [Paired release measurements](paired-release-measurements.csv) and [summary](paired-dev5-summary.csv) | Same host and inputs for 2.0.0.dev5 and 2.3.0.dev11. The [discovery comparison](paired-dev5-discovery-comparison.csv) records changes in association calls. |
| [Weighted and binary criteria](weighted-criteria.json) and [null summaries at 1%](null-calibration-first-30.csv) | The [completion record](weighted-completion.json) verifies all 570 cases. Two of seven original criteria passed. Null summaries use the same 30 panels per scenario. |
| [PCA follow-up](pca-followup-summary.csv) and [verification](pca-followup-verification.json) | Same panels, phenotypes and weights with randomized PCs and built-in exact PCs in 130 cases. The six summaries shown are from the S4 ancestry-dependent null. |
| [Exact solver pairs](exact-solver-summary.csv) and [numerical agreement](exact-solver-verification.json) | Three fresh-process timing pairs and one warmup per solver. The [protocol](exact-solver-protocol.json) gives the input hashes, seeds and thread settings. The [log](exact-solver-launch.log) gives host and power readings. |

We requested one thread per fit in the large-panel and exact-solver
comparisons. Timings reflect variable host load. For the solver comparison,
the Mac reported 67 W at launch and 45 W at completion while on AC power.
The published [environment record](run-environment.json) retains software
versions, source identities and thread settings. The full local archive,
including panels, commands, logs and association outputs, is at
`/Volumes/Extreme SSD/Datasets/mixmogam/benchmarks/results/20261216T063354Z-dev11-full-rerun`.
Some records in this bundle refer to files on that archived APFS volume.

From the repository root, run `python report/make_dev11_displays.py` with
Matplotlib, pandas, XlsxWriter and the publication-figure kit to regenerate
the figures and PCA table from this bundle. See the [report build
instructions](../../../report/README.md#rebuild-the-paper-and-the-supplement).
