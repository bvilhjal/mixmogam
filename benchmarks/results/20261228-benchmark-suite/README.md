# The benchmark suite of 28 December 2026

HRATT's tests are calibrated in unrelated people, siblings and admixed samples, and for case-control
traits. Its effects are unbiased for the variant's own chromosome. It misses the target for power:
it keeps 93–98% of LDAK-KVIK's signal where we had asked for 98%, largely because it cross-fits its
scores. BOLT-style inf reproduces BOLT-LMM's infinitesimal test within 1%. For rare variants none of the
programs tested is calibrated when the residual variance follows ancestry or the trait has heavy tails,
and mixmogam's defaults are not either. At 100,000 people HRATT takes as long as LDAK-KVIK (48 s on one thread)
and 3.1 GiB of memory against 1.2. With the moment estimator it takes 25 s and 2.5 GiB.

HRATT ran with five cross-fitting folds here, its default at the time. The [repeat with ten](../20261229-ten-folds/README.md),
the default since 2.3.0.dev18, had the same calibration and 0.7–1.7% more signal for quantitative traits.
Its default also estimated the heritability by REML. Since 2.3.0.dev19 it uses Haseman–Elston regression, the arm HRATT-HE
here, unless strong structure remains after the covariates ([comparison](../20261229-hratt-defaults/README.md)).

## What each folder holds

| Folder | Question | Driver and protocol |
|---|---|---|
| `programs/` | mixmogam and six official programs on the same files: calibration, signal, detection, effects | [`programs.py`](../../programs.py), [plan](../../programs_plan.md) |
| `geometry/` | One calibration constant against the known covariance | [`denominator_geometry.py`](../../denominator_geometry.py) |
| `anchor/` | The exact scan against GCTA's `--mlma-loco` | [`gcta_anchor.py`](../../gcta_anchor.py), [plan](../../programs_plan.md) |
| `followups/` | Weighted and case-control tests under selection | [`hratt_followups.py`](../../hratt_followups.py), [plan](../../hratt_followups_plan.md) |
| `atwell/` | Known genes in seven *Arabidopsis* traits | [`atwell_controls.py`](../../atwell_controls.py), [plan](../../atwell_controls_plan.md) |
| `estimators/` | Haseman–Elston regression and Lanczos quadrature against exact solutions | [`hratt_he_validation.py`](../../hratt_he_validation.py), [`slq_defaults.py`](../../slq_defaults.py) |
| `cost/` | Time and memory from 1,000 to 100,000 people | [`program_cost.py`](../../program_cost.py), [plan](../../programs_plan.md#cost) |
| `scalability/` | Compressed scores, shared fits and disk-backed products | scripts in the folder |

## The claims

All criteria were fixed before the runs, in the two plans. A check whose interval crosses its limit is undecided.

**Table 1. Comparison with official programs**, 25 panels of 6,144 people per design

| | Claim | Criterion | Result | Checks |
|---|---|---|---|---|
| C1 | HRATT is calibrated with PCs and, in siblings, the known pairs | Mean null χ² 0.95–1.05 | 1.00–1.02 | 6 pass |
| C2 | HRATT has the power of LDAK-KVIK | Signal ratio at least 0.98 | 0.93–0.98 | 5 fail, 1 undecided |
| C3 | BOLT-style inf reproduces BOLT-LMM's infinitesimal test | Ratio of mean χ² 0.98–1.02 | 0.99–1.01 | 12 pass |
| C4 | HRATT's effects are unbiased | Slope 0.98–1.02 on whole-genome effects | 0.97 | 3 fail |
| C5 | Dropping the PCs shifts every program | Shift in mean null χ² above 0.053 | 0.00–0.53 | 2 pass, 4 fail |
| C6 | Heavy tails give every program false associations, and ranks remove them | Hits below 5 × 10⁻⁸ on the raw trait, none on ranks | 2–3, and none | 13 pass |
| C7 | HRATT is calibrated for case-control traits and has the power of REGENIE | As C1 and C2 | 0.99–1.03 | 6 pass, 2 undecided |
| C8 | Without PCs one constant is too small for variants that follow ancestry | Highest over lowest fifth below 0.95, and 0.90–1.10 with PCs | 0.87–1.02 | 8 pass, 3 undecided |

C4 had a poor target. Leaving a chromosome out removes chance correlation with the others, which
the whole-genome effects include. Against the effects of the variant's own chromosome, added after an
interim look, the slopes were 0.99–1.00.

The protocol added 25 panels of unrelated people because C2 was undecided there. Over 50 panels the ratio was
0.979 (0.973–0.985) for the polygenic trait, still undecided, and 0.958 (0.954–0.962) for the sparse one
(`programs/extended_*.csv`). The table keeps the planned 25 panels.

**Table 2. Weighted and case-control tests**, 660 cases of 5,000 people

| | Claim | Result |
|---|---|---|
| F1 | Effects are within 5% or two standard errors | 8 of 9 pass. Weighted effects were 5.4% low (SE 2.1) under selection on the outcome |
| F2 | Cross-fitting and weighting keep the signal | Pass |
| F3, F4, F5, F7 | Null rejection within the set limits, for quantitative and case-control traits, with ancestry and with polygenic signal | Pass |
| F6 | Cross-fitting costs at most 25% more time, weighting at most 30% | Cross-fitting 0.98 and 1.03 times, pass. Weighting 1.69 times, fail. Timed again on a quiet machine (`followups/quiet_times.csv`) |

Six of 2,320 fits did not converge and are left out of the rates (`followups/statuses.csv`).
`completion.json` calls the run incomplete for that reason.

## Files

`programs/cells.csv` has one row per design, trait and program with the mean null χ², rejection
rates, detection and effect slopes. `contrasts.csv` compares pairs of programs on the same panels,
`rare.csv` counts false hits by minor allele count, `loading.csv` splits null variants
by their correlation with ancestry, `criteria.csv` judges the claims, and `runs.csv` lists
every run with its status (panels 25–49 are the extension). `arms_*.csv` hold the unplanned variants of
HRATT, also relative to its in-sample scores, and `slopes.csv` the effect slopes against both targets. Intervals are 95% over panels, and exact Poisson for counts.
`followups/cases.json.gz` holds the per-case summaries behind `aggregate.csv` and `statuses.csv`.

`cost/measurements.csv` has one row per timed fit. An earlier run of this ladder was discarded, because
LDAK-KVIK had loaded OpenBLAS in place of Apple's library
([amendment](../../programs_plan.md#amendment-29-december-2026-0235)). `cost/versions.csv` holds two unplanned checks: LDAK 6.3 and
7.01 and HRATT with and without a limit on threads, and mixmogam against its version of November.
`cost/folds.csv`, also unplanned, holds four alternating pairs of HRATT with five and ten folds at 100,000 people. Ten
took 5.5% longer with the moment estimator and 3.3% longer with REML (medians).

`manifest.json` records versions, inputs and hashes.

The commands are in the [benchmark guide](../../README.md#running-the-suite), and the results
are discussed in the [paper](../../../report/mixmogam_report.pdf) and its
[supplement](../../../report/mixmogam_supplement.pdf).
