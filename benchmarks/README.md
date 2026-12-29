# Benchmarks

These drivers measure whether mixmogam's tests are calibrated, how much signal
they keep and what they cost. The tests in `tests/` check software contracts.
Each run writes an archive under `results/<run-id>/`, and `python
benchmarks/index.py` lists them. [DESIGN.md](DESIGN.md) says what the evidence
can support and how to add a driver.

## Current evidence

The [benchmark suite of 28 December 2026](results/20261228-benchmark-suite/README.md)
holds the studies marked "suite" below. They ran with the code of 2.3.0.dev15
or 2.3.0.dev16, whose p-values are identical, and with HRATT's defaults at the time, five
cross-fitting folds and REML. Every analysis of HRATT ran again with its present defaults, ten folds and HE
([`20261229-hratt-defaults`](results/20261229-hratt-defaults/README.md)). The
[paper and supplement](../report/README.md) take HRATT's numbers and the times of the programs beside it from that run, everything
else from the other archives below, and nothing from any other.

| Question | Driver | Protocol | Archive |
|---|---|---|---|
| Are the tests calibrated, and do they find what the official programs find? | `programs.py` | [plan](programs_plan.md) | suite, `programs/` |
| What does one calibration constant do to individual variants? | `denominator_geometry.py`, and `programs.py --designs neutral` | in the drivers and [plan](programs_plan.md) | suite, `geometry/` and `programs/` |
| Does `exact` agree with GCTA's `--mlma-loco`? | `gcta_anchor.py` | [plan](programs_plan.md) | suite, `anchor/` |
| What do time and memory do from 1,000 to 100,000 people? | `program_cost.py` | [plan](programs_plan.md#cost) | suite, `cost/` |
| Do weighted and case-control tests hold under selection, and what do their tails and variances contribute? | `hratt_followups.py` | [plan](hratt_followups_plan.md) | suite, `followups/` |
| Do the methods find known *Arabidopsis* genes? | `atwell_controls.py` | [plan](atwell_controls_plan.md) | suite, `atwell/`, and [`20261017-atwell-controls`](results/20261017-atwell-controls/README.md) for log₁₀ values |
| Are the variance estimators accurate? | `hratt_he_validation.py`, `slq_defaults.py` | in the drivers | suite, `estimators/` |
| How does HRATT do in all of these with its present defaults? | the same | [plan](programs_plan.md#addendum-29-december-2026) | [`20261229-hratt-defaults`](results/20261229-hratt-defaults/README.md) |
| Ten folds or five, and HE or REML? | `programs.py`, `atwell_controls.py` | in the archives | the same, and [`20261229-ten-folds`](results/20261229-ten-folds/README.md) for REML with ten folds |
| What do ranks and a marker-specific variance do for rare variants? | in the archive | in the archive | [`20261228-rank-normal`](results/20261228-rank-normal/README.md) |
| How much of the genome may one LOCO fit leave out? | in the archive | in the archive | [`20261220-dev13-checks`](results/20261220-dev13-checks/README.md) |
| What do compressed scores and shared fits save? | in the archive | in the archive | suite, `scalability/` |

## Running the suite

Pin the thread variables first. Timings also need AC power, Low Power Mode off
and an otherwise idle machine, and the drivers stop without the first two.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
python benchmarks/denominator_geometry.py --panels 100 --output RUN/geometry
python benchmarks/programs.py --reference REF --tools tools.json --out RUN/programs --jobs 4
python benchmarks/programs.py --reference REF --tools tools.json --out RUN/arms --jobs 4 --explore
python benchmarks/program_summary.py RUN/programs RUN/summary
python benchmarks/program_slopes.py --reference REF --out RUN/summary/slopes.csv RUN/programs RUN/arms
python benchmarks/gcta_anchor.py --reference REF --tools tools.json --out RUN/anchor
python benchmarks/hratt_followups.py --jobs 2 --out RUN/followups
python benchmarks/atwell_controls.py --out RUN/atwell
python benchmarks/hratt_he_validation.py --output RUN/he
python benchmarks/slq_defaults.py --out RUN/slq
python benchmarks/program_cost.py --tools tools.json --out RUN/cost   # last, on an idle machine
```

On an Apple M2 Pro with 16 GB, `programs.py` takes about six hours with four jobs, the
weighted and case-control studies two to three hours, the cost study one and
a half hours, and the others minutes. `programs.py` and `program_cost.py` keep finished
work, so an interrupted run can be repeated.

**The official programs.** `tools.json` maps `ldak`, `bolt`, `regenie`, `gcta`
and `saige_r` to the start of a command line, and `saige_step1` and
`saige_step2` to SAIGE's scripts. A program that is missing is skipped. LDAK
7.01 and GCTA 1.95.4 come from their websites, the others from bioconda. BOLT-LMM
and REGENIE have only x86-64 builds there. LDAK for macOS needs `libcholmod` from Homebrew's
suite-sparse. If it comes from elsewhere, put that library alone in a directory on
`DYLD_LIBRARY_PATH`. A directory that also holds `libblas` replaces Apple's
library, and LDAK then takes twice as long.

```json
{"ldak": ["ldak7.01.mac"], "gcta": ["gcta64"], "bolt": ["bolt"], "regenie": ["regenie"],
 "saige_r": ["Rscript"], "saige_step1": ["step1_fitNULLGLMM.R"], "saige_step2": ["step2_SPAtests.R"]}
```

**The haplotypes.** `REF` holds four files of 1000 Genomes haplotypes, listed with their
hashes in the suite's manifest. `marker_reference.py` writes `common.npz` and
`common_other.npy`, and `rare_reference.py` in the
[rank transform archive](results/20261228-rank-normal/README.md) writes the two low-frequency files.

## Other drivers

They answer narrower questions, or belong to studies that the suite replaced. `--help`
gives their options, and each archive's README the command that made it.

| Driver | What it does |
|---|---|
| `run_benchmarks.py` | Batched exact scan against the per-variant loop of version 1, with throughput by shape |
| `scale_study.py` | Invariance to cache, threads, storage and Numba, and cost to 600,000 variants ([plan](scale_study_plan.md)) |
| `kvik_scale.py`, `scaling_ladder.py` | Cost at 400,000 variants, and by sample size, variant count and LD |
| `efficiency_paired.py`, `hratt_efficiency.py`, `efficiency_followup.py`, `revision_pairs.py` | Two source trees on the same inputs in alternating order. Use one of these to support a claim that a change is faster |
| `hratt_he_comparison.py`, `hratt_thread_scaling.py` | HE against REML, and one to eight threads |
| `mailman_products.py`, `bench_ldpred3_int8.py`, `review_memory.py` | Single kernels and allocations |
| `binary_replay.py` | Missing calls and sparse tables in binary HRATT |
| `marker_validation.py`, `marker_cost.py`, `retrospective_validation.py`, `retrospective_cost.py` | Calibration of `bolt-inf` with the marker-specific and the pooled denominator ([plan](marker_plan.md), [plan](retrospective_plan.md)) |
| `structure_calibration.py`, `sim_study.py` | Null rejection by structure loading, and discoveries per locus on coalescent data |
| `hratt_weights_binary.py` | The first weighted and case-control protocol, with LDAK 6.3 ([plan](hratt_weights_binary_plan.md)). `hratt_followups.py` uses its panels and ablations |
| `ldak_kvik_comparison.py`, `ldak_kvik_reference.py` | The matched comparison with LDAK-KVIK 6.3 on panels of 800 people, which `programs.py` replaces |

Large PLINK inputs were kept outside Git with their hashes. Seven of them were
deleted in November 2026 and can be regenerated from the recorded seeds, as
`program_cost.py` does for its panels.

## Errata for older archives

- Archives before 2.0.0 carry two driver defects. `kvik_scale.py` recorded the
  load without waiting for it to fall, and `hratt_efficiency.py` passed
  `--cache-bytes` under the wrong keyword.
- Archives through `20261003T122520Z` precede the corrections of
  2.0.0.dev1 ([review](../docs/review-2026-10-03.md)).
  `20261003T083746Z-kvik-reference` exported inbred calls with the wrong BED
  encoding, and its results are not used. Thresholds from before the
  permutation change belong to `scheme="projected"`.
- Archives before 3 October 2026 printed `lambda_gc` as median(p)/0.5, which
  runs the other way from λ_GC, and counted LD tags of causal variants as
  false positives. Their notes carry dated errata. Simulations before
  `20261003T122520Z` used blocks of 200 variants that leaked causal tags into
  the next block, and their run ids are in local time.
- The wall times of 16 December 2026 (`20261216-dev11-rerun`) were measured at
  one-minute loads of 14 to 35. The comparison between programs there is not
  a comparison of their speed. The scripts in `report/` that drew its displays were
  removed in 2.3.0.dev16 and remain in the Git history.
