# Retrospective calibration of quantitative BOLT-style inf

On 432 simulated panels, the experimental score brought rejection at a
nominal 1% to 1.00–1.04% with the simulated relationships supplied.
At a common target error rate the change in power was small. The four
mixed-trait designs using human LD cleared the prespecified one-point
margin. The independent coalescent check remained inconclusive. Keep
the constant denominator as the default.

## Data and calibration

The [main plan](../../retrospective_plan.md) used 2,048 people and 6,144
common SNPs. A [supplement](large.md) tested 6,144 people above the
automatic dispatch threshold. Family panels contained 512 or 1,536 full
sibling pairs respectively. Half the people had no sampled sibling.
Siblings shared an environmental component of variance 0.20. The family
null omitted all genetic effects. All 1,248 validation scans finished, with
identical effect estimates and CG iteration counts within each panel.

**Table 1. Rejection among markers in windows free of causal variants.**
Rates are percentages. The 1% columns give means ± Monte Carlo SE across
panels. Slash-separated entries give default / retrospective. Group
counts refer to synthetic chromosomes. All family results here use every
known pair for the retrospective score.

| Design, groups | Panels | Default at 1% | Retrospective at 1% | At 0.1% |
|---|---:|---:|---:|---:|
| Unrelated, 2 | 96 | 2.68 ± 0.09 | 1.02 ± 0.04 | 0.463 / 0.098 |
| Siblings, 4 | 96 | 2.48 ± 0.07 | 1.00 ± 0.04 | 0.428 / 0.084 |
| Siblings, 22 | 96 | 1.48 ± 0.06 | 1.03 ± 0.05 | 0.188 / 0.095 |
| Family null, 22 | 64 | 1.17 ± 0.04 | 1.00 ± 0.03 | 0.132 / 0.101 |
| Coalescent siblings, 4 | 48 | 2.59 ± 0.11 | 1.01 ± 0.05 | 0.431 / 0.084 |
| Larger siblings, 22 | 32 | 1.62 ± 0.08 | 1.04 ± 0.07 | 0.180 / 0.084 |

All but the coalescent check resampled 96 phased windows from the
[1000 Genomes Phase 3 release](https://www.internationalgenome.org/data-portal/data-collection/phase3)
(503 European reference individuals, chromosomes 21 and 22). Founder
haplotypes were drawn independently across windows. A model genetic map
allowed shared inheritance to persist between windows. The coalescent
check generated fresh genealogies with recombination hotspots and
independent assortment across windows. Mean dosage LD r² below 10 kb,
at 10–50 kb and at 100–250 kb was 0.313, 0.158 and 0.032 for the empirical
windows and 0.252, 0.108 and 0.014 for the coalescent windows. Mean
realized sibling relatedness was 0.499–0.500 and other-pair means were
within 0.001 of zero. See [diagnostics](diagnostics.csv).

**Table 2. Withholding known pairs from the correction.** Null rejection
at 1%, in percent ± Monte Carlo SE. The people and phenotypes are identical
across columns.

| Design, groups | All pairs | Half supplied | None supplied |
|---|---:|---:|---:|
| Siblings, 4 | 1.00 ± 0.04 | 1.07 ± 0.04 | 1.12 ± 0.04 |
| Siblings, 22 | 1.03 ± 0.05 | 1.06 ± 0.05 | 1.11 ± 0.05 |

## Power

**Table 3. Detection of 32 designated targets per mixed panel.** Rates
are percentages in default / retrospective order. Differences use
unrounded rates in percentage points with paired 95% bootstrap intervals.

| Design, groups | Matched null rate | Matched detection | Change [95% interval] | Detection at 0.05/6144 |
|---|---:|---:|---:|---:|
| Unrelated, 2 | 0.103 / 0.099 | 51.27 / 51.79 | +0.52 [−0.65, +1.82] | 30.31 / 12.63 |
| Siblings, 4 | 0.110 / 0.113 | 52.25 / 52.60 | +0.36 [−0.65, +1.11] | 29.10 / 12.63 |
| Siblings, 22 | 0.098 / 0.100 | 58.76 / 58.72 | −0.03 [−0.62, +0.59] | 22.40 / 16.96 |
| Coalescent siblings, 4 | 0.100 / 0.096 | 51.11 / 50.65 | −0.46 [−1.30, +1.30] | 27.54 / 11.65 |
| Larger siblings, 22 | 0.090 / 0.095 | 70.31 / 70.61 | +0.29 [−0.68, +0.88] | 33.69 / 24.90 |

Each method learned a cutoff for 0.1% null rejection on even replicates
and applied it to odd ones, then swapped folds. Each of 2,000 paired
bootstrap draws resampled panels within folds and re-estimated the
cutoffs. LD makes individual-marker standard errors unreliable. The
[estimates](summary.csv) include panel-based uncertainty, paired changes,
the incomplete-pedigree controls and recovery among the top 32 (ties
receive proportional credit).

Fewer targets cross the fixed Bonferroni threshold after correction.
That comparison allows different false-positive rates. For example, among
196,608 null markers in the two-group design, 33 crossed the threshold
with the default and three with the correction. Tail counts are too small
to validate genome-wide significance. In the larger supplement neither
method placed any designated target in its top 32. The 256 other causal
variants and their tags also compete for these ranks. Matched detection
measures threshold crossing, not fine-mapping.

The uncertainty above is conditional on the reference. These simulated
traits, LD windows and pedigrees cannot establish performance in an
observed cohort, under residual ancestry structure or with estimated
kinship. No claims extend to binary outcomes or the adaptive mixture.

## Time and memory

**Table 4. Final single-thread costs on two fixed panels of 2,048 people.**
Five rotated repeats per layout, each with a fresh process for the default,
the correction and a duplicate default. Seconds are median warm fit plus
scan. Ratios are paired retrospective / default medians [quartiles].
Peak resident memory (MiB) covers the whole worker including imports,
initial fit, warm fit and output. Each memory entry gives median / maximum.

| Layout | Default s | Retrospective s | Paired ratio | Noise factor | Default MiB | Retrospective MiB |
|---|---:|---:|---:|---:|---:|---:|
| Unrelated, 2 | 0.723 | 0.725 | 1.003 [1.000, 1.008] | 1.050 | 262.6 / 306.5 | 242.0 / 272.6 |
| Siblings, 22 | 0.741 | 0.745 | 1.001 [0.996, 1.017] | 1.050 | 231.3 / 249.8 | 262.0 / 283.4 |

Neither ratio exceeded the prespecified noise bound. The paired runs used
the same solver batches and iteration counts. Pair discovery is excluded.
Whole-worker memory was variable. The median paired difference for siblings
was +30.7 MiB, with duplicate defaults differing by up to 46.9 MiB. In the
[initial run](initial-cost/summary.csv) the sibling medians went in the
opposite direction. These data cannot establish equal peak memory.

An exploratory [allocation trace](initial-cost/allocations.json) found a one-time
4.15 MiB import in the unrelated path. The [only change](lazy-import.patch)
after the validation scans defers this import until pairs are supplied.
We repeated all timing workers. Their statistics, effects, standard errors
and p-values [matched the first run exactly](cost/verification.json).
In the [final version](allocations.json) the unrelated helpers peaked at 320 bytes of traced
allocations. With siblings, pair setup peaked at 4.15 MiB on the first
call and 94 KiB on repeat. Score adjustment peaked at 0.75 MiB. The
[trace](allocations.py) covers Python and NumPy allocations inside each
helper separately. It excludes opaque native workspaces and does not
measure peak process memory.

## Reproduction

The [frozen source](source.zip) and [digests and versions](source.json)
identify the unreleased Python checkout. The [compact records](panels.jsonl.gz)
hold the input and result hashes, diagnostics, warnings, target p-values,
top-32 counts and full null tails below 1% for each replicate. The
[summary code](../../retrospective_summary.py) recomputes both CSV files.
The raw 6,144-marker files were independently checked against all reported
point estimates. One initial validation run stopped because the benchmark
checker expected zero related pairs on every input. Passing the actual count
fixed the checker. All seeds were rerun with the original protocol.

To reproduce the summaries from this directory, pass a fresh output path.

```sh
bash repeat.sh /tmp/mixmogam-summary
```

For a new experiment use the [recorded software](source.json) plus
`threadpoolctl`. Supply the two phased genotype VCFs and the panel file
listed in [reference.sha256](reference.sha256), available from the
[IGSR release directory](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).
The script extracts the European windows and checks all four digests,
including the generated NPZ. It runs the main study, the [larger
supplement](large.py), then the timing pairs in fresh processes.

```sh
bash repeat.sh /tmp/mixmogam-replay /path/to/20130502
```

The measured validation jobs used about 0.68 CPU-hours, including panel
generation. They ran concurrently, so their times support no comparison.
Timing workers ran separately with one thread on an Apple M2 Pro with
16 GiB RAM. See the [cost protocol](../../retrospective_cost_plan.md),
[measurements](cost/measurements.csv), [paired checks](cost/comparisons.csv)
and [worker records](cost/workers.jsonl.gz). The archive omits individual
human genotypes.
