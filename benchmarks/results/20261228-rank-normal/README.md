# Rank transform and marker variance in HRATT

Two options for quantitative traits, tested on simulated two-source samples,
gene expression and known *Arabidopsis* genes: [`transform="rank-normal"`](../../../docs/quickstart.md#extreme-trait-values)
in every method, and [`denominator="marker"`](../../../docs/quickstart.md#experimental-marker-specific-calibration)
in HRATT.

- With heavy-tailed traits, all four methods gave false associations at
  rare variants. After the transform none did.
- HRATT with both options was calibrated by ancestry and detected the most.
  At minor allele counts of 21 to 40 it found 31% of the targets in the
  two-group design, against 7% by default.

**Table 1. Null tests and detection, 64 panels per design.** False hits are
null tests of variants with 1 to 40 minor alleles below 5 × 10⁻⁸ for the t₅
trait without polygenic effects, out of 536,498 in both designs (0.03 expected). The other columns
refer to the two-group design, where residual variance in A is four times
that in B. Null rejection is at the 1% level for the polygenic Gaussian
trait, in rare variants seen only in group A or only in B.
Detection is the share of targets with 21 to 40 minor alleles below
5 × 10⁻⁸. Percentages have 95% intervals over panels.

| Test | False hits | Null rejection, A only (%) | B only (%) | Detection, Gaussian (%) | Detection, t₅ (%) |
|---|---:|---:|---:|---:|---:|
| `bolt-inf`, default | 126 | 3.44 ± 0.21 | 0.12 ± 0.04 | 6.4 ± 1.9 | 7.8 ± 2.5 |
| `bolt-inf`, marker variance | 33 | 1.03 ± 0.10 | 1.02 ± 0.10 | 21.5 ± 3.8 | 20.7 ± 3.9 |
| `bolt-inf`, pooled variance, transform | 0 | 1.61 ± 0.14 | 0.60 ± 0.08 | 14.5 ± 3.3 | 13.7 ± 3.2 |
| `bolt-inf`, marker variance, transform | 0 | 1.10 ± 0.11 | 1.02 ± 0.11 | 21.9 ± 3.6 | 18.9 ± 3.5 |
| HRATT, default | 108 | 2.71 ± 0.18 | 0.11 ± 0.04 | 6.8 ± 2.4 | 7.2 ± 2.3 |
| HRATT, transform | 0 | 1.48 ± 0.12 | 0.57 ± 0.08 | 22.7 ± 3.7 | 20.9 ± 3.8 |
| HRATT, marker variance | 34 | 0.97 ± 0.10 | 0.98 ± 0.11 | 26.4 ± 4.0 | 24.4 ± 4.3 |
| HRATT, marker variance, transform | 0 | 0.96 ± 0.09 | 0.96 ± 0.11 | 31.2 ± 4.0 | 28.5 ± 4.3 |

With continuous admixture the differences are smaller. Detection at 21 to 40
minor alleles was 8.6% for the Gaussian and 10.9% for the t₅ trait with
both options in HRATT, against 7.2% and 7.0% by default.
[All rates](rates.csv), [counts per panel](counts.csv.gz),
[figure](../../../report/figures/fig4_rare.pdf)

**Table 2. Null tests below 5 × 10⁻⁸ in a larger null simulation.** Each row
has 206 million tests of variants with 1 to 40 minor alleles, so 10.3 are
expected. There is no polygenic signal, and the score uses the covariate
residual directly.

| Errors | Raw, pooled | Raw, marker | Transform, pooled | Transform, marker |
|---|---:|---:|---:|---:|
| Gaussian | 597 | 5 | 2 | 1 |
| t₅ | 43,490 | 15,522 | 4 | 3 |
| Lognormal | 188,196 | 94,814 | 9 | 5 |
| Gaussian, equal variance in A and B | 12 | 9 | 8 | 8 |

[Counts at six thresholds](tail.csv)

**Real traits.** Expression of 12,122 genes in 729 people of
[MAGE](https://zenodo.org/records/10535719) was tested against 960 variants
on chromosomes 21 and 22, where none of these genes lie. The score again uses
the covariate residual without a polygenic model. Among 11.6 million tests,
0.6 are expected below 5 × 10⁻⁸. On the raw TPM scale 2,097 were
(pooled variance) or 1,282 (marker variance), and after the transform none.
At the 1% level the transformed traits gave 1.06% (pooled) and 0.97%
(marker). [Counts](expression.csv)

Between the most and the least variable of the five continental groups, the
residual variance ratio was at least two in 20.9% of the genes on the TPM
scale, in 11.4% on a log scale and in 0.01% after the transform.
[Ratios](expression-variance.csv)

**Known genes.** The bundled RegMap panel has three quantitative traits with
one known major gene. We scanned them on both scales with four methods, a
comparison that was not planned in advance. HRATT's smallest p-value within
50 kb of the gene, with its genome-wide rank, is below. The threshold 0.05/m
is 2.4 × 10⁻⁷.

| Trait, gene | Samples | Raw | Transform |
|---|---:|---:|---:|
| FRI expression, FRI | 163 | 2.2 × 10⁻⁸ (1) | 2.2 × 10⁻¹¹ (1) |
| Sodium, HKT1 | 93 | 4.9 × 10⁻⁹ (1) | 5.5 × 10⁻⁷ (1) |
| Molybdenum, MOT1 | 93 | 1.1 × 10⁻⁶ (10) | 1.2 × 10⁻⁸ (1) |

Carriers of the best HKT1 variant on the raw scale have five of the ten
highest sodium values. FLC expression, which FLC and FRI regulate, reached the
threshold near neither gene on either scale.
[All methods and carrier counts](regmap.csv)

**Other methods.** We took the first three panels per design in which the
default `bolt-inf` had a false hit. Among their 25,191 rare variants the null
t₅ trait gave 9 false hits with `exact` and 8 with `bolt`, and none after the
transform. [Counts](methods.csv)

**Cost to a normal trait.** The transform kept 99.9% of the information of a
normal trait in 2,000 people with eight covariates, 99.3% if the sexes
differed by 2 SD and 95.2% if they differed by 4 SD. [Checks](information.csv)

**Time.** With 50,000 people, 8,000 variants and 16 strata, HRATT's step 2 took
1.22 to 1.32 times as long with the marker variance (medians of 11 pairs, for
example 0.47 against 0.39 s with four threads on an Apple M2 Pro shared with
other jobs). The transform took 0.41 s for 500,000 people and 12 covariates.
[Timings](cost.csv)

## Design

Each panel has 2,048 people, including 512 sibling pairs, and 6,144 variants
in 96 windows on 22 pseudochromosomes. Haplotypes are resampled from 1000
Genomes Phase 3, European for source A and Yoruba and Esan for source B, with
variants chosen across the frequency range. The proportion of B is 0 or 1, or
uniform on [0, 1]. The residual variance is proportional to 1.6 − 1.2 times
this proportion. A fifth of it is shared by siblings, and the rest is Gaussian
or t₅. Polygenic traits add 40 targets and 96 background effects, and null
variants are then counted only in 32 windows without effects. The covariates
are the proportion and one normal variable. All tests but the default
`bolt-inf` receive the sibling pairs.

## Limits

One pair of ancestries, haplotypes from two chromosomes, and a fourfold
variance ratio. The ancestry proportion is known. With estimated ancestry,
rejection also depends on how well the covariates capture the trait mean,
which neither option changes. Expression traits are correlated, and their
tests are nearly but not strictly null.

## Reproduction

Run with mixmogam installed. `REF` holds the reference haplotypes written by
[rare_reference.py](inputs/rare_reference.py) from the Phase 3 files and the
references of the [marker study](../20261228-marker/README.md). `MAGE` holds
the arrays written by [mage.sh](inputs/mage.sh), which downloads about 0.2 GB.

```sh
cd benchmarks/results/20261228-rank-normal
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python scan.py "$REF" counts.csv.gz && python tables.py counts.csv.gz rates.csv
python tail.py "$REF" tail.csv
python methods.py "$REF" methods.csv
python expression.py "$MAGE" expression.csv expression-variance.csv
python regmap.py regmap.csv
python information.py information.csv
python cost.py cost.csv
```

The [manifest](manifest.json) has the hashes of the package files that ran and
of the files stored here. Version 2.3.0.dev15 differs from these files only in
its version string.
