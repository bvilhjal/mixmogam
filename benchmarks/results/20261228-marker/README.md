# Marker-specific LOCO calibration in two-source samples

Allowing genotype variance to vary by marker and ancestry corrected the
large differences in false-positive rates between marker strata here.
With known ancestry, **all 24 global-null intervals** lay inside the
prespecified 0.8–1.2% range at a nominal 1%. The pooled retrospective test
met that criterion in 15 of 24 comparisons and the default constant in
3 of 24. Across both main designs, overall marker rejection at a nominal
0.1% was 0.0997–0.1024% under the global null.

The new test preserved power within the one-point margin in all three
continuous designs. In discrete samples with unequal variance, detection
rose by 4.88 and 5.96 percentage points over pooled calibration at a
matched error target. The remaining equal-variance comparison needed
a separate replication. Timing differences were within run-to-run noise.

The [method](../../../docs/design.md#marker-specific-calibration) keeps
the effect estimate and conjugate-gradient solves. Its extra pass over
the calls estimates how much each marker varies within each stratum.
When most of a marker's variation occurs in one group, that group's
residuals should have more influence on the estimated score variance.
A single pooled variance misses this when the two groups have different
residual variances.

## What was measured

The [primary plan](../../marker_plan.md) used 96 discrete and 96 continuous
panels, each with 2,048 simulated people, 512 full sibling pairs, 6,144
markers and 22 unequal pseudochromosomes. Founder haplotypes came from
96 windows on chromosomes 21 and 22 of [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3).
Source A used 503 EUR donors and B used 207 YRI and ESN donors. The
markers were common in the EUR reference. Within each family the generating
B proportion was either 0 or 1, or drawn uniformly on [0,1]. Both
retrospective tests used all known sibling pairs. The ancestry-adjusted
sibling dosage correlation averaged 0.499 in both main designs.

Each panel supplied six quantitative traits, crossing a global null or
mixed architecture with equal residual variance or one of two opposite
gradients. The gradients varied linearly from 1.6 to 0.4 or vice versa.
These are simulated differences. They say nothing about actual traits
in the reference populations. Each test included the same mean covariates.
The continuous axis entered the mean unchanged and was split into 16
rank strata for variance estimation. The evaluation separately divided
**markers** by their reference variance contrast, yielding 1,984 higher
in A, 3,531 intermediate and 629 higher in B.

The 32 PC1 checks reuse the first continuous panels, replacing the generating
axis in both models with an estimated PC. Its mean squared correlation
with the generating proportion was 0.968. Another 32 fresh panels copied
the previous local source with probability 0.7 inside chromosomes. These
checks address only global nulls. Local ancestry tracts can connect
noncausal windows to causal variants.

**Table 1. Null rejection percentages at a nominal 1%.** Each range spans the
three fixed marker strata and three residual variance settings. The last column
counts how many of the 12 pointwise 95% intervals per design, including
the three overall rates, lie entirely in 0.8–1.2%. Mixed-trait nulls
are in the 32 windows free of causal variants. The PC1 and persistent
ancestry checks use 32 panels each. Other rows use 96 panels each.

| Ancestry | Trait | Constant | Pooled | Marker | Marker intervals inside |
|---|---|---:|---:|---:|---:|
| Discrete | Null | 0.18–3.39 | 0.14–3.05 | 1.00–1.04 | 12/12 |
| Discrete | Mixed | 0.36–2.98 | 0.21–2.32 | 0.90–1.06 | 10/12 |
| Continuous | Null | 0.70–1.72 | 0.57–1.50 | 0.98–1.03 | 12/12 |
| Continuous | Mixed | 0.97–1.73 | 0.66–1.24 | 0.91–1.05 | 11/12 |
| PC1 | Null | 0.80–1.77 | 0.64–1.53 | 1.00–1.06 | 9/12 |
| Persistent | Null | 0.72–1.82 | 0.62–1.57 | 0.87–1.07 | 9/12 |

**Table 2. Target detection at a common 0.1% mixed-null error target.**
Each row uses 3,072 target tests. Percentages use opposite-fold cutoffs.
Differences are marker minus comparator in percentage points with paired
95% bootstrap intervals. The last column gives the actual held-out
null rejection percentage for the marker test.

| Ancestry | Residual variance | Marker detection | vs constant | vs pooled | Held-out null |
|---|---|---:|---:|---:|---:|
| Discrete | Equal | 51.11 [48.21, 53.48] | -0.20 [-1.17, 0.59] | -0.16 [-1.11, 0.59] | 0.106 |
| Discrete | Higher in A | 49.32 [47.01, 51.89] | 4.82 [3.06, 7.71] | 4.88 [3.03, 7.52] | 0.099 |
| Discrete | Higher in B | 54.49 [52.02, 56.84] | 5.92 [3.84, 7.62] | 5.96 [3.84, 7.71] | 0.099 |
| Continuous | Equal | 55.11 [52.99, 57.71] | 0.23 [-0.39, 0.78] | -0.20 [-0.42, 0.52] | 0.097 |
| Continuous | Higher in A | 54.26 [51.56, 56.84] | 0.88 [-0.81, 1.60] | 0.72 [-0.62, 1.53] | 0.103 |
| Continuous | Higher in B | 56.54 [54.33, 58.53] | 1.24 [0.26, 1.99] | 1.14 [0.23, 2.02] | 0.101 |

## Did power change?

In the primary study, five of six settings cleared the −1 percentage
point margin against both comparators. With discrete groups and equal
variance the difference was small, but the lower confidence limit was
below the margin. We therefore specified an [independent replication](replication.md)
of this case and kept it separate. On 192 fresh panels (6,144 targets),
matched detection was 50.47 [47.71, 52.26]%. The difference in percentage
points was 0.55 [-0.68, 0.65] versus pooled and
0.23 [-0.77, 0.59] versus constant. See the [power estimates](replication-power.csv)
and [null rates](replication-rates.csv).

## Computational cost

**Table 3. Five paired repeats on fixed mixed traits.** Times are median
warm seconds. Ratios are paired marker / pooled with interquartile range.
Peak RSS is whole-process median (maximum) in MiB. The noise factor
includes the largest duplicate timing ratio in either direction.

| Ancestry | Constant | Pooled | Marker | Ratio [IQR] | Noise factor | Pooled RSS | Marker RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| Discrete | 1.893 | 2.004 | 2.039 | 0.972 [0.959, 1.036] | 1.893 | 348.1 (373.6) | 333.6 (356.8) |
| Continuous | 2.493 | 2.095 | 1.680 | 0.847 [0.802, 0.898] | 2.785 | 327.4 (338.5) | 354.0 (369.3) |

The paired median changes from pooled to marker were 0.972× warm time and -13.1 MiB peak RSS
for discrete groups and 0.847× warm time and +26.4 MiB peak RSS for continuous admixture.
Duplicate workers differed by up to 32.2
and 76.3 MiB respectively.
All 30 comparisons passed the numerical checks. Both calls in each worker
included fitting and scanning. The peak covers the whole worker. With
one CPU thread per fresh process and rotated order on a shared Apple
M2 Pro, the one-minute load ranged from 7.0 to 12.1.
The [cost plan](../../marker_cost_plan.md), [worker records](cost/measurements.csv)
and [ratios](cost/summary.csv) define this comparison. The additional
array of marker standard deviations takes 8 bytes per marker per stratum
(0.094 and 0.75 MiB here). It is shared across traits.

Neither end-to-end comparison against pooled calibration resolved a time
difference under the noise rule. To see the cost directly we added a
[separate profile](marker_profile.md) with five warm fits per design.
Preparing and applying the marker variances took 0.74% of the warm fit (IQR 0.67–0.96%, 16 ms median, 0.74% of process CPU time)
for groups and 0.74% of the warm fit (IQR 0.66–0.90%, 16 ms median, 0.74% of process CPU time) for admixture.
These [fractions](profile.csv) measure time in the new functions. They
exclude work shared with the pooled arm and cannot establish equal total
runtime. All instrumented statistics matched the original workers exactly.

In all 4,608 trait scans on 416 distinct panels, fitted effects and CG
iterations matched across arms, including the 32 paired PC1 reruns.
All scans finished. The constant arm issued two omitted-variance warnings
in the main study. The five-worker primary and stress runs took
12.2 minutes (0.83 CPU hours).
The replication took 4.7 minutes
(0.32 CPU hours). The separate cost
workers used 266 seconds including primers (0.074 core-hours).

## How to interpret the tests

The smallest reference stratum, higher variance in B, accounts for all
intervals outside the tolerance range for the marker test in Table 1.
For example, the persistent-ancestry estimate of 0.87% has a 95%
interval of 0.69–1.06%. Point estimates are encouraging. Precision is
insufficient to certify those cells. The [full calibration table](calibration.csv)
includes counts and panel-level standard errors at all three thresholds.
The pointwise intervals condition on this finite reference and do not
adjust for multiple comparisons.

The [power table](power.csv) uses the null windows of mixed traits to
learn a separate threshold per method on the opposite fold. Each of 2,000
paired bootstrap draws resamples whole panels within folds and refits the
cutoffs. This equalizes the pooled false-positive target. It can still
reward differences in how false positives are distributed across marker
strata. At a fixed Bonferroni threshold or in the top 32, the marker test
does not always detect more targets. For example, with continuous
admixture and higher residual variance in A, Bonferroni detection was
13.83% with marker versus 14.81% with pooled calibration.

These results apply to simulated quantitative traits with a well-adjusted
mean and known relatives. They do not establish control at genome-wide
significance, with poorly measured or multidimensional ancestry, informative
missingness, rare variants, incomplete pedigrees or binary outcomes.
The constant calibration remains the default.

## Reproduction

The [source archive](source.zip) and [file hashes](source.json) identify
the tested working tree. [The manifest](manifest.json) records the parent
commit, plans and artifact hashes. No genotype files are included.
From this directory, run the following with the benchmark environment
and a new destination. The first command recomputes the tables from the
compressed panel records. The second runs the scans and timings from
the Phase 3 panel and VCFs in [the reference list](reference.sha256).

```sh
bash repeat.sh /tmp/marker-tables
bash repeat.sh /tmp/marker-full /path/to/phase3
```
