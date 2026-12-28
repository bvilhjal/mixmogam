# Retrospective calibration of quantitative BOLT-style inf

Frozen 28 December 2026 after a separate small feasibility study and
a 2,048-person timing pilot (seed 47010, excluded). The comparison is
against the existing constant denominator on identical data. It addresses
calibration, power and cost within MixMoGAM. No cross-software claim.

**Table 1. Independent panels conditional on the reference.** Each has
2,048 samples, 6,144 common variants and 96 windows. Family panels have
512 pairs of full siblings and 1,024 unrelated people.

| Cell | LD | LOCO groups | Family | Trait | Repeats |
|---|---|---:|---|---|---:|
| eur2 | empirical | 2 equal | no | mixed | 96 |
| eur4 | empirical | 4 unequal | yes | mixed | 96 |
| eur22 | empirical | 22 unequal | yes | mixed | 96 |
| null22 | empirical | 22 unequal | yes | global null | 64 |
| coal4 | coalescent | 4 unequal | yes | mixed | 48 |

Empirical windows use phased European haplotypes from the 1000 Genomes
Phase 3 release, GRCh37 chromosomes 21 and 22. From 14 and 16 Mb respectively,
use 384 kb of each 500 kb interval and select 48 evenly spaced eligible
intervals per chromosome. Take 64 common biallelic SNPs per interval
(MAF at least 5%, evenly by rank). For each window resample founder strands
independently with replacement. Group the windows into synthetic chromosomes
and simulate linked sibling transmissions with a model map. The coalescent
check regenerates both genealogies and mutations, with population growth,
hotspots and independent assortment between windows (see
[generator](retrospective_panels.py)). Report dosage LD decay and realized
sibling versus other-pair GRM. Simulated people and traits only.

Generate independent streams from (20261228, cell index, replicate) for the
founders, transmissions, effects, covariate and noise. In mixed panels, choose
one target in each of 32 random windows, 8 background effects in each of
32 other windows and reserve all 32 remaining windows for null assessment.
Random signs, standardized genotypes, variance contributions 0.005 per target
and 0.34 total background before LD. Independent normal covariate with
coefficient 0.5 included in every fit. Residual variance 0.50 (global null
1.00), of which 0.20 absolute variance is shared between siblings. Individual
noise is independent. Linked transmission may correlate realized allele
sharing between windows. Exclude every signal window from null rates.

Call the public API for default and retrospective, passing all pairs at
r = 0.5 for siblings. In the empirical mixed family cells also withhold
one half and all pairs as negative controls. Check finite outputs, identical
beta and solve iterations, and chi-square consistency. No omissions or
retuning on failure. Record warnings. See the [paired cost plan](retrospective_cost_plan.md)
for independent timing and memory measurements on eur2 and eur22 replicate 0.

Primary calibration endpoint is panel mean rejection at 1% (practical band
0.8–1.2%), secondary at 0.1%, with Monte Carlo SEs over panels. Report raw
target detection at 0.05/6144 and top-32 recovery. Primary power comparison
matches the empirical 0.1% false-positive rate using method-specific null
p-value cutoffs estimated on even replicates and applied to odd ones and
vice versa. Resample paired panels within halves 2,000 times and refit both
cutoffs in every draw. Require the lower percentile bound of the paired 95%
interval above −1 percentage point to support practical noninferiority in
a cell. No pooling across cells or genome-wide tail claim.
