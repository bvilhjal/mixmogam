# Do marker-specific variances repair retrospective LOCO calibration?

Fixed before the validation run, 28 December 2026. Compare the same quantitative
BOLT-style inf fit with default constant, pooled retrospective and marker-specific
retrospective tests. The last two use all known sibling pairs (twice kinship
0.5). Verify identical effects and CG iterations for every trait, finite
statistics and consistency of SEs, chi-squares and p-values. Retain failures.
Measure cost separately under [the paired protocol](marker_cost_plan.md),
using mixed trait 4 (zero-based) of excluded pilot 9100.

## Panels

Use 96 replicates each of discrete and continuous ancestry. Each panel contains
2,048 simulated people, including 512 full sibling pairs, and 6,144 common-in-EUR
markers. Resample phased haplotypes from 96 windows of 1000 Genomes Phase 3
chromosomes 21 and 22, arranged on 22 unequal pseudochromosomes with linked
sibling transmissions. Source A is EUR, B is YRI and ESN. Assign the B proportion
q per family, half zero and half one, or uniform on [0,1]. Sample the source of
each founder homologue independently per window conditional on q.

Adjust for x (standard normal) and q. Use group labels for discrete q, a rank
partition for continuous q. The baseline mean is 0.5x + 0.6(1 − 2q).
Cross two architectures with three residual variance multipliers, reusing
the errors within each architecture. Multipliers are 1, 1.6 − 1.2q and
0.4 + 1.2q. The noise has shared family variance 0.2 and independent variance
0.8 (global null) or 0.3 (mixed) before multiplication. Random signed effects
on standardized dosages have squared coefficients summing to 0.16 at 32
targets and 0.34 at 256 background sites in distinct sets of 32 windows.
Score nulls at every marker for global nulls and only in the remaining
32 windows for mixed traits.

Two secondary continuous checks use global nulls only. Replace q in both the
mean and variance model by randomized PC1 (package defaults, same genotypes)
in the first 32 continuous panels. Separately, retain q and copy the previous
local source with probability 0.7 within chromosomes in 32 fresh panels
(indices 1000–1031). Persistent ancestry can link otherwise distinct windows.
Do not use these panels for power. Seed construction is in [the generator](marker_panels.py).

## Estimands

Average panel rejection fractions, with pointwise two-sided 95% Student
intervals across panels. At 1% nominal, assess whether each global-null
interval lies inside 0.8–1.2%, overall and within each fixed marker stratum.
Form strata by (vA − vB)/(vA + vB) at cutoffs ±0.30 inclusive for the
outer strata, using reference haplotype variances p(1 − p). Report mixed
nulls, 0.1% and 0.01% tails as diagnostics. Neither a wide interval nor a
well-calibrated overall average establishes conditional calibration.

Estimate target detection at a matched 0.1% pooled mixed-null error rate.
Train a separate empirical cutoff for each arm on the opposite parity fold.
Refit cutoffs in 2,000 paired, within-fold panel bootstrap draws. Report
held-out null rate, detection and paired differences with percentile 95%
intervals. Require a lower bound above −1 percentage point versus each
comparator to establish power preservation for that comparison. Also show
unadjusted Bonferroni detection and recall in the top 32. Pooled comparisons
can hide differences in error allocation across strata.

## Replay

Use the [EUR reference](retrospective_reference.py) and build B at exactly
those sites. See [marker_reference.py](marker_reference.py). Keep raw
references outside the checkout. Use a new output directory.

```sh
python -m benchmarks.marker_reference "$REF/ref" "$REF/eur.npz" "$OTHER"
python -m benchmarks.marker_validation --eur "$REF/eur.npz" --other "$OTHER" --out "$OUT" --jobs 5
python -m benchmarks.marker_summary "$OUT"
```
