# December rerun on the revised MixMoGAM tree

Frozen 28 December 2026 before rerunning any panels. Test whether the changes
since cc679b38 preserve detection and calibration on the December panels and
reduce measured costs. The working package has the same version string as
the parent. Identify it by the archived patch and per-file hashes. Use the
original drivers and plans unless a change is specified below. Never write
into the input archives.

## Scientific checks

Replay the [December 20 design](results/20261220-dev13-checks/README.md)
verbatim, including its generators, seed streams, covariates, eight targets,
LD-block exclusions, two-fold threshold training and 2,000 paired whole-panel
bootstrap draws with cutoff refitting. Expect 512 matched scans, 512
infinitesimal scans and 128 exact fits. The rescaled rows reuse the fitted
statistics. Require complete, unique keys, valid probabilities and convergence.
Report target detection differences with 95% bootstrap intervals and null
rejection with panel-level uncertainty. A directional difference requires
the entire interval to lie on one side of zero. Flag null rejection outside
0.8–1.2 times nominal, and flag changes exceeding one percentage point in
detection or 0.1 point in 1% rejection relative to the archived estimates.
Recheck the mapped allocation comparison on all 524,288 markers and the
two conditional binary examples. Trace allocations separately from RSS.
Repeat an archived summary and deliberately break a pairing or finite mask
in a disposable check. No tuning on evaluation panels.

For the [December 16 workloads](results/20261216-dev11-rerun/README.md),
use the same input archives, run plans and replicate counts. Keep the
historical phensim 1.0.3 generator (6519fefb), the LDAK 6.3 executable
(8e6fd8469dead25e) and the original seeds for paired replay. Verify variant
IDs, finite masks and 0.05/m calls against each method's own archive. Record
all changes, including failures, with no zero imputation. Check common null
and causal sets across methods. Report paired differences and Monte Carlo
SE across independent panels within scenarios. Single panels are diagnostic.
Keep criteria A1–A2, P1–P7 and the follow-up rules unchanged. Use one
fitted null per binary ablation. The Atwell controls are predefined
50 kb windows on the bundled panel. They test identification and plumbing,
not genome-wide calibration or clinical prediction. No data splitting or
tuning is involved. Record checksums before opening outcomes.

## Resources and decision

Use fresh processes, record power and load, pin BLAS and Numba to one except
in declared thread sweeps, keep compiler caches separate from source and
exclude warmups from comparisons. Record cold wall, fit time where available,
peak process RSS and failures. The 16 GB machine cannot accommodate several
simultaneous 8 GB simulator arrays. Mark the 5,000 by 200,000 standard
scan skipped for memory as in December. Keep the standard 500-permutation
cell. Legacy timings (including nested programs) are descriptive only.
For revision claims require at least five rotated pairs on identical inputs,
an independent duplicate of one arm to measure noise, agreement checks,
median and IQR, and median and maximum RSS. Use the separate paired protocol
for its thresholds. A numerical failure, missing row or effect within noise
precludes a speed claim. Do not rank programs across machines or runs.

Budget based on the earlier full run and solver supplement is about 14–24
wall hours with multiple workers, up to 100 core-hours. Prioritize a serial
quiet window for timing over concurrent throughput. Record the realized
coverage of each stage. These are replication and regression checks.
LDAK-KVIK is the archived official comparator. MixMoGAM's BOLT-style
methods are internal implementations. No best-in-field claim is tested.

## Scope amendment, 28 December 2026

The user selected a focused rerun after the December 20 replay began.
Retain that replay in full. Replace the broad December 16 sweep and standard
driver with the following checks, fixed before running these arms.

1. Repeat the main [phensim comparison](ldak_kvik_comparison_plan.md)
   using the archived 800 by 6,000 panels. Six paired replicates for each
   of two LD levels, four structure/covariate settings and two traits give
   96 cases. Rerun all four methods, including both official LDAK steps.
   Score 1% rejection on the genetic null or reserved chromosome and
   detection at 0.05/m. Use each method's returned predictions for the
   operational estimates and also report estimates on successful pairs.
   Flag convergence and LDAK boundary warnings independently of process
   exit. Treat calibration under unadjusted confounding as a stress test.
   Require all 384 attempts, preserved marker IDs, no missing tests and
   exact agreement of the LDAK p-values with their own archived values for
   replay. Use within-scenario panel MCSE, never a SNP binomial SE.
2. On 32 new replicated panels with two ancestry settings, test the
   revised binary defaults under a global null. Use fixed 5% cases,
   independent sparse carrier sets with and without missingness, and a
   separate common-marker sample with 1% missingness. Check reported exact
   p-values on exchangeable panels against the conditional hypergeometric
   oracle to 1e-8 absolute error. Require no exact calls when structure z
   exceeds 3. Report the fractions actually eligible and panel SEs. Under a
   global null, flag a common-marker 1% rate outside 0.8–1.2% and show
   practical precision. Use paired null and mixed traits on these same
   common markers to check detection under missing calls. Do not rank
   methods from sparse or single-panel observations.
3. Run the [paired cost study](revision_pairs_plan.md). It alone supports
   speed claims. Archive the duplicate measurements separately.
   Defer the full scale, weights, format, positive-control, ancestry-PC
   and historical release ladders. No clinical or new cohort data.

Budget about 30 minutes at one thread per process from prior workloads.
Use the archive counts for exact replication. For new simulations 32
panels allow a 0.1 percentage point MCSE if the panel SD is 0.57 points.
Report imprecision if that target is missed.

### Binary simulation details, frozen before the binary runs

For each of 32 seeds (root 20261228, index 0–31), simulate 1,200 people,
eight chromosomes, 800 model markers and 800 independent common test
markers. The two designs have independent calls or a 90/10 ancestry
split with Balding–Nichols Fst 0.02 and no ancestry effect on the null
outcome. Use the same error draw and select 60 cases by liability rank.
On the alternative, add eight balanced, standardized target effects
(one per chromosome, total nominal variance 0.32) with residual variance
0.68. Compare complete and 1% independently missing calls using the
same fitted default REML binary HRATT model. The primary detection
threshold is 0.05/800. Sparse markers are a separate step 2 null
panel of 64 heterozygote-only sites with 6, 12, 25 or 40 carriers.
Half have 12 random no-calls. Use different spawned streams for
frequencies, calls, targets, noise, missingness and rare sites.
Record differences between the frozen parent and revised code.
Report both all returned tests and eligibility diagnostics. A missing
or invalid p-value fails that scan. No claim about 5e-8 calibration.
