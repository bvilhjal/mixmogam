# Cost of retrospective LOCO calibration

Frozen 28 December 2026 before timing. Does the optional correction change
the cost of a warm, single-trait BOLT-style inf GWAS on either of the
two mixed-trait panels used for validation? Five repeats on fixed data
measure timing noise. They give no estimate of calibration or power.

Use a new archive directory and the two validation NPZ files. Each supplies
sample-by-marker int8 calls `G`, `chromosome`, `position`, phenotype `y` and
covariates `X` (zero columns for intercept only). Read `i`, `j`, `r` from
the siblings panel in every arm. Pass these pairs only with the new
denominator on siblings. All arms explicitly request `method="bolt-inf"`.
The default and its noise control omit the denominator argument.

```sh
python benchmarks/retrospective_cost.py --unrelated "$U" --siblings "$S" --out "$OUT" --max-load 5
```

For each layout rotate the starting arm of default, retrospective, noise
one place each repeat. Run sequentially, with one fresh process per arm,
one thread and a shared temporary Numba cache. Require AC power and Low
Power Mode off on macOS and check the load before each worker. Budget
30 processes and 60 GWAS calls. Record actual one-core hours excluding load
waits. Hash the inputs and archive a frozen source copy, driver, plan and
environment. To replay, run the archived `src/retrospective_cost.py` with
the same inputs and a new output directory.

Time loading and constructing the genotype container, the first GWAS
(which may compile) and one warm GWAS separately. Each GWAS includes
fitting and scanning. Worker wall time and operating system peak RSS
include imports, both fits, validation and output. Report median and
maximum RSS per arm.

Require the requested denominator and pair count, all markers in input order, finite
effects and statistics, positive SEs and p-values in (0, 1]. Check chi-square
against the squared effect-to-SE ratio and p against the one-degree-of-freedom
chi-square survival function to relative tolerance 1e-10. Require identical
first and warm statistics and identical default and noise statistics.
Allow the new SEs, chi-squares and p-values to change. Require effects to
agree to relative tolerance 1e-12. Record the right-hand side count and CG
iterations of each LOCO solve and require the same sequence in every
paired call. Any failure invalidates the layout for timing claims.

Report the median and quartiles of the five paired warm times divided by
their respective default times. The noise factor is the larger of 1.05
and the worst default-to-duplicate ratio in either direction. Call the
new fit slower if its median ratio exceeds the factor, faster if below its
reciprocal, requiring at least four pairs in that direction. Otherwise
report that the times could not be distinguished.
