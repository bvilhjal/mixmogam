# Stage 1 regression checks, 28 December 2026

Repeat the 27 December verification designs for the two scientific blockers.
With 32 seeds (9071–9102), 1,000 people and 120 independent pairs in
non-overlapping 100 kb windows, compare automatic thinning to the exact
mean-imputed Pearson cutoff. Each pair shares 5% missing calls. Require
identical selected indices and p-values within 1e-10 of explicit selection.
Then change chromosome order from numeric to lexical while permuting penalty
factors with the same variants, on 20 simulated panels (seeds 0–19, 600
people, 240 markers). Require maximum absolute p-value change below 1e-9.
As a negative control leave penalties in their original order. At least one
replicate must detect the mismatch at 0.01 absolute p. These are invariance
checks, independent of any calibration or cost estimate. Use external
LDpred3 from the same environment in both arms and record its source.
