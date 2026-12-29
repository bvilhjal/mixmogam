# mixmogam and the official programs on the same files

Frozen on 28 December 2026 before the main runs. Pilot panels have indices of
1000 and above and enter no result.

## Why

A review of the suite found that the paper compares mixmogam with one
external program, an old LDAK-KVIK, on six panels of 800 people per cell. The
authors of BOLT-LMM ask for more than 5,000. The timings behind the abstract
came from a machine at load 14 to 35. Its results come from seven versions of
the package. This protocol replaces the matched comparison, adds the programs
a reader would name, and repeats the cost study on a quiet machine.

## Claims

Each criterion is judged on the 95% interval. Undecided counts as failed.

| | Claim | Criterion |
|---|---|---|
| C1 | HRATT is calibrated with ancestry PCs and, for siblings, the known pairs | Mean χ² of common null variants within 0.95–1.05 in each of the six cells (three designs, two architectures). Under uniform scaling this is 0.83–1.19% rejection at 1% |
| C2 | HRATT has the power of LDAK-KVIK | Ratio of calibrated signals at least 0.98 in each of the six cells |
| C3 | `bolt-inf` reproduces the infinitesimal test of BOLT-LMM | Ratio of mean χ² within 0.98–1.02, at effect sites and at null sites, in each of the six cells |
| C4 | HRATT's effects are unbiased | Slope of estimated on true effects within 0.98–1.02 for the sparse trait in each design |
| C5 | An omitted ancestry effect moves calibration more than the choice among the mixed-model programs | Admixed design, polygenic trait: the change in mean null χ² on dropping the PCs exceeds, for every program, the range across programs with the PCs |
| C6 | Heavy-tailed traits give every program false associations at rare variants, and ranks remove them | t₅ residuals, minor allele count 5–40: more null tests below 5 × 10⁻⁸ than a 95% Poisson bound allows for each program on the raw trait, and not after the rank transform |
| C7 | HRATT is calibrated for case-control traits and has the power of REGENIE | As C1 and C2 at 10% and 2% prevalence, unrelated people and siblings, against REGENIE with Firth's correction |

The other contrasts are descriptive. No claim of superiority is planned.

## Programs

| Program | Version | Settings |
|---|---|---|
| LDAK-KVIK | 7.01, native | defaults, step 1 on model variants |
| BOLT-LMM | 2.5, x86-64 under Rosetta | `--lmmForceNonInf`, `--LDscoresUseChip` (the variants are not in its LD score table), model variants |
| REGENIE | 4.1.3.1, x86-64 under Rosetta | step 1 blocks of 1,000 as its authors recommend; Firth and SPA for case-control |
| fastGWA, fastGWA-GLMM | GCTA 1.95.4, native | siblings only, with the known pairs as sparse matrix |
| Linear regression | GCTA 1.95.4 `--fastGWA-lr` | reference for signal |
| SAIGE | 1.3.1, native | first ten panels, leave one chromosome out |
| mixmogam | 2.3.0.dev15 | `hratt` (REML, cross-fitted), `hratt` with HE, `bolt-inf`, `bolt` |

Model variants have sample MAF of at least 1%. `bolt-inf` and `bolt` have no
such option and use every variant. All programs get the same covariate and
four genotype PCs. The manifest records the hash of each executable. The
literature search behind the choice of programs is that of the same day in
the review folder. Quickdraws needs a GPU and is not run.

We varied REGENIE's block size from 50 to 1,000 on two pilot panels. The
signal changed by less than 3% without a trend, so the recommended value
stands. fastGWA first received a genomic matrix cut at 0.05. In this small
genome that keeps 5% of all pairs, so it now gets the pedigree.

## Panels

6,144 people and 384 unlinked windows of 384 kb on 22 pseudochromosomes, from
1000 Genomes haplotypes of 503 European and 207 Yoruba and Esan donors. A
quarter of the windows carry no effects. They hold all common sites and the
low-frequency sites. There are about 2,650 independent segments, so N·h²/M is
0.9 (3 for a trait with this heritability in 400,000 people).

| Design | People | Traits |
|---|---|---|
| Unrelated | European | polygenic, sparse; cases at 10% and 2% |
| Siblings | European, half in full-sib pairs that share a further 10% of the trait variance | the same |
| Admixed | West African proportion uniform on 0–1, trait mean follows it | polygenic, sparse; polygenic again without the PCs |
| Groups | half European, half West African | polygenic with fourfold residual variance, and with t₅ residuals; each also rank-transformed |

Heritability is 0.4. The polygenic trait has effects at every common site
outside the null windows, with per-allele variance proportional to
[f(1−f)]^−0.25, which is LDAK's model. The sparse trait has one causal site per window with
equal expected contributions, which suits a mixture prior. We run 25 panels
per design. If C1, C2 or C3 is undecided in a cell, panels 25 to 49 of
that design are added for every program and both results are reported.

## Metrics

Null sites lie in the windows without effects. Common means sample MAF of at
least 5%. Rare classes start at a minor allele count of 5, REGENIE's default.

- **Calibration.** Mean χ² (from the p-value, 1 df) and rejection at 1% and 0.1%, averaged per panel, with Student intervals over panels.
- **Calibrated signal.** Mean χ² at effect sites divided by the mean χ² at common null sites of the same program, minus one. Ratios between programs have intervals from a jackknife over panels.
- **Detection.** Share of sparse effect sites with p < 5 × 10⁻⁸, and at a program-specific threshold that rejects 0.1% of common null sites in the other panels.
- **Effects.** Slope through the origin of estimates on the marginal effects implied by the true genetic values, per panel.
- **Tail counts.** Poisson intervals on the number of p-values below 5 × 10⁻⁸.

## Failures

A failed, timed out or non-converged run is a row. Failed and timed out runs
leave no estimate. The tables give the number of panels behind each entry, and a
program with fewer than 90% of a cell's panels is not judged there. LDAK's own
warnings are counted and its results kept.

## Cost

Separate from the runs above, on a machine with nothing else running. The
panels are the archived ladder with 20,000 variants and 1,000 to 100,000
people (`kvik_scale.py`). HRATT with HE and REML, `bolt-inf`, `exact` to
5,000 people and LDAK-KVIK 7.01 run in fresh processes with one requested
thread. Each run waits for a one-minute load below 3. There are five
repeats at 100,000 people and three elsewhere, in rotated order, and
HRATT-HE runs twice per repeat as a noise pair. We report the median and range.
Two programs are not distinguished if the ratio of their medians lies inside
the largest ratio within a noise pair. BOLT-LMM and REGENIE run under
emulation, so their times are listed apart and never ranked.

## Existing studies at the current version

- `denominator_geometry.py`: 100 panels per dispersion level instead of one, with intervals over panels.
- `hratt_followups.py`: all 660 cases of its [protocol](hratt_followups_plan.md) and criteria.
- `atwell_controls.py`: its [protocol](atwell_controls_plan.md) and criteria.
- `exact` against GCTA's `--mlma-loco` on one panel of 2,048 people per design.

## Addendum, 28 December 2026

Written after the main runs had started and before any association result of
theirs was read. The text above is unchanged.

The paper's first claim is that one calibration constant is right on average
and wrong for individual variants. Its only evidence from complete scans is
one simulated panel with an early version of the package. We therefore test
the claim in the official programs.

**Design "neutral".** The 25 admixed panels again, with the polygenic trait
minus its ancestry mean. Genotypes, genetic values and residuals are those of
the admixed design, so the two differ only by the environmental effect. Every
program of the admixed design except HRATT with HE and the BOLT-style mixture
runs with and without the four PCs. We add `bolt-inf` with the spectral
denominator, and `exact` on the first ten panels.

**Metric.** Common null variants are divided into fifths by their squared
correlation with the ancestry proportion. We report the mean χ² and the
rejection at 1% per fifth, and the ratio of the mean χ² of the highest to
that of the lowest fifth, with a jackknife over panels.

| | Claim | Criterion |
|---|---|---|
| C8 | Without PCs, a test scaled by one constant is too small for variants that load on ancestry. PCs remove the difference | Without PCs the ratio is below 0.95 for BOLT-LMM inf and for `bolt-inf`. With the PCs it is within 0.90–1.10 for every program |

## Amendment, 28 December 2026, 16:40

The first runs stopped after 12 panels and started again from the first panel.

The four PCs of the unrelated and sibling panels had followed windows with
strong LD, because every sixth common site is not a pruned set. In those
windows they explained up to 81% of a variant's variance. Programs differ in
whether they remove covariates from the variants as well as from the trait, so
their null χ² there differed for a reason that has nothing to do with their
tests. We found this when `exact` and GCTA disagreed in the same windows. With
`--mlma-no-adj-covar` GCTA agreed with `exact`.

- The PCs now come from common variants pruned within windows to r² below 0.1.
- GCTA's `--mlma-loco` runs with `--mlma-no-adj-covar`.
- The neutral design runs with the others.

Traits, programs, metrics and criteria are unchanged. Before this decision we
had seen a table of two panels per design, made to test the scripts, and the null χ² of
three panels inside and outside those windows. The stopped runs enter no result.

## Amendment, 28 December 2026, 18:30

`exact` runs on the first five neutral panels instead of ten, because each of
its fits took 45 to 60 minutes on the shared machine. No criterion uses it, and
we had read no result of these panels.

Three further arms run on the unrelated, sibling and admixed panels
(`--explore`): HRATT in-sample, HRATT with ten folds and, in siblings, HRATT
with generalized least squares. They show what cross-fitting costs and enter no
criterion.

## Interim look, 28 December 2026, 22:12

We summarised the 97 finished panels because the user of these results asked
for them. Runs, criteria and the extension rule stayed as they were, and the
extension is decided by a script.

The look showed that C4 has a poor target. The marginal effects implied by all
genetic values include chance correlation with the other chromosomes, which
every test that leaves a chromosome out removes. C4 keeps its criterion. We
also report slopes against the effects implied by the variant's own
chromosome, marked as added after this look.

## Amendment, 29 December 2026, 02:35

The first cost study is replaced, after we had seen its results. LDAK 7.01 for
macOS needs `libcholmod`. We had supplied it through `DYLD_LIBRARY_PATH` from a
directory that also holds OpenBLAS, and LDAK loaded that library in place of
Apple's. At 100,000 people it took 97 s instead of 48 s. LDAK now gets
`libcholmod` alone, and the whole ladder ran again, except for BOLT-LMM and
REGENIE, which run once per size under emulation and are not ranked.

LDAK's statistics do not depend on the library. On one panel per design they
were identical in 16 of 17 analyses and differed by at most 0.004 in
−log₁₀ p in the last.

Two unplanned checks at 100,000 people ran before the second ladder: LDAK 6.3 and 7.01
and HRATT with and without a limit on threads, and mixmogam 2.3.0.dev5 against
the current version.

## Addendum, 29 December 2026

The study is complete. Ten folds had more signal than five in the unplanned arms, so they are HRATT's
default since 2.3.0.dev18. We then repeated every HRATT run of this protocol with ten folds, on the same panels
and seeds ([archive](results/20261229-ten-folds/README.md)). The suite's verdicts keep the five folds the criteria
were written for. `--explore` now runs five folds in place of ten.

Since 2.3.0.dev19 HRATT also takes its heritability from HE, and from REML only under strong structure or where HE cannot
identify it. Its runs, the arms, the 25 further panels and its cost ran a second time with these defaults
([archive](results/20261229-hratt-defaults/README.md)), and the paper reports that run for HRATT. The verdicts are still those of
the first run. Every check came out the same in the second. The cost ladder shared the computer with other work this time. It had three repeats
at every size. The five planned at 100,000 people were cut to three when more work arrived.
