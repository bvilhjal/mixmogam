# HRATT with ten folds, 29 December 2026

HRATT cross-fits its scores with ten folds in place of five since 2.3.0.dev18, and `method="auto"` runs it above
5,000 people in place of BOLT-style inf. The [suite of 28 December](../20261228-benchmark-suite/README.md) had ten folds
only in unplanned arms, so we repeated its HRATT runs with them, on the same panels, cases and seeds.

Ten folds gave 0.7–1.7% more signal for quantitative traits and none for case-control traits. Calibration, effects
and the genes found in *Arabidopsis* did not change. At 100,000 people ten folds took 3–6% longer than five, and HRATT
0.4 times as long as BOLT-style inf. In panels of 8,000 people the two were about equal, but HRATT took 2 to 25 times as long
when relatives or principal components were missing.

The choice was made after five folds had been judged on these panels, and nothing here was fixed in advance.
The suite's verdicts keep the five folds.

The heritability is from REML throughout, the default then. HRATT has since moved to Haseman–Elston regression where the structure
is not strong, which took half the time at 100,000 people ([comparison](../20261229-hratt-defaults/README.md)).

## Ten against five folds

**Table 1. Comparison with official programs**, 25 panels of 6,144 people per row, half-widths of 95% intervals 0.01–0.02 for the
null χ² and 0.003–0.008 for ten over five folds

| Panels and trait | Null χ², five folds | Ten folds | Signal, five folds | Ten folds | Ten over five |
|---|---:|---:|---:|---:|---:|
| Unrelated, polygenic | 1.016 | 1.018 | 0.980 | 0.986 | 1.007 |
| Unrelated, sparse | 1.006 | 1.008 | 0.961 | 0.977 | 1.017 |
| Siblings, polygenic | 1.001 | 1.002 | 0.953 | 0.963 | 1.010 |
| Siblings, sparse | 1.006 | 1.009 | 0.953 | 0.968 | 1.016 |
| Admixed, polygenic | 1.006 | 1.005 | 0.949 | 0.961 | 1.013 |
| Admixed, sparse | 1.003 | 1.005 | 0.930 | 0.946 | 1.017 |
| Unrelated, 10% cases | 0.992 | 0.993 | 1.030 | 1.026 | 0.996 |
| Unrelated, 2% cases | 0.992 | 0.992 | 1.024 | 1.024 | 1.000 |
| Siblings, 10% cases | 1.005 | 1.005 | 1.021 | 1.019 | 0.998 |
| Siblings, 2% cases | 0.995 | 0.996 | 0.995 | 0.984 | 0.989 |

The signal is relative to LDAK-KVIK, and to REGENIE with Firth's correction for cases. The interval of the
last row is 0.982–0.996.

- In siblings that were not declared the mean null χ² was 1.07 and 1.05, as with five folds. BOLT-style inf had 1.04 and 1.06.
- Generalized least squares by family had 1.035 and 1.023 times the signal of the default in siblings.
- When residual variance followed ancestry, HRATT rejected 3.2% and 0.08% of the rare null variants of the two groups at a
  nominal 1%, and 1.0% of both with `denominator="marker"` and `transform="rank-normal"`.
- Against BOLT-style inf, the automatic choice until now, HRATT had 0.98–1.02 times the signal for the polygenic trait and
  1.19–1.22 times for the sparse one.

**Weighted and case-control tests.** We repeated HRATT's own tests in 375 of the suite's 660 cases, with the 10 mixed and the
first 15 of 30 null replicates of each setting. Of 825 fits 818 converged, against 820 with five folds. The others had 1% cases, or
structure without principal components. Where both converged:

- Rejection at 10⁻³ changed by at most 0.05 times the nominal rate in any null setting, and λ_GC by at most 0.002.
- The bias of the effects changed by less than one percentage point. Weighted HRATT under selection on the outcome, which had failed the suite's limit of
  5%, was 5.4% low with five folds and 4.6% low with ten (Monte Carlo SE 2.1 and 2.2).
- χ² at the QTL was 0.3–0.5% higher in unweighted tests of quantitative traits and unchanged within 0.3% in case-control tests. In weighted tests it
  changed by between −0.8% and 1.2%.

**RegMap.** HRATT found the same six of seven genes, each ranked first. The smallest p near MOT1 was 4.2 × 10⁻⁷ against
1.1 × 10⁻⁶ with five folds, above the threshold of 2.4 × 10⁻⁷ in both.

## Time and memory

**Table 2. Processor time of a scan on one thread**, with REML

| People × variants | Panel | HRATT, ten folds (s) | BOLT-style inf (s) | HRATT relative to BOLT-style inf |
|---|---|---:|---:|---:|
| 100,000 × 20,000 | Unrelated | 50 | 132 | 0.4 |
| 8,000 × 40,000 | Unrelated | 7 | 7 | 0.9 (0.7–1.3) |
| 8,000 × 40,000 | Half in sibling pairs, given in `relatedness` | 8 | 14 | 0.7 (0.6–0.9) |
| 8,000 × 40,000 | The same, not given | 27 | 14 | 3.3 (1.9–3.4) |
| 8,000 × 40,000 | Three populations, F_ST 0.05, two principal components | 7 | 7 | 0.9 (0.8–1.0) |
| 8,000 × 40,000 | The same without components | 156 | 6 | 23 (20–25) |
| 4,000 × 160,000 | Unrelated, strong LD in blocks of 40 | 34 | 10 | 2.8 (2.5–3.3) |

The first row is wall time of whole processes from the suite: 48 s with
[five folds](../20261228-benchmark-suite/cost/measurements.csv), and 3.3% more with ten in
[paired runs](../20261228-benchmark-suite/cost/folds.csv). In the other rows the seconds are from the last round of fits, when the computer was
nearly idle, and the ratios are medians and ranges over two to seven rounds. Other jobs ran beside the earlier rounds and made equal fits differ by up to
2.6 times. λ_GC was 1.01–1.05 in all of them.

- When strong structure remains after the covariates, HRATT refits each of the 22 chromosomes once per fold and warns. This happened
  without the pairs and without the components. Ten folds then took 1.2 and 1.6 times as long as five, and 1.6 times in a third panel (means of two pairs).
- Ten folds need 363 KB for the Gram matrices of 128 variants, and 13.3 KB more per covariate column. The default budget of 2 GB
  holds 680,000 variants with an intercept and 500,000 with ten principal components. With room for 61% of its blocks a fit took 1.7–2.0 times
  as long as with room for all.

## Files

| File | Content |
|---|---|
| `programs/` | As in the suite, for HRATT only. Names that end in ", five" are the suite's runs. `contrasts.csv` pairs ten with five folds and with the other programs |
| `followups/paired.csv` | Rejection relative to nominal, λ_GC and bias with five and ten folds on the same cases |
| `followups/statuses.csv` | Every fit with its status |
| `atwell/` | HRATT's scans and gene windows |
| `cost/runs.csv` | Every timed fit |
| `cost/panels.py` | Builds the panels of `runs.csv` and times one fit |
| `compare.py` | Makes `programs/` and `followups/` from the per-panel files, which are too large for Git |

`manifest.json` records versions and hashes. The runs used the code of 2.3.0.dev17 with the new default of ten folds:

```sh
python benchmarks/programs.py --reference REF --tools tools.json --out RUN/main --jobs 3 \
    --only HRATT HRATT-HE "HRATT, no pairs" "HRATT, both options"
python benchmarks/programs.py --reference REF --tools tools.json --out RUN/gls --jobs 3 --explore --designs siblings --only "HRATT, GLS"
python benchmarks/hratt_followups.py --out RUN/followups --jobs 3 --null-reps 15   # runs the other methods too
python benchmarks/atwell_controls.py --out RUN/atwell
```
