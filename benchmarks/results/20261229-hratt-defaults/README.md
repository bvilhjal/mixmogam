# HRATT with its present defaults, 29 December 2026

Every analysis of HRATT in the [paper](../../../report/mixmogam_report.pdf), its
[supplement](../../../report/mixmogam_supplement.pdf) and the README, run again with the defaults that HRATT has since
2.3.0.dev19: ten cross-fitting folds, and the heritability from Haseman–Elston regression (HE), with REML under strong
structure and where HE cannot identify it. The [suite of 28 December](../20261228-benchmark-suite/README.md) ran HRATT
with its defaults at the time, five folds and REML. It has the other programs and decides the claims fixed in advance.

The panels, cases and seeds are the suite's. The repeat was not planned, and both defaults were chosen after we had
seen the suite's results on the same data. Every check of the claims about the comparison of programs came out the
same ([`programs/criteria.csv`](programs/criteria.csv)).

**Table 1. HRATT now and in the suite**, 25 panels of 6,144 people per row, 95% intervals in brackets. The signal of
quantitative traits is relative to LDAK-KVIK and that of case-control traits to REGENIE with Firth's correction

| Panels and trait | Mean null χ², suite | Mean null χ², now | Signal, now | Now relative to the suite |
|---|---:|---:|---:|---:|
| Unrelated, polygenic | 1.02 (1.00–1.04) | 1.02 (1.00–1.04) | 0.983 (0.975–0.992) | 1.004 (0.998–1.010) |
| Unrelated, sparse | 1.01 (0.98–1.03) | 1.01 (0.99–1.03) | 0.971 (0.966–0.977) | 1.011 (1.005–1.016) |
| Siblings, polygenic | 1.00 (0.98–1.02) | 1.00 (0.98–1.02) | 0.958 (0.950–0.966) | 1.005 (0.999–1.011) |
| Siblings, sparse | 1.01 (0.99–1.02) | 1.01 (0.99–1.03) | 0.959 (0.950–0.967) | 1.006 (1.000–1.013) |
| Admixed, polygenic | 1.01 (0.99–1.02) | 1.00 (0.99–1.02) | 0.958 (0.951–0.965) | 1.010 (1.005–1.015) |
| Admixed, sparse | 1.00 (0.98–1.02) | 1.00 (0.98–1.02) | 0.940 (0.936–0.944) | 1.010 (1.006–1.015) |
| Unrelated, 10% cases | 0.99 (0.97–1.01) | 0.99 (0.97–1.01) | 1.028 (1.010–1.046) | 0.997 (0.993–1.002) |
| Unrelated, 2% cases | 0.99 (0.97–1.01) | 0.99 (0.97–1.01) | 1.024 (0.976–1.075) | 1.001 (0.992–1.009) |
| Siblings, 10% cases | 1.01 (0.99–1.02) | 1.00 (0.99–1.02) | 1.021 (0.997–1.044) | 1.000 (0.993–1.006) |
| Siblings, 2% cases | 0.99 (0.98–1.01) | 1.00 (0.98–1.01) | 0.984 (0.942–1.028) | 0.990 (0.983–0.997) |

Over 50 panels of unrelated people the signal was 0.982 (0.977–0.987) times LDAK-KVIK's for the polygenic trait and
0.968 (0.965–0.972) for the sparse one ([`programs/extended_contrasts.csv`](programs/extended_contrasts.csv)).

## Cross-fitting

**Table 2. Ten folds, five folds and in-sample scores**, with HE in all. The signal is relative to in-sample scores, and
the slope is that of estimated effects on those of the variant's own chromosome, for the sparse trait

| Panels | Signal, ten folds | Signal, five folds | Slope, ten folds | Slope, five folds | Slope, in-sample |
|---|---:|---:|---:|---:|---:|
| Unrelated, polygenic / sparse | 0.987 / 0.988 | 0.980 / 0.969 | 1.000 | 0.999 | 0.875 |
| Siblings, polygenic / sparse | 0.971 / 0.972 | 0.962 / 0.952 | 1.003 | 1.004 | 0.843 |
| Admixed, polygenic / sparse | 0.990 / 0.989 | 0.979 / 0.972 | 0.993 | 0.993 | 0.872 |

Theory predicts 0.987 with ten folds and 0.973 with five. Siblings lose more, because their folds keep families
together. Generalized least squares by family gave them 3.5% (2.7–4.3) and 2.4% (1.8–3.0) more signal than the default.

## HE against REML

**Table 3. HRATT with HE and with REML**, ten folds in both

| Panels and trait | Mean null χ², REML | Mean null χ², HE | Signal, HE relative to REML |
|---|---:|---:|---:|
| *Components and pairs given, HE is the default* | | | |
| Unrelated, polygenic | 1.018 (0.999–1.037) | 1.016 (0.996–1.036) | 0.997 (0.992–1.002) |
| Unrelated, sparse | 1.008 (0.985–1.032) | 1.007 (0.985–1.029) | 0.994 (0.989–0.999) |
| Siblings, polygenic | 1.002 (0.983–1.020) | 1.001 (0.983–1.020) | 0.995 (0.991–1.000) |
| Siblings, sparse | 1.009 (0.992–1.026) | 1.009 (0.992–1.026) | 0.991 (0.987–0.995) |
| Admixed, polygenic | 1.005 (0.992–1.018) | 1.005 (0.992–1.017) | 0.997 (0.994–1.000) |
| Admixed, sparse | 1.005 (0.986–1.024) | 1.004 (0.984–1.023) | 0.993 (0.990–0.996) |
| Unrelated, 10% cases | 0.993 (0.975–1.011) | 0.992 (0.974–1.011) | 1.002 (0.999–1.004) |
| Unrelated, 2% cases | 0.992 (0.975–1.010) | 0.992 (0.975–1.010) | 1.000 (0.999–1.001) |
| Siblings, 10% cases | 1.005 (0.986–1.025) | 1.005 (0.985–1.024) | 1.002 (0.999–1.004) |
| Siblings, 2% cases | 0.996 (0.977–1.015) | 0.996 (0.977–1.015) | 1.001 (1.000–1.001) |
| Two ancestries, unequal variance | 1.066 (1.045–1.087) | 1.065 (1.044–1.085) | 0.997 (0.994–1.000) |
| Two ancestries, heavy tails | 1.007 (0.991–1.022) | 1.006 (0.991–1.021) | 0.995 (0.993–0.998) |
| *Pairs or components missing, REML is the default* | | | |
| Siblings, polygenic, pairs not given | 1.070 (1.049–1.091) | 1.009 (0.991–1.028) | 0.992 (0.988–0.997) |
| Siblings, sparse, pairs not given | 1.050 (1.035–1.066) | 0.997 (0.982–1.011) | 0.989 (0.986–0.993) |
| Admixed, polygenic, no components | 0.995 (0.974–1.015) | 5.797 (2.736–8.858) | 0.128 (0.074–0.221) |
| Admixed, trait without ancestry, no components | 1.028 (1.015–1.042) | 1.161 (1.003–1.319) | 0.773 (0.649–0.922) |

HE weights each eigenvector of the kinship matrix by its squared eigenvalue. Under strong structure the leading ancestry
axes decide the estimate, and what is left of the ancestry inflates the tests. Siblings that were not declared set off
the same structure test. There HE was calibrated and REML was not. The default takes REML in both cases, because the
test cannot tell them apart. [`estimator.csv`](estimator.csv) gives the estimator of every run.

In 11 of 36 null fits with 60 to 120 unrelated people and 20,000 variants the HE moments did not identify the
heritability, and the default took REML. This did not happen in 24 fits with 250 or 500 people. These fits are not archived.

## Rare variants

With a residual variance that differed fourfold between two ancestries, HRATT rejected 3.2% of the rare null variants seen
only in the more variable group and 0.08% of those seen only in the other, at a nominal 1%. With
`denominator="marker"` and `transform="rank-normal"` it was 1.0% of both ([`programs/rare.csv`](programs/rare.csv)).

**Table 4. HRATT in the [study of the two options](../20261228-rank-normal/README.md)**, columns as in its Table 1

| Test | False hits | Null rejection, A only (%) | B only (%) | Detection, Gaussian (%) | Detection, t₅ (%) |
|---|---:|---:|---:|---:|---:|
| Default | 108 | 2.80 ± 0.18 | 0.09 ± 0.03 | 7.6 ± 2.3 | 7.4 ± 2.4 |
| Transform | 0 | 1.59 ± 0.11 | 0.49 ± 0.07 | 23.4 ± 4.0 | 22.5 ± 3.8 |
| Marker variance | 34 | 0.98 ± 0.10 | 1.02 ± 0.11 | 28.5 ± 4.5 | 26.8 ± 4.7 |
| Marker variance, transform | 0 | 0.98 ± 0.09 | 0.97 ± 0.10 | 33.8 ± 4.2 | 30.9 ± 4.6 |

With continuous admixture detection was 10.2% (Gaussian) and 12.3% (t₅) with both options, against 7.2% and 7.4% by default.

## Weighted and case-control tests

All 660 cases of the suite's [protocol](../../hratt_followups_plan.md) ran again, with samples of 5,000 people from populations of 40,000. The
fits of the other methods are identical to the suite's. Of 2,320 fits 2,315 converged. The five others had structure without principal components.

**Table 5. The criteria of the protocol**

| | Claim | Suite | Now |
|---|---|---|---|
| F1 | Effects are within 5% or two standard errors | 8 of 9 pass. Weighted effects 5.4% low (SE 2.1) under selection on the outcome | 9 of 9 pass. Weighted effects 4.6% low (SE 2.2) there |
| F2 | Cross-fitting and weighting keep the signal | Pass | Pass. QTL χ² 1.005–1.013 times that with in-sample scores for quantitative traits, 0.995–0.997 for case-control traits |
| F3, F4, F5, F7 | Null rejection within the set limits, for quantitative and case-control traits, with ancestry and with polygenic signal | Pass | Pass |
| F6 | Cross-fitting costs at most 25% more time, weighting at most 30% | Weighting fails, 1.69 times on a quiet machine | Weighting fails, 1.83 times. Cross-fitting 1.16 and 1.12 times. The machine was shared |

Rejection at 10⁻³ changed by at most 0.063 times the nominal rate in any null setting and λ_GC by at most 0.002. The suite judges the criteria. `completion.json`
calls the run incomplete because of the five fits ([`followups/paired.csv`](followups/paired.csv), [`criteria.json`](followups/criteria.json)).

## RegMap

The *Arabidopsis* accessions are strongly structured, so HRATT takes REML for all eight traits. It found six of the seven
genes known in advance, each ranked first genome-wide. For MOT1 the smallest p-value was 4.2 × 10⁻⁷, against a threshold of
2.4 × 10⁻⁷ ([`atwell/windows.csv`](atwell/windows.csv)). With HE in place of REML HRATT found the same six, with HKT1 ranked
second. The heritabilities differed widely, for instance 0.35 against 1.00 for avrRpt2
([`atwell/heritability.csv`](atwell/heritability.csv)), as expected in 84 to 166 accessions.

On ranks HRATT's smallest p-value went from 1.4 × 10⁻⁸ to 9.3 × 10⁻¹² for FRI, from 6.3 × 10⁻⁹ to 3.8 × 10⁻⁷ for HKT1 and from
4.2 × 10⁻⁷ to 2.2 × 10⁻⁸ for MOT1, each time at rank 1 on the transformed scale. With the threshold above it finds MOT1 there and misses HKT1, as in the
[study of the two options](../20261228-rank-normal/README.md) ([`rank/regmap.csv`](rank/regmap.csv)). The scans of the other methods are identical to those of that study.

## Time and memory

**Table 6. Wall time of whole scans of 20,000 variants on one thread**, medians and ranges of three fits, six for HRATT, and the ratio with its 95% interval

| People | HRATT | HRATT, REML | BOLT-style inf | LDAK-KVIK 7.01 | LDAK-KVIK over HRATT, within repeats |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 2.6 s (2.5–3.1) | 2.5 s (2.4–2.6) | 2.1 s (2.0–2.2) | 1.9 s (1.8–2.5) | 0.78 (0.59–1.03) |
| 2,500 | 2.7 s (2.7–2.8) | 3.1 s (3.0–3.1) | 2.9 s (2.8–3.1) | 2.1 s (2.0–2.6) | 0.82 (0.58–1.16) |
| 5,000 | 3.4 s (3.3–3.5) | 4.2 s (4.1–6.0) | 4.5 s (4.5–4.7) | 3.3 s (3.2–3.3) | 0.96 (0.89–1.03) |
| 10,000 | 4.8 s (4.7–5.2) | 6.6 s (6.5–6.6) | 8.5 s (8.4–8.6) | 6.0 s (5.9–6.0) | 1.22 (1.15–1.30) |
| 20,000 | 7.3 s (7.1–8.5) | 11.7 s (11.5–11.9) | 20 s (19.9–20.4) | 12.1 s (12.0–14.9) | 1.73 (1.43–2.09) |
| 50,000 | 16.6 s (15.6–20.1) | 30 s (28.4–29.9) | 61 s (57.2–62.0) | 29 s (28.2–31.0) | 1.73 (1.68–1.78) |
| 100,000 | 31 s (30.6–34.0) | 63 s (58.8–66.4) | 172 s (162.8–181.4) | 55 s (50.5–61.5) | 1.75 (1.41–2.18) |

The panels are the suite's. Other programs used one to five of the computer's ten cores, and all times are 10–30% longer than in the suite, which had the
computer to itself and HRATT with five folds. We had planned five repeats at 100,000 people and stopped after three, when more work reached the computer. On the quiet
computer four fits with ten folds and HE took 26–29 s and 2.5 GiB ([`folds.csv`](../20261228-benchmark-suite/cost/folds.csv)), and LDAK-KVIK 48 s and 1.2 GiB. The peaks in
`cost/measurements.csv` read too low, because macOS compresses memory when it is short, so the paper takes them from the suite.

**Table 7. Processor time of a scan on one thread**, medians in seconds, with the range of the ratio over the paired rounds

| People × variants | Panel | HRATT | BOLT-style inf | HRATT relative to BOLT-style inf |
|---|---|---:|---:|---:|
| 8,000 × 40,000 | Unrelated | 5 | 8 | 0.6 (0.6–0.6) |
| 8,000 × 40,000 | Half in sibling pairs, given in `relatedness` | 8 | 9 | 0.8 (0.8–0.8) |
| 8,000 × 40,000 | The same, not given (REML) | 34 | 8 | 4.2 (3.3–4.2) |
| 8,000 × 40,000 | Three populations, two principal components | 6 | 9 | 0.6 (0.6–0.7) |
| 8,000 × 40,000 | The same without components (REML) | 159 | 8 | 20 (19–20) |
| 4,000 × 160,000 | Unrelated, strong LD | 41 | 13 | 3.1 (2.9–3.2) |

These are the panels of the [ten-fold archive](../20261229-ten-folds/cost/panels.py), in alternating order, three rounds
each and two without components, while another program used four of the ten cores.
λ_GC was 1.01–1.05 in all of them.

## Files

| File | Content |
|---|---|
| `programs/` | As in the suite, for HRATT only. "HRATT" is the default. Names that end in ", REML" or ", HE" are one estimator throughout, with ten folds, and ", HE" is left out where it is the default. ", protocol" marks the suite's runs. "HRATT, 5 folds" and "HRATT, in-sample" have HE. `extended_*.csv` include the 25 further panels |
| `rank/` | HRATT's counts per panel and rates in the study of the rank transform and the marker variance, and the RegMap scans on both scales |
| `followups/` | As in the suite. `paired.csv` sets each HRATT test beside its run in the suite, over the cases where both converged |
| `atwell/` | HRATT's scans, gene windows and heritabilities with both estimators |
| `cost/` | `measurements.csv` has every fit of Table 6 and `runs.csv` those of Table 7 |
| `scalability/gram.json` | HRATT with its Gram matrices in memory, rebuilt or on disk, from the suite's [`bench.py`](../20261228-benchmark-suite/scalability/bench.py) |
| `estimator.csv` | The estimator that the default takes in every run of `programs/` |
| `compare.py`, `rank_scan.py`, `estimator.py`, `regmap_h2.py` | Make the tables, the counts in `rank/`, `estimator.csv` and `atwell/heritability.csv` |

`manifest.json` records versions and hashes. The runs with REML are from [`20261229-ten-folds`](../20261229-ten-folds/README.md),
the others were made with HE in every run and the default takes them where `estimator.csv` says so:

```sh
python benchmarks/programs.py --reference REF --tools none.json --out HE/main --jobs 4 --only HRATT "HRATT, no pairs" "HRATT, both options"
python benchmarks/programs.py --reference REF --tools none.json --out HE/gls --jobs 4 --explore --designs siblings --only "HRATT, GLS"
python benchmarks/programs.py --reference REF --tools none.json --out NOW/arms --jobs 4 --explore --only "HRATT, in-sample" "HRATT, 5 folds"
python benchmarks/programs.py --reference REF --tools none.json --out NOW/extension --jobs 4 --designs unrelated --first 25 --panels 25 --only HRATT
python benchmarks/hratt_followups.py --out NOW/followups --jobs 4
python benchmarks/program_cost.py --tools ldak.json --out NOW/cost --max-load 9
python rank_scan.py REF rank/counts.csv.gz 4
python compare.py --suite SUITE --reml TEN --he HE --now NOW
python benchmarks/program_slopes.py --reference REF --out he.csv HE/main HE/gls NOW/arms
python benchmarks/program_slopes.py --reference REF --out reml.csv TEN/main
python compare.py --slopes he.csv reml.csv
```

The released code takes REML where the default does. Six panels ran again with it, and their p-values are bit-identical to the runs with HE or REML that
`estimator.csv` names. The five-fold runs are bit-identical to those of the suite's arm HRATT-HE, and the weighted fits to those of the ten-fold archive,
which had HE already. The rows with HE in `atwell/` are from `benchmarks/atwell_controls.py` with HE in every scan.
