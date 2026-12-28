# MixMoGAM calibration, power and cost on 28 December 2026

This [focused replay](../../december_replay_plan.md#scope-amendment-28-december-2026)
tested the unreleased Python changes relative to `cc679b38`. Both versions
identify as 2.3.0.dev13. The [source digests](source.json) and
[package patch](package.patch) distinguish them. All panels are synthetic.

**Table 1. Detection at a common target of 0.1% null rejection.** Entries
are percentages. Differences are percentage points with paired 95%
bootstrap intervals. [Estimates](estimates/detection.csv) include
uncertainty for both rates and both differences.

| Design | BOLT-style mixture | HRATT-REML | Mixture minus HRATT | Realized rejection, mixture / HRATT |
|---|---:|---:|---:|---:|
| Independent | 83.59 | 81.15 | +2.44 (+0.68 to +4.10) | 0.104 / 0.100 |
| Linked and structured | 81.05 | 82.91 | −1.86 (−3.52 to +0.98) | 0.093 / 0.107 |

Each method trained its threshold on other panels. The bootstrap refit
both thresholds on each of 2,000 paired draws of whole panels. There were
128 panels per design, each with 384 people, 960 markers and eight targets.
The second design also changes ancestry and background effects. No single
advantage holds across both designs.

The [20 December experiment](../20261220-dev13-checks/README.md) reproduced
its summary exactly across 1,152 fresh fits. The maximum absolute change
among stored target and lower-tail p-values was 3.02 × 10⁻⁸. The
[calibration results](estimates/calibration.csv) still flag the default
infinitesimal test. With two, four and sixteen equal leave-one-chromosome-out
(LOCO) groups, rejection at nominal 1% was 2.44%, 1.56% and 1.16%
(panel SE 0.11, 0.07 and 0.05 points). The alternative scale is a diagnostic.
It pushed rejection to 0.68% on the unequal four-group sibling panels.
It cannot serve as a general correction.

## Changed methods

- [Stage 1](audit.json) matched the Pearson thinning rule on all 32 panels
  with shared no-calls. The parent retained 2,109 extra markers. Reordering
  chromosomes with their LDpred3 penalties changed no p-value on 20 panels.
  Deliberately misaligning penalties changed results on all 20.
- [Binary HRATT](estimates/binary.csv) completed 320 scans per revision on
  32 panels per design with 60 cases among 1,200 people. With 1% missing
  calls, common-marker null rejection was 0.934% (SE 0.055 points) without
  structure and 0.941% (0.078) with structure. Targets were detected at
  0.05/800 in 22.66% and 21.09% of tests. Both changes from complete calls
  were zero on average (paired SE 0.79 and 0.56 points).
- All 2,048 unstructured sparse tests agreed with the independent conditional
  calculation within 10⁻¹⁵. Rejection fell from 1.074% to 0.488%
  (−0.586 ± 0.136 points, paired SE). The change reflects discrete tails.
  The structure guard sent all 2,048 structured tests to the approximation.
  Their 0.781% rate (SE 0.222 points) is imprecise. Neither experiment
  resolves calibration at 5 × 10⁻⁸.
- The [mapped scan](mapped.json) verified the same outputs across 524,288
  markers. Compared with the older `ae8db811` implementation, traced
  allocation through the first block fell from 21,507,187 to 95,062 bytes.
  This measures temporary allocations separately from resident memory.

## External reference

The [quantitative comparison](estimates/kvik.csv) uses the same archived
800-person, 6,000-marker panels across methods. It refits both steps of
[official LDAK-KVIK 6.3](literature/sota-search.md) for all 96 cases.
The two LD settings each have six paired replicates per scenario.
On the genetic null the 1% endpoint covers all markers. Under a mixed
trait it covers the reserved chromosome. Detection counts the ten targets
at 0.05/6,000.

All 384 processes returned complete scans. Six of 96 HRATT fits failed
a convergence diagnostic, all under unadjusted confounding on mixed
traits. Review of the saved LDAK logs added upper caps and repeated
variational-Bayes warnings missed by the launch parser. We retained its
original flags. In total 52 of 96 LDAK fits had at least one flag. The
overlapping counts are 18 lower and 28 upper heritability caps,
10 imprecision warnings and 15 fits with convergence warnings.
The `returned` rows include all outputs. The `unflagged` rows restrict
each pair to fits without these flags. The records separately count chunk
exclusions and removal of the polygenic contribution by model selection.
See the [panel rows](kvik-panels.csv) for the corresponding denominators
and comparisons with each method's archived output.

Under confounding without covariates, HRATT rejected 0.57% and 0.64%
of null tests, versus 13.73% and 15.83% for LDAK. With two ancestry PCs
these became 0.97% and 0.93% versus 1.00% and 0.97%. On those adjusted
mixed traits the paired HRATT minus LDAK detection differences were
0.00 and −1.67 points (SE 0.00 and 1.67). Equal counts on six panels
do not establish equivalence. The unadjusted stress test cannot rank power.

All 96 official vectors reproduced the October input archive exactly.
All methods retained their own finite masks and Bonferroni decisions.
Maximum absolute log₁₀ p differences relative to October were 0.934
for HRATT, 0.656 for the infinitesimal test and 0.0000142 for exact
LOCO. The [direct 16 December comparison](december-parity.csv) resolves
when the larger changes arose. Against December, the largest absolute
log₁₀ p change was 0.00000102 for HRATT and zero for the other three
methods. No 1% rejection or Bonferroni call changed across 2,304,000
tests. [Verification script](december_anchor.py)

No unflagged LDAK pairs remained under unadjusted confounding, so the
stress results use returned outputs only. All six pairs per LD setting
remained for the PC-adjusted mixed-trait comparison. Fields prefixed
`pc_` compare that covariate adjustment with the same unadjusted traits.
Fields prefixed `vs_archive_` compare against the October input archive.
A blank estimate means there were no eligible pairs. SE needs two pairs.

## Time and peak memory

**Table 2. Five interleaved pairs per fixed panel.** Warm times are medians
in seconds. The ratio is the median of paired reference / candidate times
with the interquartile range. Memory is the median peak resident size
in MiB with the maximum in parentheses. The arrow runs from parent to
revision, except that band rows compare the revised default with the
optional band solver. [Measurements](pairs/measurements.csv) ·
[Agreement checks](pairs/comparisons.csv) · [Summary](pairs/summary.csv)

| Workload | Warm s | Ratio (IQR) | Noise bound | Peak MiB (max) | Verdict |
|---|---:|---:|---:|---:|---|
| Binary, 1% missing | 3.1652 → 0.5651 | 5.60 (5.60–5.81) | 1.09 | 235 (293) → 260 (332) | faster |
| Binary, complete | 0.1397 → 0.1146 | 1.23 (1.21–1.24) | 1.11 | 221 (229) → 214 (230) | faster |
| HRATT-HE | 0.2797 → 0.1949 | 1.41 (1.40–1.48) | 1.05 | 218 (260) → 214 (247) | faster |
| Packed scan | 0.1638 → 0.1290 | 1.26 (1.25–1.36) | 1.07 | 237 (240) → 232 (266) | faster |
| Spectral, four traits | 0.4944 → 0.2649 | 1.87 (1.78–1.94) | 1.16 | 205 (282) → 230 (264) | faster |
| Exact, 384 | 0.0385 → 0.0366 | 1.06 (1.04–1.08) | 1.05 | 186 (187) → 191 (193) | faster |
| Band, 384 | 0.0366 → 0.0428 | 0.87 (0.85–0.90) | 1.05 | 191 (193) → 188 (193) | slower |
| Exact, 768 | 0.1447 → 0.1391 | 1.03 (0.99–1.05) | 1.11 | 211 (251) → 211 (244) | not distinguished |
| Band, 768 | 0.1391 → 0.1065 | 1.25 (1.24–1.31) | 1.11 | 211 (244) → 211 (218) | faster |
| Exact, 1536 | 0.6341 → 0.6346 | 1.03 (0.98–1.05) | 1.17 | 282 (301) → 287 (303) | not distinguished |
| Band, 1536 | 0.6346 → 0.3891 | 1.61 (1.61–1.65) | 1.17 | 287 (303) → 297 (317) | faster |

All 135 single-thread workers and 95 agreement checks passed on the
Apple M2 Pro. Each fixed panel used five rotated repeats in fresh
processes, with a second revised run to measure noise. A directional
claim required four of five ratios on the same side of one and a median
outside the larger of 1.05 and the worst duplicate ratio in either
direction. Warm times exclude the first call. Peak RSS includes both
calls, imports and output. The packed scan excludes model construction.
The two larger default exact comparisons were within noise. The band
solver was slower at 384 people and faster at 768 and 1,536. These
three points do not establish a general crossover size.

Across the tested range, log median warm time versus log sample count
had slopes 2.02 ± 0.06 for the parent, 2.06 ± 0.08 for the revision and
1.59 ± 0.16 for band. Regression SEs have one residual degree of freedom.
These slopes describe one panel per size with 2,048 markers and four
groups. [Timing protocol](../../revision_pairs_plan.md) ·
[Scaling estimates](pairs/completion.json)

## Reproduction and limits

The [manifest](manifest.json) maps extracts to the local raw run and
records the parent, dirty patch, plans, interpreter, commands and input
hashes through the linked records. [drivers.zip](drivers.zip) preserves
the exact run drivers, including the original parser. The [ledger](ledger.jsonl)
contains the commands and resource measurements. Published logs replace
the local home directory, temporary directory and machine name with
`$HOME`, `$TMPDIR` and `benchmark-host`. The manifest preserves the original
digests in `original_metadata_sha256`. The two
[pilots](pilots/) only check the revised weighting and follow-up drivers.
They cannot satisfy the full protocols.

From the MixMoGAM root, rebuild the estimates in a new directory.

```sh
d=benchmarks/results/20261228-working-tree
out=$(mktemp -d)
python "$d/summarize.py" "$out/estimates"
diff -r "$d/estimates" "$out/estimates"
```

For a new run, use LDpred3 0.11.39 at the recorded revision, the fast
extra, Git history in the sibling phensim checkout and the archived LDAK
6.3 executable. The [script](repeat.sh) reconstructs the frozen package,
checks source digests, and runs the scientific and cost comparisons.
Append `--prepare-only` to check source reconstruction without fitting.
The optional pilots have separate commands in the ledger.

```sh
PY=$(command -v python) LDAK="$HOME/bin/ldak63" bash "$d/repeat.sh" "$out/replay"
```

This focused run omits the large scale, full weighting, format, positive
control, extra ancestry-PC and historical release studies. It tests the
Python and Numba paths on one host. The results describe these designs
and sizes. They do not predict clinical performance or rank current
external releases.
