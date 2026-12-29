# Quickstart

This page walks through a typical analysis: load genotypes and phenotypes, add
ancestry principal components (PCs), run a LOCO scan, then the optional extras.
Use Python 3.10 or later in the 2.3 development checkout. The commands
below include HRATT and `step2`, which are absent from version 2.0.1.

```sh
git clone https://github.com/bvilhjal/mixmogam.git
cd mixmogam
python -m pip install -e ".[fast,plot]"
python -m mixmogam --version
python -m mixmogam step2 --help
```

Other extras (`formats`, `bgen`, `hdf5`, `dataframe`) go in the same brackets.
The `bgen` extra pulls in `cbgen`, which has no wheels for Python 3.13 or later
and compiles from source there: it needs a C compiler, CMake and network access,
and with GCC 14 or later also
`CFLAGS="-std=gnu17 -Wno-error=implicit-function-declaration"`.
Developers also need:

```sh
python -m pip install -e ".[test,lint]"
```

Replace the example paths with your files. For an analysis that generates
its own data, see the [tutorial](tutorial.md). The examples below use
hard-called genotypes (PLINK, PGEN, VCF/BCF, or BGEN with a hard-call threshold) and a
phenotype file keyed by sample ID.

Terms used below: LOCO, leave-one-chromosome-out; REML, restricted maximum
likelihood; HE, Haseman-Elston regression; EMMA/EMMAX, the mixed-model fit and plug-in
F test behind `exact`; MLMM, the multi-locus mixed model; GxE,
gene-by-environment interaction; Kish effective sample size, n adjusted for unequal weights.

## Load genotypes

```python
from mixmogam import Genotypes

gt = Genotypes.load_plink("data/cohort", mmap=True)  # .bed/.bim/.fam, two-bit mapped calls
# or: Genotypes.load_eigenstrat("data/prefix")
# or: from mixmogam.io.regmap import read_regmap (v1 CSV formats)
# or: Genotypes.load("data/cohort.pgen", packed=True)
# or: Genotypes.load("data/cohort.vcf.gz", packed=True)

gt = gt.filter_variants(min_mac=5, max_missing=0.1)
```

`mmap=True` reads calls straight from the .bed file. Variant filtering and
sample selection keep packed mapped inputs mapped: non-contiguous variants
and changed sample sets are copied in bounded chunks to a temporary file
(`TMPDIR`, or `directory=` on the filters). Budget disk for that subset.
Unchanged samples and contiguous variants share read-only mapped storage;
writable in-memory inputs keep independent copies when selected by indices.
Filter variants after
aligning samples, since `min_mac` and `max_missing` count the samples present.
`mixmogam gwas` does not filter variants. No-calls are replaced by the
variant's mean.

## Load phenotypes and align

```python
from mixmogam.io.phenofile import read_phenotypes

pheno = read_phenotypes("phenotypes.csv")    # wide, long, or PLINK; .gz also accepted
samples, y = pheno.complete("FT")
gt, _ = gt.align_samples(samples)
```

## Covariates and ancestry PCs

```python
import numpy as np
from mixmogam.io.covariates import read_covariates, write_covariates
from mixmogam.pca import principal_components

cov = read_covariates("covariates.txt", sample_ids=gt.sample_ids)  # PLINK .cov or sample_id layouts
pcs = principal_components(gt, k=10)          # exact SVD of a thinned marker panel
# solver="randomized" computes only the leading subspace when k is small
X = np.column_stack([cov.values, pcs])
write_covariates("pcs.txt", gt.sample_ids, pcs, names=[f"PC{j}" for j in range(1, 11)])
```

Rows are matched on the sample ID column (the PLINK IID), and missing values
are rejected with the offending samples named. Include PCs whenever weights or
case fractions vary with ancestry or the environment tracks it; their scale
does not matter.

Use enough components to span the ancestry structure, K - 1 for K discrete
populations. In one simulated replicate of four populations with
population-specific environments (1,000 x 10,000), two components left 58% of
the environment in the trait and three left 0.3%. With three, every method
converged and they agreed. With two, BOLT-style mixture (mixmogam) and HRATT, with
HE or REML, hit their iteration caps and returned the statistics of failed
fits, while the exact path and BOLT-style inf (mixmogam) converged
([archive](../benchmarks/results/20261025T201718Z-kvik-covariates-small/README.md)).
`principal_components(..., return_info=True)` reports the
`explained_variance_ratio`, which shows where the spectrum drops off.

The marker panel is thinned at random and not pruned for LD. In a sample with
little structure, a component can then follow a haplotype block, such as an
inversion or the HLA, and remove the signal of the variants in it. In a
simulated European sample ten default components explained up to 90% of the
variance of a common variant, and 5% after pruning to r² < 0.1. Prune first, for
example with PLINK's `--indep-pairwise`, and pass the pruned variants with
`n_markers=None, solver="randomized"`, or supply external PCs.

Check `extra["cv_converged"]` and `extra["loco_converged"]` before reading any
HRATT or BOLT-style mixture (mixmogam) statistic. `hratt` always reports both
(with an LDpred3 stage 1 they are false when a lassosum2 fit stopped above 10x
its KKT tolerance or a fast chain, refits included, has an h2 split R-hat above
1.1). `bolt` reports CV convergence on every fit and LOCO convergence
whenever the mixture reached the LOCO fit. The mixture can still fail
calibration. Check `extra["use_mixture"]` to see which test supplied the
p-values and `extra.get("note")` for the reason for a fallback. With
`exact` and `bolt-inf`, a failed solve raises. The accompanying `RuntimeWarning`
is shown once per session by default, so test the flags yourself when looping
over traits.

The float64 SVD has a 4 GiB working-memory budget, checked before
allele-frequency scanning and panel allocation; the estimate excludes the
resident genotypes and library overhead. For larger cohorts lower `n_markers`
or supply external PCs; `max_memory_gib=8` raises the budget without changing
the algorithm (CLI: `pca --max-memory-gib`, `gwas --pca-max-memory-gib`).

## Association scan (LOCO by default)

The README lists [options by situation](../README.md#options-by-situation) with their benchmark results.

```python
from mixmogam import gwas

result = gwas(y, gt)                         # exact LOCO EMMAX to 5,000 samples, HRATT above
result = gwas(y, gt, X=X, method="exact", n_threads=4)  # parallel standardization (fast extra)
result = gwas(y, gt, X=X, method="bolt-inf")  # BOLT-style inf: no kinship matrix formed
result = gwas(y, gt, X=X, method="bolt")      # BOLT-style mixture (two-Gaussian prior)
result = gwas(y, gt, X=X, method="hratt")     # HRATT: elastic-net two-step test
result = gwas(y, gt, X=X, method="bolt-inf", denominator="spectral")  # structure-aware

result.genomic_control()                     # lambda_GC (> 1 = inflation)
result.extra.get("calibration_cv")            # available when calibration is performed
result.write_csv("gwas.csv")

from mixmogam import plot_manhattan, plot_qq   # needs the plot extra
plot_manhattan(result, savepath="manhattan.png")
plot_qq(result.p, savepath="qq.png")
# or directly on the result:
result.plot_manhattan(savepath="manhattan.png")
result.plot_qq(savepath="qq.png")
```

`variance_solver="tridiagonal"` (exact only, opt-in) reduces each LOCO
group's kinship to tridiagonal form once, so every likelihood evaluation of
the REML search is a banded factorization instead of a dense one; the scan
still uses the dense factor at the optimum. Likelihoods agree with the
default `"cholesky"` to about 1e-9. Full scans of 6,144 markers ran 1.30
times faster at n = 1,024 and 1.48 times at n = 2,048, where log10 p moved
by at most 9e-7 and peak process memory did not rise. The gain was 1.04
times on a 768-sample panel. In the December replay with 3,000 samples
and 44,000 markers, median fit times across three pairs were 39.6 s
with Cholesky and 44.1 s with tridiagonal REML. Both returned the same
eight Bonferroni hits.
[Solver timings and agreement](../benchmarks/results/20261216-dev11-rerun/README.md)

`result.extra["variance_solver"]` records
the choice.

For quantitative traits observed in the same people, pass one phenotype per
column. Align every column and the covariates to the genotype sample order
and use the same complete sample set for all columns.

```python
import numpy as np

height_result, bmi_result = gwas(
    np.column_stack((height, bmi)), gt, X=X, method="bolt-inf", trait_batch_size=8,
)
```

The fit shares genotype moments, the spectral basis and REML trace probes.
Each trait retains its own REML stopping point, LOCO solves and calibration.
`trait_batch_size` (default 8) bounds the number of phenotype Lanczos vectors
processed together. Each batch advances the shared probe vectors again.
Results arrive in column order. A single column returns
one `GwasResult`, as does a one-dimensional phenotype.

To plot Manhattan and QQ figures from a written result file, run

```sh
mixmogam plot --in gwas.csv --out-prefix gwas   # writes gwas_manhattan.png, gwas_qq.png
```

The Manhattan plot draws the genome-wide line at `--alpha` (default 0.05;
`--no-threshold` omits it), a dotted suggestive line at `--suggestive`
(default 1e-5; 0 omits it) and annotates the `--label-top` smallest-p
variants (default 5; 0 omits them); `--title` titles both figures. The API
takes the same options: `plot_manhattan(result, alpha=..., suggestive=...,
label_top=...)`. The QQ plot shades a 95% pointwise Beta order-statistic
band (`plot_qq(..., band=False)` omits it) and annotates lambda_GC
(`show_lambda=False` omits it). Both plots draw p below 1e-300, including
p = 0, at 1e-300; the QQ plot marks those points and counts them.

Every method tests a SNP against a polygenic model built without its
own chromosome. More than 25 chromosomes are merged into 25 contiguous
groups (`max_loco_groups`).

### Checking LOCO calibration

For `bolt-inf` and `bolt`, check how much of the marker panel each
leave-one-chromosome-out (LOCO) fit excludes. The following uses an
infinitesimal fit so the two scales refer to the same test.

```python
fit = gwas(y, gt, X=X, method="bolt-inf")
info = fit.extra
print("Largest omitted share", max(info["loco_omitted_fraction"]))
print("Calibration spread", info["calibration_cv"])
print("Relative scale change",
      info["calibration_omitted"] / info["calibration_constant"] - 1)
```

The last line asks how much the scale would change if the excluded
markers contributed independent noise in proportion to their number.
An absolute change above 5% triggers a warning. A small spread across
calibration markers can coexist with a large shift in the common scale.
Both constants describe the infinitesimal component even when you request
a mixture or spectral scan. The diagnostic leaves p-values unchanged.

If the shift is large, compare against per-group REML refits with
`method="exact"` on the same panel where feasible. Keep linked regions
together. A marker share can be a poor proxy for the share of genetic
variance, especially if a few loci carry much of the signal. The
[simulation checks](../benchmarks/results/20261220-dev13-checks/README.md)
illustrate why applying the alternative scale can cost power.

Where reported, `calibration_cv` is the spread of the ratio between the exact
and retrospective test denominators over the calibration SNPs (30 by
default); a large spread means the two-step methods' proportional-denominator
approximation is poor. `bolt-inf` and `bolt` warn when it exceeds 5% with the
constant denominator. It was 0.5% in simulations without structure, 23%
in simulations with strong structure and 13% on the RegMap genotypes.
In two other four-population simulations with three ancestry PCs it was
1.40% and 0.23% for `bolt-inf`.
[Structure calibration](../benchmarks/results/20261003T081812Z-structure-calibration/NOTES.md),
[small panel](../benchmarks/results/20261025T201718Z-kvik-covariates-small/confounded-pc3/bolt-inf.diagnostics.json),
[large panel](../benchmarks/results/20261025T201847Z-kvik-covariates-large/confounded-pc3/bolt-inf.diagnostics.json)

The spectral denominator is itself an approximation. It is heuristic for
mixture or elastic-net statistics, so prefer the exact path
when it is feasible (see the [design notes](design.md)). For `method="bolt"`,
effects and standard errors come from `bolt-inf` even when the mixture
supplies the p-values, as `extra["effect_method"]` records.

### Extreme trait values

In every quantitative method, one person with an extreme trait value can
produce a tiny p-value at a rare variant they carry. `gwas` warns when the
data allow this. `transform="rank-normal"` replaces the trait by normal
scores of its ranks, adjusted for `X`, before the scan.

```python
result = gwas(y, gt, X=X, method="hratt", transform="rank-normal")
```

```sh
mixmogam gwas --geno cohort --pheno traits.txt --covar pcs.txt \
  --method hratt --transform rank-normal --out scan.csv
```

In simulated panels of 2,048 people with t₅ errors, 536,498 null tests of
variants with 1 to 40 minor alleles gave 126 p-values below 5 × 10⁻⁸ with
`bolt-inf` and 108 with HRATT, where 0.03 are expected. After the transform
there were none. In 11.6 million nearly null tests of gene expression in
729 people the number fell from 2,097 to 0.

Ranks also change which associations stand out. In HRATT scans of the bundled
*Arabidopsis* panel, the smallest p-value near a known gene went from
1 × 10⁻⁸ to 9 × 10⁻¹² for FRI expression and from 4 × 10⁻⁷ to 2 × 10⁻⁸ for
molybdenum (MOT1). For sodium (HKT1), where carriers have five of the ten
highest values, it went from 6 × 10⁻⁹ to 4 × 10⁻⁷.
The archives have the [simulations and real traits](../benchmarks/results/20261228-rank-normal/README.md) and HRATT's present results on
[rare variants](../benchmarks/results/20261229-hratt-defaults/README.md#rare-variants) and [*Arabidopsis*](../benchmarks/results/20261229-hratt-defaults/README.md#regmap).

Effects are in SD units of the transformed trait. If you need raw units,
fit the raw trait as well and take only the effect from it. The transform
is for quantitative traits without sampling weights. `hratt_step1` accepts
the same argument, and `mixmogam.phenotypes.rank_normal(y, X)` returns the
transformed trait. [How it works](design.md#rank-based-normal-scores)

### Experimental retrospective calibration

For a quantitative trait, keep the same fitted effects and recalibrate
their standard errors and p-values. With unrelated samples, omit
`relatedness`. With relatives, supply external pairs in the analysis sample
order. For example, if samples 0 and 1 are full siblings, use

```python
fit = gwas(y, gt, X=X, method="bolt-inf", denominator="retrospective",
           relatedness=([0], [1], [0.5]))
print(fit.extra["loco_groups"], fit.extra["calibration_by_group"])
```

The third array holds twice kinship. Python also accepts a sparse
relationship matrix or a [converted pedigree](#relatives). File inputs
use sample IDs. For example, on the command line use

```sh
mixmogam gwas --geno cohort --pheno traits.txt --method bolt-inf \
  --denominator retrospective --relatedness pairs.kin0 --out scan.csv
```

A KING table or GCTA sparse GRM retains pairs above kinship 0.025 by
default. Set `--relatedness-threshold` to change this file filter. Supply
`--method bolt-inf` explicitly. Automatic pair detection belongs to HRATT.

Include covariates for ancestry. The calculation assumes that the supplied
pairs account for remaining correlations among samples at null markers.
Missing pairs or residual population structure can distort p-values.
The constant and its spread describe the reference fit. The active factors
are in `calibration_by_group`. The two constant-based warnings and
`expected_null_scale` apply to the reference calculation only. See the
[derivation](design.md#retrospective-calibration-for-bolt-inf) and
[larger-panel validation](../benchmarks/results/20261228-retrospective/README.md).

### Experimental marker-specific calibration

When genotype variance differs by ancestry, `denominator="marker"`
estimates it separately for each marker and stratum. It works with
`method="hratt"` and `method="bolt-inf"`. Keep the ancestry adjustment in
the mean model. For example, suppose `ancestry.txt` contains a continuous
admixture proportion called `ancestry` and any other covariates.

```python
cov = read_covariates("ancestry.txt", sample_ids=gt.sample_ids)
axis = cov.values[:, cov.names.index("ancestry")]
fit = gwas(y, gt, X=cov.values, method="hratt", denominator="marker",
           variance_axis=axis, relatedness="pairs.kin0", transform="rank-normal")
print(fit.extra["variance_stratum_sizes"], fit.extra["calibration_by_variant"][:5])
```

```sh
mixmogam gwas --geno cohort --pheno traits.txt --method hratt \
  --denominator marker --covar ancestry.txt --variance-axis ancestry \
  --relatedness pairs.kin0 --transform rank-normal --out scan.csv
```

The axis stays continuous in `X`. Only the variance calculation uses
rank bins, up to 16, keeping ties together. For 2 to 32 discrete groups
use `variance_groups=labels` instead and include all group contrasts in
`X`, for example `labels[:, None] == np.unique(labels)[1:]` for a NumPy
array of labels. The CLI takes the exact name of a numeric column with
`--variance-groups NAME` and constructs the contrasts after sample selection.
Choose exactly one source. Each stratum needs at least two people.

The marker variance does not limit extreme trait values, hence the
[transform](#extreme-trait-values) in the example. In two groups whose
trait variance differed fourfold, HRATT with both options found 34% of the
true effects at 21 to 40 minor alleles at p < 5 × 10⁻⁸. It found 23% with the
transform alone and 8% with neither
([results](../benchmarks/results/20261229-hratt-defaults/README.md#rare-variants)).

Both routes assume unrelated samples unless you supply pairs as above.
`bolt-inf` keeps the effects of its constant calibration, and HRATT reports
its unscaled slopes. HRATT fits can be saved and tested on other files,
[including dosages](#biobank-scale-hratt-in-two-steps).
If an otherwise testable marker has zero score variance, mixmogam warns
and returns `NaN` for the standard error, test statistic and p-value.
Small strata, differential missingness and uncertain ancestry estimates
can distort calibration. See the [assumptions](design.md#marker-specific-calibration)
and [calibration and power results](../benchmarks/results/20261228-marker/README.md).

## Case-control outcomes and sampling weights

HRATT analyses 0/1 outcomes and sampling-weighted samples, alone or together:

```python
result = gwas(y01, gt, X=X, method="hratt", trait="binary")      # cases 1, controls 0
result = gwas(y, gt, X=X, method="hratt", sample_weights=w)       # e.g. 1 / P(participation)
result = gwas(y01, gt, X=X, method="hratt", trait="binary", sample_weights=w)

result.extra["n_spa"]          # variants whose tail came from the saddlepoint
result.extra["spa_unavailable"]  # tails it could not give, by reason (p is NaN)
result.extra["design_effect"]  # with weights: n / Kish effective sample size
result.extra["prevalence"]     # binary: (weighted) case fraction
result.extra["offset_slope"]   # each LOCO group's fitted score coefficient
```

Without `trait="binary"`, a 0/1 (or other two-valued) phenotype is fitted as a
Gaussian trait, and HRATT warns; use `trait="binary"` for case-control data, or
filter `UserWarning` to silence the warning. Weights must be finite and positive (drop samples with zero weight) and
are rescaled to mean one. With weights HRATT always fits
heritability by HE; REML is unavailable because the weights define no
likelihood. Binary `beta` is a one-step log-odds approximation per counted
allele, conditional on the polygenic score, and can be poor for large effects
or sparse counts. Its `se` is the null-score linearization, independent of the
tail rule, not a logistic-model standard error. Exports therefore name them
`beta_one_step` and `se_null_score`, and `posterior_probabilities()` rejects
them. With missing genotypes the score, information, variance and tail
use the called samples for that marker. Distinct missingness patterns
can require separate logistic fits. An unavailable called-sample null
gives missing results and sets `extra["null_converged"]` to false.

In simulated samples of 5,000 people unweighted quantitative effects were within about 1% of the
target without selection on the outcome. Weighted effects were 4.6% low (Monte Carlo SE 2.2%)
under selection on the outcome, where weighted least squares was 4.0% low (SE 2.9%), and 7.8% low (SE 3.1%) at
F_ST 0.05 without principal components. Binary effects were within about 3% (SE 4–9%)
([simulations](../benchmarks/results/20261229-hratt-defaults/README.md#weighted-and-case-control-tests)). A one-step log odds ratio approaches
e^beta - 1 for a rare risk allele and a rare outcome, so it overstates larger effects. For a 5% allele at
5% prevalence it was 18% above the fitted logistic effect at odds ratio 1.5 and 31% above at 2
(review simulations of 16 November, not archived in this repo).

### Sparse binary tests

Check `extra["n_exact"]` and `extra["n_sparse_approx"]`. Sparse means
at most 50 minor alleles or at most five expected in the smaller arm
under random allocation, among called samples. With a finite SPA threshold,
the intercept-only test can enumerate case allocations conditional on
genotype counts, including below the screening threshold. This requires
exchangeable labels, equal weights, zero estimated genetic variance, a
constant offset, unit calibration and no flagged strong structure or
relatedness correction. The code limits enumeration to 65,536 table cells.
Discrete tests can be conservative. Sparse results outside these conditions
use approximations and trigger a warning. Check the counts in each arm
and validate hits under the actual sampling design.

Other tests use a saddlepoint approximation (SPA) above |z| = 2 by
default. `spa_threshold=np.inf` selects normal tails only.
`spa_two_sided="doubled"` doubles the
tail beyond the observed score instead of adding both tails at +-|u|, putting
half the level in each tail. The tail is read from the null genotype
distribution at the test's calibrated z, which rescales the score by the square
root of lambda (1/kappa with `relatedness=`) times the ratio of that
distribution's variance to the test's. When the rescaled score lies beyond
every attainable value, or its tail cannot be computed, its p-value is NaN
rather than the normal tail. With few cases this happens at moderate z, even
at lambda = 1. `extra["spa_unavailable"]` counts these by reason
(`beyond_support`, `unresolved_root`, `invalid_rescaling`), and a
RuntimeWarning names them.

With ancestry covariates, the saddlepoint tail uses each sample's predicted
allele frequency and assumes conditional Hardy-Weinberg equilibrium; an
intercept-only design uses empirical genotype frequencies. HRATT warns when
strong structure remains after the covariates. Close relatives also make the
structure test strong, and PCs do not correct them, so the warning also says
to pass `relatedness=` (`--relatedness`) when the samples include relatives.

`trait`, `sample_weights`, `spa_threshold`, `spa_two_sided`, `loco_folds`,
`stage1`, `stage1_kwargs` and the `model_snps*` and `relatedness*` options belong
to HRATT. `gwas` raises TypeError if one is passed with another method, `auto`
included, so pass `method="hratt"`. The command line instead moves `auto` to
HRATT at any sample size when `--trait`, `--weights`, `--stage1` (including `--stage1 enet`),
`--model-snps`, `--relatedness` or `--save-step1` is given.

| Keyword | Accepted by |
|---|---|
| `n_threads` | `exact`, `hratt` |
| `variance_solver` | `exact` |
| `trait_batch_size` | `bolt-inf` |
| `gram_cache_bytes`, `gram_cache_dir`, `vb_tol`, `vb_max_iter` | `bolt`, `hratt` |
| `cv_tol`, `he_probes`, `alpha_method`, `heritability_method`, `cv_fraction` | `hratt` |

## Relatives

For close relatives, HRATT can use kappa_g. The CLI accepts `--relatedness`
with a KING or PLINK 2 `.kin0` file, a sparse GCTA GRM prefix (`.grm.sp` and
`.grm.id`) or `auto` (KING-robust on common non-model SNPs). Python also
accepts `(i, j, r)` arrays with `r = 2 phi` or a converted pedigree. Put parents
before children, use zero-based parent rows (−1 for unknown) and list
genotyped rows in the sample order of `gt`.

```python
from mixmogam._relatedness import pedigree_relatedness

rel = pedigree_relatedness(father, mother, genotyped)
result = gwas(y, gt, X, method="hratt", relatedness=rel)
```

IDs in a file
are aligned to `gt.sample_ids`. A supplied pedigree or pair file is assumed
complete: every close relative of every sample is present. Relatives missing
from it lower kappa_g when omitted pairs have positively correlated residuals,
shrinking the test denominator and potentially inflating test statistics (the
exact direction depends on pair signs and refits); leftover residual sharing
can also trip the structure test and masquerade as strong structure (an
explicit LDpred3 stage 1 then refuses the run). The default
`relatedness_correction="auto"` means `"kappa"` when
`relatedness=` is given: scores are divided by kappa_g and the covariate
factor c_X, and lambda is 1. Without `relatedness=` it means `"lambda"` (the
structure lambda when the structure test is strong, otherwise none).
`relatedness_correction="gls"` (unweighted quantitative traits) whitens the
residual with a family covariance fitted to it and, by default, tests the
whitened score against its variance given the phenotypes, as kappa_g does
(`relatedness_options["gls_variance"]`: `"retrospective"`, or
`"prospective"`, the only variance before 2.3.0). In simulated sibships with
a household effect it gave 1.5-2 times kappa_g's QTL chi-square at the same
null calibration, also with families ascertained on the trait. In the
[suite's](../benchmarks/results/20261228-benchmark-suite/README.md) panels, with half the sample in sibling
pairs that share a further 10% of the trait variance, it gave 2-4% more. The
prospective variance gave a null mean chi-square of 0.90 when the fitted
family covariance hit its bound in unascertained sibships. In a separate
design with both parents genotyped (h² = 0.6, household c² = 0.2), the null
mean was 1.047 (Monte Carlo standard error 0.014 over eight seeds), and
1.008 (0.009) with the retrospective variance. The simulation outputs are
outside this repository. GLS needs one dense inverse per related cluster
(`max_cluster`, 5,000 samples).

This is the supported path for related samples, and it is required when
`sample_weights` are also used. Without `relatedness=`, weighted tests in
simulated families ranged from conservative to badly inflated (lambda
0.70-1.92 in a 3-seed simulation from internal review runs, not archived
in this repo). Unweighted tests
without it leave close relatives to the structure lambda, which is only
a partial correction.

Limits:

- `"auto"` (KING-robust) only runs for n <= `relatedness_options["king_max_n"]`
  (50,000). Biobank-scale analyses must supply a pedigree or a precomputed
  pair file.
- Phi keeps only pairs above `relatedness_threshold` (default 0.025). With
  `"auto"` the floor is max(threshold, max(0, location) + 4 SD) of the KING
  noise, and is never below master's bound max(threshold, 4 x 1.4826 x MAD),
  from up to 1e6 random pairs (every pair when n(n-1)/2 <= 1e6). The
  location is their median and the SD is 1.4826 x their MAD; a negative
  location (a between-population median) does not lower the floor. There
  is no upper-half structure switch. `"auto"` is reliable without
  population structure. Under structure that MAD is inflated by the gap
  between within- and between-population pairs, so the 4-SD floor can sit
  above 0.0625, 0.125 or even 0.25 and drop 3rd-degree, 2nd-degree or
  full-sib pairs from Phi (two populations at F_ST 0.08 with PCs: floor
  0.24-0.26, 14-86% of sib pairs dropped, null lambda_GC +0.05 against a
  pedigree; review simulations, not archived); a warning names the degree
  lost. The family cross-fit folds also link KING pairs above the trigger's
  uncapped n-aware cutoff (about one null pair expected among all pairs). The LOCO-refit trigger still counts pre-floor pairs
  against z = isf(1/N) around max(0, location), with the 0.0884 cap, the
  0.0625 warning and the 1% rule, so a refit can fire even when Phi is
  empty. When relatives are detected but not modeled in Phi, a warning
  recommends a pedigree or pairs (e.g. KING run within ancestry groups).
  Supply a pedigree or a pair file through `relatedness=` instead of
  `"auto"` under structure. More distant relatedness is left to the
  structure test, so include ancestry PCs among the covariates.
- kappa_g replaces the structure lambda. With strong structure and no PCs,
  that can leave structured variants inflated; pass PCs, or set
  `relatedness_options["structure_without_pcs"] = "error"` to refuse the run.
- `gwas_by_group` applies `relatedness=` inside each group only. Do not split
  relatives across groups.

Useful `relatedness_options` (defaults in
`mixmogam._relatedness.RELATEDNESS_OPTIONS`):

- `loco_refit`: `"auto"` (default) refits the per-chromosome stage 1 when there
  is evidence of relatives or strong structure; `True` forces it, `False` turns
  it off (research comparisons only; in-model nulls can inflate). An explicit
  `ldpred3-inf` stage 1 skips the relatives refit, because its LOCO is
  block-exact given the shared h2, and records `loco_refit_reason` `"n/a
  (block-exact LOCO)"`. `ldpred3-lassosum2` chooses its
  hyperparameters on all chromosomes, so it is not block-exact: with
  relatives it refits like the elastic net (in-model null mean chi-square
  1.122 without the refit, against 1.033 for the refitted elastic net, in
  review simulations not archived under `benchmarks/results/`).
  `extra["loco_refit"]` records whether the refit actually ran.
- `loco_refit_min_related`: 0.01. For `"auto"` KING pairs, the refit needs at
  least this fraction of samples in a pair above a noise-aware cutoff
  (location + z σ_eff, the floor's location and SD, with z set so the
  expected number of null pairs among all n(n-1)/2 is about 1, and σ_eff
  inflated if the upper tail of the pair subsample is heavier than
  Gaussian). The trigger counts KING phi before the Phi floor. The cutoff is
  capped at 0.0884 (KING's 2nd/3rd-degree bound) unless
  `relatedness_threshold` is at least 0.0884. Once the cutoff exceeds 0.0625,
  3rd-degree relatives and first cousins no longer count, and a warning
  recommends a pedigree or external pairs (the refit is not disabled). The 4-SD floor that fills Phi still admits a number of noise
  pairs that grows with n², which at n = 20,000 can exceed 1% of samples
  (simulation estimate from internal review runs, not archived in this repo); the trigger does not count those. A handful of
  true close pairs below 1% of samples does not fire: the leak there was
  estimated at <= ~0.0014, and the refit costs 1.3-3.8x the stage-1 CPU
  (both from review simulations at n = 2,000, not archived under
  `benchmarks/results/`). A supplied pedigree or
  file triggers the refit from a single pair above the threshold.
- `crossfit_folds`: `"family"` (default since 2.3.0) keeps each family
  (connected pairs above the threshold) in one cross-fit fold and needs no
  refit; `"random"` (the earlier default) splits families and refits each
  group. Random folds let each sample's LOCO score read its relatives'
  phenotypes, which carry the tested variant, so effects shrink toward zero
  while p-values stay calibrated: 6-36% too small in simulated families,
  <1% with a fifth of the samples in sib pairs (review simulations, not
  archived in this repo). `extra["relatedness"]["crossfit_leak"]` measures
  the exposure (mean squared relatedness to relatives in other folds) and
  random folds warn above 0.05. With kappa_g, family folds give a weaker
  QTL chi-square in family-rich panels (0.66-0.92x the random folds' at
  n = 2,000; internal review runs, not archived); `"gls"` recovers it. Binary
  traits balance cases across the family folds. Members of a family of more than 500 are assigned to
  folds one by one while smaller families stay whole. If that leaves too few families for the folds, all
  folds are random. Both cases warn and refit each group. KING noise pairs alone (no evidence of
  relatives) keep the ordinary random folds.
- `unrelated_min_phi` / `unrelated_min_n`: the structure test uses a maximal
  set with no pair closer than 3rd degree (phi 0.0442), and falls back to every
  sample if that set is under 100.
- `kinship_variants`: the variants an external KING / GRM file was estimated
  on; HRATT warns when more than `kinship_max_model_overlap` (10%) of them are
  stage-1 model SNPs.
- `carrier_families_p` (1e-4), `carrier_families_max` (3),
  `carrier_families_max_maf` (0.05): see the rare-variant caveat below.

The command line accepts `--relatedness FILE|auto`, `--relatedness-threshold`,
`--relatedness-correction` and `--kinship-variants`.

With related samples, binary tests of variants with MAF below about 5% can be
anti-conservative even after the kappa_g correction: in simulated families,
null rare variants read 1.2-2.3x the nominal rate at p = 1e-3 (up to about
3.5x at 1e-4), worst when the carriers sit in one to three families, at
every minor-allele count (simulation estimate from internal review runs, not archived in this repo).
When whole sibships carry the allele (every sib of two families, a
pattern Mendelian transmission rarely produces) it reached 3.6x at 1e-3
and 5x at 1e-4 (review simulations of 16 November, not archived). The saddlepoint assumes
independent carriers; a minimum allele count does not fix it. Variants with p <
`relatedness_options["carrier_families_p"]` (1e-4) and MAF < 5% get a
`carrier_families` column (distinct families among the minor-allele carriers,
from the close-pair graph) and `few_carrier_families` (three or fewer);
binary scans warn when any is flagged. Confirm such hits in an unrelated
subset, or by gene-dropping through the pedigree.

HRATT's LOCO predictors are trained on the other folds (`loco_folds=10`), while
variance components and model selection use the whole trait. In [simulations](../benchmarks/results/20261229-hratt-defaults/README.md)
the slope of estimated effects on those of the variant's own chromosome was 0.99-1.00 with ten folds and with five, and 0.84-0.87
with the in-sample scores of `loco_folds=1`. Ten folds had 1-3% less signal than in-sample scores and five folds 2-5% less.
With 100,000 people ten folds took 3-6% longer than five. If strong structure remains after the covariates, HRATT takes REML and refits
every fold for each LOCO group. It then took 4 to 20 times as long as `bolt-inf`
([timings](../benchmarks/results/20261229-hratt-defaults/README.md#time-and-memory)). Principal components and `relatedness=` avoid this.
In-sample scores also separated cases from controls in some rare-outcome fits. With relatives
`loco_folds=1` warns, since effects were about 0.2 of the truth in simulated sibships. With relatives, the folds
keep families whole (`crossfit_folds` above).

## Model SNP storage

A subset of a mapped two-bit panel stays on disk automatically. With other
inputs, `--model-snps-stream off` (default) selects rows in memory. Use `on`
to extract a two-bit file or `auto` to do so above 8 GiB. An explicit
`--model-snps-stream-threshold GB` uses decimal gigabytes. Allow about
`k × ceil(n / 4)` bytes of temporary space for `k` model SNPs and `n`
samples, plus a small header. Stage 1 rereads the file on each pass.

With `on` or `auto`, `--model-snps-cache DIR` keeps extracted rows for
reuse. Create the directory first. In Python,
`model_snps_stream={"mode": "auto", "cache_dir": "cache",
"verify": True}` also rehashes the cached payload. This checks stored bytes.
It cannot verify that sample labels or the original input files were correct.
Inspect `result.extra["model_snps"]["stream"]` for the storage decision.

## Larger HRATT fits

Install the `fast` extra for Numba and set thread limits before Python
starts, for example:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=8 python analysis.py
```

In that script, after loading and aligning `y` and `gt`:

```python
result = gwas(y, gt, method="hratt", n_threads=4, random_state=0)
print(result.extra["heritability_method"], result.extra["h2"])
print(result.extra["cv_converged"], result.extra["loco_converged"])
```

`gram_cache_bytes` (default 2e9) budgets the Gram matrices of the
128-variant blocks, one budget shared by HRATT's hold-out and cross-fitted
fits. A block takes about 360 KB plus 13 KB per covariate column (the
intercept counts), so 2 GB hold about 680,000 variants with an intercept
only and about 500,000 with ten principal components. By default each sweep
rebuilds blocks that exceed the RAM budget. A REML fit that could keep 61% of its blocks took
1.7-2.0 times as long as one that kept them all ([timings](../benchmarks/results/20261229-ten-folds/README.md#time-and-memory)). Set `gram_cache_dir` to an
existing writable scratch directory to compute the overflow blocks once and
read them from temporary files for the rest of the fit. Both modes use the
same stored precision and fit the same model. BOLT-style mixture accepts
the same options, with 1 GB by default. For example, add `--gram-cache-mb 512 --gram-cache-dir
/scratch` to a `mixmogam gwas --method hratt` command when that directory
has space for the overflow blocks. The CLI budget is in MiB.

For each fitted stage, `result.extra["gram_cache"]` reports `ram_bytes`,
`disk_bytes`, cached and total blocks, and `sweep_gram_builds` (including
blocks added on the first sweep). HRATT's `joint_required_bytes` counts
the arrays needed to retain the hold-out and cross-fit caches together.
The OS page cache, genotype pages, fitted effects, residuals and solver
scratch also use memory. For ten folds, 128-variant blocks,
float32 Grams and eleven covariate columns, the joint cache is approximately
3,980 bytes per model SNP: about 5.7 GB for 1.44M SNPs, or 3.2 GB with `loco_folds=5`. Larger budgets
avoid repeated Gram products; they do not remove the genotype passes
required by the model.

Pass aligned covariates as `X=X`, including ancestry PCs under population or
environmental confounding; the intercept is added internally. One thread is the default. `random_state` (default 0)
fixes the trace probes, the hold-out and the fold assignment. The same seed
and thread setup reproduce p-values exactly; other seeds change them, more so
at small n, so report the seed. `exact` is deterministic and takes none.
Heritability comes from projected single-component randomized
HE (one variance component, not a partitioned fit), or from REML when strong structure remains after the covariates or HE cannot
identify it. `heritability_method="reml"` or `"he"` fixes the choice; `"he"` requires the default
`alpha_method="he"` and warns under strong structure. Inspect the boundary and precision diagnostics in `result.extra["he_variance"]` and the
CV/LOCO convergence flags before interpreting a fit; trace-probe uncertainty
is not a confidence interval for heritability.

Two settings trade accuracy for time. Where HRATT takes REML, `slq_tol` (default 1e-6) stops the
Lanczos iterations once h2 has converged, after 8 to 24 passes over the genotypes;
`slq_tol=0` always runs 24, and the default moved log10 p by at most 4e-5 in
tests. `cv_tol` (default `vb_tol`) loosens the tolerance of HRATT's hold-out
grid fit alone; `cv_tol=1e-4` halves that fit's sweeps but can change the
selected prior and hence the results (see the
[design notes](design.md#order-of-steps-prior-selection-and-convergence)).

`n_threads=4` parallelizes preparation, the Gram matrices of the
cross-fitted fits (up to four worker threads, each with about 20 bytes of
scratch per sample and block variant: 0.5 GB at 200,000 samples, at most
2 GiB in all), the step-2 scores and independent model updates while
keeping the SNP order within each model. Preparation gives the same values at
every thread count; parallel residual products may change rounding. A whole
HRATT fit gains little beyond four threads (1.5x at four on an M2 Pro, no more
at six, slower at eight; 14 November efficiency review, not archived in this
repo): the variational products, the residual refresh and
HE's alpha selection stay serial, and on CPUs with performance and efficiency
cores every parallel region waits for the slowest core. Keep step 1 at four
threads, or at most the number of performance cores; step 2 is parallel
throughout and uses more. Detected
BLAS pools are limited internally, but Apple Accelerate needs the
`VECLIB_MAXIMUM_THREADS` setting above, and the count cannot exceed Numba's
configured limit. The first use of each kernel pays Numba's compilation.
Compiled kernels are cached on disk (`cache=True`), by default next to the
package's sources. When several processes or checkouts run at once (batch
jobs, benchmark grids, several worktrees on one environment), give each run
a writable cache of its own, e.g. `NUMBA_CACHE_DIR=$TMPDIR/numba-$JOB`:
a shared or stale cache was behind intermittent `ReferenceError: underlying
object has vanished` crashes while Numba saved a kernel in concurrent
simulation runs, which a per-run `NUMBA_CACHE_DIR` stopped. Results do not
depend on the cache, only the first-call compile time does.
During parallel sweeps the workers spin between launches instead of sleeping
at once (as OpenMP does on Apple silicon). This shortens launch latency at the cost of
1.5-2x the process CPU time during parallel fits
([speed review](../benchmarks/results/20261026-hratt-speed-review/README.md)); gains
appear only with several threads and can reverse on a loaded host, and one thread is
unaffected. Set `KMP_BLOCKTIME` or `OMP_WAIT_POLICY` to keep the runtime's
own policy.

No float copy of the genotypes is kept; every pass decodes them. For large
panels store the calls two bits each: `Genotypes.load_plink(prefix,
packed=True)` holds the bed codes in memory (a quarter of the int8 bytes),
`mmap=True` maps them from the file, and `Genotypes(G, packed=True)` packs an
array. Results are identical to int8 storage, and QC counts calls straight
from the packed bytes. Residuals and workspaces stay resident, so the fit is
not fully out of core.

int8 arrays decode fastest variant-major, each variant's calls contiguous, as
the readers return them and as `Genotypes(G.T)` gives for a C-ordered
(variants, samples) array: about 0.16 ns per call on one M2 Pro thread, against 1 ns
for a C-ordered (samples, variants) array, which needs a transpose (unarchived
measurements; CHANGELOG 2.0.0.dev7). Analysis
association entry points call `variant_major()` and make one int8 copy rather than
transposing on every pass; the caller's array is not modified.
`np.asfortranarray(G)` (or `packed=True`) avoids the copy, and selecting or
aligning samples keeps the given order.

`rust=True` runs the coordinate sweeps in the optional Rust backend
(`python -m pip install ./native`; x86-64 with AVX2 and FMA): 16 candidate
models per SNP in AVX2 lanes, on up to `n_threads` workers over groups of 16
models. Given the same inputs, a Rust sweep gives bit-identical output
across thread counts. Matrix products elsewhere in a fit can round differently.
`result.extra["sweep_backend"]` records the backend used for fitting, including
candidate models, or `None` if no sweep ran. Saved HRATT step-1 fits carry
this value into step 2. The optional backend
pays off where sweeps dominate, at small n with many variants and fits that
converge slowly (1.1-1.6 times faster HRATT on the Atwell panel); large-n
fits are bound by matrix products and gain little.

## Biobank scale: HRATT in two steps

Fit step 1 once and test any number of genotype files against it, block by
block (`mixmogam.steps`):

```python
from mixmogam.genotypes import Genotypes
from mixmogam.io.bgen import iter_bgen_dosages
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2

hm3 = Genotypes.load_plink("hm3", mmap=True).filter_samples(keep)  # stays mapped
step1 = hratt_step1(y, hm3, X, n_threads=4)
step1.save("height.npz")  # arrays and JSON, no pickles

step1 = HrattStep1.load("height.npz")
calls = (Genotypes.load_plink(f"chr{c}", mmap=True) for c in range(1, 23))
hratt_step2(step1, calls, n_threads=8, out="height.tsv.gz")
# Pass PGEN paths directly to score compressed rare variants.
pgen_files = [f"chr{c}.pgen" for c in range(1, 23)]
hratt_step2(step1, pgen_files, chunk_bytes=32 * 1024**2, out="height_pgen.tsv.gz")
dosages = (block for c in range(1, 23) for block in iter_bgen_dosages(f"chr{c}.bgen"))
hratt_step2(step1, dosages, n_threads=8, out="height_imputed.tsv.gz")
```

`hratt_step1` stores its own copy of the phenotype. You may reuse the input
array for another trait after fitting. Recompute any fits made with an
earlier version if the original array changed before scoring or saving.
`hratt_step2` selects step 1's samples from each file (by ID, any order),
maps each chromosome to step 1's LOCO group (variants on other chromosomes
are an error) and tests every variant: hard calls give `hratt`'s statistics
for the same variants. With `out=` the results are written as each block is
tested. Keep the saved fit, input files, sidecars and outputs separate.
The CLI checks aliases, including hard links. For a Python iterator, ensure
that no output aliases a file the iterator will open later. All
blocks for a trait must have the same columns. If a later block fails, the
file contains only earlier blocks. Without `out=` the function returns the
results in memory. A list of step 1s is tested in one read of the files,
sharing the standardized blocks of traits fitted on the same samples and
covariates. Chromosome names may differ by a `chr` or `CHR` prefix between
files. Within the fitting panel, give each chromosome one name.

When retesting the fitting panel, pass the in-memory fit and the original
`Genotypes` object to reuse the prepared genotype moments. A fit loaded
from disk recomputes them in one extra pass over that panel.

With PGEN hard calls, passing a path or prefix lets the reader score a rare
record from its list of samples differing from the common homozygote.
This requires the `fast` extra and compatible unweighted, quantitative
float32 fits with no relatedness correction or marker variance. Dense records and other fits
use the ordinary scorer. Passing blocks from `mixmogam.io.iter_genotypes`
also works for PGEN and VCF/BCF. Binary scans reuse the group's logistic
null for complete calls. When calls are missing, the null fit, score and
tail use the same called samples. Many distinct call masks can therefore
increase fitting time. Saved predictions scale with samples times LOCO groups.

For a supplied genotype panel, step 2 checks chromosome labels in slices of
at most 8,192 variants and assigns groups one scoring block at a time.
Reducing `chunk_bytes` bounds the scoring work even on wide panels.

The CLI uses the same streamed readers for BED, PGEN, VCF/BCF and BGEN;
`--chunk-mb` controls input blocks as well as step-2 blocks. It is a working
buffer budget, not a process RAM limit: metadata, native indexes, decoded
scratch and saved LOCO state are additional. One full variant is the
minimum. EIGENSTRAT, TPED and HDF5 still use whole-file readers. Use `out=`
for a large scan; collecting returned blocks/results retains them in RAM.
When the fitting panel is also the target, one command saves the fit and
writes its association results in blocks.

```sh
mixmogam gwas --geno hm3 --mmap --pheno traits.txt --pheno-name height \
    --save-step1 height.npz --out height.tsv.gz --chunk-mb 32
```

At 500,000 samples and 10M variants, even two-bit hard calls occupy 1.25 TB.
Fit step 1 on a separately prepared model panel, then scan the full panel
in step 2; this avoids the full panel's initial normalization and subset
heritability comparison. It also changes the panel used by those checks,
so record that choice. Model-SNP selection, HE versus REML, and fewer LOCO
refits are scientific choices, not automatic memory optimizations. A mapped
panel still incurs every required disk pass. The dense exact method needs
2 TB for a single float64 500,000-by-500,000 matrix, before decomposition
workspaces. These storage fixes do not establish validated runtime or
calibration at 500K by 10M.

In the November benchmark, one trait and 1,024 variants at 500,000 samples
used a median 477 MiB of process memory with direct PGEN scoring. The file
had 992 sparse records. The scan loaded a saved HRATT step-1 fit, used a
16 MiB chunk budget and wrote TSV. [Measurements](../benchmarks/results/20261119-dev5-rerun/README.md#500000-sample-pgen-scan)

Dosages are standardized like calls (mean and population SD over the observed
values, missing values at the mean) and tested in float64; integer dosages
reproduce the hard-call statistics to about 1e-5. They are tested for
unweighted quantitative traits with the lambda, kappa_g or marker variance only.
Under strong structure lambda is calibrated in step 1, on its own variants.
`denominator="spectral"` needs the one-call `hratt`.

## The mixed model by hand

```python
from mixmogam import LMM, kinship

K = kinship.realized_relationship(gt)
fit = LMM(y, K=K).fit()                      # EMMA REML grid + Brent
print(fit.pseudo_heritability, fit.delta)
res = fit.scan(gt, with_betas=True)          # classic EMMAX: the tested SNP
                                             # is in K (proximal contamination)
```

## Stepwise MLMM, GxE, permutations, two kinships

```python
from mixmogam.stepwise import mlmm
from mixmogam.scan import scan_gxe, permutation_min_p, fit_two_kinships
from mixmogam import gwas_by_group

out = mlmm(y, gt, K=K, max_steps=10)         # forward-backward; float32 scans
out["selected"]["ebic"], out["selected"]["mbonf"]
scan_gxe(LMM(y, X=E, K=K).fit(), gt, E)      # interaction given the main effect
scan_gxe(LMM(y, X=E, K=K).fit(), gt, E, polygenic_gxe=True)  # + polygenic K*(EE')
out = gwas_by_group(y, gt, groups)           # one gwas per group
out["results"], out["difference"]            # b0, b1; Wald test of b1 - b0
permutation_min_p(fit, gt, n_perm=1000)      # whitened-residual permutations
fit_two_kinships(y, K_close, K_structure)     # weights including 0 and 1
```

`gwas_by_group` needs two non-overlapping groups with no relatives split
between them. Its per-group effects show whether an interaction is a
difference in size or in sign.

Two-kinship fits reject covariance components that cannot be distinguished
after covariate adjustment. `weight=None` with zero shares means the ordinary
linear model won, with zero genetic variance. The mixture profile does a dense
eigensolve per candidate weight, so it is meant for small to moderate n.

Input kernels are checked for symmetry, finiteness and positive
semidefiniteness, then centered before EMMAX scaling. This prevents valid
continuous-environment kernels `diag(E) @ K @ diag(E)` from becoming
indefinite during scaling. An intercept is always fitted, so centering
preserves REML's projected covariance. ML also uses centered kernels;
its likelihood can differ from an uncentered ML fit. Centering costs
O(n²) arithmetic without a dense centering matrix. It does not model
environment-dependent residual variance.

## Command line

`mixmogam gwas` and `mixmogam pca` (the `mixmogam` command; also
`python -m mixmogam`) run the same code on files and write byte-identical
output:

```sh
mixmogam pca  --geno data/cohort --k 10 --out pcs.txt
mixmogam gwas --geno data/cohort --pheno phenotypes.csv --pheno-name FT \
              --covar pcs.txt --out gwas.csv
mixmogam gwas --geno data/cohort --pheno phenotypes.csv --pheno-name case \
              --trait binary --weights weights.txt --pcs 10 --out gwas.csv
```

Phenotype and covariate rows are aligned to the genotype sample IDs; samples
without a phenotype or with a non-positive weight are dropped, and the count
is printed. `--pcs K` appends the built-in PCs
(`mixmogam pca` writes them for other settings); `--trait` and `--weights`
select the HRATT weighted/binary path. `--weights FILE` is a sample ID (or
FID IID) followed by one weight column, read like a covariate file;
`--relatedness FILE|auto` (with `--relatedness-threshold`,
`--relatedness-correction` and `--kinship-variants`) turns on the kappa_g
correction for close relatives in HRATT, and `--n-threads` applies to `exact` and
`hratt` only.

The same commands accept PGEN and VCF/BCF through `--geno`; `--packed`
retains two-bit calls and `--mmap` maps BED directly. BGEN requires explicit
`--hard-call-threshold`. PLINK phenotype tables use `--pheno-format plink`;
for 1=control, 2=case add `--trait binary --binary-coding 1/2`.
An output ending in `.tsv.gz` is a compressed tab-separated result.
See [file formats](formats.md) for dependencies and input limits.

`mixmogam gwas --rust` runs the variational sweeps of `--method hratt` or
`bolt` in the optional Rust backend (see [Larger HRATT fits](#larger-hratt-fits)).

## Input and inference contracts

- Align phenotype and covariate rows by sample ID before scanning. Duplicate
  genotype IDs and repeated phenotype observations are rejected; aggregate
  replicates yourself.
- For `power_analysis` and `locus_summary`, supply a Boolean mask of panel
  length or distinct zero-based causal indices. Use a nonnegative window in
  base pairs. Combine blocks with `GwasResult.concat` only when their trait,
  test and effect definitions agree.
- Refitting an `LMM` supersedes its previous `LMFit`, and operations on a
  superseded fit raise an error.
- Calls are diploid hard calls in 0/1/2, with -1 missing. PLINK 1 loads count
  BIM A1 and preserve A1/A2. Recode haploid inbred 0/1 calls to 0/2 before
  interpreting diploid MAC or allele frequency. `allele_freqs()` returns the
  counted-allele frequency; `allele_freqs(minor=True)` returns MAF.
- `gwas(..., dtype=...)` controls exact-scan arithmetic only. Two-step methods
  store int8 or two-bit calls and decode them to float32. Unknown exact-method
  options raise an error rather than silently disappearing.
- Migration notes per release, such as changed random draws, are in the
  [changelog](../CHANGELOG.md).
- `permutation_min_p(..., scheme="whitened")` permutes coordinates in the
  residual subspace. The earlier projected-residual approximation is
  `scheme="projected"`.
- Posterior association probabilities require an explicit effect-size prior:
  `result.posterior_probabilities(priors, prior_variance=W)`, where `W` is a
  variance in squared phenotype units per counted allele. They use a normal
  approximation from `beta` and `se` and are not fine-mapping probabilities.
  Binary one-step effects are rejected. `extra["posterior_effect_method"]`
  names the effect source; for `method="bolt"` it is `bolt-inf`, also when
  the mixture supplies p.
- CSV/TSV preserves variant columns and full float precision. `af` is the
  frequency of `effect_allele` (BIM A1 or VCF/PGEN ALT), not MAF. `n` is the
  analysed headcount. It is omitted for binary and sampling-weighted scores,
  because downstream readers often take it as the effective sample size,
  which these tests do not determine; the headcount stays in `result.n`. An
  explicitly supplied `result.n_eff` is exported separately, can be
  nonintegral, and is never read back as headcount. Binary effects keep the
  score-estimate labels above.
- `gwas(..., genome_build="GRCh38")` or CLI `--genome-build GRCh38` declares
  the coordinate assembly in the CSV, and `read_csv` and variant subsetting
  preserve it. It is a label only, with no liftover or assembly check. Other
  fit and calibration metadata in `result.extra` is not serialized.
