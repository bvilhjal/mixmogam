# mixmogam engine design

These notes describe how the current package computes its statistics. API
contracts are in the docstrings and the [quickstart](quickstart.md); the
statistical evidence is in the [research report](../report/README.md), and the
[2026-10-03 review](review-2026-10-03.md) records the input-encoding, MAC,
prediction and permutation corrections.

## Model

\[
y = X\beta + u + e,\qquad u\sim N(0,v_gK),\qquad
e\sim N(0,v_eI),\qquad \delta=v_e/v_g.
\]

Covariates X always include an intercept. `K = None` gives the ordinary
linear model on the same machinery.

## Association: LOCO by default

`gwas(y, gt, method=...)` tests every SNP against a polygenic model built
without its own chromosome. With the tested SNP inside the kinship, the
polygenic term absorbs part of its effect (proximal contamination). In
historical simulations from 3 October (before later fixes), the exact non-LOCO
scan was deflated: lambda_GC 0.91 at n = 4,000 (three seeds;
[archive](../benchmarks/results/20261003T120104Z-sim-study/NOTES.md)) and 0.85
at n = 10,000 (one run;
[archive](../benchmarks/results/20261003T001500Z-sim-study-large/NOTES.md),
erratum). In scenario S3 (n = 4,000, 30 QTLs) LOCO raised locus-level power
from 0.33 to 0.51. More than 25 chromosomes
are merged into 25 contiguous groups of balanced size.

| method | residual tested against | calibration |
|---|---|---|
| `exact` | V_{-g}^{-1/2}-whitened phenotype, REML refit per group | plug-in F test |
| `bolt-inf` | V_{-g}^{-1} y by batched CG | one constant from 30 exact prospective statistics |
| `bolt` | y minus the mixture-prior LOCO prediction if selected | LDSC intercept or median matched to `bolt-inf`, with fallback to its test |
| `hratt` | y minus the cross-fitted elastic-net LOCO score times its fitted coefficient (binary: the logistic score with it as a covariate) | lambda = 1, or LDAK-KVIK's rule under strong structure |

The two-step methods fit their variance components once, on all variants,
rather than per LOCO group as `exact` does. `auto` uses `exact` up to
n = 5,000 and `hratt` above, or `bolt-inf` for several traits, for
`denominator="spectral"` and without Numba. HRATT, the Heritability-weighted Residual
Association Two-step Test, follows the design of LDAK-KVIK (Hof & Speed 2025)
with the departures listed below; it is not LDAK-KVIK.

A kinship models covariance. It does not remove a systematic environmental
mean along an ancestry axis, which needs explicit covariates (`X`) such as the
top principal components (`mixmogam.pca`, or `--pcs` on the command line). In
a [stress test](../benchmarks/results/20261003T122520Z-sim-study/NOTES.md) with two
demes at F_ST 0.02 and an environment that carried 50% of the variance, exact LOCO gave an
all-variant lambda_GC of 1.27, and QTL-free SNPs in the top 1% of environmental loading had
mean chi2 2.27. With PC1 these fell to 1.11 and 1.13. Non-LOCO's 0.98 there is the same
offset hidden by proximal-contamination deflation.

## Exact engine

- Variance components: EMMA REML/ML from one eigendecomposition of K,
  profile grid plus Brent. Covariates are represented by their orthonormal
  basis throughout fitting and whitening; coefficients are converted back
  to the supplied units only on return (equation (1) below).
- Scan: the EMMAX statistic as BLAS-3, per SNP block
  G~ = (I - QQ') W G' with W = (L + delta I)^{-1/2} U' (one GEMM in eigen
  coordinates and one rank-q residualization), then closed-form F, beta and
  se. Any W with W'W = V^{-1} gives the same statistics; the symmetric root
  U W, a second GEMM, is formed only for permutations of sample entries. There
  is no per-SNP solve. GEMMs are float32 by default. Eigenvectors come from the
  divide-and-conquer driver and are stored contiguously in descending order.
- Relationship matrices standardize each block of hard calls in one fused
  Numba pass. `gwas(method="exact", n_threads=k)` standardizes and converts
  blocks in parallel with unchanged values.
- LOCO (`gwas(method="exact")`): K_{-g} by subtraction from one pass over all
  SNPs plus one pass over group g. Subtraction cancels when group g holds most
  of the SNPs, so such a complement, and both complements when there are two
  groups, are summed directly over the other SNPs instead (float64 symmetric
  rank-k updates on 1,024-SNP tiles; two groups need one genotype pass, not
  two). Each group's REML fit uses Cholesky
  factorizations of K_{-g} + delta I. Each group starts with the same
  21-point grid over log delta. When cubic interpolation suggests a peak
  between monotone grid values, the solver checks the actual likelihood at
  the midpoint. Brent's method refines the detected peaks, including
  competing boundaries, to an absolute tolerance of 1e-5 in log delta.
  For fixed group membership the result is independent of traversal order.
  This finite search can still miss a peak between evaluations.
  `variance_solver="tridiagonal"` evaluates the same likelihoods on one
  tridiagonal reduction per group (dsytrd; one dormqr rotation of [Q y]),
  by banded Cholesky per delta, and factors densely only at the optimum. SNPs are
  whitened by triangular solves. On one development panel, log10 p agreed
  with the eigendecomposition route within 1.2e-7.
- `LMM.fit()` returns an `LMFit` that holds its model. The model caches the fit
  without a back reference (`fit_result` binds it on access), so no reference
  cycle keeps K and its eigendecomposition alive until garbage collection.

### Likelihood and prior identities

Let X = QR be a thin QR factorization, and write H = K + delta I.
The REML determinant correction simplifies to equation (1):

\[
\log|X^T H^{-1}X|-\log|X^TX|
=\log|Q^T H^{-1}Q|. \tag{1}
\]

The two factors involving R cancel. Working directly with Q avoids forming
ill-conditioned normal equations in the supplied covariate units. Both
likelihood engines and their scans now use Q; the returned coefficients
still satisfy beta = R^{-1} gamma. This is the same model. A shift of 10^7
in two covariate columns changed the former eigen likelihood by 0.056 in a
60-sample test, although the intercept makes the shift immaterial. The
regression tests cover offsets, units, fitted values and both scan precisions.

For stochastic traces, let P project onto the residual subspace after
removing the covariates and the retained leading eigenvectors. Write
r = rank(P), and let A be the covariance operator restricted to this
subspace. For independent Rademacher vectors z_b, equation (2) estimates
only the departure from the identity contribution:

\[
\widehat{\mathrm{tr}f(A)}
= r f(1)+\frac1B\sum_{b=1}^{B}(Pz_b)^T
  \{f(A)-f(1)I\}(Pz_b). \tag{2}
\]

Use f(t) = log(t + delta) for the determinant and f(t) = 1/(t + delta)
for its derivative. Add the retained eigenvalues' contributions exactly.
The identity term and these eigenvalues therefore carry no probe noise.
Lanczos quadrature evaluates the remaining quadratic forms; see
[Ubaru, Chen and Saad (2017)](https://epubs.siam.org/doi/10.1137/16M1104974)
for the underlying trace method. Equation (2) is a control-variate
rearrangement used here, not a claim of a new estimator.

A probe projected to zero remains in the average. For three samples and
an intercept, two of the eight Rademacher vectors vanish. Dropping them
makes the mean squared projected norm 8/3 instead of the correct rank, 2.
Zero-vector quadrature now contributes zero without an operator call.
Probe generation must remain independent of the design. Null and
roundoff-sized eigenvalues are excluded from deflation, even when the bulk
median is zero; they may lie in the covariate space. Deflation remains
approximate unless its retained subspace is invariant.

These changes add no genotype passes or dense sample covariance. They
change stochastic fits for a fixed seed. They are exact for identity bulk
plus exactly deflated spikes, but do not guarantee smaller error in every
finite-probe fit. In a 300-sample, 1,200-variant check over 12 seeds, the
48-probe heritability RMSE against exact REML changed from 0.0259 to 0.0241
without structure, and from 0.0164 to 0.0179 with four populations and
F_ST = 0.35. These are numerical checks on two panels, not calibration or
power validation; defaults remain 48 probes and at most 24 steps. The check
used `simulate_genotypes` with seed 21 and four populations, `simulate_traits`
with seed 22, h2 = 0.5 and ten causal variants, SLQ seeds 0 through 11 and
`slq_tol=0` (Python 3.14.6, NumPy 2.4.6, SciPy 1.18.0).
The [3 November implementation change](https://github.com/bvilhjal/mixmogam/commit/3906246e95e4f007b865828acedbfb430f327e89)
records this summary. The raw outputs are unarchived.

Finally, a Gaussian prior component of variance v and prior probability pi
has conditional mean m and log weight ell given by equation (3), with
a = x'x / s2e and b = x'r / s2e:

\[
m=\frac{bv}{1+av},\qquad
\ell=\log\pi-\tfrac12\log(1+av)+\tfrac12bm. \tag{3}
\]

At v = 0 this becomes m = 0 and ell = log(pi): a point mass retains its
probability. The former code dropped that component. The same correction
applies to the Gaussian part of the elastic-net mixture and to a Laplace
component whose rate tends to infinity. The default grids have positive
component scales; custom zero-scale priors are now handled correctly.
Direct integration and a separate spike-and-slab calculation check this
boundary. The Gaussian calculation also avoids division by tiny v.

## Two-step engine (K-free)

- **Streaming LOCO operator** (`_loco.LocoGenotypes`): standardized SNP blocks,
  computed on demand from the stored calls, that never straddle a group.
  `rows()` and `blocks()` return covariate-projected rows; the passes below
  decode unprojected rows and project on the sample side. One pass applies
  every K_{-g} to its own column, so the BOLT-style LOCO solves, the 30
  calibration solves and the LOCO eigenbases share GEMMs. Called-genotype
  means and standard deviations are prepared once; the unweighted trace is
  accumulated in that pass and a weighted trace evaluated only when needed.
  Genotypes must not change during a fit.
- **Conjugate gradients** (`_cg`): batched over columns and preconditioned by
  the top-64 kinship eigenpairs plus a flat bulk, since strong structure puts
  a few eigenvalues far above the bulk and slows plain CG. The
  covariate-projected kinship equals the REML operator S K S, so one
  randomized basis (width 128) serves both the REML deflation and the
  preconditioner. The calibration SNPs' prospective solves share the LOCO
  residuals' CG passes: polymorphic SNPs are drawn first and the first
  `n_calibration` with GRAMMAR chi2 < 5 (Aulchenko et al. 2007, as cited by Loh et al. 2015) are kept afterwards (rejection
  sampling), with a short second solve if too few qualify. The CG
  recurrence drifts from the true residual, most when float32 products
  round the search directions, so convergence is accepted only after one
  float64 product recomputes the residual; columns still above the
  tolerance restart from their iterate (at most three times).
- **Variational Bayes** (`_vb`): iterated conditional posterior means, fitted
  for every cross-validation fold x hyperparameter, every cross-fitting fold
  or every LOCO group at once. Within a 128-SNP block, residual products come
  from one GEMM and are corrected through the block's Gram matrix as earlier
  SNPs move.
  - Gram matrices are shared across fits, prepared only for the requested
    folds, computed in float64 and stored in the genotype precision as packed
    upper triangles (the only part the sweeps read). BOLT-style mixture and
    HRATT keep blocks in order up to `gram_cache_bytes` (default 1e9 for the mixture and 2e9 for HRATT).
    With an existing `gram_cache_dir`, overflow blocks and their covariate
    coefficients are written once and mapped read-only for the fit.
    Without a scratch directory each sweep rebuilds the blocks outside the budget.
  - When the folds partition the samples (cross-fitting, BOLT-LMM's
    cross-validation), the all-sample Gram is the sum of the fold Grams, taken
    from fold-sorted samples. The different summation order changes float32
    rounding, which the iterations amplify to at most 1e-5 in log10 p
    (BOLT-LMM's cross-validation).
  - With cross-fitted scores (`loco_folds` >= 2) HRATT prepares the hold-out
    and cross-fitted Grams in one pass, from the cross-fit folds' products,
    their sum and one product over the hold-out. They share one budget that
    caches every hold-out Gram first; neither stores the all-sample Gram, which
    neither reads. In RAM-only mode, once the hold-out cache is released, the
    cross-fit fills the freed budget with first-sweep Grams in block order.
    With disk overflow, all blocks are available from preparation. With `loco_folds=1`
    both fits share one engine and one cache, which keeps the all-sample Gram.
  - Residuals accumulate in float64. The optional Numba coordinate loop
    sweeps one model column at a time along contiguous Gram rows, and every
    column keeps its SNP order, serially or in parallel. Fits of 2 to 32
    columns keep residuals and updates column-major; wider fits (BOLT-LMM's
    90-column cross-validation, HRATT's strong-structure refit) stay
    sample-major.
- **Multiple BOLT-style inf phenotypes.** With a common sample set and
  covariate design, the genotype moments, spectral basis and stochastic
  trace quadrature depend only on the genotypes, design and random seed.
  All batches use the same probes. Within a batch the traits share each
  trace quadrature calculation. Each trait uses the rule at its own REML
  stopping point, followed by its own LOCO solves and prospective calibration.
  `trait_batch_size` bounds the simultaneous phenotype Lanczos vectors.
- **REML**, for `bolt-inf` and `bolt` and where HRATT takes it (step 1b below): deflated stochastic Lanczos quadrature on
  the operator, with at most 24 Lanczos steps and 48 Rademacher probes. A pass
  over the genotypes costs about the same for 1 to 64 columns, and the
  phenotype rule and trace probes share batched products. 24 steps matched 96
  to five digits in the archived spectra. Before the trace changes in
  equation (2), 12 probes left h2 with an SD of 0.12 over probe seeds at
  n = 500 under strong structure, against 0.02 with 48 (archive
  `20261004-slq-defaults`); those historical error measurements do not
  describe the revised estimator. The run stops after step
  j >= 8 once the h2 fitted from the j-step rules has changed by less than
  `slq_tol` (1e-6) at each of the last two steps and the last three fits each
  found a bracketed root; `slq_tol=0` runs all 24. The root guard matters
  with more samples than variants, where short rules held h2 at the grid end
  (0.99995 for a true 0.5). The deflation
  keeps only eigenvalues at least four times the median of a 128-wide
  randomized basis. HRATT builds that basis only under strong structure with
  REML heritability, where its ridge solves reuse it as a preconditioner
  (otherwise they build their own 64-pair one); elsewhere deflation kept no
  eigenvalue or did not bring h2 closer to exact REML on the benchmark
  panels.

HRATT normally selects the frequency-weight exponent `alpha` by randomized
single-component HE (Haseman & Elston 1972; Wu & Sankararaman 2018) and fits heritability from the same products. Alpha is chosen from -1,
-0.75, -0.5, -0.25 and 0 by the HE fit score (the sum of y_i y_j K_ij over
i != j, squared, over the sum of K_ij^2), with the second moment from
`he_probes` = 32 Rademacher probes (Hutchinson 1990), all from one genotype pass.
The heritability fit is `vg K + ve (I - QQ')` with nonnegative variance components in the covariate
residual space, a different estimator rather than a faster REML.
`extra["he_variance"]` keeps the unconstrained estimates, boundary status and
trace-probe precision (not sampling uncertainty in heritability). HE fits report the
variational noise floor of 0.001 on the unit-variance phenotype scale.

`heritability_method="auto"` replaces HE by REML in two cases, for traits without sampling weights. HE weights each
eigenvector of K by its squared eigenvalue, so under strong structure the leading ancestry axes decide the estimate.
In admixed panels without principal components HE gave a mean null χ² of 5.8 for a trait that followed ancestry and 1.2 for one that
did not, against 1.0 for both with REML ([archive](../benchmarks/results/20261229-hratt-defaults/README.md)). LDAK revises
its HE estimate by REML there too. REML costs little in this case, since the refits per LOCO group take most of the time.
The second case is a sample in which the HE moments do not identify h2. That was 11 of 36 null fits with 60 to 120 unrelated people
and 20,000 variants, and none of 24 with 250 or 500 (unarchived). An explicit `"he"` raises there.

### Order of steps, prior selection and convergence

The code labels HRATT's steps (1a) structure test, (1b) power alpha and h2,
(1d) prior, (1e) LOCO scores and (2) tests. The structure test correlates up to 512 evenly spread variants on different
chromosomes. Structure is strong when n_eff times their mean r^2, less one,
exceeds 0.1 with a z-score above 3. n_eff is tr(PV)^2 / tr(PVPV), with V the
working weights and P the projector off the covariates: n - q unweighted.
Under weights it is 1 / E r^2 of independent variants to first order, a few
samples low (2-5% with lognormal weights and 150 samples), and near the Kish
size of the weights less q when q is small. On a maximal unrelated set the
covariates are refitted within the set, a variant counts only if its calls
vary there, and n_eff is the set's. LDAK's own test (`findrels.c`, commit
78573c1) asks instead for a two-sided p below 0.001 (|z| > 3.29) under the
analytic null variance of r^2; mixmogam's z uses an empirical standard
error.

The prior on each variant's effect is elastic-net: p Laplace + (1 - p)
N(0, F h2_j / (1 - p)), with h2_j = w_j h2 / sum(w) and
w_j = [f_j (1 - f_j)]^(1 + alpha), the alpha-scaled frequency weights of
Speed et al. (2017) without LDAK's LD weights (their GCTA model with free
alpha), as in LDAK-KVIK.
(p, F) is chosen from ten points (`HRATT_GRID`, LDAK-KVIK's grid) by held-out
error. A random `cv_fraction` (0.1) of the samples, stratified by case status
for binary traits, is held out; all ten models are fitted to the rest in one
variational fit; and the model with the smallest held-out mean squared error,
predicted from the held-out samples' calls alone, is kept for the cross-fitted
fits below.

A variational fit stops when, in every model column, the squared change in
fitted values over a sweep, relative to the squared norm of the column's
(masked) targets, is below `vb_tol` (1e-5), or after `vb_max_iter` (100)
sweeps. `extra["cv_converged"]` and `extra["loco_converged"]` report whether
the hold-out and LOCO fits stopped on the tolerance, and the package warns when
either did not. Hitting the cap matters: in a four-population panel where two
principal components explained only 42% of the environment, the elastic-net
fits hit it and returned the statistics of failed fits (quickstart).
`cv_tol` (default `vb_tol`) sets the tolerance of the hold-out fit alone.
`cv_tol=1e-4` needs about half that fit's sweeps but changes the estimator: at
n = 5,000 it changed the chosen model in 4 of 32 runs, each time away from the
converged choice, and where the hold-out fit does not converge at `vb_tol` it
changed 37-48 calls at 0.05/m in 2 of 3 runs. It is therefore opt-in.
[Proposal synthesis](../benchmarks/results/20261026-hratt-speed-review/proposals/synthesis-report.md)

| iteration | stops when | cap | on failure |
|---|---|---|---|
| Lanczos REML | h2 stable to `slq_tol` | 24 passes | none |
| conjugate gradients (LOCO, calibration) | relative residual below `cg_tol` (1e-6); recomputed in float64 (up to 3 restarts) for float32 storage | 2,000 | `RuntimeError`, no statistics |
| conjugate gradients (`LMM` GLS and prediction, streaming or truncated K) | relative residual below 1e-8; recomputed in float64 (up to 3 restarts) for an operator with a narrower float dtype and `matmul(X, dtype=)` | 1,000 / 2,000 | `RuntimeError` |
| variational fit, hold-out | relative change below `cv_tol` (default `vb_tol`, 1e-5) | `vb_max_iter` (100) | `RuntimeWarning`, `cv_converged` false, results returned |
| variational fit, cross-fit, LOCO, BOLT cross-validation | relative change below `vb_tol` | 100 | as above, `loco_converged` |
| HRATT lambda, strong structure | fixed point to 1e-10 | 20 | `RuntimeWarning` when it does not settle, when no variant passes the screen (lambda' is used) or when lambda leaves [0.5, 2] |
| LDpred3 stage 1 (`ldpred3-lassosum2`) | KKT violation <= 10x its tolerance, refits included | ldpred3's own | `RuntimeWarning`, `cv_converged` / `loco_converged` false |

Binary working probabilities are clipped to [1e-4, 1 - 1e-4] with a warning;
the no-Numba fallback and a partial Gram cache also warn.

### Cross-fitted LOCO scores

HRATT's LOCO scores are cross-fitted (`loco_folds=10`). The samples are split
into ten folds, by case status for binary traits. The chosen elastic-net
model is fitted genome-wide on all but one fold, ten fits in one sweep, and a
sample's score for group g is its own fold's fit without group g's variants.
That is REGENIE's design: its level-0 and level-1 predictions are both made
out of fold, and its LOCO predictor drops the tested chromosome's share of
the whole-genome fit, an approximation its authors found close to an exact
LOCO refit (Mbatchou et al. 2021; regenie `src/Data.cpp`). Under strong structure each group's model is refitted
without its variants instead (ten fits per group, `extra["loco_refit"]`).
Only each fold's held-out samples are predicted; on some BLAS implementations
changing a product's row count can alter its last bits.

With relatives, folds that split families reopen the leak that cross-fitting
closes. A sample's score is then fitted on folds that hold its relatives,
whose phenotypes carry the tested variant through the alleles they share, so
subtracting the score shrinks effects toward zero, the bias of GRAMMAR
(Aulchenko et al. 2007). Mefford et al. also found attenuation with
cvBLUP adjustment in simulated pedigrees.
[Mefford et al. (2020), Tables 4 and 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC7185352/)

With random folds and kappa_g, null lambda_GC stayed near 1 in the
16 November review. Effects were 16–27% below truth in sibships of four
and under 1% low with a fifth of the samples in sib pairs.
[16 November review](review-2026-11-16.md)

In follow-up simulations with both parents genotyped (h² = 0.6, household
c² = 0.2), random-fold effects were 28–36% smaller than the exact LMM's.
With family folds the mean slope against the exact LMM was 0.976 (Monte
Carlo standard error 0.016 over eight seeds). The follow-up simulation
outputs are outside this repository. Since 2.3.0
the default keeps detected families together
(`relatedness_options["crossfit_folds"] = "family"`). Members of a family of more than 500
are assigned one by one while smaller families stay whole. If that leaves too few families for the folds, all folds
are random. HRATT warns in both cases and refits each group.

Each group's score enters with its own least-squares coefficient (logistic for
binary traits), kept in [0, 1]. This slope is fitted over the full cohort
to the out-of-fold predictions. With h2 near zero
an unrestricted slope reached 1,000. Binary scores whose fitted coefficient
exceeds one, or whose fit with the score as a covariate diverges with a
positive slope score at zero, enter as fixed offsets (coefficient one). A
group's score is dropped when it anti-predicts (non-positive coefficient, or a
divergent fit whose slope score at zero is not positive: the profile
likelihood is concave, so it then peaks at zero), lies in the covariates'
span, or its fixed-offset fit also diverges.

An in-sample fit (`loco_folds=1`) puts a fraction near
df/n of each sample's own phenotype into its score.
- Effects were about a third too small in simulations. A common residual
  scale cancels from the standardized score. A fitted predictor can also
  change the residual's direction and the resulting p-value.
- For a rare binary outcome a case's working response is about 1/mu0, so the
  same absorption gives cases offsets of tens of logit units. At 1% prevalence
  2 of 30 null replicates stopped with a separation error, the per-group null
  logistic fit with the in-sample offset diverging
  (`benchmarks/results/20261005-hratt-weights-binary/`).
- Heritability on the Pearson scale was overestimated there (REML median 0.10
  on null traits, up to 1.0).

A fold's samples are excluded from the fit of marker effects. Their outcomes
still enter the full-cohort covariate adjustment, the initial binary null fit,
the variance components and model selection. The tuning holdout samples
individuals and can split families. Cross-fitting therefore reduces
self-prediction without making scores independent of held-out outcomes. In the
pilots, it reduced effect attenuation and extreme null offsets.

The [supplement](../report/mixmogam_supplement.pdf) gives the effects with and
without outcome selection. Under outcome selection (S3) unweighted HRATT was
8.0% low and weighted HRATT 4.6% low (MCSE 2.2).
The REML median of 0.10 (up to 1.0) is archived in
`20261005-hratt-weights-binary` (`null_binary0.01_S0`, `hratt-bin.extra.h2`,
28 replicates, in-sample scores), as are the 2 separation failures.

Dropping a group's share of a genome-wide fit (REGENIE's approximate LOCO)
costs ten fits in total. Without structure, unarchived simulations gave
null lambda_GC 0.975–1.023 against 0.975–1.018 for per-group refits.
REGENIE validated it with the top principal component among the covariates.
Under strong structure without PCs it fails: a genome-wide fit spreads the ancestry signal over every
chromosome, so dropping one chromosome's share leaves ancestry in its
residual (at Fst 0.15 without principal components, null-chromosome
lambda_GC 1.5-4.4 split against 0.9-1.1 refitted; internal simulations,
not archived). HRATT therefore refits
each group under strong structure. "Strong" means the structure test's
excess (n_eff x the mean r^2 between unlinked SNPs, minus one) is above 0.1
with z > 3. That excess measures correlation between unlinked SNPs, not the
chi-square inflation of a trait, so it does not bound the inflation left
below the threshold. Below it HRATT drops each group's share without a
refit. The evidence for that is the unstructured comparison above; the
leftover inflation in weakly structured samples below the threshold has not
been measured.

The docstrings of `mixmogam.twostep` list each departure from the reference
implementations: stochastic Lanczos REML instead of BOLT-LMM's Monte Carlo REML; HRATT's
single-component HE rather than LDAK-KVIK's partitioned HE with large-effect
exclusions, and REML under strong structure (`alpha_method="reml"` scans REML
likelihoods instead); no LD weights (Speed et al. 2012) in the frequency weights; a 1% relative
gain in CV R^2 (pooled over folds) before BOLT-style mixture (mixmogam) uses
the mixture. BOLT-LMM v2.5 instead requires a 1% relative reduction in
prediction MSE on the first CV fold (`predBoostMin = 0.01`,
`src/BoltMain.cpp:555`; `predBoost = 1 - (1 - PVE_best) / (1 - PVE_inf)`,
`src/BoltParEstCV.cpp:234`; `--lmmForceNonInf` overrides it), which neither
Loh et al. 2015 ("by at least a specified amount") nor the manual states.
BOLT-LMM's gate is Delta R^2 >= 0.01 (1 - R^2_inf), mixmogam's
Delta R^2 > 0.01 R^2_inf. For positive R^2_inf below 0.5 the latter
threshold is smaller (0.001 versus 0.009 at R^2_inf = 0.1).

Each BOLT-style training fold fits the covariate regressions for both
phenotype and markers, then applies the fitted coefficients to the held-out
samples. Pooled prediction R² uses the training-fitted covariate-only model
as its baseline. The folds share genotype standardization and the full-sample
REML fit, so this is a tuning criterion. Evaluate prediction in an independent
sample. A custom grid without the infinitesimal reference gets `(0.5, 0.5)`
prepended. Inspect `extra["cv_grid"]` for the order tested.

Calibration still depends on LD. Projection leaves `d = n − rank(X)`
dimensions, counting the intercept. Independent isotropic residual directions
have mean squared correlation `1/d`. The adjusted contribution
`r² − (1 − r²)/(d − 1)` therefore has mean zero and equals one at perfect
correlation. Weighted rows retain the earlier approximation `d = n − 1`.
A marker with no residual variance contributes nothing. Near the covariate
span, the code projects the original calls in double precision before
rounding to storage precision, avoiding cancellation in the LD products
and calibration scores.
When LD scores have little variation (CV below 0.2), `bolt` matches the
median test statistic to that of `bolt-inf`. Otherwise it divides the raw
mixture statistic by the ratio of the mixture and infinitesimal LDSC
intercepts. Each regression applies the chi-square cutoff separately. To assess the
ratio's stability, both fits omit the same stretch of genome at a time,
ordered by chromosome and position. Variants at one position stay in one
block. The jackknife uses up to 200 blocks,
with at least 10 blocks and 20 jointly usable variants per block.

Both intercepts must stay positive in every deletion and exceed twice
their jackknife SE in the full fit. The ratio's SE must be at most 20%
of the ratio. These are stability checks. They cannot establish that the
intercept model fits a particular genetic architecture. If a check fails
or the median ratio is invalid, `bolt` warns and returns the infinitesimal
statistics. The infinitesimal fit always supplies effects and standard
errors because the in-sample mixture slopes were attenuated even after
the p-values were calibrated.

### What is new in HRATT, and what has precedent

HRATT is mostly assembled from published parts; its name is not a claim of a
new method family. Precedent, with the source each part was checked against:

- Two-step design, the 512-SNP inter-chromosome structure test, the alpha grid
  (-1, -0.75, -0.5, -0.25, 0) chosen by randomized HE, the ten-point (p, F)
  elastic-net grid with a 90/10 hold-out, the lambda rule (one without strong
  structure, else mean-matched to GRAMMAR-Gamma-calibrated ridge statistics
  over SNPs with lambda U < 6 and lambda' T < 6) and weighted linear regression
  for binary step 1: LDAK-KVIK (Hof & Speed 2025), checked against its
  technical documentation (www.ldak-kvik.com/docs/technical) and source
  (github.com/dougspeed/LDAK), not the paper's Methods; the technical page
  does not cover binary traits, whose weighted regression is in the
  preprint's Online Methods (medRxiv 2024.07.25.24311005). The docs write the
  lambda equation as lambda sum T = lambda' sum U, the reciprocal of their
  own sentence; mixmogam follows the sentence (lambda = lambda' sum T / sum U).
- Frequency weights: w_j = [f_j (1 - f_j)]^(1 + alpha) of Speed et al.
  (2017) without LDAK's LD weights (their GCTA model with free alpha), as in
  LDAK-KVIK. This is not the LDAK-Thin model (Speed, Holmes & Balding 2020),
  which thins SNPs to weights of zero or one and fixes alpha = -0.25.
- Variance moments: HE regression (Haseman & Elston 1972) and randomized HE
  (Wu & Sankararaman 2018, with Gaussian probes), here with Rademacher trace
  probes (Hutchinson 1990). One pass over the genotypes with one probe set
  shared across components is RHE-mc (Pazokitoroudi et al. 2020); sharing
  the probes across alphas is common random numbers, an implementation
  detail.
- Out-of-fold whole-genome predictions: REGENIE's step 1 (Mbatchou et al.
  2021; both levels predict held-out folds, and the LOCO predictor drops each
  chromosome's share of the whole-genome fit, regenie `src/Data.cpp` at
  65ec67f), and cross-validated in-cohort predictors for mixed models
  (Mefford et al. 2020).
- A polygenic score in the association model with a fitted coefficient:
  PGS-adjusted GWAS (Bennett et al. 2021, a leave-one-chromosome-out score
  as a fixed-effect covariate; Campos et al. 2023), and cross-validated
  predictors as covariates (Mefford et al. 2020).
- The relatedness factor: MASTOR's retrospective variance (Jakobsdottir &
  McPeek 2013); BOLT-LMM-inf already reduces the retrospective/prospective
  ratio to one calibration constant estimated on random SNPs (Loh et al.
  2015). HRATT's kappa_g estimates it per LOCO group. The `"gls"` correction
  imitates fastGWA's sparse-relatedness model (Jiang et al. 2019; off-diagonal
  GRM elements "e.g., those < 0.05" set to zero, which is mixmogam's default
  threshold of 0.025 on phi), fitted to the LOCO residual rather than the
  phenotype, and by default tests its GLS-weighted score against MASTOR's
  retrospective variance; pairs come from KING (Manichaikul et al. 2010) or a
  GCTA sparse GRM (Yang et al. 2011).
- `stage1="ldpred3-*"`: LDpred2 (Privé et al. 2020) and lassosum2 (Privé et
  al. 2022, *HGG Advances*).
- The spectral denominator: a heuristic variant of exact eigen-based
  statistics (Kang et al. 2008; Lippert et al. 2011; Svishcheva et al. 2012).
- Elsewhere: EBIC for stepwise selection (Chen & Chen 2008); polygenic GxE
  (Sul et al. 2016); SLQ (Ubaru, Chen & Saad 2017) and randomized subspace
  iteration (Halko, Martinsson & Tropp 2011).

Plausibly new:

- cross-fitting the LDAK-KVIK elastic-net predictor. LDAK-KVIK builds its
  final model "using all samples" and its LOCO models as warm-started refits
  without each chromosome (`quickpred.c` in the LDAK source at 78573c1), then
  corrects effects with one genome-wide factor, `Effect_Calibration`, applied
  in step 2 (`singled.c`). Cross-fitting itself is REGENIE's design, so only
  its use with this predictor is new;
- a per-group least-squares slope clipped to [0, 1] (fitted coefficients on
  a polygenic score have precedent; the clip does not);
- estimating the retrospective factor separately for each LOCO group. The
  BOLT-LMM preprint notes that the denominator formally differs by
  chromosome and treats the denominators as approximately equal.
  [Loh et al., bioRxiv 10.1101/007799](https://doi.org/10.1101/007799)
- the structure-conditional switch between REGENIE's approximate LOCO
  (dropping a group's share of a genome-wide fit) and refitting each group.
  LDAK-KVIK switches other parts of its procedure on the same test.

The [suite of 28 December](../benchmarks/results/20261228-benchmark-suite/README.md) and the
[repeat of its HRATT runs](../benchmarks/results/20261229-hratt-defaults/README.md) with the present defaults
compare HRATT with LDAK-KVIK on the same panels and have ablations of 1, 6 and 7:

1. Cross-fitting against in-sample scores (`loco_folds=1`). It removes the
   attenuation of effects (own-chromosome slopes 0.99–1.00 against 0.84–0.87). Where N·h²/M is 0.9, ten folds
   cost 0.01–0.03 of the signal and five folds 0.02–0.05. A score from nine
   tenths of the people predicts less, which should cost 0.013, and one from four fifths 0.027 (S1.11 of the
   [supplement](../report/mixmogam_supplement.pdf)). Siblings lost most, because family folds also
   withhold the sibling's phenotype. Where
   N·h²/M was 0.13 ten folds cost nothing (paired QTL χ² ratio 1.005–1.013, predicted 0.997). LDAK-KVIK's effect
   calibration reaches the same slopes (0.99–1.00) and keeps the signal, so in these
   data cross-fitting is an alternative to that calibration and not an improvement on it.
2. Per-group kappa against `"gls"` with known siblings: the same null
   χ² (1.00 and 1.01), and 2–4% more signal for `"gls"`.
3. The spectral against the constant denominator without PCs in admixed samples: null variants in the
   fifth most correlated with ancestry had χ² 1.01 times those in the lowest fifth with
   `bolt-inf` and the spectral denominator, and 0.87–0.88 with one constant.

Ablations needed before any of the rest is claimed as an improvement (each
with null-chromosome calibration, power at matched error rates, the
effect-size slope and replicate seeds). With principal components and known relatives HE and REML gave the same calibration, and HE had
0.3–0.9% less signal for quantitative traits; the others have no committed results:

2. fixed offset (coefficient one) against the fitted slope, with and without
   the [0, 1] clip;
3. drop-share against per-group refit on a grid of structure strengths around
   the switch, with and without PCs;
4. single-component against partitioned randomized HE, for alpha and h2;
5. fitted alpha against alpha = -1 and a fixed alpha;
6. per-group kappa against a global factor and the `"gls"` component, with
   close relatives present (the 16 November review simulations compared
   kappa with prospective and retrospective GLS under family folds, outside
   this repo);
7. spectral against constant and exact denominators;
8. elastic net against `ldpred3-inf` and `ldpred3-lassosum2` at matched
   marker sets (so far only an out-of-repo review simulation at n <= 2,000).

### Stage-1 predictor seam

The whole-genome predictor of step (1e) sits behind a small contract
(`mixmogam.stage1`): a fit returns the LOCO residuals, the hold-out errors and
the convergence records, and the residual construction (each group's score
with its least-squares slope in [0, 1]) is shared. Effects are per unit of the
covariate-projected standardized rows, counting the allele `Genotypes.G`
encodes, which are exactly the rows `_out_of_fold_loco` multiplies whatever
the predictor.

`stage1="ldpred3-inf"` and `stage1="ldpred3-lassosum2"` replace the variational
fit with cross-fitted LDpred3 effects (the optional sibling package, imported
only when requested). The summary statistics are the covariate-adjusted
marginal regressions of the working phenotype on the projected rows, one set
per cross-fit training set from one genotype pass. The LD blocks are the
correlations of those same rows, group-pure so that LOCO groups never straddle
a block. LDpred3's own panel builder is not used: its dosage convention
(non-negative calls, negatives as missing) cannot carry signed standardized
rows, and these correlations are the covariate-adjusted LD the marginal
regressions imply. `stage1="auto"` fits the elastic net and `ldpred3-inf` and
keeps the one with the lower hold-out error (lassosum2 is not a candidate).

The block-independent model has three accepted consequences:

- Cross-block LD is ignored; long-range-LD regions are fitted blockwise.
- Shared hyperparameters (the genome-wide h2 of the infinitesimal fit; the
  (s, lambda) lassosum2 selects per fold) leak the tested chromosome into the
  other chromosomes' effects at second order, as in BOLT-LMM and REGENIE.
  Given the hyperparameters, block effects do not interact, so a sample's
  fitted value less its own group's share is the fit without that group.
  For `ldpred3-inf` (one shared h2) that is the leave-chromosome-out fit,
  and the relatives refit is skipped. `ldpred3-lassosum2`
  selects its hyperparameters on all chromosomes, so with relatives it refits
  leave-group-out like the elastic net (lassosum2's in-model null mean
  chi-square was 1.122 without the refit, in unarchived review simulations).
  Under strong structure after the covariates, an explicit LDpred3 stage 1
  refuses to run, because block-diagonal LD cannot absorb ancestry (null
  lambda_GC 1.2-1.6 without PCs, in simulations at n <= 3,000 and one
  n = 20,000 seed; internal review runs, not archived). Add ancestry PCs to `X` (`--pcs K` on the command line),
  use `stage1="enet"` or `"auto"`, or pass
  `stage1_kwargs={"allow_strong_structure": True}`.
- The LD reference is the analysis cohort, shared across folds: a held-out
  fold's genotypes enter its prediction through the LD, never its phenotype.

The fitters are deterministic (the infinitesimal closed form; lassosum2 with
per-fold pseudo-validation on the fold's own rows), so the statistics carry no
Monte Carlo noise. The LDpred3 options are quantitative-only and need
`loco_folds >= 2`; binary traits keep the elastic-net stage 1. They are meant
to save cost, not to add accuracy (little gain is expected there): once the LD
is built, folds, grid points and traits share it, so each further fit should
cost little. This has not yet been benchmarked.

### Case-control outcomes and sampling weights

HRATT fits sampling weights w (scaled to mean one) and binary outcomes in one
row-scaled working model. With working weights v and s = sqrt(v), it fits
y~ = s y, X~ = s X and genotypes z~ = s z, so every solver keeps its
`vg K + ve I` form. v = w for quantitative traits and v = w mu0 (1 - mu0) for
binary ones, whose working response (y - mu0) / (mu0 (1 - mu0)) uses the
covariate-only (weighted) logistic fit: one IRLS step, as LDAK-KVIK's binary
step 1 is a weighted linear regression. Constant v leaves step 1 unscaled;
unit sampling weights still select HE and the tests below. Preparation stores
the scaled coefficients Q~'z~ and norms, and decoding multiplies rows by s.

With weights HRATT always uses HE. Its least-squares fit of
yy' on `vg K + ve S D S` (D the weights) weights each diagonal moment by 1/D
so that every moment is design-consistent; with unit weights it is the
projected HE above. The structure test's n_eff follows v (step 1a above).

Step 2 tests a variant's score z'a against its variance zvar |a|^2 rho_j
when genotypes are drawn given the covariates. For quantitative traits a is
the weighted LOCO residual s r~. For binary traits a = w (y - mu), where mu
comes from the group's logistic null. The cross-fitted LOCO score has a
coefficient in [0, 1] as described above. An in-sample score has coefficient
one. The logistic solver checks convergence on the fitted logits so changing
covariate units does not change the stopping rule. It treats a fitted
covariate contribution above 30 in absolute logit units as a warning sign
of separation and rejects the fit. This conservative numerical check can
also reject an extreme finite fit. The identity U = z'a assumes the
logistic score equations hold. If `null_converged` is false, the
adjustment in U can persist and the saddlepoint reconstruction can differ
from the raw genotype sum.

zvar is the unweighted genotype variance after covariates, and rho_j the ratio
of the a^2-weighted to the plain mean of the samples' binomial genotype
variances p_ij (1 - p_ij). Each p_ij is half the genotype count fitted on the
covariates, as in SPAmix (Ma et al. 2025), with its deviations from the mean
shrunk by (F - 1) / F. Covariates unrelated to the genotype give rho_j = 1,
and unweighted quantitative traits reduce to the unweighted statistic with
normal tails. The variance assumes that, given the covariates, the weights do
not depend on the tested genotype. Participation weights from a model that
includes genotypes or a polygenic score correlated with the variant break it
at first order: a per-allele participation log odds ratio of -0.1 at a 5%
allele makes the true null variance 1.18 times the modeled one, and -0.3 makes
it 1.64 times (exact quadrature, 16 November review, not archived).

For binary outcomes with missing calls the logistic null is fitted again
on each called subset within a LOCO group. The predictor stays fixed.
The calculation drops lost covariate directions, restricts family corrections
to called pairs and uses the same centered score in the screen and tail.
An unfit null gives missing values. Sharing fits by call mask within a
bounded tile limits memory, though many unique masks can be expensive.

For sparse binary markers with exchangeable labels the test enumerates
allocations of the smaller arm to the three genotype classes at fixed
margins. Their probabilities are multivariate hypergeometric. The default
two-sided p-value sums probabilities at least as far from the conditional
mean allele count as observed. A finite SPA threshold enables this branch.
See [eligibility and counts](quickstart.md#sparse-binary-tests). The
eligibility checks cannot establish exchangeability from the data alone.

Otherwise weighted and binary analyses use a saddlepoint approximation
above |z| = 2. Near the center (within 0.05 null standard deviations),
the local normal limit avoids cancellation in the root calculation. With covariates it draws each called genotype independently
from Binomial(2, p_ij), conditional on the observed missing-call mask. This
uses the whole conditional distribution, not only its variance, and assumes
Hardy-Weinberg equilibrium given the covariates; an intercept-only design
keeps empirical genotype frequencies. The conditional-binomial cumulants are
evaluated directly; scores close to zero or to a support boundary, where
rounding is most sensitive, use the four-point probability calculation. A
pooled distribution with a corrected variance still gave inflated tails when
ancestry predicted both weights and allele frequency. The tail is read at the
score rescaled to the test's calibrated z, u sqrt(lambda K''(0) / V), with
lambda (1/kappa_g with relatedness), K''(0) the null distribution's variance
and V the test's. A ratio lambda K''(0) / V above one moves scores near the
edge of the support beyond it, where the null distribution has no tail. With
2 cases among 128 samples and one covariate, conditional-binomial variances
1.03 and 1.14 times V moved two of 384 variants at |z| about 2.5 and
lambda = 1 past the edge (`test_m1_streamed_step2_warns_once_with_the_total`
in `tests/test_review_2026_12_15.py`). Such a score,
an unresolved root or an invalid variance ratio gets p = NaN, counted by
reason in `extra["spa_unavailable"]` and named in one RuntimeWarning, never
the normal tail. A rescaled score on the edge (to rounding) gets the exact
tail: the product over samples of the probability of each sample's extreme
value.

Two departures from common practice follow from pilots
(`benchmarks/hratt_weights_binary_plan.md`). The Huber-White sandwich sum
a^2 Z^2 of weighted GWAS replaces each genotype's variance by its own square;
under selection on the outcome a few samples carry the score. There it
rejected 17 times too often at 1e-3 for MAF 1-5% and 37 times at 1e-4 for
MAF >= 1% ([suite](../benchmarks/results/20261228-benchmark-suite/README.md)).
The model-based logistic
variance sum mu (1 - mu) g~^2 trusts fitted probabilities that an in-sample
LOCO offset overfits when cases are few (lambda_GC 0.55 in the pilot with 50
cases in 5,000). With cross-fitted offsets its lambda_GC was 1.00-1.02 in the suite.

Quantitative effects are weighted least-squares slopes of the LOCO residual,
multiplied by lambda under strong structure as LDAK-KVIK's step 2 reports
epsilon_1 = lambda beta-hat (the per-dataset lambda is not in their standard
errors); with `relatedness=` they are not lambda-scaled, and under `"gls"`
they are GLS slopes. Binary ones are one-step log-odds approximations U / J,
with null-score standard errors sqrt(V / lambda) / J that do not depend on the
tail rule. J profiles out the covariates and, when its slope is freely
fitted, the LOCO score. For a rare risk allele and a rare
outcome U / J tends to e^beta - 1, so larger effects are overstated (for a 5%
allele at 5% prevalence, 18% above the same model's MLE at odds ratio 1.5 and
31% at 2; 2-14% at 20% prevalence; 0-3% low at 50%; review simulations
of 16 November, not archived), and `gwas_by_group` differences between groups
of different prevalence inherit the bias. Binary exports label them `beta_one_step` and `se_null_score`,
and posterior probabilities reject them. lambda keeps its rule and multiplies
the statistic. `denominator="spectral"` is unavailable with weights or binary
traits, as are `alpha_method="reml"` and `heritability_method="reml"` with
weights; `heritability_method="he"` requires `alpha_method="he"`.

`spa_two_sided="doubled"` doubles the tail beyond the score (LDAK's default)
instead of adding both tails at +-|u| (SPAtest, SAIGE, REGENIE). It targets
alpha/2 per tail, which discrete scores can undershoot. The
[first validation](../benchmarks/results/20261005-hratt-weights-binary/README.md)
(`benchmarks/hratt_weights_binary_plan.md`) found low-frequency tails
5.75-fold at 1e-3 at Fst 0.05 when the weights depended on ancestry, and
effects 32% attenuated by in-sample LOCO scores. The conditional-binomial
tails, rho_j and cross-fitting were designed to fix those. In the
[suite of 28 December](../benchmarks/results/20261228-benchmark-suite/README.md), with five folds, they passed five
of seven prespecified criteria, failing on weighted effects under selection on the outcome
(5.4% low against a limit of 5%) and on weighted run time (1.7 times that of unweighted fits against 1.3). With ten folds the
effects were 4.6% low and only the run time failed ([repeat](../benchmarks/results/20261229-hratt-defaults/README.md#weighted-and-case-control-tests)).

### Step 2 apart from step 1

`hratt` is step 1 (`_hratt_stage1`: structure test, relatedness, variance
components, prior choice, LOCO scores, lambda and kappa_g) followed by step 2
(`_hratt_test`), which needs only the LOCO residuals or predictions (n x
groups), lambda, kappa_g and c_X, the scale sy, the covariate basis and row
scale, and the relatedness pairs. Every step-2 statistic is a function of one
variant's calls and these, so any partition of the variants gives the same
values: `mixmogam.steps` saves the state and streams genotype files through
step 2 in blocks. Quantitative tests reuse projected residuals and GLS
covariance inverses. Binary scans fit the null logistic coefficients once
per LOCO group. They reconstruct score workspaces from the coefficients
and predictions as groups are visited, retaining one workspace per trait.
The saved predictions occupy one value per sample and group. On 14 configurations
(quantitative, HE with a model-SNP subset, weighted, binary, kappa_g, GLS
with both denominators, strong structure) the split gave `hratt`'s values
bitwise on the same panel, and after saving, shuffling samples, adding
samples and splitting the panel per chromosome into 37-variant blocks,
bitwise for the projection-only tests and within 3e-12 relative where BLAS
products of other shapes round apart (weighted, binary, GLS). For
`denominator="marker"` the state also holds each person's stratum and the
residual products of Equation (7). Its files have format version 2, which
earlier releases refuse to load.

Two quantities are defined over variants rather than per variant. Lambda
under strong structure is calibrated on the step-1 panel's statistics, as
with `model_snps`. The GLS `"gamma"` denominator averages over `n_gamma`
random variants; `hratt_step1` draws them from its panel with `hratt`'s seed.
The spectral denominator's factors exist only for step-1 variants, so it
stays in the one-call function.

Step 2's score numerators z_j'w_g come from one kernel that reads each
variant's stored calls, applies the lookup table (and the float32 row
scale) and accumulates the product in float64, parallel over variants, so
no decoded rows are written and every thread count gives the same values.
They differ from the decoded-row product only in summation order (~1e-16
relative).

A PGEN record can encode a common homozygote and a list of exceptions.
For compatible unweighted quantitative fits, the direct scorer sums each
covariate and each trait's projected residual once across samples. A variant
starts with the common homozygote's contribution and adjusts only the listed
samples, including missing calls. It uses the same float32 lookup values for
scores as the dense scan. Dense records, nearly rank-deficient projections
and scores near numerical zero use the ordinary hard-call kernel to preserve
its handling of undefined statistics. The reader restores file order when
a block contains both representations.

### Optional HRATT parallelism and memory budgets

`n_threads=1` is the default. Above one, the `fast` extra parallelizes genotype
preparation over variants and coordinate updates over independent candidate
models, cross-fitting folds or LOCO columns; each model keeps its sequential
SNP order. For fits with at least 50,000 samples, a pool of at most four
workers splits each residual update's matrix product over sample rows (above
32 model columns a bounded workspace also serves the forward product). This
needs `threadpoolctl`; without it those products stay serial. Smaller products
use the ordinary path. Temporary Numba and detected BLAS limits are restored on
exit. HRATT's joint Gram preparation hands sub-blocks to up to four worker
threads, each with its own decode and gather scratch (about 20 bytes per
sample and block variant), within 2 GiB of extra scratch; each sub-block's
arithmetic is unchanged, so the Grams are identical at any worker count. Under Numba's OpenMP layer the workers spin for 1 ms between a parallel
fit's launches instead of sleeping at once, unless `KMP_BLOCKTIME` or
`OMP_WAIT_POLICY` is set. The [quickstart](quickstart.md#larger-hratt-fits)
gives the measured gain and a complete configuration, including Apple
Accelerate.

Prepared genotypes are never stored projected. Preparation keeps, per variant,
the three standardized call values, the covariate coefficients c = z Q and the
squared norm of the projected values Z = z (I - QQ'), computed in float64 by
one compiled kernel over 64-variant tiles. Each variant sums its samples in
order, so every thread count and storage order gives the same values. Later passes
decode unprojected rows by table lookup and remove the covariates elsewhere:
operator products project their n x c operands (Z P = z (I - QQ') P, and sums
of Z' t are projected once), variational fitting corrects each 128-SNP block's
products by its coefficients, and Gram matrices, the HE diagonal and LD scores
add rank-q corrections to products of unprojected rows.

No float copy of the genotypes is retained; every pass decodes them. Calls may
be stored two bits each (`PackedCalls`, PLINK's bed layout, in memory or
memory-mapped). Preparation computes the mean and variance from exact call
counts, so int8 and two-bit storage give identical values. Variant-major
int8 decodes by vectorized comparisons, two-bit codes through byte tables;
analysis entry points make one variant-major copy of sample-major int8 input
(decoding speeds are in the quickstart). Packed QC, indexing and sample
selection work on the two-bit codes without a decoded temporary.

One-pass consumers decode 16 MiB slices (at least 256 variants, at most
512 MiB) into reused buffers, or straight into float64 tiles where they need
float64 rows. The `bolt` method's in-sample LD scores (BOLT-LMM by default reads a
reference LD-score table, `--LDscoresFile`; estimating them among the
analysed SNPs, as mixmogam does, is the analogue of its `--LDscoresUseChip` option) stream each chromosome in
position order, compute each pair once and keep their working tiles within
`max_memory_gib` (an `ld_scores` argument, default 1.0 GiB, that `bolt` does
not expose). PLINK decoding and genotype validation also use bounded tiles.
When a variant is nearly explained by covariates, subtracting two squared
norms loses precision. HRATT checks the residual norm directly for these
variants and reports missing statistics when no variation remains.
Gram matrices, residuals and workspaces stay resident, so the analysis is not
out of core.

On Apple Accelerate, one and
four threads gave identical p-values in all 16 checked configurations,
including the variational fits on a synthetic 50,000-sample panel. With other
BLAS builds parallel matrix products can change reduction order, so a fixed
seed does not guarantee bitwise identity across thread counts. The adaptive
Lanczos stop (`slq_tol`) moved log10 p by at most 4e-5 in those 16
configurations; the CHANGELOG lists the rounding-level effects of the other
performance changes.

## Structure-aware denominator (mixmogam extension)

The constant-denominator paths evaluated here use one genome-wide calibration
factor (this is not a description of every REGENIE or SAIGE mode). That is
exact only if the prospective denominator z_j' V_{-g}^{-1} z_j is proportional
to z_j' z_j. Under strong structure it is not: SNPs aligned with the leading
kinship eigenvectors have smaller denominators. When prospective calibration
is performed, `calibration_cv` reports the spread of the ratio over the
calibration SNPs (30 by default). It was 0.5% without structure, 23% at
simulated F_ST = 0.3 and 13% on *A. thaliana* (spectral: 0.4%, 0.3%, 3%).
`bolt-inf` and `bolt` warn when it exceeds 5% with the constant denominator
(HRATT warns through its structure test). In the 16 November review, four
populations at F_ST 0.2 without PCs gave 0.17, with tail rates at p < 0.01 of
2.25% in the lowest loading quintile and 0.31% in the highest, but no
overall inflation; K - 1 PCs brought it to 0.02 (review simulations, not
archived). Without PCs at F_ST 0.15, `bolt-inf` effects were also 4.8% high
(MCSE 1.6), against -0.6% for exact.

`denominator="spectral"` replaces the constant using the top-k eigenpairs
(U_g, L_g) of the SNP's own LOCO kinship:

\[
c'v_g\left[\left\|(L_g+\delta I)^{-1/2}U_g'z\right\|^2
+\frac{z'z-\|U_g'z\|^2}{\bar\lambda_g+\delta}\right], \tag{4}
\]

with c' calibrated on the same 30 SNPs. Covariates leave d = n − rank(X)
dimensions. The bulk mean is the remaining trace divided by d − k. At
k = d the tail term is zero. When the search spans all d dimensions, a
single residual basis serves every group, including the null directions of
a rank-deficient kinship. At fixed lambda, the quantitative HRATT spectral
factor multiplies the test statistic and divides the squared standard error,
leaving the slope unchanged. The default width doubles from 64 up to 512,
capped at d, until the calibration spread falls below 3%. Rejected widths
are screened on the calibration SNPs alone; the whole-genome arithmetic is used
for the accepted width and for decisions near 3% or flagged as
ill-conditioned. The guard is conservative and does not prove bit-identical
width selection on every platform. The bulk of an LD-rich kinship is not flat:
on a coalescent sample (n = 1,500) the constant left a 1.11 → 0.93 chi2
gradient against exact by loading quintile, which the spectral denominator
removed at k = 256 (archive `20261003T120104Z-sim-study`). A full-kinship
basis is not enough: on *A. thaliana* (5 chromosomes, long-range LD) it left a
6% error in the top loading quintile, because each SNP's own LD block sits
inside the full kinship (a development measurement, not archived).

Null lambda_GC by structure-loading quintile (the share of z_j in the top-10
kinship eigenvectors), six replicates, from the earlier implementation
(archive `20261003T081812Z-structure-calibration`):

| data | exact LOCO | `bolt-inf` | + spectral | `hratt` (earlier version) | + spectral |
|---|---|---|---|---|---|
| simulated, no structure | 0.98-1.02 | 0.98-1.02 | 0.98-1.02 | 1.00-1.04 | 1.00-1.04 |
| simulated, 4 pops, F_ST 0.3 | 0.92-1.05 | 1.34 → 0.64 | 0.92-1.05 | 1.37 → 0.73 | 1.01-1.12 |
| *A. thaliana* RegMap | 0.98-1.04 | 1.19 → 0.86 | 0.98-1.04 | 1.16 → 0.85 | 0.97-1.03 |

FPR at p < 0.01 follows suit (strong simulated structure: BOLT-style inf (mixmogam)
2.45% → 0.11%, spectral 1.06-1.37%, exact 1.11-1.31%). Through HRATT's lambda
rule the transferred correction flattens the gradient but leaves about 7%
overall inflation under strong simulated structure.

### Sensitivity to the omitted group

A small `calibration_cv` says the ratios agree with each other. They can
still share a scale error. BOLT-style scans estimate variance components
on the full panel, then normalize the remaining kinship separately after
omitting each group. Suppose the omitted group contributes a fraction
$f$ of genetic variance as independent noise. For $H=K_{-g}+(v_e/v_g)I$
and $v=H^{-1}z$ in the covariate-residual space, the score variance is

$$
\mathrm{Var}(v^\top y\mid z,K_{-g})
= (1-f)v_g z^\top v + f(v_g+v_e)\lVert v\rVert^2 . \tag{5}
$$

The first term at $f=0$ gives the usual prospective denominator.
`extra["loco_omitted_fraction"]` gives each group's fraction of markers.
Using these fractions for $f$ in Equation (5) gives `calibration_omitted`,
which the code compares with `calibration_constant` on the same solved
markers. Both refer to the infinitesimal model even in a mixture or
spectral scan. A relative shift above 5% triggers a warning. This is a
sensitivity check only. Linkage, family structure and a concentration of
effects in one group can all violate the assumptions. Check null markers
in simulations with effects elsewhere and compare with per-group REML
refits before interpreting small p-values.

In the [paired simulations](../benchmarks/results/20261220-dev13-checks/README.md),
changing from two to sixteen equal LOCO groups reduced rejection of null
markers at the 1% threshold from 2.44% to 1.16%. In a separate sibling
design with the eight target effects on the smallest of four chromosomes,
applying the alternative scale reduced detection from 29.88% to 20.31%.
The first experiment varies the omitted fraction. The second shows why
that fraction alone cannot determine a correction.

### Retrospective calibration for bolt-inf

Instead of assigning the held-out chromosome a share of the phenotypic
variance, ask how much the score would vary if we drew a new null marker
while holding the LOCO residual fixed. Let $Q$ be an orthonormal basis for
the design including the intercept and $P=I-QQ^\top$. Let $z_j$ and $w_g$
be the projected genotype and LOCO residual, respectively. If the null
genotype has projected mean zero and covariance $\sigma_j^2 PRP$, its
expected squared length is $\sigma_j^2\mathrm{tr}(PR)$. The score
variance is $\sigma_j^2 w_g^\top Rw_g$. Substituting the observed length gives

$$
T_j=\frac{(z_j^\top w_g)^2\,[n-\mathrm{tr}(Q^\top RQ)]}
              {(z_j^\top z_j)(w_g^\top Rw_g)}. \tag{6}
$$

With unrelated people $R=I$ and the raw retrospective statistic already
in memory gives Equation (6). With external pairs $R$ has a unit diagonal
and off-diagonal entries twice the kinship coefficient. The existing sparse
HRATT calculation supplies the group multiplier $s_g$ on the raw variance,
the product of $w_g^\top Rw_g/\lVert w_g\rVert^2$ and
$(n-\mathrm{rank}(Q))/\mathrm{tr}(PR)$. The constant fit still
supplies the effect estimates. Multiplying its standard errors by
$\sqrt{s_g/c}$ makes their squared Wald statistics agree with Equation (6).
This needs no further genotype pass or linear solve. Estimating pairs is
outside this operation.

This experimental option uses a retrospective argument related to
[MASTOR](https://pmc.ncbi.nlm.nih.gov/articles/PMC3644644/). The chi-square
reference is approximate. The full-panel variance fit can depend on the
marker. Residual ancestry, omitted pairs, LD with causal markers and
misspecified genotype covariance can violate the assumptions. Even well
calibrated null p-values do not establish unbiased effects. See the
[validation](../benchmarks/results/20261228-retrospective/README.md).

### Marker-specific calibration

Equation (6) assumes one genotype variance per marker. If a marker varies
mainly in one ancestry group, the residuals in that group should carry
more weight in its score variance. For `denominator="marker"` let $x_j$
contain allele counts, with missing calls filled by the marker mean.
Assume $P\,\mathrm E(x_j)=0$ after adjusting the mean for ancestry. Write
$v_{ja}$ for the variance in stratum $a$ and $S_j$ for the diagonal matrix
with entry $\sqrt{v_{ja}}$ for each person in that stratum. With $w_g$
held fixed and $R$ as in Equation (6), the working model gives

$$
\mathrm{Cov}(x_j)=S_j R S_j,\qquad
D_j=\mathrm{Var}(x_j^\top w_g)
   =\sum_{a,b}\sqrt{v_{ja}v_{jb}}\,w_{ga}^\top R_{ab}w_{gb}. \tag{7}
$$

Here $w_{ga}$ selects people in $a$. A relative pair contributes twice
kinship times the product of the two genotype standard deviations to the
covariance, even across strata. Within a stratum of size $n_a$, relatedness
increases the variance of the sample mean. Allowing for that when we
center the counts gives the estimate

$$
\widehat v_{ja} =
\frac{\sum_{i\in a}(x_{ij}-\bar x_{ja})^2}
     {n_a-1-(2/n_a)\sum_{\substack{i,k\in a\\ i<k}} R_{ik}}. \tag{8}
$$

One additional pass over hard calls supplies Equation (8). The residual
products in Equation (7) are shared across markers in each LOCO group.
The test uses $(x_j^\top w_g)^2/\widehat D_j$ with an approximate
$\chi^2_1$ reference. A zero denominator leaves the test and standard
error undefined. The effect estimate of `bolt-inf` still uses the constant
calibration.

HRATT uses Equation (7) with its own LOCO residuals. The variance then
replaces lambda and kappa_g, and effects are the unscaled slopes.
Sofer et al. ([2021](https://doi.org/10.1038/s41467-021-23655-2)) describe
the same problem from the phenotype side as variance stratification. The
correction concerns the variance of the score. Its tails can still be
heavier than those of $\chi^2_1$ (next section).

`variance_groups` requires group contrasts in the mean model.
`variance_axis` keeps the axis continuous in the mean and uses rank bins
for variance only. The common mean within a bin is then approximate.
Small bins give noisy estimates, differential missingness can alter the
within-bin variance, and estimated ancestry can leave residual structure.
Genotype variation that the covariates explain within a stratum stays in
Equation (8) and makes the test conservative.
See the [examples](quickstart.md#experimental-marker-specific-calibration)
and [validation plan](../benchmarks/marker_plan.md).

### Rank-based normal scores

The score of a variant with one carrier is that person's residual. If the
residuals have heavier tails than a normal distribution, $\chi^2_1$
understates how large such a score can be. `transform="rank-normal"`
bounds the residuals before any model is fitted. Let $h$ replace a vector
by the normal scores of its ranks,
$h(v)_i=\Phi^{-1}\left(\frac{\mathrm{rank}(v_i)-3/8}{n+1/4}\right)$, with ties sharing
their mean rank, and let $P$ project out the covariates.
From the trait $y$ compute

$$
r=P\,h(y),\qquad \tilde y=P\,h(r/\hat\sigma),\qquad
\log\hat\sigma_i^2=a+s\,(q_i-\bar q)^\top\hat g. \tag{9}
$$

Ranking first keeps extreme values out of the covariate fit. The division
puts groups with different trait variances on one scale, if the covariates
$q_i$ tell them apart. The constant $a$ and the coefficients $\hat g$ come from
a gamma likelihood for $r_i^2$. With equal variances the fitted log variances
still scatter, with a sum of squares of about $\phi(k-1)$ for $k$ design
columns and dispersion $\phi$. We set $s$ to one minus the ratio of that
number to the observed sum of squares, or to zero if negative. The last
projection adjusts the scores for the covariates again, as Sofer et al.
([2019](https://doi.org/10.1002/gepi.22188)) recommend.

The largest of $n$ normal scores is 3.4 for 2,000 people and 4.7 for
500,000. A single carrier needs 5.45 for a p-value of $5\times10^{-8}$.
Effects and heritability refer to $\tilde y$. The first ranking compresses
the distance between groups with very different means. For a normal trait it
cost 0.7% of the information if the sexes differed by 2 SD and 5% if they
differed by 4 SD ([check](../benchmarks/results/20261228-rank-normal/information.csv)).
The transform does not replace Equation (7), because the polygenic model can
remove a different share of the variance in each group. With a pooled
variance HRATT still rejected 1.59% and 0.49% of null rare variants private to
the more and the less variable group at the 1% level. With Equation (7) it
rejected 0.98% and 0.97%
([simulations](../benchmarks/results/20261229-hratt-defaults/README.md#rare-variants)).

## Other analyses

- **GxE**: the 1-df interaction test is conditional on the SNP main effect,
  with E among the covariates. `polygenic_gxe=True` adds a K * (EE') variance
  component (Sul et al. 2016). Two-kernel fits validate the raw kernels, then
  center them before EMMAX scaling. With an intercept this preserves REML's
  projected covariance and prevents scaling from making valid interaction
  kernels indefinite. ML also uses centered kernels; its likelihood can
  change. `gwas_by_group` instead runs `gwas` in each of
  two groups, with variance components fitted per group, and tests b1 - b0
  as a difference of independent estimates. Without GxE its difference
  correlates 0.92 with the pooled interaction estimate under strong
  structure, with 16% larger standard errors: the per-group fits do not use
  relatedness across groups (one simulation: n = 400, 3 populations,
  F_ST 0.2; not archived).
- **Permutations**: GLS-whitened null residuals are rotated into an
  orthonormal residual basis, permuted there and rotated back (Abney 2015);
  whitening alone does not make fitted residual entries exchangeable. All
  permutations share each SNP-block GEMM. `scheme="projected"` reproduces the
  pre-review approximation. Raw-phenotype permutation (v1) gave a 7.6%
  family-wise error at a nominal 5% under structure (an October review
  simulation, not archived).
- **MLMM**: forward inclusion with REML refits, backward elimination, and
  selection by EBIC or mBonf on ML likelihoods (Segura et al. 2012). The
  kinship and its eigenbasis are the same in every visited model, so the SNPs
  are rotated into eigen coordinates once (within `cache_bytes`, 4e9 bytes by
  default) and each forward scan only rescales and residualizes them:
  O(n m q) per step instead of O(n^2 m). Forward scans default to float32;
  cofactor tests and likelihoods stay float64.
- **Kinships**: GRM (called-only standardization), IBS, exact LOCO by
  subtraction, windowed local/global pairs, LDAK-style weights. Dense GRM
  blocks use one float64 widening and symmetric rank-k products. Exact LOCO
  keeps the full sum and recomputes one chromosome at a time rather than
  holding all chromosome matrices beside the returned LOCO matrices. The
  streaming operator keeps four standardized call values per variant, so
  exhausting its float-panel cache does not restore per-product
  standardization; its `n_threads` (default 1) decodes those products in
  parallel with the same values.

## Truncated spectrum (not a default path)

A randomized top-k basis with the discarded spectrum treated as a flat bulk
at its mean is mixmogam's own approximation. It calibrates poorly, so
truncated scans warn and large-n association uses the two-step statistics:

| n | k | lambda_GC (exact non-LOCO scan) |
|---|---|---|
| 4,000 | 128 / 512 / 1,024 | 2.13 / 1.28 / 0.95 (0.91) |
| 10,000 | 1,024 | 1.30 (0.85); 84 vs 50 significant non-causal SNPs |

## Measured resources

Timings are in the
[benchmark suite](../benchmarks/results/20261228-benchmark-suite/README.md)
and the report. From 50,000 samples the variational sweep threads its
genotype products for any number of model columns; four threads then sped
a cross-fit with five folds up 1.4-1.5-fold on the 50,000 x 20,000 HAPNEST panels
([archive](../benchmarks/results/20261007-kvik-20k-crossfit-gemm/README.md)).
