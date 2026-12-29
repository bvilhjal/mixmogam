# mixmogam

mixmogam fits linear mixed models for genome-wide association studies (GWAS) in
Python. By default each variant is tested against a polygenic background fitted
without its own chromosome (leave-one-chromosome-out, LOCO). It has an exact scan for a few
thousand people and three faster methods for more.

One of these is HRATT, a two-step test with cross-fitted scores. In simulated samples of 6,144
people it was calibrated, its effects were within 1% of those that the variant's own chromosome implies, and it had
94–98% of LDAK-KVIK's signal. With 100,000 people it took a little over half as long as LDAK-KVIK and twice the memory. HRATT also tests
case-control traits and weighted samples (both experimental). The [paper](https://github.com/bvilhjal/mixmogam/blob/master/report/mixmogam_report.pdf)
describes the method and the evidence.

The core needs only NumPy and SciPy. For the two-step methods, install the `fast`
extra (Numba): without it they fall back to much slower Python code and warn. In
single fits on one 1,000 x 20,000 panel, the fallback took 4.8 times as long for
BOLT-style inf, 68 times for HRATT and 187 times for BOLT-style mixture
([measurements](https://github.com/bvilhjal/mixmogam/blob/master/benchmarks/results/20261029-report-evidence/scale-study/measurements.csv)).

Development version 2.3.0.dev19 (2026-12-29). Changes are in the [changelog](https://github.com/bvilhjal/mixmogam/blob/master/CHANGELOG.md), the methods in the
[design notes](https://github.com/bvilhjal/mixmogam/blob/master/docs/design.md), and the evidence in the
[research report](https://github.com/bvilhjal/mixmogam/blob/master/report/README.md).

**Table 1. Association methods**

| `gwas(..., method=)` | Implementation |
|---|---|
| `"exact"` | EMMAX with an exact REML refit per LOCO group. Cholesky is the default solver. |
| `"bolt-inf"` | BOLT-style inf (mixmogam): an infinitesimal model after BOLT-LMM-inf, solved by conjugate gradients (CG), with a constant score calibration by default |
| `"bolt"` | BOLT-style mixture (mixmogam): a two-Gaussian mixture prior after BOLT-LMM, with variational fitting and cross-validation |
| `"hratt"` | HRATT: cross-fitted elastic-net LOCO scores and structure-dependent calibration; quantitative or case-control, optionally sampling-weighted |
| `"auto"` (default) | `exact` through 5,000 samples and `hratt` above. For several traits at once, with `denominator="spectral"` or without Numba, `bolt-inf` above |

Throughout these docs, *BOLT-style inf* and *BOLT-style mixture* mean mixmogam's
`bolt-inf` and `bolt`, never the BOLT-LMM program.

For several quantitative traits measured in the same people, pass a complete
samples-by-traits matrix to `gwas(Y, gt, X, method="bolt-inf")`. Two or more
columns return a list of results in column order. One column returns a single
result. Genotype preparation, the spectral basis and REML trace
probes are shared. Each trait keeps its own convergence check, LOCO solves and
calibration. `trait_batch_size` controls how many phenotype vectors enter a
Lanczos pass together (default 8).

## Options by situation

**Table 2. Options for `gwas` and what they did in the benchmarks**

| Data | Options | Result |
|---|---|---|
| Up to 5,000 people | the default, `method="exact"` | 18 s for 2,500 people and 5 minutes for 5,000, with 20,000 variants |
| More people | the default, `method="hratt"` | About half a minute for 100,000 people and 20,000 variants, a fifth of the time of `bolt-inf`. `bolt-inf` can be faster in strong LD, or when relatives or principal components are left out ([Table 5](#performance)). 0.98–1.01 times the signal of `bolt-inf` for a polygenic trait and 1.18–1.22 times for a sparse one |
| Effects to be used in scores or meta-analyses | `method="hratt"` | Slope 0.99–1.00 on the effects of the variant's own chromosome, against 0.84–0.87 with in-sample scores (`loco_folds=1`) |
| [Close relatives](docs/quickstart.md#relatives) | `method="hratt", relatedness=pairs` | Mean null χ² 1.00–1.01 in samples with sibling pairs, 1.05–1.07 when they are not given. `relatedness_correction="gls"` had 2–4% more signal |
| [Trait variance that differs between ancestries](docs/quickstart.md#experimental-marker-specific-calibration) | `denominator="marker", variance_groups=ancestry, transform="rank-normal"` with `hratt` or `bolt-inf`, and the ancestry groups also in `X` | At a nominal 1% HRATT rejected 1.0% of the rare null variants seen only in the more variable of two groups and 1.0% of those seen only in the other, against 3.2% and 0.08% by default |
| [Extreme trait values](docs/quickstart.md#extreme-trait-values) | `transform="rank-normal"`, any method | No false hits below 5 × 10⁻⁸ in 536,498 tests of rare variants, against 108 with HRATT and 126 with `bolt-inf` on the raw trait |
| [Cases and controls](docs/quickstart.md#case-control-outcomes-and-sampling-weights) | `method="hratt", trait="binary"` | Mean null χ² 0.99–1.00 and 0.98–1.03 times the signal of REGENIE's Firth test, with 10% and 2% cases |
| [Sampling weights](docs/quickstart.md#case-control-outcomes-and-sampling-weights) | `method="hratt", sample_weights=w` | Under selection on the outcome, 0.96 times the nominal rate at 10⁻³ for variants at 1–5% frequency, against 17 times with the sandwich variance. Effects were 5% too small |

Ancestry principal components were among the covariates wherever ancestry varied. The results are from the
[benchmark suite](benchmarks/results/20261228-benchmark-suite/README.md), those of HRATT from its
[repeat](benchmarks/results/20261229-hratt-defaults/README.md) with the present defaults, and the row on extreme values is from
[a second study](benchmarks/results/20261228-rank-normal/README.md).
The marker-specific variance is experimental. It and the rank transform are for quantitative traits without sampling weights.
`gwas` warns when one extreme value could decide the test of a rare variant.

## Compared with other programs

The [benchmark suite](benchmarks/results/20261228-benchmark-suite/README.md) ran LDAK-KVIK,
BOLT-LMM, REGENIE, fastGWA and SAIGE on the same files as mixmogam: 6,144 people built from
1000 Genomes haplotypes, 25 panels of each kind, four principal components as covariates. HRATT ran a second time
after its defaults had changed, and the table has that run ([archive](benchmarks/results/20261229-hratt-defaults/README.md)).

**Table 3. Null χ² and signal at causal variants, polygenic / sparse trait**

| | Mean null χ² | | | Signal relative to LDAK-KVIK | | |
|---|---|---|---|---|---|---|
| | Unrelated | Siblings | Admixed | Unrelated | Siblings | Admixed |
| LDAK-KVIK 7.01 | 1.01 / 1.01 | 1.03 / 1.02 | 0.96 / 0.97 | 1 / 1 | 1 / 1 | 1 / 1 |
| BOLT-LMM 2.5 | 1.02 / 0.98 | 1.04 / 1.00 | 1.01 / 0.97 | 0.99 / 0.99 | 0.99 / 1.00 | 0.96 / 0.96 |
| REGENIE 4.1 | 1.01 / 1.01 | 1.00 / 1.01 | 1.01 / 0.99 | 0.95 / 0.79 | 0.94 / 0.79 | 0.92 / 0.76 |
| fastGWA | – | 1.00 / 1.00 | – | – | 0.89 / 0.74 | – |
| Linear regression | 1.01 / 1.01 | 1.07 / 1.08 | 0.96 / 0.95 | 0.88 / 0.73 | 0.85 / 0.71 | 0.86 / 0.72 |
| **HRATT** | 1.02 / 1.01 | 1.00 / 1.01 | 1.00 / 1.00 | 0.98 / 0.97 | 0.96 / 0.96 | 0.96 / 0.94 |
| **BOLT-style mixture** | 1.03 / 1.04 | 1.05 / 1.05 | 1.01 / 1.03 | 0.99 / 0.99 | 0.98 / 0.99 | 0.95 / 0.96 |
| **BOLT-style inf** | 1.03 / 1.02 | 1.04 / 1.06 | 1.01 / 1.01 | 0.99 / 0.81 | 0.98 / 0.81 | 0.95 / 0.77 |

A calibrated test has a null χ² of 1. Half-widths of the 95% intervals are 0.01–0.03 for the null χ² and
0.01–0.02 for the signal. HRATT had 2–6% less signal than LDAK-KVIK. Cross-fitting its scores accounts for
1–3 points of that, where theory predicts 1, and removes a 13–16% shrinkage of its effects. LDAK-KVIK and
BOLT-LMM rescale all effects by one factor instead, and theirs were within 1.5% of the truth.

`bolt-inf` reproduced BOLT-LMM's infinitesimal test (mean χ² within 1%), and `bolt` had the same signal as
BOLT-LMM within 1%. When a trait's variance differed fourfold between ancestries, LDAK-KVIK, BOLT-LMM, REGENIE, linear regression and the defaults
of mixmogam all had too many hits at the rare variants of one group and too few at those of the other. Table 2 gives the numbers for HRATT.

## Install

This guide uses the **2.3 development checkout**, with Python 3.10 or later.
The older 2.0.1 package lacks the saved HRATT fits and `step2` command used here.

```sh
git clone https://github.com/bvilhjal/mixmogam.git
cd mixmogam
python -m pip install -e ".[fast,plot]"
python -m mixmogam --version
python -m mixmogam step2 --help
```

Every extra is optional: `fast` adds Numba and threadpoolctl,
`formats` PGEN/BCF readers, `bgen` the upstream reader for BGEN hard calls and dosage fallback, `plot` matplotlib,
`hdf5` h5py for legacy storage, `dataframe` pandas for `to_dataframe()`,
`test` pytest and `lint` ruff.

The `bgen` extra pulls in `cbgen`, which has no wheels for Python 3.13 or later
and compiles from source there: it needs a C compiler, CMake and network access,
and with GCC 14 or later also
`CFLAGS="-std=gnu17 -Wno-error=implicit-function-declaration"`.

```sh
python -m pip install -e ".[test,lint]"   # developers
```

The optional Rust backend (`rust=True`, `mixmogam gwas --rust`) runs the
variational sweeps of `hratt` and `bolt` and parses RegMap files. It needs a
Rust toolchain and either an x86-64 CPU with AVX2 and FMA or an ARM64 CPU
with NEON (e.g. Apple Silicon, AWS Graviton):

```sh
python -m pip install ./native
```

See [native/README.md](native/README.md) for what it accelerates and by how much.

## Quickstart

Replace `data/cohort`, `phenotypes.csv` and `trait` with your PLINK prefix,
phenotype file and column. For a complete analysis with simulated data,
run `python docs/tutorial/tutorial.py`. See the [tutorial](docs/tutorial.md)
and [examples](examples/).

```python
from mixmogam import Genotypes, gwas
from mixmogam.io.phenofile import read_phenotypes

gt = Genotypes.load_plink("data/cohort", mmap=True)
pheno = read_phenotypes("phenotypes.csv")
samples, y = pheno.complete("trait")
gt, _ = gt.align_samples(samples)
gt = gt.filter_variants(min_mac=5, max_missing=0.1)
result = gwas(y, gt)
result.write_csv("gwas.csv")
```

This shell example also adjusts for ten ancestry principal components (PCs).
Both commands align rows by sample ID.

```sh
mixmogam pca  --geno data/cohort --k 10 --out pcs.txt
mixmogam gwas --geno data/cohort --pheno phenotypes.csv --pheno-name trait \
              --mmap --covar pcs.txt --out gwas.tsv.gz
```

`gwas` and HRATT's step 1 read integral hard calls 0/1/2 with -1 for missing; a
separate step 2 can test imputed dosages (unweighted quantitative traits). PLINK 1 counts BIM A1, recorded as `result.effect_allele`,
and the output `af` is that allele's frequency (it can exceed 0.5). VCF/BCF
and PGEN hard calls load through `Genotypes.load(path)`; BGEN needs an
explicit hard-call threshold. For repeated analyses, PLINK BED with
`mmap=True` (CLI `--mmap`) reads the two-bit calls straight from the file.
`genome_build="GRCh38"` (CLI `--genome-build`) labels the assembly in the
output without converting coordinates. LOCO needs at least two chromosomes,
and phenotype and covariate rows must follow the genotype sample order. The
[quickstart](https://github.com/bvilhjal/mixmogam/blob/master/docs/quickstart.md) covers the rest of the API, including
threads, two-bit storage and memory budgets for large HRATT fits, and
[file formats](https://github.com/bvilhjal/mixmogam/blob/master/docs/formats.md) the input contracts.

## HRATT

HRATT (Heritability-weighted Residual Association Two-step Test) follows the
two-step design of LDAK-KVIK (Hof & Speed 2025, *Nat Genet*) but is not
LDAK-KVIK. Step 1 fits an elastic-net LOCO predictor whose prior scales with
frequency as [f(1 - f)]^(1 + alpha) (Speed et al. 2017; no LD weights, as in LDAK-KVIK); step 2 runs retrospective score tests with a structure-dependent
calibration. The LOCO scores are cross-fitted as in REGENIE, so each fold's
predictor is trained on the other samples, while full-cohort covariate
projection (and the initial binary covariate null), variance components and
model selection still use the whole trait.

Heritability is fitted by projected single-component HE (Haseman-Elston regression). REML (restricted maximum
likelihood) takes over in two cases. One is strong structure left after the covariates, where the leading ancestry axes decide the HE
estimate. In admixed panels without principal components HE gave a mean null χ² of 5.8 for a trait that followed ancestry and
1.2 for one that did not, and REML 1.0 for both ([archive](benchmarks/results/20261229-hratt-defaults/README.md)). The other is a sample too small
for HE, below a few hundred unrelated people. `heritability_method="reml"` (`--heritability-method reml`) always uses REML. It takes
twice as long at 100,000 people and had 0.3–0.9% more signal for quantitative traits. `result.extra["heritability_method"]` names the estimator used, and `result.extra["he_variance"]`
has the diagnostics of HE.

```python
gwas(y01, gt, X, method="hratt", trait="binary")      # case-control
gwas(y, gt, X, method="hratt", sample_weights=w)      # e.g. 1 / P(participation)
```

For binary traits, step 2 fits a logistic null for each LOCO group. By
default the cross-fitted score enters with a coefficient in [0, 1]. A
nonpositive slope drops the score, as does a divergent fit whose slope
score at zero is not positive. A slope above one or another divergent fit
triggers a retry with a fixed offset. In-sample scores always enter as
fixed offsets. Check `result.extra["null_converged"]` before interpreting
the score tests. Missing calls trigger a refit on the called samples.
For sparse markers, check `n_exact` and `n_sparse_approx` in `result.extra`.
The [binary test](docs/quickstart.md#sparse-binary-tests) can overreject when
it relies on an approximation. With covariates, the saddlepoint tail uses
sample-specific allele frequencies and assumes conditional Hardy-Weinberg equilibrium, so include
ancestry covariates when weights or case fractions vary with ancestry. Binary
effects are one-step approximations, not fitted logistic effects.

The weighted and binary paths are experimental. In
[simulations with selection](benchmarks/results/20261229-hratt-defaults/README.md#weighted-and-case-control-tests) on covariates,
outcome or case status they passed six of seven criteria set beforehand, and five in a first run with five folds. Weighted fits took 1.7–1.8 times
as long as unweighted ones, against a limit of 1.3. Weighted effects were 4.6% low (Monte Carlo SE 2.2%) under selection on the outcome. The [quickstart](docs/quickstart.md#case-control-outcomes-and-sampling-weights)
gives the effects in the other settings.

### Relatives

Pass close relatives with `relatedness=`: index pairs with twice their kinship, a
[converted pedigree](docs/quickstart.md#relatives), a KING `.kin0` table or a sparse GCTA GRM
(CLI `--relatedness`). `"auto"` looks for them with KING-robust in up to 50,000 people. It is meant for samples
without population structure. With structure it can miss even full siblings, and no archived
benchmark tests it.

Families of up to 500 people stay in one fold, because a score that has seen a relative's phenotype shrinks the effects.
The default correction divides each statistic by the null inflation that the pairs imply, one factor per LOCO
group. For unweighted quantitative traits `relatedness_correction="gls"` also uses the relatives'
residuals to sharpen the test. Table 2 has the results for both. Relatives set off HRATT's
structure warning, and principal components do not correct them. The
[quickstart](docs/quickstart.md#relatives) covers the options, their limits and the evidence behind the defaults.

### Stage-1 model SNPs (large panels)

HRATT can fit step 1 on a subset of variants and still test every variant in step 2, as
BOLT-LMM's `--modelSnps`, LDAK-KVIK's thinned predictors and REGENIE's step 1 do. Every
model SNP keeps the LOCO rule: no chromosome's scores contain its own variants.

```python
gwas(y, gt, X, method="hratt", model_snps="hm3")       # human data: HapMap3 variants
gwas(y, gt, X, method="hratt", model_snps="auto")      # other species / no HM3 coverage
gwas(y, gt, X, method="hratt", model_snps="hm3",
     model_snps_include=["rs1234", "6:25000000-34000000"])  # plus known loci
```

```
mixmogam gwas --geno imputed_hardcalls --pheno y.txt --pcs 10 --out r.csv --model-snps hm3
mixmogam hm3 match --geno imputed_hardcalls             # the match report only
mixmogam hm3 info [--map hm3-ldpred2]                   # map size and provenance
```

Stage 1 needs hard calls (for example BGEN with `--hard-call-threshold`). Step 2, run
apart from it (next section), can also test imputed dosages.

**Human data: `"hm3"` (recommended; see "What a subset costs" below).**
- By default it uses the 1,444,196 HapMap3+ variants of ldpred3's UK Biobank European LD
  reference (Privé's `map_hm3_plus.rds`, figshare
  [10.6084/m9.figshare.21305061](https://doi.org/10.6084/m9.figshare.21305061), CC BY 4.0).
  This is a superset of LDpred2's 1,054,330 HapMap3 variants, plus 389,866 mostly
  low-frequency ones.
- LDpred2's set (figshare
  [10.6084/m9.figshare.19213299](https://doi.org/10.6084/m9.figshare.19213299), CC BY 4.0) is
  also bundled. Select it with `model_snps_options={"map": "hm3-ldpred2"}` or
  `--hm3-map hm3-ldpred2`.
- Both maps are bundled (8.4 MB and 5.9 MB) and need no network
  ([provenance](mixmogam/data/README.md)). `"map"` also accepts a file written by
  `mixmogam hm3 build`.
- Variants are matched by rsID and/or chromosome:position, in GRCh37 or GRCh38. The build is
  detected from the overlap unless `build=` (`--hm3-build`) or `genome_build=` says otherwise.
- Chromosome names `chr1`, `1`, `X` and `23` are all accepted.
- Allele swaps and strand flips are counted, not corrected, because stage 1 does not depend on
  orientation. Indels or other alleles found at an HM3 site, duplicates, and variants with
  MAF ≤ 1% are dropped. The counts for each reason are in
  `result.extra["model_snps"]["options"]["hm3"]`.
- If fewer than half of the HM3 variants on the panel's chromosomes match, or fewer than
  300,000 match (for example an unimputed array, the wrong build, or another species), HRATT
  warns and falls back to `"auto"`.

**Other data: `"auto"`.**
- Keeps variants with MAF > 1%, then greedy pairwise pruning to r² < 0.5 within 100 kb.
- r² is estimated on 10,000 samples drawn at random with seed 0, so a file sorted by cohort or
  ancestry does not bias it.

**`None` (the default)** fits stage 1 on every variant, with results byte-identical to
earlier versions.

**What a subset costs.** Stage 1 sees only the polygenic signal its SNPs tag, so its LOCO
scores can remove less of the signal that relatives share and of population stratification,
and null statistics can inflate. In family simulations with 2,000 people,
HapMap3+ reduced the excess mean null statistic compared with HapMap3.
Those subset comparisons are described in the `hratt` docstring; the repository
does not archive the runs. Whatever the subset, step 2 tests every variant.

**Subset storage.** Mapped packed panels keep their subsets mapped. For other
panels, `--model-snps-stream on` writes a temporary two-bit subset to disk.
`auto` does so above 8 GiB by default. See [disk space and cache reuse](docs/quickstart.md#model-snp-storage)
for `--model-snps-cache` and `--model-snps-stream-threshold`.

**Warnings and notes.** HRATT compares the subset's HE heritability with the same estimate
on every variant. That is an extra randomized-HE pass over the whole panel, and it can cost
more than the stage-1 fit: 2.3 s of a 5.8 s fit on 5,000 x 400,000 with every tenth variant as
a model SNP (14 November efficiency review, not archived in this repo). `model_snps_h2_check=False` (`--no-model-snps-h2-check`) skips it, and with it
the predicted-inflation warning below. A ratio below 0.85 is only a note in
`result.extra["model_snps"]["notes"]`, not a warning: HapMap3-like sets sit near 0.7 and are
calibrated in unrelated samples. HRATT warns, and records the details in
`result.extra["model_snps"]["warnings"]`, when:
- the predicted rise in the null mean chi-square, the structure-test excess × the h² the
  subset misses, is above 0.02 (needs the h² check, and `relatedness=` off). The warning
  points to `relatedness=` for relatives, as well as to PCs and a larger subset.
- HapMap3 matching kept under half of the map's variants on a chromosome that has variants.
- `"auto"` keeps more than 80% of the variants.

For elastic-net HRATT or BOLT-style mixture fits with limited RAM, set
`gram_cache_bytes` and pass an existing scratch directory as `gram_cache_dir`
(CLI `--gram-cache-mb` in MiB and `--gram-cache-dir`). Blocks beyond the RAM
budget go to temporary files, then each sweep reads their exact packed Gram
matrices. The files live for the fit. `result.extra["gram_cache"]` reports
RAM bytes, mapped bytes and Gram rebuilds for each fitting stage. The byte
budget covers retained arrays. Solver scratch and the OS page cache also use memory.

### Biobank scale: step 1 once, step 2 per file

`hratt` fits step 1 and tests the same panel in one call. For large cohorts, fit step 1 once
(typically on the HapMap3 hard calls), save it, and stream step 2 over the other files, as
REGENIE and LDAK-KVIK do:

```
mixmogam gwas --geno hm3 --mmap --pheno y.txt --pheno-name height --pcs 10 --save-step1 height.npz
mixmogam gwas --geno hm3 --mmap --pheno y.txt --pheno-name bmi --pcs 10 --save-step1 bmi.npz
mixmogam step2 --step1 height.npz bmi.npz --geno chr{1..22} --mmap --n-threads 8 \
    --out height.tsv.gz bmi.tsv.gz
mixmogam step2 --step1 height.npz --geno chr{1..22}.bgen --dosage --out height.tsv.gz
```

```python
from mixmogam.steps import HrattStep1, hratt_step1, hratt_step2

hratt_step1(y, hm3, X, n_threads=4).save("height.npz")  # fit the step-1 panel
files = (Genotypes.load_plink(f"chr{c}", mmap=True) for c in range(1, 23))
hratt_step2(HrattStep1.load("height.npz"), files, n_threads=8, out="height.tsv.gz")
```

- Step 2 selects step 1's samples in every block (any order; other samples are ignored)
  and writes results as it goes. Give each trait a distinct output file and
  keep the same variant columns across input blocks. If a later block fails,
  discard the incomplete output. The CLI streams BED, PGEN, VCF/BCF and BGEN input;
  Python exposes these readers as `mixmogam.io.iter_genotypes`. `--chunk-mb`
  budgets input and testing buffers (default 256 MiB), with one variant as the minimum.
  It also controls writes from `gwas --save-step1 --out` on the fitting panel.
  Metadata, native indexes, decoded scratch and the n x groups LOCO residuals need
  additional memory. Legacy EIGENSTRAT, TPED and HDF5 inputs still load whole files.
- Pass PGEN paths or prefixes directly to `hratt_step2` for compressed rare-variant
  scoring. The CLI selects this path automatically. With the `fast` extra,
  unweighted quantitative fits can share it when they use the default float32
  genotype precision, the same sample and covariate layout and LOCO groups,
  and no relatedness correction or marker variance. Other fits and dense records use the ordinary
  hard-call scorer. Binary scans keep one active group's score workspace per trait.
- The BGEN dosage reader decodes 8- and 16-bit probabilities directly, including
  missing calls. Other widths use `bgen-reader` from that record onward. Zlib
  uses the standard library. Zstandard uses Python 3.14's `compression.zstd`,
  the `zstandard` package, or the upstream reader. [BGEN layout 2 specification](https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html)
- Hard calls get the statistics `hratt` gives the same variants. Dosages
  (`mixmogam.io.bgen.iter_bgen_dosages`, or `Dosages` blocks) are tested for unweighted
  quantitative traits with the lambda, kappa_g or marker variance; binary, weighted and GLS tests
  need hard calls.
- Several step 1s are tested in one read of the files. Traits fitted on the same samples and
  covariates also share the standardization, the costly part of step 2.
- Lambda (under strong structure) is calibrated in step 1 on its own panel.
  `denominator="spectral"` is available only in the one-call `hratt`.
- Samples without a phenotype no longer copy a memory-mapped panel into memory:
  `filter_samples` repacks the kept samples into a temporary file (in `TMPDIR`) and maps it.
  Variant filtering keeps mapped storage too. Unchanged samples and contiguous variants
  share read-only mappings; other selections require disk space for the selected panel.

These storage paths do not establish practical runtime at 500K samples by 10M variants:
the packed calls alone occupy 1.25 TB and step 1 still makes repeated passes over its
model panel. The [quickstart](docs/quickstart.md#biobank-scale-hratt-in-two-steps)
covers panel selection and memory budgets. Starting from a saved HRATT fit,
direct PGEN scoring wrote results for 1,024 variants in 500,000 samples at a
median process peak of 477 MiB. [Scan protocol and reader comparison](https://github.com/bvilhjal/mixmogam/blob/master/benchmarks/results/20261119-dev5-rerun/README.md#500000-sample-pgen-scan)

## Performance

Whole scans of 20,000 variants and one trait on an Apple M2 Pro with 16 GiB of memory, one thread per
program, medians over fresh processes ([archive](benchmarks/results/20261229-hratt-defaults/README.md#time-and-memory)):

**Table 4. Wall time, and peak memory at 100,000 people**

| People | HRATT | HRATT, REML | BOLT-style inf | Exact | LDAK-KVIK 7.01 |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 2.6 s | 2.5 s | 2.1 s | 2.6 s | 1.9 s |
| 2,500 | 2.7 s | 3.1 s | 2.9 s | 18.5 s | 2.1 s |
| 5,000 | 3.4 s | 4.2 s | 4.5 s | 291 s | 3.3 s |
| 10,000 | 4.8 s | 6.6 s | 8.5 s | – | 6.0 s |
| 20,000 | 7.3 s | 11.7 s | 20 s | – | 12.1 s |
| 50,000 | 16.6 s | 30 s | 61 s | – | 29 s |
| 100,000 | 31 s | 63 s | 172 s | – | 55 s |
| Memory | 2.5 GiB | 3.1 GiB | 3.6 GiB | – | 1.2 GiB |

Other programs shared the computer, and equal runs differed by 3–10% at 100,000 people. On the idle computer HRATT took 26–29 s there,
LDAK-KVIK 48 s and BOLT-style inf 132 s. The exact scan and the memory are from there. Without a limit on threads LDAK-KVIK took 38 s.
LDAK's Linux build uses Intel's maths library, so its relative speed can differ on Linux.

`method="auto"` runs the exact scan up to 5,000 samples. When that takes too long, choose `hratt` or `bolt-inf`. With fewer
people their order depends on the data ([archive](benchmarks/results/20261229-hratt-defaults/README.md#time-and-memory)):

**Table 5. Processor time of HRATT and `bolt-inf` in seconds**, medians of two or three paired rounds

| People × variants | Panel | HRATT | `bolt-inf` | Ratio |
|---|---|---:|---:|---:|
| 8,000 × 40,000 | Unrelated | 5 | 8 | 0.6 |
| 8,000 × 40,000 | Half in sibling pairs, given in `relatedness` | 8 | 9 | 0.8 |
| 8,000 × 40,000 | The same, not given (REML) | 34 | 8 | 4.2 |
| 8,000 × 40,000 | Three populations, two principal components | 6 | 9 | 0.6 |
| 8,000 × 40,000 | The same without components (REML) | 159 | 8 | 20 |
| 4,000 × 160,000 | Unrelated, strong LD | 41 | 13 | 3.1 |

When strong structure remains after the covariates, HRATT takes REML, refits every chromosome and warns. Here this happened
without the pairs and without the components.

Step 2 alone, from a saved HRATT fit, tested 1,024 PGEN variants in 500,000 people in 0.6 s. Most of them were
stored as sparse records, which it scores without decoding. With decoding it took 1.7 s.

## Interpretation and limitations

- The two-step methods (`bolt-inf`, `bolt`, `hratt`) are research
  implementations inspired by BOLT-LMM, REGENIE and LDAK-KVIK, not those
  programs. `denominator="spectral"` is a mixmogam extension, and its use
  with mixture and elastic-net statistics is heuristic. The
  [design notes](https://github.com/bvilhjal/mixmogam/blob/master/docs/design.md)
  list where they depart from those programs.
- Each test is an association conditional on the covariates and a fitted
  polygenic covariance, not evidence of causation.
- `exact` refers to the matrix algebra. EMMAX still plugs estimated variance
  components into the F test.
- Neither LOCO nor a kinship removes an environment that tracks ancestry;
  that needs covariates spanning the ancestry structure (K - 1 principal
  components for K populations). In one replicate of a four-population panel
  (1,000 x 10,000), three PCs made every method converge and agree (lambda_GC
  1.06-1.10 on null variants).
  With none, or two, BOLT-style mixture (mixmogam) and HRATT, with HE or REML, did not converge,
  while `exact` and BOLT-style inf (mixmogam) stayed near calibration
  ([archive](https://github.com/bvilhjal/mixmogam/blob/master/benchmarks/results/20261025T201718Z-kvik-covariates-small/README.md)).
  Check `extra["cv_converged"]` and `extra["loco_converged"]`.
- Only HRATT models binary outcomes and weights. A 0/1 phenotype passed
  without `trait="binary"` is fitted as Gaussian, and HRATT warns; use
  `trait="binary"` for case-control data, or filter `UserWarning` to
  silence the warning.
- `bolt` mixture p-values come with infinitesimal-model effects and standard
  errors (`extra["effect_method"] == "bolt-inf"`).
- `bolt` uses the mixture when its cross-validated R² beats the infinitesimal model's by
  more than 1% of that R² (`min_cv_gain`). BOLT-LMM v2.5 instead requires a 1% relative
  reduction in prediction error on its first CV fold, so `bolt` switches to the mixture more
  readily whenever the infinitesimal R² is below 0.5 (details in `docs/design.md`).
- `bolt-inf` and `bolt` report [sensitivity to omitted variance](docs/design.md#sensitivity-to-the-omitted-group).
  A large LOCO group can leave null markers miscalibrated even with little
  variation in the calibration ratios. Check null markers in simulations with
  signal elsewhere and compare with per-group REML refits ([how to](docs/quickstart.md#checking-loco-calibration)).
- A genome-wide lambda near one can hide miscalibration within SNP groups.
  The benchmarks are simulations on one host plus one real panel; the
  corrected permutation scheme and real-cohort calibration still need larger
  independent studies.

## Citation and references

Cite the software with [CITATION.cff](https://github.com/bvilhjal/mixmogam/blob/master/CITATION.cff) and the papers for the
methods you use. Each paper's PMID and lookup URL is in
[report/references.json](https://github.com/bvilhjal/mixmogam/blob/master/report/references.json).

**Table 6. Method references**

| If you use | Cite |
|---|---|
| the software itself | [CITATION.cff](https://github.com/bvilhjal/mixmogam/blob/master/CITATION.cff), version 2.3.0.dev19 |
| `method="exact"` (EMMAX with an exact REML refit per LOCO group) | Kang HM et al. (2008). Efficient control of population structure in model organism association mapping. *Genetics* **178**(3). [doi:10.1534/genetics.107.080101](https://doi.org/10.1534/genetics.107.080101); Kang HM et al. (2010). Variance component model to account for sample structure in genome-wide association studies. *Nat Genet* **42**(4). [doi:10.1038/ng.548](https://doi.org/10.1038/ng.548) |
| `method="bolt-inf"` or `method="bolt"` | Loh PR et al. (2015). Efficient Bayesian mixed-model analysis increases association power in large cohorts. *Nat Genet* **47**(3). [doi:10.1038/ng.3190](https://doi.org/10.1038/ng.3190) |
| `method="hratt"`: its two-step design | Hof JP, Speed D (2025). LDAK-KVIK performs fast and powerful mixed-model association analysis of quantitative and binary phenotypes. *Nat Genet* **57**(9). [doi:10.1038/s41588-025-02286-z](https://doi.org/10.1038/s41588-025-02286-z). HRATT is inspired by, and is not, LDAK-KVIK |
| HRATT's frequency weights w_j = [f_j(1 − f_j)]^(1+alpha), without LDAK's LD weights (Speed et al.'s GCTA model with free alpha; not LDAK-Thin, which also thins SNPs and fixes alpha = −0.25) | Speed D et al. (2017). Reevaluation of SNP heritability in complex human traits. *Nat Genet* **49**(7). [doi:10.1038/ng.3865](https://doi.org/10.1038/ng.3865) |
| HRATT's randomized HE (alpha selection, `heritability_method="he"`) | Haseman JK, Elston RC (1972). *Behav Genet* **2**(1). [doi:10.1007/BF01066731](https://doi.org/10.1007/BF01066731); Wu Y, Sankararaman S (2018). A scalable estimator of SNP heritability for biobank-scale data. *Bioinformatics* **34**(13). [doi:10.1093/bioinformatics/bty253](https://doi.org/10.1093/bioinformatics/bty253); Hutchinson MF (1990). *Commun Stat Simul Comput* **19**(2). [doi:10.1080/03610919008812866](https://doi.org/10.1080/03610919008812866); Pazokitoroudi A et al. (2020). RHE-mc. *Nat Commun* **11**. [doi:10.1038/s41467-020-17576-9](https://doi.org/10.1038/s41467-020-17576-9) |
| HRATT's cross-fitted LOCO scores, and dropping a chromosome's share of the whole-genome fit (REGENIE's approximate LOCO) | Mbatchou J et al. (2021). Computationally efficient whole-genome regression for quantitative and binary traits. *Nat Genet* **53**(7). [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7) |
| `trait="binary"` saddlepoint tails | Zhou W et al. (2018). *Nat Genet* **50**(9). [doi:10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y); Dey R et al. (2017). *Am J Hum Genet* **101**(1). [doi:10.1016/j.ajhg.2017.05.014](https://doi.org/10.1016/j.ajhg.2017.05.014); Bi W et al. (2020). *Am J Hum Genet* **107**(2). [doi:10.1016/j.ajhg.2020.06.003](https://doi.org/10.1016/j.ajhg.2020.06.003); Ma Y et al. (2025). SPAmix. *Genome Biol* **26**(1). [doi:10.1186/s13059-025-03827-9](https://doi.org/10.1186/s13059-025-03827-9) |
| `sample_weights=` (participation or inverse-probability weights) | Schoeler T et al. (2023). Participation bias in the UK Biobank distorts genetic associations and downstream analyses. *Nat Hum Behav* **7**(7). [doi:10.1038/s41562-023-01579-9](https://doi.org/10.1038/s41562-023-01579-9) |
| `transform="rank-normal"` | McCaw ZR et al. (2020). Operating characteristics of the rank-based inverse normal transformation for quantitative trait analysis in genome-wide association studies. *Biometrics* **76**(4). [doi:10.1111/biom.13214](https://doi.org/10.1111/biom.13214); Sofer T et al. (2019). A fully adjusted two-stage procedure for rank-normalization in genetic association studies. *Genet Epidemiol* **43**(3). [doi:10.1002/gepi.22188](https://doi.org/10.1002/gepi.22188) |
| `denominator="marker"`, for the problem it addresses (variance stratification) | Sofer T et al. (2021). Variant-specific inflation factors for assessing population stratification at the phenotypic variance level. *Nat Commun* **12**(1). [doi:10.1038/s41467-021-23655-2](https://doi.org/10.1038/s41467-021-23655-2) |
| stepwise MLMM (`mixmogam.stepwise`) | Segura V et al. (2012). An efficient multi-locus mixed-model approach for genome-wide association studies in structured populations. *Nat Genet* **44**(7). [doi:10.1038/ng.2314](https://doi.org/10.1038/ng.2314) |
| ancestry components (`mixmogam.pca`) | Price AL et al. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nat Genet* **38**(8). [doi:10.1038/ng1847](https://doi.org/10.1038/ng1847) |
| residual-coordinate permutations | Abney M (2015). Permutation testing in the presence of polygenic variation. *Genet Epidemiol* **39**(4). [doi:10.1002/gepi.21893](https://doi.org/10.1002/gepi.21893) |
| the spectral and streaming LMM solvers | Lippert C et al. (2011). *Nat Methods* **8**(10). [doi:10.1038/nmeth.1681](https://doi.org/10.1038/nmeth.1681); Listgarten J et al. (2012). *Nat Methods* **9**(6). [doi:10.1038/nmeth.2037](https://doi.org/10.1038/nmeth.2037); Svishcheva GR et al. (2012). *Nat Genet* **44**(10). [doi:10.1038/ng.2410](https://doi.org/10.1038/ng.2410) |
| the variational alternative the report compares with (Quickdraws) | Loya H et al. (2025). *Nat Genet* **57**(2). [doi:10.1038/s41588-024-02044-7](https://doi.org/10.1038/s41588-024-02044-7) |
| lambda_GC, confounding and mixed-model pitfalls | Yang J et al. (2014). Advantages and pitfalls in the application of mixed-model association methods. *Nat Genet* **46**(2). [doi:10.1038/ng.2876](https://doi.org/10.1038/ng.2876); Sul JH et al. (2018). Population structure in genetic studies: confounding factors and mixed models. *PLoS Genet* **14**(12). [doi:10.1371/journal.pgen.1007309](https://doi.org/10.1371/journal.pgen.1007309) |
| the bundled *A. thaliana* panel in [`at_data/`](https://github.com/bvilhjal/mixmogam/blob/master/at_data/README.md) | Atwell S et al. (2010). Genome-wide association study of 107 phenotypes in *Arabidopsis thaliana* inbred lines. *Nature* **465**(7298). [doi:10.1038/nature08800](https://doi.org/10.1038/nature08800); Horton MW et al. (2012). *Nat Genet* **44**(2). [doi:10.1038/ng.1042](https://doi.org/10.1038/ng.1042); Baxter I et al. (2008). *PLoS Genet* **4**(2). [doi:10.1371/journal.pgen.1000004](https://doi.org/10.1371/journal.pgen.1000004) |
| the simulated benchmark panels | Wharrie S et al. (2023). HAPNEST. *Bioinformatics* **39**(9). [doi:10.1093/bioinformatics/btad535](https://doi.org/10.1093/bioinformatics/btad535); Baumdicker F et al. (2022). msprime 1.0. *Genetics* **220**(3). [doi:10.1093/genetics/iyab229](https://doi.org/10.1093/genetics/iyab229); Kelleher J et al. (2016). *PLoS Comput Biol* **12**(5). [doi:10.1371/journal.pcbi.1004842](https://doi.org/10.1371/journal.pcbi.1004842) |
| `relatedness=` (KING pairs, `"kappa"` and `"gls"` corrections, GCTA sparse GRM input) | Manichaikul A et al. (2010). Robust relationship inference in genome-wide association studies. *Bioinformatics* **26**(22). [doi:10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559); Jakobsdottir J, McPeek MS (2013). MASTOR. *Am J Hum Genet* **92**(5). [doi:10.1016/j.ajhg.2013.03.014](https://doi.org/10.1016/j.ajhg.2013.03.014); Jiang L et al. (2019). fastGWA. *Nat Genet* **51**(12). [doi:10.1038/s41588-019-0530-8](https://doi.org/10.1038/s41588-019-0530-8); Yang J et al. (2011). GCTA. *Am J Hum Genet* **88**(1). [doi:10.1016/j.ajhg.2010.11.011](https://doi.org/10.1016/j.ajhg.2010.11.011) |
| `stage1="ldpred3-inf"`, `"ldpred3-lassosum2"` | Privé F et al. (2020). LDpred2: better, faster, stronger. *Bioinformatics* **36**(22-23). [doi:10.1093/bioinformatics/btaa1029](https://doi.org/10.1093/bioinformatics/btaa1029); Privé F et al. (2022). Identifying and correcting for misspecifications in GWAS summary statistics and polygenic scores. *HGG Adv* **3**(4). [doi:10.1016/j.xhgg.2022.100136](https://doi.org/10.1016/j.xhgg.2022.100136) |
| the BOLT-style calibration-marker screen (GRAMMAR chi2 < 5) | Aulchenko YS, de Koning DJ, Haley C (2007). Genomewide rapid association using mixed model and regression. *Genetics* **177**(1). [doi:10.1534/genetics.107.075614](https://doi.org/10.1534/genetics.107.075614) |
| stochastic Lanczos REML and randomized subspace iteration | Ubaru S, Chen J, Saad Y (2017). *SIAM J Matrix Anal Appl* **38**(4). [doi:10.1137/16M1104974](https://doi.org/10.1137/16M1104974); Halko N, Martinsson PG, Tropp JA (2011). *SIAM Rev* **53**(2). [doi:10.1137/090771806](https://doi.org/10.1137/090771806) |
| stepwise model selection by the `"ebic"` criterion | Chen J, Chen Z (2008). Extended Bayesian information criteria for model selection with large model spaces. *Biometrika* **95**(3). [doi:10.1093/biomet/asn034](https://doi.org/10.1093/biomet/asn034) |
| `polygenic_gxe=True` | Sul JH et al. (2016). Accounting for population structure in gene-by-environment interactions in genome-wide association studies using mixed models. *PLoS Genet* **12**(3). [doi:10.1371/journal.pgen.1005849](https://doi.org/10.1371/journal.pgen.1005849) |

Citing a paper does not transfer its validation to this implementation.

Also available: stepwise MLMM, GxE, genotypic tests, residual-coordinate
permutations, two-kinship fits and Manhattan/QQ plots. The
[tutorial](https://github.com/bvilhjal/mixmogam/blob/master/docs/tutorial.md) walks through one simulated analysis. Dated
reviews ([3 October](https://github.com/bvilhjal/mixmogam/blob/master/docs/review-2026-10-03.md),
[25 October](https://github.com/bvilhjal/mixmogam/blob/master/docs/review-2026-10-25.md),
[29 October](https://github.com/bvilhjal/mixmogam/blob/master/docs/review-2026-10-29.md),
[14 November](https://github.com/bvilhjal/mixmogam/blob/master/docs/review-2026-11-14.md),
[16 November](https://github.com/bvilhjal/mixmogam/blob/master/docs/review-2026-11-16.md)) record corrections, measurements and
release checks. The Python 2 package remains under the `v1.0-legacy` Git tag.
