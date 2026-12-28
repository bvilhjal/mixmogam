# Paired cost of the 27 December changes

Frozen on 28 December 2026 before timing. The question is whether changing
the Python implementation reduces the time of a warm analysis on fixed
inputs without changing inferences. For exact LOCO, compare the two revisions
at their default solver, then compare the opt-in band solver against the
revised default. Neither comparison ranks different statistical methods.

**Table 1. Fixed workloads for revision_pairs.py**

| Workload | People | Markers | LOCO groups | Analysis |
|---|---:|---:|---:|---|
| binary, complete | 512 | 4,096 | 8 | HRATT binary with 1% missing or complete calls, identical labels |
| hratt-he | 1,024 | 4,096 | 8 | HRATT with Haseman–Elston variance estimation |
| packed | 2,048 | 8,192 | — | LMM.scan with covariates, no kinship, effects returned |
| spectral | 512 | 4,096 | 8 | Four traits together, BOLT-style inf, spectral width 64 |
| exact | 384, 768, 1,536 | 2,048 | 4 | Exact REML per group, default scan precision |

Reuse the 27 December efficiency study's synthetic design. Four child
streams from SeedSequence([20261227, people, markers, groups]) draw
diploid haplotype chains in independent blocks of 64, causal effects,
environment and missingness. The packed scan has eight chromosome labels.
Each chain copies its previous call with probability 0.8, otherwise draws
an allele at the block frequency. Standardized genetic and residual
components have equal weight before adding four covariates. The highest
10% of liabilities define cases. Three further traits add independent
normal errors to the first. Every workload except complete uses 1%
independent no-calls. Save the input arrays once and check file and packed
call hashes. Five timing replicates measure one panel per size. They do
not estimate variation across phenotypes or power.

Pin BLAS and Numba to one thread. Use frozen Python copies and separate
temporary compiler caches for the two sources. Each repeat runs before,
after and a duplicate after in separate processes, plus band for exact.
Reverse the order on alternate repeats and rotate the starting arm.
Record input preparation, first call (which may compile), then one warm
call on the same panel. Only the latter enters speed ratios. Process wall,
CPU and peak RSS include both calls, imports and output. A warm GWAS
includes preparation inside gwas, fitting and testing. The packed scan
excludes LMM construction. The host guard precedes each process.
Allow roughly ten minutes (0.17 core-hours) on the M2 Pro based on the
27 December pilot, excluding load waits. Record actual cost.

Require all five pairs and noise controls. Failed fits and false convergence
flags invalidate a cell. Require matching selected priors and test modes,
positive finite p-values, no changed calls at 0.05/M or 5e-8, maximum
absolute log10 p difference at most 1e-4 and maximum absolute differences
in beta, standard error and fitted heritability at most 1e-5. The packed
scan and duplicate revised run must reproduce these arrays byte for byte.
Any discrepancy invalidates a speed claim. Compare warm times by median
paired ratio (reference over candidate) with quartiles. The noise factor
is the larger of 1.05 and the largest ratio, in either direction, between
the revised default and its duplicate. Call a change faster or slower only
outside that factor and with at least four of five pairs in that direction.
Summarize memory by median and maximum. Fit the slope of log median time
against log sample count with its regression SE only across all three
eligible exact sizes.

Run from the checkout with the fast extra installed. Supply a new archive
path and the two roots that contain mixmogam/. Reproduce using the archived
driver and the archived before and after directories as source roots.

```sh
python benchmarks/revision_pairs.py --before "$BASE" --after . --out "$OUT" --max-load 5
```
