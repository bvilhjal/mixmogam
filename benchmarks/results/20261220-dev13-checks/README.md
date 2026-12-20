# Chromosome exclusion and detection in MixMoGAM 2.3.0.dev13

These exploratory simulations support [Section 3.8 of the paper](../../../report/mixmogam_report.pdf)
and [Section S4.17 of the supplement](../../../report/mixmogam_supplement.pdf).
All phenotypes and calls are synthetic. The 22-group layout uses the relative
autosomal marker counts of the bundled HapMap3 map.

**Table 1. Detection at a common target error rate.** Each entry is a
percentage. The last column gives the paired detection difference in
percentage points with a 95% bootstrap interval. Each method used its own
cutoff, estimated on separate panels to target 0.1% rejection in null blocks.

| Design | Adaptive BOLT-style | HRATT-REML | Difference (95% interval) |
|---|---:|---:|---:|
| Independent | 83.59 | 81.15 | +2.44 (0.68 to 4.10) |
| Linked and structured | 81.05 | 82.91 | −1.86 (−3.52 to 0.98) |

[Matched panels](matched.csv) have 384 people, 960 variants and eight
targets. Each row gives the target p-values, total null count and all null
p-values below 0.02. The lower tail suffices for every cutoff used here.
For each design we held out the even seeds and calibrated on the odd seeds,
then reversed their roles. The 2,000 bootstrap replicates resample whole
panels within each half, preserving pairs and refitting the cutoffs. Seeds
0–127 identify the panels and seed 9541 fixes resampling. The two designs
also differ in background effects and ancestry. The interval for linked
markers includes zero.

**Table 2. Calibration of the infinitesimal test.** On 128 new linked
panels (seeds 256–383), we changed the number of groups without splitting
any LD block. Entries give mean rejection of null markers at a nominal
1%, with Monte Carlo SE in parentheses.

| Equal LOCO groups | Standard (%) | Sensitivity rescaling (%) |
|---:|---:|---:|
| 2 | 2.441 (0.113) | 1.014 (0.050) |
| 4 | 1.558 (0.072) | 1.064 (0.052) |
| 16 | 1.160 (0.054) | 1.050 (0.051) |

The [scale records](scale.csv) also include 64 panels of 160 sibling
pairs per layout. In the four-group design (seeds 800–863), all targets
lie on the smallest chromosome. In the 22-group design (seeds 1000–1063),
they lie on chromosomes 20–22. Replacing the default scale with the
[omitted-variance sensitivity](../../../docs/design.md) reduced target
detection at 0.05/960 by 9.57 and 0.78 percentage points, respectively.
The change includes the effect of altered null rejection. The package
reports the sensitivity and leaves the fitted test unchanged.

## Reproduction

Run from the root of this revision with the `fast` and `test` extras.
The [manifest](manifest.json) identifies the software and inputs. The
first command below using `reproduce.py` summarizes the stored records.
Passing a fresh, **nonexistent** directory regenerates both CSV files.
Use a new directory for each run. The [summary](summary.json) stores
fractions and the [warning counts](warnings.json) group calibration
warnings with numbers replaced by `#`. All 1,152 fitted scans produced
finite p-values and passed the recorded convergence checks.

```sh
D=benchmarks/results/20261220-dev13-checks
W=$(mktemp -d)
export PYTHONPATH="$PWD" NUMBA_CACHE_DIR="$W/numba"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
python "$D/reproduce.py" "$D" > "$W/summary.json"
diff -u "$D/summary.json" "$W/summary.json"
python "$D/reproduce.py" "$W/panels" > "$W/new.json" 2> "$W/warnings.json"
python -m pytest -q tests/test_binary_review.py -k conditional_rejection_set
```

The last command checks the two sparse binary examples in Section S4.17
by summing hypergeometric probabilities over rejected allocations.

For the [allocation comparison](memory.json), use a Git checkout containing
the reviewed parent. Both runners share the current model, compiled kernels
and 64 MiB mapped BED payload. The comparison isolates step 2 grouping.

```sh
git show ae8db811e57ca09f90007801903ab1f40aef471d:mixmogam/steps.py > "$W/old_steps.py"
python "$D/memory.py" "$W/old_steps.py"
```

The peak traced allocation through the first 16 markers fell from
21,507,219 to 93,230 bytes. These values exclude input construction,
fitting and untraced native buffers. They vary with the interpreter.
The full comparison checked every result field across all 524,288
markers in blocks of 1,024. It did not measure cold-disk throughput.
