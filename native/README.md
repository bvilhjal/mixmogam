# mixmogam-rust

The optional Rust backend of mixmogam: `rust=True` in the API
(`gwas(..., method="hratt" | "bolt", rust=True)`, `hratt`, `bolt`,
`hratt_step1`, `read_regmap`) and `mixmogam gwas --rust` on the command
line. Requesting it when it is not installed, or on a CPU without AVX2 and
FMA, raises ImportError; nothing falls back silently. `mixmogam/_rust.py`
loads it and checks `API_VERSION`.

| Kernel | Replaces | Measured (Windows, Ryzen 7 7730U, one thread) |
|---|---|---|
| `sweep_block` | Numba `_vb._sweep_block` / `_sweep_block_parallel`, both priors | one 128-SNP x 25-model block 469 -> 173 us (2.7x); `VBEngine.fit` 2.2x; whole HRATT 1.13-1.58x on Atwell traits |
| `read_regmap_numeric` | the per-cell Python loop of `read_regmap` | the bundled 842 MB RegMap CSV in 1.7 s instead of 65 s, identical calls |

## Build

Needs a Rust toolchain (stable, 1.85+) and maturin, which pip fetches:

```sh
RUSTFLAGS="-C target-cpu=x86-64-v3" python -m pip install ./native
```

`target-cpu=x86-64-v3` (AVX2 + FMA) is required: the lane arithmetic uses
AVX2 intrinsics and is only inlined when they are enabled. The module
reports whether the running CPU supports it (`cpu_supported()`).

On the Windows development host the toolchain lives in the ldpred3
benchmark workspace (`x86_64-pc-windows-gnu`); export its `CARGO_HOME`,
`RUSTUP_HOME`, a `CARGO_TARGET_DIR`, and put its `cargo/bin` and MinGW
`binutils` on `PATH` before the command above.

## How the sweep works

Numba evaluates the posterior mean one model column at a time with scalar
libm `exp`/`log`/`log1p`/`erfc`, most of each SNP update. Columns are
independent, so here each SNP evaluates 16 columns at once, in four AVX2
registers per value (`vmath::V`). The four registers matter: the long FMA
chains (`exp` is a degree-13 polynomial, `erfc` a 28-term Chebyshev
recurrence, Numerical Recipes' `erfccheb`) are latency bound, and one
register per value gave no speedup at all. `ln` is fdlibm's and `ln1p`
Goldberg's x ln(1 + x) / ((1 + x) - 1). Per-column logs (ln p, log1p(-p),
ln(lam / 2)) come from scalar libm once per sweep, as in Numba; the x < -20
asymptotic tail runs only when a lane needs it. Gram matrices are read as
the packed upper triangles `VBEngine` stores, and the priors follow
`_pm_enet` / `_pm_mixture` exactly, including their point masses (a zero
variance, an infinite Laplace rate).

Every lane is computed independently, so a column's result depends neither
on the columns sharing its chunk nor on the thread count: `n_threads`
spreads 16-column chunks over a rayon pool with bit-identical results.
Against Numba only exp, ln, log1p (within an ulp) and erfc (within 1.2e-13
relative) differ, so fits agree to rounding: engine fits within 1e-9 of the
largest coefficient, HRATT and BOLT p-values within 1e-6 on the log10
scale in the tests, 6e-6 on the slowest Atwell trait.

## Where it helps and where it does not

Whole HRATT on 2.3.0.dev6, one thread, default against `rust=True` in the
same process (`explore/compare_total.py`):

| Trait | n | Default | Rust | Speedup | max dlog10 p | top 20 | converged |
|---|---|---|---|---|---|---|---|
| FRI | 163 | 19.8 s | 17.6 s | 1.13x | 2.6e-9 | 20/20 | both |
| avrPphB | 90 | 163.5 s | 115.8 s | 1.41x | 6.0e-6 | 20/20 | neither |
| avrB, binary | 87 | 121.4 s | 76.8 s | 1.58x | 2.1e-7 | 20/20 | neither |

- The sweep is 70% of `VBEngine.fit` on FRI (line profile,
  `explore/line_fit.py`) and Rust makes the fit 2.2x faster; how much of a
  whole run that is depends on the fits' share, largest when they do not
  converge quickly.
- The covariate corrections and residual refreshes around each sweep are
  compiled Numba loops in this version, so they stay there.
- Saddlepoint tails (`_spa.py`) were 1% of binary HRATT on avrB and 4% with
  sampling weights; they stay in Numba.
- Large n (simulated 10,000 x 20,000, variant-major): HRATT is mostly BLAS
  products and sweeps are about 1%; `_products` ran at 90% of OpenBLAS
  SGEMM's rate for the same shapes, so a native kernel has little to gain.
- Decoding, standardization and the moment kernels stay in Numba: they are
  bandwidth bound and already vectorized.

## Experimental: products from two-bit codes

`packed_forward` / `packed_backward` (`packed.rs`) compute z P and z' T
straight from `PackedCalls` codes, either fused (an L1 tile decoded into a
register-blocked FMA kernel) or by genotype class (P rows summed over each
variant's non-majority codes only). Nothing calls them yet;
`explore/packed_bench.py` compares them with Numba decoding plus OpenBLAS
SGEMM. At n = 50,000-200,000 (10^9 genotypes) with 8 threads the fused
kernel was 1.2-2.1 times faster and the class kernel up to 1.95 times on a
rare-variant spectrum, both more accurate (float64 tile sums); single-
threaded the first forward kernels re-streamed P per variant block and were
slower. They now walk sample tiles outermost and need re-measuring.

## Reproduce

`explore/` holds the measurement scripts. On Windows put `explore` and
`explore/winshim` on `PYTHONPATH` (the Atwell driver imports the Unix-only
`resource`).

- `accuracy.py`, `speed.py`: lane math and posterior means against
  NumPy/SciPy/Numba.
- `prof_atwell.py STAGE PID`, `breakdown.py PID`: profiles on the Atwell
  panel (cached as `.npy` under `MIXMOGAM_PANEL_CACHE`, default a temp
  directory).
- `compare_total.py PID[:binary]...`, `compare_atwell.py PID...`,
  `compare_sim.py N M`, `threads_atwell.py PID THREADS...`: default against
  `rust=True` HRATT.
- `line_fit.py PID [rust]`: line profile of `VBEngine.fit` (needs
  `line_profiler`); `spa_profile.py PID [weights]`: binary/weighted HRATT.
- `memory_peaks.py N M [packed]`, `memory_profile.py`: allocation sites at
  each HRATT phase's peak (tracemalloc); `hratt_reference.py` saves results
  for before/after comparisons.
- `breakdown_sim.py N M`, `gemm_rate.py N M`, `decode_rate.py`,
  `decode_share.py`: the large-n BLAS and decoding analyses.

Tests: `tests/test_rust_backend.py` and the `--rust` cases of
`tests/test_cli.py` (skipped when the extension is absent).
