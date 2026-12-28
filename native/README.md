# mixmogam-rust

The optional Rust backend of mixmogam: `rust=True` in the API
(`gwas(..., method="hratt" | "bolt", rust=True)`, `hratt`, `bolt`,
`hratt_step1`, `read_regmap`) and `mixmogam gwas --rust` on the command
line. It needs an x86-64 CPU with AVX2 and FMA, or an ARM64 one (NEON).
Requesting it when it is not installed, or on another CPU, raises
ImportError; nothing falls back silently. `mixmogam/_rust.py` loads it and
checks `API_VERSION`. This checkout requires mixmogam-rust 0.2.0 (API 5).
Rebuild older installations with the command below.

The measurements below were made during development, and their raw outputs
are unarchived.

| Kernel | Replaces | Measured, one thread |
|---|---|---|
| `sweep_block` | Numba `_vb._sweep_block` / `_sweep_block_parallel`, both priors | one 128-SNP block on an Apple M2 Pro: elastic net with 25 models 155 -> 91 us (1.7x), 10 models 1.5x, 1 model 0.6x; mixture with 90 models 470 -> 211 us (2.2x) |
| `read_regmap_numeric` | the per-cell Python loop of `read_regmap` | the bundled 842 MB RegMap CSV in 1.7 s instead of 65 s, identical calls (Ryzen 7 7730U) |

## Build

Needs a Rust toolchain (stable, 1.85+) and maturin, which pip fetches:

```sh
python -m pip install ./native
```

ARM64 needs no flags. On x86-64 keep the default target flags: the crate
rejects global AVX or FMA flags, including `-C target-cpu=native` on hosts
that enable them. The module checks AVX2 and FMA at runtime before entering
the specialized kernels, so a baseline wheel can report an unsupported CPU
through `cpu_supported()` at import time.

## How the sweep works

Numba updates one model column at a time. Columns are independent, so here
each SNP evaluates 16 (AVX2) or 8 (NEON) columns at once, in four registers
per value (`vmath::V`), leaving out the columns that are already fitted. The
four registers matter: the long FMA chains are latency bound, and one
register per value gave no speedup at all.

No posterior mean takes a logarithm (formulas at `_pm_mixture` and
`_pm_enet` in `mixmogam/_vb.py`). The Gaussian mixture needs one
exponential. The elastic net needs up to two, and Mills' ratio
R(y) = (1 - Phi(y)) / phi(y) at two points; a chunk of ridge columns needs
neither. Below y = 20 the lanes evaluate R as one degree-22 polynomial in
4.5 / (4.5 + y), Numba from a table of short ones. From y = 20 both use the
same nine-term tail expansion, also for 1 - y R(y): as a difference, that is
only rounding noise for a marker with next to no variance. Against a
60-digit reference, both backends' errors stay below 4e-14 of a marker's
standard error.

Priors without that form (a zero or infinite Laplace rate, a mixture weight
of 0 or 1) keep the logarithmic one, point masses included. Its `erfc` is a
28-term Chebyshev recurrence, `ln` is fdlibm's and `ln1p` Goldberg's
x ln(1 + x) / ((1 + x) - 1). Gram matrices are read as the packed upper
triangles `VBEngine` stores. [fdlibm `e_log.c`](https://netlib.org/fdlibm/e_log.c),
[Goldberg (1991), Theorem 4](https://doi.org/10.1145/103162.103163),
[Press et al., Numerical Recipes, 3rd ed., §6.2](https://www.numerical.recipes/book.html)

Every lane is computed independently, so a column's result depends neither
on the columns sharing its lanes nor on the thread count: `n_threads`
spreads tasks of 16 columns over a Rayon pool with bit-identical results. A
single task runs without a pool, and only the two pools used last stay alive.
In complete fits, small differences between Rust and Numba sweeps can change
how a residual rounds to float32 before the next matrix product. On the
fixed regression panel, the tests check coefficients, residuals and
predictions within 1e-9 of the largest magnitude of each output. The
end-to-end HRATT and BOLT tests check p-values within 1e-6 on the log10 scale.

## Where it helps and where it does not

Whole `gwas` runs on simulated traits, 1,024 samples and 4,096 SNPs, Apple M2
Pro, medians of interleaved runs. P-values agree within 5e-7 on the log10
scale.

| Method | Threads | Default | Rust | Speedup |
|---|---|---|---|---|
| `bolt` | 1 | 0.78 s | 0.57 s | 1.4x |
| `hratt`, elastic net chosen | 1 | 0.52 s | 0.39 s | 1.3x |
| `hratt`, ridge chosen | 1 | 1.47 s | 1.23 s | 1.2x |
| `hratt`, elastic net chosen | 4 | 0.34 s | 0.38 s | 0.9x |
| `hratt`, ridge chosen | 4 | 1.09 s | 1.22 s | 0.9x |

- With several threads Numba spreads HRATT's model columns over workers that
  are already running, while a Rayon worker has to be woken for each block.
- x86-64 has not been timed since the logarithms went. With them, a 25-model
  block was 2.7x faster than Numba's on a Ryzen 7 7730U, and whole HRATT
  runs 1.1-1.6x.
- The covariate corrections and residual refreshes around each sweep are
  compiled Numba loops, so they stay there.
- Saddlepoint tails (`_spa.py`) were 1% of binary HRATT on avrB and 4% with
  sampling weights; they stay in Numba.
- Large n (simulated 10,000 x 20,000, variant-major): HRATT is mostly BLAS
  products and sweeps are about 1%; `_products` ran at 90% of OpenBLAS
  SGEMM's rate for the same shapes, so a native kernel has little to gain.
- Decoding, standardization and the moment kernels stay in Numba: they are
  bandwidth bound and already vectorized.

## Experimental: products from two-bit codes

`packed_forward` / `packed_backward` (`packed.rs`) take C-contiguous
NumPy arrays for the codes, lookup table and right-hand side. They compute
z P and z' T straight from `PackedCalls` codes, either fused (an L1 tile decoded into a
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
