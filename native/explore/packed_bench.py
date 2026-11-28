"""Genotype products from two-bit codes: current path vs Rust kernels.

The current path decodes 256-variant slices of PackedCalls with Numba into
float32 rows, then multiplies with OpenBLAS SGEMM (as LocoGenotypes does).
The Rust kernels (`packed_forward` / `packed_backward`) work on the codes:
"dense" fuses decoding into a register-blocked FMA kernel, "class" sums
P rows only over each variant's non-majority genotypes.

Usage: packed_bench.py N M C [C...] --threads 1 8 --spectrum common rare
Times are ns per genotype per product (forward z P or backward z' T), and
"both" is the pair (one decode serves both in the current path).
"""
import argparse
import os
import time

ap = argparse.ArgumentParser()
ap.add_argument("n", type=int)
ap.add_argument("m", type=int)
ap.add_argument("c", type=int, nargs="+")
ap.add_argument("--threads", type=int, nargs="+", default=[1])
ap.add_argument("--spectrum", nargs="+", default=["common", "rare"])
ap.add_argument("--reps", type=int, default=2)
args = ap.parse_args()
os.environ.setdefault("NUMBA_NUM_THREADS", str(max(args.threads)))
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, str(max(args.threads)))

import numpy as np  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402
import mixmogam_rust as R  # noqa: E402
from mixmogam._packed import PackedCalls  # noqa: E402
from mixmogam._standardize import decode_table  # noqa: E402

SLICE = 256


def simulate(n, m, spectrum, seed=0):
    rng = np.random.default_rng(seed)
    f = rng.uniform(0.01, 0.5, m)
    if spectrum == "rare":
        rare = rng.random(m) < 0.5
        f[rare] = rng.uniform(0.001, 0.01, rare.sum())
    data = np.empty((m, (n + 3) // 4), dtype=np.uint8)
    lut = np.zeros((m, 4), dtype=np.float32)
    for s in range(0, m, 500):
        e = min(s + 500, m)
        G = rng.binomial(2, f[s:e], size=(n, e - s)).astype(np.int8)
        flip = rng.random(e - s) < 0.3  # A1 major for some variants
        G[:, flip] = 2 - G[:, flip]
        G[rng.random(G.shape) < 0.01] = -1
        data[s:e] = PackedCalls.pack(G).data
        ok = G >= 0
        mu = (G * ok).sum(0) / ok.sum(0)
        sd = np.sqrt(((G - mu) ** 2 * ok).sum(0) / ok.sum(0))
        sd = np.where(sd > 0, sd, 1.0)
        lut[s:e, :3] = ((np.arange(3)[:, None] - mu) / sd).T
    carriers = 1 - ((1 - f) ** 2)  # share of non-majority genotypes (minor allele)
    return PackedCalls(data, n), lut, float(np.mean(np.minimum(carriers, 1 - carriers + 2 * f * (1 - f))))


def current(P_or_T, packed, lut, threads, backward, dtype=np.float32):
    n, m = packed.shape
    buf = np.empty((SLICE, n), dtype=dtype)
    lut_d = lut.astype(dtype)
    if backward:
        out = np.zeros((n, P_or_T.shape[1]))
    else:
        out = np.empty((m, P_or_T.shape[1]))
    with threadpool_limits(limits=threads, user_api="blas"):
        for s in range(0, m, SLICE):
            idx = np.arange(s, min(s + SLICE, m))
            z = decode_table(packed, idx, lut_d[idx], buf[: idx.size], threads)
            if backward:
                out += z.T @ P_or_T[idx].astype(dtype)
            else:
                out[idx] = z @ P_or_T.astype(dtype, copy=False)
    return out


def both_current(P, packed, lut, threads):
    """One decode per slice serving both products, as LocoGenotypes._products."""
    n, m = packed.shape
    buf = np.empty((SLICE, n), dtype=np.float32)
    total = np.zeros((n, P.shape[1]))
    with threadpool_limits(limits=threads, user_api="blas"):
        for s in range(0, m, SLICE):
            idx = np.arange(s, min(s + SLICE, m))
            z = decode_table(packed, idx, lut[idx], buf[: idx.size], threads)
            total += z.T @ (z @ P)
    return total


def timed(fn, reps):
    fn()
    best = np.inf
    for _ in range(reps):
        t = time.perf_counter()
        out = fn()
        best = min(best, time.perf_counter() - t)
    return best, out


def rel_err(x, ref):
    return float(np.max(np.abs(x - ref)) / np.max(np.abs(ref)))


n, m = args.n, args.m
print(f"n={n} m={m} ({n * m / 1e9:.2f}e9 genotypes, packed {n * m / 4 / 2**20:.0f} MiB)", flush=True)
for spectrum in args.spectrum:
    packed, lut, carrier = simulate(n, m, spectrum)
    print(f"\nspectrum={spectrum}: mean non-majority share {carrier:.2f}", flush=True)
    rng = np.random.default_rng(1)
    for c in args.c:
        P = rng.standard_normal((n, c)).astype(np.float32)
        T = rng.standard_normal((m, c)).astype(np.float32)
        ref_f = current(P.astype(np.float64), packed, lut, max(args.threads), False, np.float64)
        ref_b = current(T.astype(np.float64), packed, lut, max(args.threads), True, np.float64)
        G = n * m
        for th in args.threads:
            row = {}
            tf, out = timed(lambda: current(P, packed, lut, th, False), args.reps); ef = rel_err(out, ref_f)
            tb, out = timed(lambda: current(T, packed, lut, th, True), args.reps); eb = rel_err(out, ref_b)
            t2, _ = timed(lambda: both_current(P, packed, lut, th), args.reps)
            row["current"] = (tf, tb, t2, ef, eb)
            for method in ("dense", "class"):
                tf, out = timed(lambda: R.packed_forward(packed.data, n, lut, P, method, th), args.reps); ef = rel_err(out, ref_f)
                tb, out = timed(lambda: R.packed_backward(packed.data, n, lut, T, method, th), args.reps); eb = rel_err(out, ref_b)
                t2, _ = timed(lambda: R.packed_backward(packed.data, n, lut,
                                                        R.packed_forward(packed.data, n, lut, P, method, th).astype(np.float32),
                                                        method, th), args.reps)
                row[method] = (tf, tb, t2, ef, eb)
            base = row["current"][2]
            print(f"  c={c:3d} threads={th}:  ns/genotype fwd | bwd | both (z' z P)   speedup(both)   rel.err fwd, bwd vs float64", flush=True)
            for name, (tf, tb, t2, ef, eb) in row.items():
                print(f"    {name:8s} {tf / G * 1e9:6.3f} | {tb / G * 1e9:6.3f} | {t2 / G * 1e9:6.3f}   {base / t2:5.2f}x   {ef:.1e}, {eb:.1e}", flush=True)
