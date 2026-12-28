#!/usr/bin/env python
"""Measured-evidence benchmark suite for mixmogam.

Usage:
    python benchmarks/run_benchmarks.py [--quick] [--out DIR]

Produces a CSV of timings plus a stdout table, written to
``benchmarks/results/<run-id>/benchmarks.csv`` (or ``--out``). This core
driver writes no source snapshot or environment manifest of its own.
Refuses to run on battery power like the sibling suites
(timings would not be trustworthy).
"""

from __future__ import annotations

import argparse
import datetime as dt
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from _harness import THREAD_VARS, power_state  # noqa: E402
from mixmogam import LMM  # noqa: E402
from mixmogam.genotypes import Genotypes  # noqa: E402
from mixmogam.kinship import realized_relationship  # noqa: E402
from mixmogam.scan import permutation_min_p  # noqa: E402
from mixmogam.simulate import simulate_genotypes, simulate_traits  # noqa: E402


def bench_scan_vs_reference(n=2000, m=10000, seed=5):
    """Batched engine scan vs the v1-style per-SNP least-squares loop."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests"))
    from tests import _reference

    G = simulate_genotypes(n=n, m=m, n_pop=5, pop_fst=0.3, seed=seed)
    K = realized_relationship(Genotypes(G.T))
    y = simulate_traits(G, h2=0.5, n_causal=10, seed=seed + 1)["y"]

    t0 = time.perf_counter()
    fit = LMM(y, K=K).fit()
    t_fit = time.perf_counter() - t0

    t0 = time.perf_counter()
    res = fit.scan(G, dtype=np.float32)
    t_new = time.perf_counter() - t0

    # reference: v1 math, per-SNP lstsq (only a subset for tractability)
    step = max(m // 1000, 1)
    idx = np.arange(0, m, step)
    t0 = time.perf_counter()
    ps_ref, _, _ = _reference.emmax_scan(G[idx], y, K, delta=fit.delta)
    t_ref = time.perf_counter() - t0
    t_ref_full = t_ref * m / len(idx)
    np.testing.assert_allclose(res["ps"][idx], ps_ref, rtol=2e-3, atol=1e-12)

    return {
        "benchmark": "scan_vs_reference",
        "n": n,
        "m": m,
        "fit_s": t_fit,
        "scan_new_s": t_new,
        "reference_markers": len(idx),
        "reference_subset_s": t_ref,
        "estimated_reference_full_s": t_ref_full,
        "estimated_speedup_vs_v1_style": t_ref_full / t_new,
        "dtype": "float32",
    }


def memory_limit():
    """Physical memory, capped by the cgroup v2 limit where available."""
    limits = []
    if hasattr(os, "sysconf"):
        try:
            limits.append(os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"))
        except (OSError, ValueError):
            pass
    if sys.platform == "darwin" and not limits:
        limits.append(int(subprocess.check_output(["sysctl", "-n", "hw.memsize"])))
    try:
        limits.append(int(Path("/sys/fs/cgroup/memory.max").read_text()))
    except (OSError, ValueError):
        pass
    return min((v for v in limits if v > 0), default=None)


def bench_scan_scaling(sizes, dtype=np.float32, seed=9):
    rows = []
    limit = memory_limit()
    for n, m in sizes:
        # simulate_traits holds int8 calls, float64 calls, centered and
        # normalized arrays together. This lower bound excludes workspaces.
        required = 25 * n * m
        if limit is not None and required >= limit:
            rows.append(dict(benchmark=f"scan_n{n}_m{m}_{np.dtype(dtype).name}", n=n, m=m,
                             dtype=np.dtype(dtype).name, status="skipped_memory",
                             simulation_min_bytes=required, memory_limit_bytes=limit))
            continue
        G = simulate_genotypes(n=n, m=m, n_pop=4, pop_fst=0.3, seed=seed)
        K = realized_relationship(Genotypes(G.T))
        y = simulate_traits(G, h2=0.5, n_causal=5, seed=seed + 1)["y"]
        fit = LMM(y, K=K).fit()
        t0 = time.perf_counter()
        fit.scan(G, dtype=dtype)
        t = time.perf_counter() - t0
        rows.append(
            {
                "benchmark": f"scan_n{n}_m{m}_{np.dtype(dtype).name}",
                "n": n,
                "m": m,
                "scan_s": t,
                "snps_per_s": m / t,
                "dtype": np.dtype(dtype).name,
            }
        )
    return rows


def bench_permutations(n=1500, m=5000, n_perm=500, seed=13):
    G = simulate_genotypes(n=n, m=m, n_pop=4, pop_fst=0.3, seed=seed)
    K = realized_relationship(Genotypes(G.T))
    y = simulate_traits(G, h2=0.5, n_causal=5, seed=seed + 1)["y"]
    gt = Genotypes(G.T, chromosome=np.ones(m, dtype=int), position=np.arange(m))
    fit = LMM(y, K=K).fit()
    t0 = time.perf_counter()
    out = permutation_min_p(fit, gt, n_perm=n_perm, dtype=np.float32)
    t = time.perf_counter() - t0
    return {
        "benchmark": "permutations_batched",
        "n": n,
        "m": m,
        "n_perm": n_perm,
        "total_s": t,
        "perm_snps_per_s": n_perm * m / t,
        "threshold_05": out["threshold_05"],
    }


def thread_env(threads, base=None):
    """A worker environment with all five thread variables pinned alike."""
    env = dict(os.environ if base is None else base)
    env.update({key: str(threads) for key in THREAD_VARS})
    return env


def bench_thread_scaling():
    """(fit, kinship, scan) at 1/2/4 BLAS threads via subprocess workers."""
    py = sys.executable
    rows = []
    for threads in (1, 2, 4):
        env = thread_env(threads)
        out = subprocess.run(
            [py, str(Path(__file__).parent / "_thread_worker.py")],
            capture_output=True,
            text=True,
            env=env,
            check=True,
        ).stdout.strip().splitlines()[-1]
        t_kin, t_fit, t_scan = (float(v) for v in out.split(","))
        rows.append(
            {
                "benchmark": f"thread_scaling_{threads}t",
                "n": 2000,
                "m": 20000,
                "kinship_s": t_kin,
                "fit_s": t_fit,
                "scan_s": t_scan,
                "blas_threads": threads,
            }
        )
    base = rows[0]
    for r in rows:
        r["scan_speedup_vs_1t"] = base["scan_s"] / r["scan_s"]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    power_state()  # refuses battery power and Low Power Mode on macOS

    rows = []
    rows.append(
        bench_scan_vs_reference(n=1000 if args.quick else 2000,
                                m=2000 if args.quick else 10000)
    )
    sizes = [(500, 100000), (2000, 100000)]
    if not args.quick:
        sizes += [(5000, 200000)]
    rows += bench_scan_scaling(sizes)
    rows += bench_scan_scaling([(2000, 100000)], dtype=np.float64)
    rows.append(bench_permutations(n_perm=100 if args.quick else 500))
    rows += bench_thread_scaling()

    import csv

    out = Path(args.out) if args.out else Path(
        f"benchmarks/results/{dt.datetime.now().strftime('%Y%m%dT%H%M%SZ')}"
    )
    out.mkdir(parents=True, exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    for row in rows:
        row.setdefault("status", "ok")
    with open(out / "benchmarks.csv", "x", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"\nwrote {out / 'benchmarks.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
