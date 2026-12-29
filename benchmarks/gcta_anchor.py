"""The exact scan against GCTA's --mlma-loco on one panel per design (protocol: programs_plan.md).

    python benchmarks/gcta_anchor.py --reference REF --tools tools.json --out RUN

Both fit REML once per left-out chromosome and test every variant with the exact
denominator, so their results should agree apart from the reference distribution
(F against chi-square). GCTA by default removes the covariates from the trait
only, so it gets --mlma-no-adj-covar, which also removes them from the variants. anchor.csv has one row per panel, trait and chromosome.
Variants whose statistics differ by more than 5% are recomputed by dense
generalized least squares at our variance ratio, and dense.csv keeps them.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy import linalg, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import program_panels as panels  # noqa: E402
import program_summary as summary  # noqa: E402
import programs  # noqa: E402


def dense(G, chromosome, X, y, c, delta, test):
    """Effect and F statistic of each tested variant with the covariance of chromosome c's group."""
    use = chromosome != c
    Z = G[:, use].astype(float)
    Z -= Z.mean(0)
    Z /= Z.std(0)
    L = linalg.cholesky(Z @ Z.T/use.sum() + delta*np.eye(len(y)), lower=True)
    W, v = linalg.solve_triangular(L, np.column_stack([X, G[:, test]]), lower=True), linalg.solve_triangular(L, y, lower=True)
    k, out = X.shape[1], []
    for j in range(k, W.shape[1]):
        A = W[:, [*range(k), j]]
        b, rss, *_ = np.linalg.lstsq(A, v, rcond=None)
        out.append((b[-1], b[-1]**2/(rss[0]/(len(y) - k - 1)*np.linalg.inv(A.T @ A)[-1, -1])))
    return np.array(out).T


def gcta_variances(text):
    """Genetic and residual variance of every REML fit: the last iteration before convergence."""
    return np.array(re.findall(r"^\d+\t\S+\t(\S+)\t(\S+)\s*\nLog-likelihood ratio converged", text, re.MULTILINE), float).T


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--tools", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n", type=int, default=2048)
    ap.add_argument("--index", type=int, default=1003)
    args = ap.parse_args()
    from mixmogam import Genotypes, gwas
    tool = json.loads(args.tools.read_text())["gcta"]
    ref, rows, checked = panels.reference(args.reference), [], []
    for design in ("unrelated", "siblings", "admixed"):
        p = panels.panel(ref, design, args.index, args.n)
        keep = p["maf"] >= programs.COMMON
        p |= {k: p[k][keep] for k in ("chromosome", "position", "window", "maf", "null")} | {
            "G": np.asfortranarray(p["G"][:, keep])}
        traits, x = panels.traits(p)
        pcs = panels.ancestry_pcs(p)
        d = args.out / design
        d.mkdir(parents=True)
        programs.export(p, traits, x, pcs, d)
        X, m, chromosome = np.column_stack([x, pcs]), p["G"].shape[1], p["chromosome"]
        gt = Genotypes(p["G"], chromosome=chromosome, position=p["position"])
        for trait in ("polygenic", "sparse"):
            y = traits[trait]["y"]
            ours = gwas(y, gt, X, method="exact")
            log = d / f"mlma-{trait}.log"
            programs.call([*tool, "--mlma-loco", "--mlma-no-adj-covar", "--bfile", "geno", "--pheno", f"y-{trait}.txt", "--qcovar", "covar-pcs.txt",
                           "--thread-num", 1, "--out", f"mlma-{trait}"], log)
            value, effect = programs.read(d / f"mlma-{trait}.loco.mlma", "SNP", "p", "b", m)
            a, b = stats.chi2.isf(ours.p, 1), summary.chi2_from_log10p(value)
            g, e = gcta_variances(log.read_text())
            delta = np.asarray(ours.extra["delta"], float)
            for c in range(1, 23):
                i = np.flatnonzero(chromosome == c)
                apart = i[np.abs(a[i] - b[i]) > .05*(1 + b[i])]
                rows.append(dict(design=design, trait=trait, chromosome=c, variants=len(i), h2=1/(1 + delta[c-1]),
                                 gcta_h2=g[c-1]/(g[c-1] + e[c-1]), chi2_correlation=np.corrcoef(a[i], b[i])[0, 1],
                                 mean_chi2_ratio=a[i].mean()/b[i].mean(), more_than_5_percent_apart=len(apart)))
                if len(apart):
                    bd, fd = dense(p["G"], chromosome, np.column_stack([np.ones(args.n), X]), y, c, delta[c-1], apart)
                    f = stats.f.isf(ours.p[apart], 1, args.n - X.shape[1] - 2)
                    checked += [dict(design=design, trait=trait, chromosome=c, variant=int(j), maf=p["maf"][j], dense_beta=u,
                                     beta=ours.beta[j], gcta_beta=effect[j], dense_f=v, f=w, gcta_chi2=b[j])
                                for j, u, v, w in zip(apart, bd, fd, f)]
            print(design, trait, f"correlation {np.corrcoef(a, b)[0, 1]:.6f}, apart {sum(r['more_than_5_percent_apart'] for r in rows[-22:])}",
                  flush=True)
    summary.write(args.out / "anchor.csv", rows)
    summary.write(args.out / "dense.csv", checked)


if __name__ == "__main__":
    main()
