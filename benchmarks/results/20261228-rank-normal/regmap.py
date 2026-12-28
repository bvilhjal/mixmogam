"""Known major genes on the RegMap panel, raw and rank-transformed: ``python regmap.py regmap.csv [JOBS]``.

The traits, genes, windows, filters and threshold (0.05/m) are those of benchmarks/atwell_controls.py. That plan fixed
the raw scale, so the transformed scans are exploratory. The four avr traits take two values and have no ranks to use.
"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
import atwell_controls as controls  # noqa: E402

from mixmogam import LMM, gwas  # noqa: E402
from mixmogam.phenotypes import rank_normal  # noqa: E402


QUANTITATIVE = ("44", "16", "30", "43")


def scan(task):
    pid, transform = task
    gt, y, _ = controls.trait_panel(controls.load_genotypes(), controls.read_phenotypes(str(controls.AT_PHENO)), pid)
    pcs = controls.principal_components(gt, k=10)
    rows = []
    for method in controls.METHODS:
        converged = ""
        if method == "ols+pcs":
            p = LMM(rank_normal(y, pcs) if transform else y, X=pcs).fit().scan(gt, dtype=np.float32)["ps"]
        else:
            fit = gwas(y, gt, method=method, transform=transform or None)
            p, converged = fit.p, bool(np.all(fit.extra.get("loco_converged", True)))
        for c in controls.CONTROLS:
            if c[0] == pid:
                w = controls.window_row(p, gt, c[4], c[5], c[6], .05 / gt.n_variants)
                best = np.flatnonzero((gt.chromosome == c[4]) & (gt.position == w["best_position"]))[0]
                call = np.asarray(gt.G[:, best])
                minor = call == (2 if call[call >= 0].mean() < 1 else 0)
                order = np.argsort(y)
                rows.append(dict(trait=c[1], gene=c[2], prespecified_pair=c[7], n=len(y), variants=gt.n_variants, method=method,
                                 transform=transform, best_p=f"{w['best_p']:.3g}", genome_rank=w["genome_rank"],
                                 bp_outside_gene=w["bp_outside_gene"], recovered=w["recovered"], converged=converged,
                                 minor_carriers=int(minor.sum()), carriers_among_10_highest=int(minor[order[-10:]].sum()),
                                 carriers_among_10_lowest=int(minor[order[:10]].sum())))
    return rows


if __name__ == "__main__":
    controls.check_gene_bodies()
    tasks = [(pid, transform) for pid in QUANTITATIVE for transform in ("", "rank-normal")]
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        rows = [r for part in pool.map(scan, tasks) for r in part]
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(*r.values())
