"""Real traits: ``python expression.py INPUT_DIR expression.csv expression-variance.csv``.

Expression (TPM) of 12,122 genes on chromosomes 1-20 in 729 people of MAGE, tested against 960 variants on
chromosomes 21 and 22, so nearly every test is null. INPUT_DIR holds genotypes.npz (inputs/mage_genotypes.py)
and expression.npz (inputs/mage_tpm.py). The second table compares the residual variances of the five
continental groups, largest over smallest, on three scales.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from mixmogam.phenotypes import rank_normal

CUTS = (1e-2, 1e-3, 5e-8)


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    g, tpm = np.load(root / "genotypes.npz"), np.load(root / "expression.npz")["tpm"]
    G, group, mac, contrast = g["G"].astype(float), g["a"], g["mac"], g["contrast"]
    n, H = G.shape[1], np.eye(5)[group]
    size = H.sum(axis=0)
    # Sex, sequencing batch, five principal components and the contrasts of the five continental groups.
    X = np.column_stack([g["sex"], g["batch"][:, 1:], g["PC"], H[:, 1:]])
    Q = np.linalg.qr(np.column_stack([np.ones(n), X]))[0]
    centered = G - G.mean(axis=1, keepdims=True)
    pooled = ((centered**2).sum(axis=1) - ((centered @ Q)**2).sum(axis=1)) / (n - Q.shape[1])
    means = (G @ H) / size
    strata = np.stack([((G[:, group == k] - means[:, [k]])**2).sum(axis=1) / (size[k] - 1) for k in range(5)], axis=1)
    rare = mac < .1 * n
    variants = {"all": mac > 0, "MAC 1": mac == 1, "MAC 2-5": (mac > 1) & (mac < 6), "MAC 6-20": (mac > 5) & (mac < 21),
                "MAF < 5%": rare, "MAF >= 5%": ~rare, "MAF < 5%, more variable in AFR": rare & (contrast >= .3),
                "MAF < 5%, less variable in AFR": rare & (contrast <= -.3)}
    log = np.log2(tpm + .1)
    traits = {"": tpm - (tpm @ Q) @ Q.T, "log2(TPM + 0.1)": log - (log @ Q) @ Q.T, "rank-normal": rank_normal(tpm.T, X).T}
    spread = []
    for scale, W in traits.items():
        v = (W**2 @ H) / (size - 1)
        ratio = v.max(axis=1) / v.min(axis=1)
        spread.append(dict(scale=scale or "TPM", genes=len(W), median_ratio=round(float(np.median(ratio)), 3),
                           percent_at_least_2=round(100 * float((ratio >= 2).mean()), 2),
                           percent_at_least_4=round(100 * float((ratio >= 4).mean()), 2),
                           largest_value_sd=round(float((np.abs(W).max(axis=1) / W.std(axis=1)).max()), 2)))
    write(sys.argv[3], spread)
    rows = []
    for transform in ("", "rank-normal"):
        W = traits[transform]
        score2, energy = (W @ G.T)**2, W**2 @ H
        for variance, V in (("pooled", energy.sum(axis=1)[:, None] * pooled), ("marker", energy @ strata.T)):
            for name, use in variants.items():
                stat = score2[:, use] / V[:, use]
                rows.append(dict(transform=transform, variance=variance, variants=name, tests=stat.size,
                                 **{f"p<{c:g}": int((stat > chi2.isf(c, 1)).sum()) for c in CUTS}))
    write(sys.argv[2], rows)
