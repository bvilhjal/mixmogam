"""The heritability of the RegMap traits by HE and by REML, as HRATT fits it, and which of them the default takes.
Writes atwell/heritability.csv.

    python regmap_h2.py
"""
import csv
from pathlib import Path
import sys
import warnings

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import atwell_controls as controls  # noqa: E402
from mixmogam import gwas  # noqa: E402

if __name__ == "__main__":
    warnings.simplefilter("ignore")
    gt, phenotypes, rows = controls.load_genotypes(), controls.read_phenotypes(str(controls.AT_PHENO)), {}
    for pid, trait, *_ in controls.CONTROLS:
        if trait in rows:
            continue
        g, y, _ = controls.trait_panel(gt, phenotypes, pid)
        # the shortest possible fit after the heritability, which is all we keep
        fit = {m: gwas(y, g, method="hratt", heritability_method=m, grid=[(0., 1.)], loco_folds=2, vb_max_iter=2).extra
               for m in ("he", "reml", "auto")}
        rows[trait] = dict(phenotype_id=pid, trait=trait, people=len(y), variants=g.n_variants, h2_he=round(fit["he"]["h2"], 3),
                           h2_reml=round(fit["reml"]["h2"], 3), default=fit["auto"]["heritability_method"])
    with open(HERE / "atwell/heritability.csv", "w", newline="") as f:
        table = csv.DictWriter(f, list(next(iter(rows.values()))), lineterminator="\n")
        table.writeheader()
        table.writerows(rows.values())
