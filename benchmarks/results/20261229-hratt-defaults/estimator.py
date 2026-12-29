"""Which estimator HRATT's default takes in every HRATT run of benchmarks/programs.py, without fitting anything.

    python estimator.py --reference REF [--jobs 4]

The default is HE, or REML where the structure test is strong. Each run is stopped at that point. Writes estimator.csv.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]


class Decided(Exception):
    pass


def one(task):
    import programs
    from mixmogam import Genotypes, twostep

    def decide(st, struct, *args, **kwargs):
        raise Decided("reml" if struct["strong"] else "he")
    twostep._hratt_variance = decide
    reference, design, index = task
    p = programs.panels.panel(programs.panels.reference(reference), design, index, 6144)
    traits, x = programs.panels.traits(p)
    pcs = programs.panels.ancestry_pcs(p)
    gt = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    plan = programs.arms(p, traits, x, pcs, gt, None, {}, index)
    if design == "siblings":
        plan += [a for a in programs.arms(p, traits, x, pcs, gt, None, {}, index, explore=True) if a[1] == "HRATT, GLS"]
    rows = []
    for names, label, covariates, run in plan:
        if not label.startswith("HRATT") or label == "HRATT-REML":
            continue
        try:
            run()
        except Decided as found:
            rows.append(dict(design=design, panel=index, trait=names[0], covariates=covariates, program=label, estimator=str(found)))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--panels", type=int, default=25)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    from program_panels import DESIGNS
    tasks = [(args.reference, d, k) for k in range(args.panels) for d in DESIGNS]
    with ProcessPoolExecutor(args.jobs) as pool:
        rows = [r for found in pool.map(one, tasks) for r in found]
    rows.sort(key=lambda r: tuple(map(str, (r["design"], r["trait"], r["covariates"], r["program"]))) + (r["panel"],))
    with open(HERE / "estimator.csv", "w", newline="") as f:
        table = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    print(len(rows), "runs", {e: sum(r["estimator"] == e for r in rows) for e in ("he", "reml")})
