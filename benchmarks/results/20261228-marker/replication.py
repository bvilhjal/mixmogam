"""One independent power replication. Use the frozen source per repeat.sh."""
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from marker_validation import H, ARMS, checked_stats, panel_for, strata
from marker_summary import compress, estimate, matched, resampling, calibration

N = 192


def scan(task):
    import mixmogam
    eur, other, out, rep = task
    if Path(mixmogam.__file__).resolve().parents[1] != Path(__file__).resolve().parents[1]:
        raise RuntimeError("expected frozen package")
    H.power_state()
    start = time.process_time()
    p = panel_for(eur, other, "discrete", 2000+rep)
    G = mixmogam.Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    digest = hashlib.sha256()
    for a in p.values():
        digest.update(a.tobytes())
    row = dict(rep=rep, input_sha256=digest.hexdigest(), warnings={}, results={})
    bins = np.load(out / "strata.npy")
    scores = {}
    for arm in ARMS:
        opts = dict(denominator=arm)
        if arm != "constant":
            opts.update(relatedness=tuple(p[k] for k in ("i","j","r")))
        if arm == "marker":
            opts.update(variance_groups=p["ancestry"])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            f = mixmogam.gwas(p["Y"][:, 3], G, p["X"], method="bolt-inf", **opts)
        checked_stats(f, G, arm, n_pairs=0 if arm=="constant" else 512)
        row["warnings"][arm] = [str(w.message) for w in caught]
        if arm == "constant":
            beta, row["cg"] = f.beta, f.extra["cg_iterations"]
        if not np.array_equal(f.beta, beta) or f.extra["cg_iterations"] != row["cg"]:
            raise ValueError(f"{rep} {arm} changed effects or iterations")
        row["results"][arm] = compress(f.p, bins, p["null"], p["target"], True)
        scores[arm] = f.p
    path = out / "runs" / f"rep-{rep:03d}.npz"
    np.savez(path, **scores, null=p["null"], target=p["target"])
    row.update(cpu_s=time.process_time()-start, output_sha256=H.digest(path))
    return row


def summarize(out):
    with gzip.open(out/"replication.jsonl.gz","rt") as f:
        rows = [json.loads(line) for line in f]
    if [r["rep"] for r in rows] != list(range(N)) or len({r["input_sha256"] for r in rows}) != N:
        raise ValueError("incomplete or duplicated replication")
    weights = resampling(N)
    power, rates, paired = [], [], {}
    for arm in ARMS:
        data = [r["results"][arm] for r in rows]
        info = dict(arm=arm, panels=N, architecture="mixed", variance="equal", cell="discrete")
        rates.extend(calibration(data, info))
        v = matched([np.array(d["tail"]) for d in data],
                    np.array([d["target"] for d in data]), 2048, weights)
        paired[arm] = v[:, 1]
        entry = dict(**info, **estimate("matched_null", v[:, 0]), **estimate("power", v[:, 1]))
        if arm == "marker":
            for ref in ARMS[:2]:
                entry.update(estimate("vs_"+ref, paired[arm]-paired[ref]))
        power.append(entry)
    H.write_csv(out/"replication-power.csv", power)
    H.write_csv(out/"replication-rates.csv", rates)


def run(out, eur, other):
    (out/"runs").mkdir(parents=True)
    np.save(out/"strata.npy", strata(eur,other))
    H.save_json(out/"manifest.json", H.environment_manifest(dict(power=H.power_state(),
        command=sys.argv, eur=H.digest(eur), other=H.digest(other), source=H.digest(__file__),
        plan=H.digest(Path(__file__).with_suffix(".md")))))
    tasks = [(eur, other, out, rep) for rep in range(N)]
    with ProcessPoolExecutor(5) as pool, gzip.open(out/"replication.jsonl.gz","xt") as f:
        for i, row in enumerate(pool.map(scan, tasks), 1):
            print(json.dumps(row,separators=(",",":")), file=f, flush=True)
            if i%16 == 0:
                print(i, "of", N, flush=True)


if __name__ == "__main__":
    out, *refs = map(Path, sys.argv[1:])
    if refs:
        run(out, *refs)
    summarize(out)
