"""Larger-panel check against automatic dispatch. Run with the main frozen source."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
import mixmogam
from retrospective_validation import H, simulate, panels, checked_stats

REPEATS = 32


def panel(reference, rep):
    # The panels have the same window positions and marker order.
    parts = [simulate(reference, "eur22", 10000 + 3*rep + k) for k in range(3)]
    p = parts[0].copy()
    for key in ("position", "chromosome", "window"):
        if not all(np.array_equal(p[key], q[key]) for q in parts):
            raise ValueError("unmatched markers")
    G = p["G"] = np.asfortranarray(np.vstack([q["G"] for q in parts]))
    for key in ("i", "j", "r"):
        p[key] = np.concatenate([q[key] + (2048*k if key != "r" else 0) for k, q in enumerate(parts)])
    rng = np.random.default_rng([81228, rep])
    tw, bw, nw = np.split(rng.permutation(96), 3)
    p["target"] = tw*64 + rng.integers(64, size=32)
    bg = np.concatenate([w*64 + rng.choice(64, 8, replace=False) for w in bw])
    p["null"] = np.isin(p["window"], nw)
    p["X"] = rng.normal(size=(len(G), 1))
    u = rng.normal(size=len(G))
    u[p["j"]] = u[p["i"]]
    y = .5*p["X"][:, 0] + np.sqrt(.2)*u + np.sqrt(.3)*rng.normal(size=len(G))
    for sites, v in ((p["target"], .16/3), (bg, .5-.16/3)):
        Z = G[:, sites].astype(float)
        Z -= Z.mean(axis=0)
        Z /= Z.std(axis=0)
        y += Z @ rng.choice([-1., 1.], len(sites)) * np.sqrt(v/len(sites))
    p["y"] = y
    return p


def check(rep):
    H.power_state()
    start = time.process_time()
    root = Path(sys.argv[1])
    if Path(mixmogam.__file__).resolve().parents[1] != root / "accuracy/src":
        raise RuntimeError("expected the primary snapshot")
    p = panel(root / "eur.npz", rep)
    digest = hashlib.sha256()
    for a in p.values():
        digest.update(a.tobytes())
    gt = mixmogam.Genotypes(p["G"], position=p["position"], chromosome=p["chromosome"])
    pairs = tuple(p[k] for k in ("i", "j", "r"))
    with warnings.catch_warnings(record=True) as a:
        warnings.simplefilter("always")
        one = mixmogam.gwas(p["y"], gt, p["X"])
    with warnings.catch_warnings(record=True) as b:
        warnings.simplefilter("always")
        two = mixmogam.gwas(p["y"], gt, p["X"], method="bolt-inf",
                             denominator="retrospective", relatedness=pairs)
    checked_stats(one, gt, "constant")
    checked_stats(two, gt, "retrospective", n_pairs=1536)
    if not np.array_equal(one.beta, two.beta) or one.extra["cg_iterations"] != two.extra["cg_iterations"]:
        raise ValueError("changed effect or iterations")
    path = root / "large/runs" / f"large22-{rep:03d}.npz"
    np.savez(path, default=one.p, complete=two.p, null=p["null"], target=p["target"])
    return dict(cell="large22", rep=rep, **panels.diagnostics(p), input_sha256=digest.hexdigest(),
                output_sha256=H.digest(path), c=one.extra["calibration_constant"],
                cg=one.extra["cg_iterations"], complete_scale=float(np.mean(two.extra["calibration_by_group"])),
                warnings=[str(w.message) for w in a], complete_warnings=[str(w.message) for w in b],
                cpu_s=time.process_time()-start)


if __name__ == "__main__":
    out = Path(sys.argv[1]) / "large"
    (out / "runs").mkdir(parents=True)
    H.save_json(out / "manifest.json", H.environment_manifest(dict(power=H.power_state(), command=sys.argv,
                script=H.digest(__file__), source=H.digest(out.parent / "accuracy/src/snapshot.json"))))
    with ProcessPoolExecutor(2) as pool, (out / "ledger.jsonl").open("x") as f:
        for i, row in enumerate(pool.map(check, range(REPEATS))):
            print(json.dumps(row), file=f, flush=True)
            print(i + 1, "of", REPEATS, flush=True)
