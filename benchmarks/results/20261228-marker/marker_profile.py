"""Measure time inside the new functions. See marker_profile.md."""
from pathlib import Path
import sys
import time

import numpy as np
from marker_cost import H, LAYOUTS, prepare, base
import mixmogam
from mixmogam._marker import MarkerVariance


def timed(fn, name):
    def measure(*args, **kwargs):
        start, cpu = time.perf_counter(), time.process_time()
        result = fn(*args, **kwargs)
        elapsed, used = time.perf_counter()-start, time.process_time()-cpu
        if name+"_s" in current:
            raise RuntimeError(f"duplicate {name} call")
        current[name+"_s"], current[name+"_cpu_s"] = elapsed, used
        return result
    return measure


def run(root, cost):
    if Path(mixmogam.__file__).resolve().parents[1] != Path(__file__).resolve().parents[1]:
        raise RuntimeError("expected frozen package")
    H.save_json(root/"profile-env.json", H.environment_manifest(dict(power=H.power_state(), command=sys.argv)))
    MarkerVariance.prepare = staticmethod(timed(MarkerVariance.prepare, "prepare"))
    MarkerVariance.apply = timed(MarkerVariance.apply, "apply")
    fit = timed(mixmogam.gwas, "fit")
    rows = []
    for layout in LAYOUTS:
        path = root / (layout+".npz")
        y, gt, X, options = prepare(path, layout, "marker")
        with np.load(cost/"runs"/f"{layout}-0-marker"/"stats.npz") as reference:
            for rep in range(-1, 5):
                H.power_state()
                current.clear()
                result = fit(y, gt, X, **options)
                values = base.checked_stats(result, gt, "marker", 512)
                for key in values:
                    np.testing.assert_array_equal(values[key], reference[key])
                for suffix in ("_s", "_cpu_s"):
                    total = current["prepare"+suffix] + current["apply"+suffix]
                    current["fraction"+suffix] = total/current["fit"+suffix]
                rows.append(dict(layout=layout, rep=rep, primer=rep<0, **current))
                H.write_csv(root/"profile.csv", rows)
                print(layout,rep,round(current["fraction_s"],5),flush=True)


if __name__ == "__main__":
    current = {}
    run(*map(Path,sys.argv[1:]))
