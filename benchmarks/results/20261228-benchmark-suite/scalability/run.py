"""Make the inputs once, time the three comparisons and write measurements.json.

    PYTHONPATH=CHECKOUT:CHECKOUT/benchmarks python run.py [--max-load 3]

Run it in a scratch directory with the other scripts of this folder.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import mixmogam
from _harness import digest, environment_manifest, wait_for_quiet

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--max-load", type=float, default=3.)
limit = ap.parse_args().max_load
env = dict(os.environ, NUMBA_NUM_THREADS="4", **{f"{k}_NUM_THREADS": "1" for k in ("OPENBLAS", "OMP", "MKL")},
           VECLIB_MAXIMUM_THREADS="1")
if not Path("highn-step1.npz").exists():
    subprocess.run([sys.executable, "pgen_panels.py"], check=True, env=env)
out = dict(package_version=mixmogam.__version__, environment=environment_manifest({}),
           input_sha256={f.name: digest(f) for f in sorted(Path(".").iterdir()) if f.suffix in (".npz", ".pgen", ".psam", ".pvar")})
for part in ("pgen", "bolt", "gram"):
    waited = wait_for_quiet(limit)
    before = os.getloadavg()
    subprocess.run([sys.executable, "bench.py", part], check=True, env=env)
    out[part] = json.loads(Path(f"{part}.json").read_text())
    out.setdefault("load", {})[part] = dict(before=before, after=os.getloadavg(), waited_seconds=round(waited))
Path("measurements.json").write_text(json.dumps(out, indent=1) + "\n")
