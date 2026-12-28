#!/bin/bash
# bash repeat.sh NEW_DIR [REFERENCE_DIR]  (omit raw reference files for tables only)
set -euo pipefail
bundle=$(cd "$(dirname "$0")" && pwd)
py=$(command -v "${PY:-python}")
mkdir "${1:?new directory}"
out=$(cd "$1" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR="$out/cache"
"$py" -m zipfile -e "$bundle/source.zip" "$out/source"
"$py" - "$bundle" "$out/source" <<'PY'
import json, hashlib, sys
from pathlib import Path
bundle, root = map(Path, sys.argv[1:])
meta = json.loads((bundle/"source.json").read_text())
for name, digest in meta["files"].items():
    if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
        raise SystemExit(f"source mismatch: {name}")
PY
b="$out/source/benchmarks"
export PYTHONPATH="$out/source:$b"
cp "$bundle"/{replication,marker_profile}.{md,py} "$b/"
normalize() {
    "$py" - "$@" <<'END'
import sys
from pathlib import Path
for p in map(Path, sys.argv[1:]):
    p.write_text(p.read_text())
END
}
if [[ $# -eq 1 ]]; then
    cp "$bundle/panels.jsonl.gz" "$out"
    "$py" "$b/marker_summary.py" "$out"
    cp "$bundle/replication.jsonl.gz" "$out"
    "$py" "$b/replication.py" "$out"
    normalize "$out"/*.csv
    for table in calibration power replication-rates replication-power; do
        cmp "$out/$table.csv" "$bundle/$table.csv"
    done
    exit
fi
ln -s "$(cd "$2" && pwd)" "$out/ref"
cd "$out"
"$py" "$b/retrospective_reference.py" ref eur.npz
"$py" "$b/marker_reference.py" ref eur.npz other.npy
shasum -a 256 -c "$bundle/reference.sha256"
"$py" "$b/marker_validation.py" --out validation --eur eur.npz --other other.npy --jobs 5
"$py" "$b/marker_summary.py" validation
"$py" "$b/replication.py" replication eur.npz other.npy
"$py" - <<'PY'
from marker_panels import simulate
import numpy as np
for cell in ("discrete", "continuous"):
    p = simulate("eur.npz", "other.npy", cell, 9100)
    np.savez(cell+".npz", **{k:p[k] for k in ("G","X","chromosome","position","i","j","r","ancestry")},
             y=p["Y"][:, 4])
PY
"$py" "$b/marker_cost.py" --discrete discrete.npz --continuous continuous.npz --out cost
"$py" "$b/marker_profile.py" "$out" "$out/cost"
