#!/bin/bash
# bash repeat.sh NEW_DIR [REFERENCE_DIR]   (omit references for the summary only)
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
for path, digest in [(root/k, v) for k, v in meta["files"].items()] + [(bundle/"large.py", meta["supplement"])]:
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit(f"source mismatch: {path}")
PY
b="$out/source/benchmarks"
export PYTHONPATH="$out/source:$b"
if [[ $# -eq 1 ]]; then
    cp "$bundle/panels.jsonl.gz" "$out"
    "$py" "$b/retrospective_summary.py" "$out"
    cmp "$out/summary.csv" "$bundle/summary.csv"
    cmp "$out/diagnostics.csv" "$bundle/diagnostics.csv"
    exit
fi
ln -s "$(cd "$2" && pwd)" "$out/ref"
cd "$out"
"$py" "$b/retrospective_reference.py" ref eur.npz
shasum -a 256 -c "$bundle/reference.sha256"
"$py" "$b/retrospective_validation.py" --out "$out/accuracy" --reference "$out/eur.npz" --jobs 4
PYTHONPATH="$out/accuracy/src" "$py" "$bundle/large.py" "$out"
"$py" "$b/retrospective_summary.py" "$out" --raw accuracy --large-raw large
(cd "$out/source" && patch -s -p1 < "$bundle/lazy-import.patch")
"$py" - "$bundle" "$out/source" <<'PYCODE'
import json, hashlib, sys
from pathlib import Path
bundle, root = map(Path, sys.argv[1:])
for k, v in json.loads((bundle/"source.json").read_text())["cost_after_patch"].items():
    if hashlib.sha256((root/k).read_bytes()).hexdigest() != v:
        raise SystemExit(f"patched source mismatch: {k}")
PYCODE
"$py" "$b/retrospective_cost.py" --unrelated accuracy/eur2.npz --siblings accuracy/eur22.npz --out cost --max-load 5
PYTHONPATH="$out/cost/src" "$py" "$bundle/allocations.py" "$out/accuracy" > "$out/allocations.json"
