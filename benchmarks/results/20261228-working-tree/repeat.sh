#!/bin/bash
# From the MixMoGAM root. Use an empty, new output path on AC power.
set -euo pipefail
out=${1:?new output directory}
[[ "$out" = /* ]] || { echo "Use an absolute output path" >&2; exit 1; }
repo=$PWD
bundle=$repo/benchmarks/results/20261228-working-tree
origin=$repo/benchmarks/results/20261006-phensim-kvik-dev6
py=$(command -v "${PY:-python}")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR="$out/cache"
mkdir "$out"
mkdir "$out"/{before,after,old}
git archive cc679b38a4383d71290629dbf1f04bd9c90ca754 mixmogam | tar -xf - -C "$out/before"
git archive cc679b38a4383d71290629dbf1f04bd9c90ca754 mixmogam benchmarks/results/20261220-dev13-checks | tar -xf - -C "$out/after"
(cd "$out/after"; patch -s -p1 < "$bundle/package.patch")
git -C ../phensim archive 6519fefb3a1cd0b95e7018789b3863d79dab3af3 phensim | tar -xf - -C "$out/after"
git show ae8db811e57ca09f90007801903ab1f40aef471d:mixmogam/steps.py > "$out/old/steps.py"
bench="$out/after/benchmarks"
"$py" -m zipfile -e "$bundle/drivers.zip" "$bench"
"$py" - "$bundle" "$out" <<'PY'
import hashlib, json, pathlib, sys
bundle, out = map(pathlib.Path,sys.argv[1:])
for name, sha in json.loads((bundle/'source.json').read_text())['files'].items():
    if hashlib.sha256((out/name).read_bytes()).hexdigest()!=sha:
        raise SystemExit('Wrong source '+name)
PY
if [[ "${2:-}" = --prepare-only ]]; then exit; fi
ldak=${LDAK:-$HOME/bin/ldak63}
"$py" - "$ldak" <<'PY'
import hashlib, pathlib, sys
import ldpred3
if hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest() != '8e6fd8469dead25e0e4ffc3fbf4b5ed7e50c8088b444ff7c1e7734ba12b2b6ef':
    raise SystemExit('Expected the archived LDAK 6.3 executable')
if ldpred3.__version__ != '0.11.39':
    raise SystemExit('Expected LDpred3 0.11.39')
PY
cd "$out/after"
export PYTHONPATH="$out/after:$bench"
"$py" -c 'from _harness import power_state; power_state()'
anchor="$bench/results/20261220-dev13-checks"
"$py" "$anchor/reproduce.py" "$out/dec20" > "$out/summary.json" 2> "$out/warnings.json"
cmp "$anchor/summary.json" "$out/summary.json"
"$py" "$anchor/memory.py" "$out/old/steps.py" > "$out/mapped.json"
"$py" "$bench/ldak_kvik_comparison.py" --ldak "$ldak" --rerun-from "$origin" --methods exact bolt-inf hratt ldak-kvik --out "$out/phensim"
for source in after before; do
    (cd "$out/$source"
     export PYTHONPATH="$out/$source:$bench"
     "$py" "$bench/invariants.py" "$out/invariants-$source.json"
     "$py" "$bench/binary_replay.py" "$out/binary-$source")
done
unset PYTHONPATH
cd "$repo"
"$py" "$bundle/check_runs.py" "$out" "$origin" "$out/audit"
"$py" "$bench/timing/revision_pairs.py" --before "$out/before" --after "$out/after" --out "$out/revision-pairs" --max-load 5
