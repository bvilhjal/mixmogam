"""Exploratory attribution after observing wide whole-worker memory variation.

Use the frozen pair of 2,048-person panels from the cost study. Trace Python
and NumPy allocations local to each new helper. This excludes opaque native
scratch, retained memory from the preceding helper and the underlying fit.
"""
import json
from pathlib import Path
import sys
import tracemalloc

import mixmogam
from mixmogam import twostep
from retrospective_cost import H, prepare

root = Path(sys.argv[1]).resolve()
if Path(mixmogam.__file__).resolve().parents[1] != root.parent / "cost/src":
    raise RuntimeError("expected the timing snapshot")
H.power_state()
results = {}


def traced(fn):
    def call(*args, **kwargs):
        tracemalloc.start()
        try:
            result = fn(*args, **kwargs)
            results[layout][phase][fn.__name__] = tracemalloc.get_traced_memory()[1]
            return result
        finally:
            tracemalloc.stop()
    return call


twostep._retrospective_pairs = traced(twostep._retrospective_pairs)
twostep._retrospective_test = traced(twostep._retrospective_test)
for layout, cell in (("unrelated", "eur2"), ("siblings", "eur22")):
    y, gt, X, options = prepare(root / (cell + ".npz"), layout, "retrospective")
    results[layout] = {}
    for phase in ("first", "repeat"):
        results[layout][phase] = {}
        mixmogam.gwas(y, gt, X, **options)
print(json.dumps(results, indent=2))
