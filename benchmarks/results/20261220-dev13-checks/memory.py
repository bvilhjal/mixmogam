"""Measure step 2 working allocations with the same mapped panel and fitted trait."""
from dataclasses import fields
import gc
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import tracemalloc

import numpy as np
from mixmogam import Genotypes, hratt_step1, steps
from mixmogam._packed import _map_readonly, PackedCalls


def check(a, b):
    assert type(a) is type(b)
    if isinstance(a, np.ndarray):
        assert a.dtype == b.dtype and a.shape == b.shape
        if a.dtype.hasobject:
            np.testing.assert_array_equal(a, b)
        else:
            assert a.tobytes() == b.tobytes()
    elif isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            check(a[key], b[key])
    elif isinstance(a, (list, tuple)):
        for left, right in zip(a, b, strict=True):
            check(left, right)
    else:
        np.testing.assert_equal(a, b)


def measure(before, path):
    n, m = 512, 524288
    rng = np.random.default_rng(887)
    G = rng.binomial(2, .27, (n, 960)).astype('i1')
    model = Genotypes(G, chromosome=np.arange(960) % 8 + 1, packed=True)
    fit = hratt_step1(G[:, 0] + rng.normal(size=n), model, heritability_method='he')
    labels = np.repeat(np.arange(8)+1, m//8)
    with path.open('wb') as f:
        f.write(b'\x6c\x1b\x01')
        for _ in range(m//8192):
            rows = rng.choice(np.array([0, 2, 3], np.uint8), size=(8192, n), p=[.55, .38, .07])
            f.write(rows.reshape(-1, 4).dot(np.array([1, 4, 16, 64], np.uint8)).tobytes())

    def panel():
        with path.open('rb') as f:
            data = _map_readonly(f, 3, (m, n//4))
        return Genotypes(PackedCalls(data, n), chromosome=labels)

    def blocks(module, data, width):
        return module._Runner([fit], 1, width*n//4).blocks(data)

    peaks = {}
    for name, module in [('ae8db811', before), ('dev13', steps)]:
        list(blocks(module, model, 1024))  # warm the compiled kernels
        stream = blocks(module, panel(), 16)
        gc.collect()
        tracemalloc.start()
        first = next(stream)
        peaks[name] = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        assert len(first[0]) == 16
        stream.close()

    data = panel()
    total = 0
    for (a,), (b,) in zip(blocks(before, data, 1024), blocks(steps, data, 1024), strict=True):
        for field in fields(a):
            check(getattr(a, field.name), getattr(b, field.name))
        total += len(a)
    assert total == m
    return dict(first_block_peak_bytes=peaks, variants_verified=total, samples=n)


if __name__ == '__main__':
    spec = importlib.util.spec_from_file_location('mixmogam._baseline_steps', sys.argv[1])
    baseline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(baseline)
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps(measure(baseline, Path(tmp)/'wide.bed'), indent=2))
