"""Numba genotype decode rate against a memory-bandwidth reference.
Usage: decode_rate.py N K (K variants per call)."""
import os, sys, time
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np
from mixmogam._standardize import decode_table
from mixmogam._packed import PackedCalls
n, k = int(sys.argv[1]), int(sys.argv[2])
m = 4096
rng = np.random.default_rng(0)
G = np.asfortranarray(rng.integers(-1, 3, (n, m)).astype(np.int8))  # variant-major
lut = rng.standard_normal((m, 4)).astype(np.float32)
out = np.empty((k, n), dtype=np.float32)
def rate(fn, reps):
    fn(0); t = time.perf_counter()
    for r in range(reps): fn(r)
    return (time.perf_counter() - t) / reps / (k * n) * 1e9
starts = [(r * k) % (m - k) for r in range(64)]
dec = lambda r: decode_table(G, np.arange(starts[r % 64], starts[r % 64] + k), lut[:k], out)
src = np.empty((k, n), dtype=np.float32)
cpy = lambda r: np.copyto(out, src)
reps = max(3, int(2e8 // (k * n)))
print(f"n={n} k={k}: numba int8 decode {rate(dec, reps):.3f} ns/genotype, float32 copy (bandwidth ref) {rate(cpy, reps):.3f} ns/genotype")
P = PackedCalls.pack(G)
decp = lambda r: decode_table(P, np.arange(starts[r % 64], starts[r % 64] + k), lut[:k], out)
print(f"           numba 2-bit decode {rate(decp, reps):.3f} ns/genotype")
call = lambda r: decode_table(G, np.arange(0, 1), lut[:1], out[:1])
t = time.perf_counter()
for _ in range(20000): call(0)
print(f"           per-call overhead (1 variant): {(time.perf_counter() - t) / 20000 * 1e6:.1f} us")
