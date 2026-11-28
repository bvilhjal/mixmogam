import os, sys, time, collections, warnings
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from mixmogam import _loco, gwas, Genotypes
from mixmogam.simulate import simulate_genotypes, simulate_traits
warnings.simplefilter("ignore")
calls = collections.Counter(); secs = collections.defaultdict(float)
f = _loco.LocoGenotypes._products
def w(self, P, col_group, weights):
    t = time.perf_counter(); r = f(self, P, col_group, weights); dt = time.perf_counter() - t
    c = np.shape(P)[1]; calls[c] += 1; secs[c] += dt; return r
_loco.LocoGenotypes._products = w
n, m = int(sys.argv[1]), int(sys.argv[2])
G = simulate_genotypes(n, m, seed=7); y = simulate_traits(G, h2=0.4, n_causal=20, seed=8)["y"]
gt = Genotypes(G.T, chromosome=np.repeat(np.arange(1, 6), m // 5), position=np.tile(np.arange(m // 5) * 1000 + 1, 5))
gwas(y, gt, method="hratt")
for c in sorted(calls):
    fl = 4.0 * n * m * c * calls[c]
    print(f"c={c:4d} calls={calls[c]:3d} time={secs[c]:6.2f}s  {fl/secs[c]/1e9:6.1f} GFLOP/s (two GEMMs, decode included)")
# raw OpenBLAS SGEMM rate for the same shapes
z = np.random.default_rng(0).standard_normal((420, n)).astype(np.float32)
for c in sorted(calls):
    P = np.random.default_rng(1).standard_normal((n, c)).astype(np.float32)
    z @ P; t = time.perf_counter()
    for _ in range(10): T = z @ P; z.T @ T
    dt = (time.perf_counter() - t) / 10
    print(f"  raw sgemm pair, 420 x {n} x {c}: {4*420*n*c/dt/1e9:6.1f} GFLOP/s")
big = np.random.default_rng(2).standard_normal((2048, 2048)).astype(np.float32)
big @ big; t = time.perf_counter(); big @ big; dt = time.perf_counter() - t
print(f"  square 2048 sgemm: {2*2048**3/dt/1e9:.1f} GFLOP/s (single-thread peak reference)")
