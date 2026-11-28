import time, numpy as np
from numba import njit
from mixmogam import _vb
pm = _vb._pm_enet
@njit(cache=False)
def run(u, gjj, s2e, p, lam, v):
    acc = 0.0
    for i in range(u.size):
        acc += pm(u[i], gjj[i], s2e, p, lam, v)
    return acc
@njit(cache=False)
def run_gram(U, row, d):
    nb = U.size
    for a in range(nb):
        for c in range(a + 1, nb):
            U[c] -= row[c] * d
rng = np.random.default_rng(0); N = 4_000_000
u = rng.normal(0, 3, N); gjj = rng.uniform(100, 170, N)
run(u[:10], gjj[:10], 1.0, 0.3, 2.0, 0.01)
t = time.perf_counter(); run(u, gjj, 1.0, 0.3, 2.0, 0.01); dt = time.perf_counter() - t
print(f"_pm_enet: {dt / N * 1e9:.1f} ns/call")
U = np.zeros(128); row = rng.normal(size=128); run_gram(U, row, 0.1)
t = time.perf_counter()
for _ in range(20000): run_gram(U, row, 0.1)
dt = time.perf_counter() - t
print(f"gram loop over a 128-SNP block: {dt / 20000 / 128 * 1e9:.1f} ns per SNP update")
