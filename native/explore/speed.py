import time, numpy as np, mixmogam_rust as R
from scipy.special import erfc
from numba import njit
from mixmogam import _vb
x = np.random.default_rng(0).uniform(-5, 5, 20000); xp = np.abs(x) + 0.1
def tm(f, a, reps=300):
    f(a); t = time.perf_counter()
    for _ in range(reps): f(a)
    return (time.perf_counter() - t) / reps / a.size * 1e9
for name, arr, ref in (("exp", x, np.exp), ("ln", xp, np.log), ("erfc", x, erfc)):
    print(f"{name:5s} rust {tm(lambda a: R.math_batch(name, a), arr):.2f} ns/elem   numpy/scipy {tm(ref, arr):.2f}")
pm = _vb._pm_enet
@njit
def ref_batch(u, gjj, s2e, p, lam, v):
    out = np.empty(u.size)
    for i in range(u.size):
        out[i] = pm(u[i], gjj[i], s2e[i], p[i], lam[i], v[i])
    return out
rng = np.random.default_rng(3); N = 200_000
# realistic sweep inputs: one column prior per lane, typical HRATT ranges
args = (rng.normal(0, 30, N), rng.uniform(80, 170, N), np.full(N, 0.8), np.full(N, 0.3), np.full(N, 3.0), np.full(N, 1e-4))
ref_batch(*(a[:10] for a in args)); R.posterior_batch(1, *(a[:10] for a in args[:3]), np.column_stack([a[:10] for a in args[3:]]))
reps = 20
t = time.perf_counter(); [ref_batch(*args) for _ in range(reps)]; a = (time.perf_counter() - t) / reps / N * 1e9
t = time.perf_counter(); [R.posterior_batch(1, args[0], args[1], args[2], np.column_stack(args[3:])) for _ in range(reps)]; b = (time.perf_counter() - t) / reps / N * 1e9
print(f"pm_enet numba {a:.1f} ns, rust {b:.1f} ns  -> {a/b:.1f}x")
