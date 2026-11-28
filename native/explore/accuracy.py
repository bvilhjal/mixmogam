import time, numpy as np
from scipy.special import erfc
import mixmogam_rust as R
from numba import njit
from mixmogam import _vb
rng = np.random.default_rng(1)
def ulps(a, b):
    ok = np.isfinite(b) & (b != 0)
    return np.max(np.abs(a[ok] - b[ok]) / np.spacing(np.abs(b[ok])))
x = np.concatenate([rng.uniform(-708, 709, 10**6), rng.uniform(-5, 5, 10**6), [-np.inf, 0.0, -800.0, np.nan]])
e = R.math_batch("exp", x); print("exp  max ulp", ulps(e[:-4], np.exp(x[:-4])), "specials", e[-4:])
x = np.concatenate([np.exp(rng.uniform(-700, 700, 10**6)), rng.uniform(0.5, 2, 10**6), [0.0, -1.0, np.inf, 5e-324, 1e-310]])
l = R.math_batch("ln", x); print("ln   max ulp", ulps(l[:-5], np.log(x[:-5])), "specials", l[-5:], np.log(x[-2:]))
x = np.concatenate([rng.uniform(-6, 27, 10**6), rng.uniform(-1, 1, 10**5)])
c = R.math_batch("erfc", x); ref = erfc(x); ok = ref > 1e-300
print("erfc max rel", np.max(np.abs(c[ok] / ref[ok] - 1)))

pm = _vb._pm_enet
@njit
def ref_batch(u, gjj, s2e, p, lam, v):
    out = np.empty(u.size)
    for i in range(u.size):
        out[i] = pm(u[i], gjj[i], s2e[i], p[i], lam[i], v[i])
    return out
N = 2_000_000
u = rng.normal(0, 1, N) * np.exp(rng.uniform(-3, 6, N))
gjj = np.exp(rng.uniform(np.log(1), np.log(1e5), N))
s2e = np.exp(rng.uniform(-3, 1, N))
p = rng.uniform(0, 1, N); p[::17] = 0.0; p[::19] = 1.0
lam = np.exp(rng.uniform(-4, 6, N)); lam[::23] = np.inf; lam[::29] = 0.0
v = np.exp(rng.uniform(-12, 0, N)); v[::31] = 0.0
args = (u, gjj, s2e, p, lam, v)
a = R.posterior_batch(1, args[0], args[1], args[2], np.column_stack(args[3:])); b = ref_batch(*args)
print("pm_enet nan rust/numba", np.isnan(a).sum(), np.isnan(b).sum())
scale = np.maximum(np.abs(b), 1e-300)
rel = np.abs(a - b) / scale; big = np.abs(b) > 1e-12 * np.abs(u / gjj).max()
print("pm_enet max rel err", rel[np.abs(b) > 0].max(), " median", np.median(rel[np.abs(b) > 0]))
i = np.argsort(rel)[-3:]
for j in i: print("   worst", [f"{t[j]:.4g}" for t in args], a[j], b[j])
# timing, same calling pattern
ref_batch(*(t[:10] for t in args)); R.posterior_batch(1, *(t[:10] for t in args[:3]), np.column_stack([t[:10] for t in args[3:]]))
t0 = time.perf_counter(); ref_batch(*args); t1 = time.perf_counter(); R.posterior_batch(1, args[0], args[1], args[2], np.column_stack(args[3:])); t2 = time.perf_counter()
print(f"numba {1e9*(t1-t0)/N:.1f} ns/call, rust lanes {1e9*(t2-t1)/N:.1f} ns/call, speedup {(t1-t0)/(t2-t1):.1f}x")
