"""Share of rust=True HRATT spent decoding genotypes. Usage: decode_share.py PID [binary]"""
import os, sys, time, collections, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from mixmogam import _loco, _vb, gwas
warnings.simplefilter("ignore")
T = collections.defaultdict(float); N = collections.Counter()
def wrap(cls, name):
    f = getattr(cls, name)
    def w(*a, **k):
        t = time.perf_counter()
        try: return f(*a, **k)
        finally: T[name] += time.perf_counter() - t; N[name] += 1
    setattr(cls, name, w)
wrap(_loco.LocoGenotypes, "_decode"); wrap(_vb.VBEngine, "_gram"); wrap(_vb.VBEngine, "fit"); wrap(_loco.LocoGenotypes, "_products")
gt_t, y = L.trait(sys.argv[1])
kw = {"trait": "binary"} if len(sys.argv) > 2 else {}
gwas(y, gt_t, method="hratt", rust=True, **kw)  # warm
T.clear(); N.clear()
t = time.perf_counter(); gwas(y, gt_t, method="hratt", rust=True, **kw); total = time.perf_counter() - t
print(f"trait {sys.argv[1]} rust=True total {total:.1f}s")
for k in sorted(T, key=T.get, reverse=True): print(f"  {k:10s} {T[k]:7.2f}s  {T[k]/total:5.1%}  calls {N[k]}  ({T[k]/N[k]*1e6:.1f} us/call)")
