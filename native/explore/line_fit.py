"""Line profile of VBEngine.fit during HRATT. Usage: line_fit.py PID [rust]"""
import os, sys, warnings
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.path.dirname(__file__))
import prof_atwell_lib as L
from line_profiler import LineProfiler
from mixmogam import _vb, gwas
warnings.simplefilter("ignore")
gt_t, y = L.trait(sys.argv[1])
rust = len(sys.argv) > 2
gwas(y, gt_t, method="hratt", rust=rust)  # warm
lp = LineProfiler(_vb.VBEngine.fit)
lp.runcall(gwas, y, gt_t, method="hratt", rust=rust)
lp.print_stats(output_unit=1e-3, stripzeros=True)
