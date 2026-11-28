"""Profile mixmogam stages on the Atwell panel. Usage: prof_atwell.py STAGE [PID]"""
import cProfile, pstats, sys, time, os, tempfile
from pathlib import Path
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
ROOT = Path(r"C:\Users\bjarn\Documents\REPOS\mixmogam")
sys.path.insert(0, str(ROOT / "benchmarks"))
import atwell_controls as ac
from mixmogam import Genotypes, gwas
from mixmogam.io.phenofile import read_phenotypes
HERE = Path(__file__).parent
CACHE = Path(os.environ.get("MIXMOGAM_PANEL_CACHE", Path(tempfile.gettempdir()) / "mixmogam-atwell-panel"))

def load():
    if not (CACHE / "calls.npy").exists():
        CACHE.mkdir(exist_ok=True)
        gt = ac.load_genotypes()
        np.save(CACHE/"calls.npy", gt.G); np.save(CACHE/"chrom.npy", gt.chromosome)
        np.save(CACHE/"pos.npy", gt.position); np.save(CACHE/"samples.npy", np.asarray(gt.sample_ids, dtype=str))
        np.save(CACHE/"vids.npy", np.asarray(gt.variant_ids, dtype=str))
    return Genotypes(np.load(CACHE/"calls.npy"), sample_ids=list(np.load(CACHE/"samples.npy")),
                     chromosome=np.load(CACHE/"chrom.npy"), position=np.load(CACHE/"pos.npy"),
                     variant_ids=list(np.load(CACHE/"vids.npy")))

def show(prof, n=25):
    st = pstats.Stats(prof); st.sort_stats("tottime").print_stats(n)

stage = sys.argv[1]
if stage == "read":
    prof = cProfile.Profile(); t=time.perf_counter(); prof.enable()
    from mixmogam.io.regmap import read_regmap
    gt = read_regmap([str(ac.CACHE)], data_format="binary")
    prof.disable(); print("read", time.perf_counter()-t); show(prof); sys.exit()
gt = load()
pid = sys.argv[2] if len(sys.argv) > 2 else "32"
pheno = read_phenotypes(str(ac.AT_PHENO))
gt_t, y, _ = ac.trait_panel(gt, pheno, pid)
print("n", gt_t.n_samples, "m", gt_t.n_variants, flush=True)
gwas(y[:], gt_t, method=stage)  # warm JIT
prof = cProfile.Profile(); t=time.perf_counter(); prof.enable()
res = gwas(y, gt_t, method=stage)
prof.disable(); print(stage, "seconds", round(time.perf_counter()-t, 2)); show(prof, 30)
