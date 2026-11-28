import os, sys, tempfile
from pathlib import Path
import numpy as np
ROOT = Path(r"C:\Users\bjarn\Documents\REPOS\mixmogam")
sys.path.insert(0, str(ROOT / "benchmarks"))
import atwell_controls as ac
from mixmogam import Genotypes
from mixmogam.io.phenofile import read_phenotypes
CACHE = Path(os.environ.get("MIXMOGAM_PANEL_CACHE", Path(tempfile.gettempdir()) / "mixmogam-atwell-panel"))
def load():
    if not (CACHE / "calls.npy").exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        gt = ac.load_genotypes()
        np.save(CACHE / "calls.npy", gt.G); np.save(CACHE / "chrom.npy", gt.chromosome)
        np.save(CACHE / "pos.npy", gt.position); np.save(CACHE / "samples.npy", np.asarray(gt.sample_ids, dtype=str))
        np.save(CACHE / "vids.npy", np.asarray(gt.variant_ids, dtype=str))
    return Genotypes(np.load(CACHE/"calls.npy"), sample_ids=list(np.load(CACHE/"samples.npy")),
                     chromosome=np.load(CACHE/"chrom.npy"), position=np.load(CACHE/"pos.npy"),
                     variant_ids=list(np.load(CACHE/"vids.npy")))
def trait(pid):
    gt = load(); pheno = read_phenotypes(str(ac.AT_PHENO))
    gt_t, y, _ = ac.trait_panel(gt, pheno, pid)
    return gt_t, y
