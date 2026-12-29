"""mixmogam and the official programs on the same files (protocol: programs_plan.md).

    python benchmarks/programs.py --reference REF --tools tools.json --out RUN --panels 25 --jobs 4

REF holds the four haplotype files named in program_panels.py. tools.json maps
``ldak``, ``bolt``, ``regenie``, ``gcta`` and ``saige_r`` (Rscript) to the start
of a command line, a list of strings, and ``saige_step1`` and ``saige_step2`` to
SAIGE's two scripts. Leave a program out to skip it. Each panel writes one .npz
with -log10 p and effects per trait and test, and one .json with a row per run.
Finished panels are kept, so an interrupted run resumes. The seconds recorded
here come from a shared machine and support no claim about speed.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import warnings

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
from _harness import THREAD_VARS, digest, git_state, save_json  # noqa: E402
from ldak_kvik_comparison import reference_diagnostics  # noqa: E402
import program_panels as panels  # noqa: E402

TIMEOUT = 3600
FEW, EXACT = 10, 5  # SAIGE and the exact scan run on the first panels only
COMMON = 0.01  # step 1 of every two-step program uses variants above this frequency
CHROMOSOMES = range(1, 23)


# ----------------------------------------------------------------------
# Files
# ----------------------------------------------------------------------
def export(p, traits, x, pcs, d):
    """PLINK, trait and covariate files. Every program counts allele A."""
    from mixmogam import Genotypes
    from mixmogam.io.plink import write_plink
    n, m = p["G"].shape
    ids, snps = np.array([f"S{k}" for k in range(n)]), np.array([f"v{k}" for k in range(m)])
    model = np.flatnonzero(p["maf"] >= COMMON)
    for name, use in (("geno", np.arange(m)), ("model", model)):
        write_plink(Genotypes(p["G"][:, use], sample_ids=ids, chromosome=p["chromosome"][use],
                              position=p["position"][use], variant_ids=snps[use],
                              allele1=np.full(len(use), "A"), allele2=np.full(len(use), "G")), str(d / name))
        (d / f"{name}.fam").write_text("".join(f"{s} {s} 0 0 0 -9\n" for s in ids))
    (d / "model.snps").write_text("\n".join(snps[model]) + "\n")
    names = [f"PC{k+1}" for k in range(pcs.shape[1])]
    covariates = np.column_stack([x, pcs])

    def table(path, head, columns, header=True):
        with open(d / path, "w") as f:
            if header:
                f.write(" ".join(["FID", "IID", *head]) + "\n")
            f.writelines(f"{s} {s} " + " ".join(f"{v:.9g}" for v in row) + "\n" for s, row in zip(ids, columns))

    Y = np.column_stack([t["y"] for t in traits.values()])
    table("pheno.txt", traits, Y)
    table("covar.txt", ["x", *names], covariates)
    table("saige.txt", [*traits, "x", *names], np.column_stack([Y, covariates]))
    table("covar-pcs.txt", (), covariates, False)
    table("covar-nopcs.txt", (), covariates[:, :1], False)
    for k, name in enumerate(traits):
        table(f"y-{name}.txt", (), Y[:, [k]], False)
    # fastGWA's sparse relationship matrix from the known pairs. Thresholding
    # genomic values would keep noise: this genome has few independent segments.
    entries = [(k, k, 1.) for k in range(n)] + [(int(b), int(a), .5) for a, b in zip(p["i"], p["j"])]
    (d / "pairs.grm.sp").write_text("".join(f"{a}\t{b}\t{r}\n" for a, b, r in sorted(entries)))
    (d / "pairs.grm.id").write_text("".join(f"{s}\t{s}\n" for s in ids))


def read(path, snp, column, beta, m, *, log10p=False, chi2=False):
    """-log10 p and effect per variant, NaN where the program gives no test."""
    with open(path) as f:
        head = f.readline().split()
        take = [head.index(c) for c in (snp, column, beta)]
        rows = [[r[k] for k in take] for r in map(str.split, f)]
    at = np.array([int(r[0][1:]) for r in rows])
    if len(np.unique(at)) != len(at):
        raise ValueError(f"duplicated variants in {path}")
    value, effect = (np.array([float("nan") if r[k] in ("NA", "nan", "") else float(r[k]) for r in rows]) for k in (1, 2))
    if chi2:
        value = -(stats.norm.logsf(np.sqrt(value)) + np.log(2)) / np.log(10)  # chi2.logsf underflows above 1,400
    elif not log10p:
        with np.errstate(divide="ignore"):
            value = -np.log10(value)
    out = np.full((2, m), np.nan)
    out[:, at] = value, effect
    return out


# ----------------------------------------------------------------------
# Programs. Each returns {(trait, test): array of -log10 p and effects}.
# ----------------------------------------------------------------------
def call(command, log):
    env = dict(os.environ, **{k: "1" for k in THREAD_VARS}, R_PROFILE_USER="/dev/null", R_LIBS_USER="")
    with open(log, "w") as f:
        done = subprocess.run([str(c) for c in command], stdout=f, stderr=subprocess.STDOUT, cwd=log.parent,
                              env=env, timeout=TIMEOUT)
    if done.returncode:
        raise RuntimeError(f"exit {done.returncode}: " + Path(log).read_text(errors="replace")[-300:])


def ldak(tool, d, m, trait, covar="pcs", binary=False):
    out = f"ldak-{trait}-{covar}"
    files = ["--bfile", "geno", "--pheno", f"y-{trait}.txt", "--covar", f"covar-{covar}.txt", "--max-threads", 1]
    call([*tool, "--kvik-step1", out, *files, "--extract", "model.snps", "--random-seed", 1,
          *(["--binary", "YES"] if binary else [])], d / f"{out}.1.log")
    call([*tool, "--kvik-step2", out, *files], d / f"{out}.2.log")
    note = reference_diagnostics((d / f"{out}.1.log").read_text(errors="replace"))["fit_issues"]
    return {(trait, "LDAK-KVIK"): read(d / f"{out}.step2.assoc", "Predictor", "Wald_P",
                                       "Approx_Log_OR" if binary else "Effect", m)}, note


def bolt(tool, d, m, trait, covar="pcs"):
    out = f"bolt-{trait}-{covar}"
    call([*tool, "--bfile=geno", "--phenoFile=pheno.txt", f"--phenoCol={trait}", "--covarFile=covar.txt",
          "--qCovarCol=x", *(["--qCovarCol=PC{1:4}"] if covar == "pcs" else []), "--lmmForceNonInf",
          "--LDscoresUseChip", "--modelSnps=model.snps", "--numThreads=1", "--verboseStats",
          f"--statsFile={out}.stats"], d / f"{out}.log")
    return {(trait, test): read(d / f"{out}.stats", "SNP", column, "BETA", m, chi2=True)
            for test, column in (("BOLT-LMM inf", "CHISQ_BOLT_LMM_INF"), ("BOLT-LMM", "CHISQ_BOLT_LMM"))}, ""


def regenie(tool, d, m, traits, covar="pcs", binary=False, bsize=1000):
    out = f"regenie-{traits[0]}-{covar}"
    files = ["--phenoFile", "pheno.txt", "--phenoColList", ",".join(traits), "--covarFile", "covar.txt",
             *(["--covarColList", "x"] if covar == "nopcs" else []), "--threads", 1, "--bt" if binary else "--qt"]
    call([*tool, "--step", 1, "--bed", "model", *files, "--bsize", bsize, "--out", f"{out}-fit"], d / f"{out}.1.log")
    tests = {"REGENIE": []} if not binary else {"REGENIE Firth": ["--firth", "--approx"], "REGENIE SPA": ["--spa"]}
    found = {}
    for k, (test, extra) in enumerate(tests.items()):
        call([*tool, "--step", 2, "--bed", "geno", *files, *extra, "--bsize", 400, "--pred", f"{out}-fit_pred.list",
              "--out", f"{out}-{k}"], d / f"{out}-{k}.2.log")
        for trait in traits:
            found[trait, test] = read(d / f"{out}-{k}_{trait}.regenie", "ID", "LOG10P", "BETA", m, log10p=True)
    return found, ""


def gcta(tool, d, m, trait, model, covar="pcs"):
    """``lr`` is ordinary regression, ``mlm`` and ``mlm-binary`` are fastGWA with the known pairs."""
    out = f"gcta-{trait}-{model}-{covar}"
    call([*tool, "--bfile", "geno", f"--fastGWA-{model}", *([] if model == "lr" else ["--grm-sparse", "pairs"]),
          *(["--joint-covar"] if model == "mlm-binary" else []), "--pheno", f"y-{trait}.txt", "--qcovar",
          f"covar-{covar}.txt", "--maf", "0.0001", "--thread-num", 1, "--out", out], d / f"{out}.stdout")
    test = {"lr": "Linear regression", "mlm": "fastGWA", "mlm-binary": "fastGWA-GLMM"}[model]
    return {(trait, test): read(d / f"{out}.fastGWA", "SNP", "P", "BETA", m)}, ""


def saige(tools, d, m, trait):
    out = f"saige-{trait}"
    call([*tools["saige_r"], tools["saige_step1"], "--plinkFile=model", "--phenoFile=saige.txt",
          f"--phenoCol={trait}", "--covarColList=x,PC1,PC2,PC3,PC4", "--sampleIDColinphenoFile=IID",
          "--traitType=binary", f"--outputPrefix={out}", "--nThreads=1", "--LOCO=TRUE",
          "--IsOverwriteVarianceRatioFile=TRUE"], d / f"{out}.1.log")
    parts = []
    for c in CHROMOSOMES:
        call([*tools["saige_r"], tools["saige_step2"], "--bedFile=geno.bed", "--bimFile=geno.bim",
              "--famFile=geno.fam", "--AlleleOrder=alt-first", f"--SAIGEOutputFile={out}-{c}.txt", f"--chrom={c}",
              "--minMAF=0", "--minMAC=5", f"--GMMATmodelFile={out}.rda",
              f"--varianceRatioFile={out}.varianceRatio.txt", "--LOCO=TRUE", "--is_Firth_beta=TRUE",
              "--pCutoffforFirth=0.05"], d / f"{out}.2.{c}.log")
        parts.append(read(d / f"{out}-{c}.txt", "MarkerID", "p.value", "BETA", m))
    return {(trait, "SAIGE"): np.where(np.isfinite(parts), parts, 0).sum(0)
            + np.where(np.isfinite(parts).any(0), 0, np.nan)}, ""


def local(gt, y, X, name, test, **options):
    from mixmogam import gwas
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = gwas(y, gt, X, **options)
    with np.errstate(divide="ignore"):
        value = -np.log10(r.p)
    failed = [k for k in ("cv_converged", "loco_converged", "null_converged")
              if k in r.extra and not np.all(r.extra[k])]
    return {(name, test): np.array([value, r.beta])}, ", ".join(failed)


def arms(p, traits, x, pcs, gt, d, tools, index, explore=False):
    """Every planned run of one panel as (traits, name, covariates, function). Skips programs without a tool.

    ``explore`` gives the unplanned arms instead: what cross-fitting costs HRATT,
    and its generalized least squares option for relatives.
    """
    m, design = p["G"].shape[1], p["design"]
    model = np.flatnonzero(p["maf"] >= COMMON)
    X = {"pcs": np.column_stack([x, pcs]), "nopcs": x[:, None]}
    pairs = dict(relatedness=(p["i"], p["j"], np.full(len(p["i"]), .5))) if len(p["i"]) else {}
    has = tools.__contains__
    plan = []

    def add(names, label, covar, fn, *a, **k):
        plan.append((names, label, covar, lambda: fn(*a, **k)))

    def own(name, test, covar="pcs", *, design_matrix=None, **options):
        add([name], test, covar, local, gt, traits[name]["y"], X[covar] if design_matrix is None else design_matrix,
            name, test, **options)

    quantitative = [t for t in traits if not t.startswith("cases")]
    hratt = dict(method="hratt", model_snps=model)
    if explore:
        for t in quantitative:
            for folds, name in ((1, "HRATT, in-sample"), (5, "HRATT, 5 folds")):
                own(t, name, **hratt, **pairs, loco_folds=folds)
            if pairs:
                own(t, "HRATT, GLS", **hratt, **pairs, relatedness_correction="gls")
        return plan
    for covar in ("pcs", "nopcs") if design in ("admixed", "neutral") else ("pcs",):
        use = quantitative if covar == "pcs" else ["polygenic"]
        if has("regenie"):
            add(use, "REGENIE", covar, regenie, tools["regenie"], d, m, use, covar)
        for t in use:
            if has("gcta"):
                add([t], "Linear regression", covar, gcta, tools["gcta"], d, m, t, "lr", covar)
                if pairs:
                    add([t], "fastGWA", covar, gcta, tools["gcta"], d, m, t, "mlm", covar)
            if has("ldak"):
                add([t], "LDAK-KVIK", covar, ldak, tools["ldak"], d, m, t, covar)
            if has("bolt"):
                add([t], "BOLT-LMM", covar, bolt, tools["bolt"], d, m, t, covar)
            if t.endswith("-ranked"):  # our transform starts from the raw trait
                continue
            own(t, "HRATT", covar, **hratt, **pairs)
            own(t, "BOLT-style inf", covar, method="bolt-inf")
            if design == "neutral":
                own(t, "BOLT-style inf, spectral", covar, method="bolt-inf", denominator="spectral")
                if index % 1000 < EXACT:
                    own(t, "Exact LOCO", covar, method="exact")
            if covar == "nopcs" or design == "neutral":
                continue
            if design == "groups":
                own(t, "HRATT, both options", design_matrix=np.column_stack([X["pcs"], p["ancestry"]]), **hratt,
                    transform="rank-normal", denominator="marker", variance_groups=p["ancestry"])
                continue
            own(t, "HRATT-REML", **hratt, **pairs, heritability_method="reml")
            own(t, "BOLT-style mixture", method="bolt")
            if pairs:
                own(t, "HRATT, no pairs", **hratt)
    binary = [t for t in traits if t.startswith("cases")] if design in ("unrelated", "siblings") else []
    if binary and has("regenie"):
        add(binary, "REGENIE", "pcs", regenie, tools["regenie"], d, m, binary, binary=True)
    for t in binary:
        if has("ldak"):
            add([t], "LDAK-KVIK", "pcs", ldak, tools["ldak"], d, m, t, binary=True)
        if has("gcta") and pairs:
            add([t], "fastGWA-GLMM", "pcs", gcta, tools["gcta"], d, m, t, "mlm-binary")
        if has("saige_r") and index % 1000 < FEW:
            add([t], "SAIGE", "pcs", saige, tools, d, m, t)
        own(t, "HRATT", **hratt, **pairs, trait="binary")
    return plan


# ----------------------------------------------------------------------
# One panel
# ----------------------------------------------------------------------
def one(task):
    reference, tools, out, design, index, n, only, explore = task
    name = f"{design}-{index:03d}"
    done = Path(out) / f"{name}.json"
    if done.exists():
        return name, None
    from mixmogam import Genotypes
    start = time.perf_counter()
    d = Path(out) / f"work-{name}"
    if d.exists():
        shutil.rmtree(d)  # a panel that was interrupted
    d.mkdir()
    p = panels.panel(panels.reference(reference), design, index, n)
    traits, x = panels.traits(p)
    if design == "groups":  # what a user of an official program would submit
        traits.update({f"{t}-ranked": dict(traits[t], y=panels.rank_scores(traits[t]["y"])) for t in list(traits)})
    pcs = panels.ancestry_pcs(p)
    export(p, traits, x, pcs, d)
    m = p["G"].shape[1]
    gt = Genotypes(p["G"], chromosome=p["chromosome"], position=p["position"])
    rows, arrays = [], {}
    for names, label, covar, run in arms(p, traits, x, pcs, gt, d, tools, index, explore):
        if only and label not in only:
            continue
        t0 = time.perf_counter()
        try:
            found, note = run()
            status = "not_converged" if "converge" in note else "ok"
        except subprocess.TimeoutExpired:
            found, note, status = {}, f"over {TIMEOUT} s", "timed_out"
        except Exception as error:  # a failed fit is a result
            found, note, status = {}, repr(error)[:500], "failed"
        seconds = time.perf_counter() - t0
        for (trait, test), values in found.items():
            arrays[f"{trait}|{test}|{covar}"] = values.astype(np.float32)
        rows.append(dict(design=design, panel=index, traits=" ".join(names), run=label, covariates=covar,
                         status=status, note=note, seconds=round(seconds, 2),
                         tested=min((int(np.isfinite(v[0]).sum()) for v in found.values()), default=0)))
    truth = {k: p[k] for k in ("maf", "null", "window")}
    if design == "groups":  # 1 for variants seen in the Europeans only, -1 for the other group only
        eur, other = (np.any(p["G"][p["ancestry"] == a], 0) for a in (0, 1))
        truth["private"] = eur.astype(np.int8) - other
    if design in ("admixed", "neutral"):
        truth["loading"] = panels.loading(p["G"], p["ancestry"])
    # The marginal effects that the true genetic values imply, given the covariates.
    Q = np.linalg.qr(np.column_stack([np.ones_like(x), x, pcs]))[0].astype(np.float32)
    for t, v in traits.items():
        if t.endswith("-ranked"):
            continue
        Z = p["G"][:, v["causal"]].astype(np.float32)
        Z -= Q @ (Q.T @ Z)
        g = v["g"].astype(np.float32)
        truth[f"causal|{t}"] = v["causal"]
        truth[f"slope|{t}"] = (Z.T @ (g - Q @ (Q.T @ g))) / (Z*Z).sum(0)
    np.savez_compressed(Path(out) / f"{name}.npz", **truth, **arrays)
    failed = [r for r in rows if r["status"] in ("failed", "timed_out")]
    if failed:
        logs = Path(out) / "failed" / name
        shutil.copytree(d, logs, ignore=lambda _, files: [f for f in files if not f.endswith((".log", ".stdout"))],
                        dirs_exist_ok=True)
    shutil.rmtree(d)
    save_json(done, dict(rows=rows, variants=m, samples=n, seconds=round(time.perf_counter() - start, 1),
                         pc1_ancestry_r2=float(np.corrcoef(pcs[:, 0], p["ancestry"])[0, 1]**2)
                         if p["ancestry"].any() else None))
    return name, dict(runs=len(rows), failed=len(failed), seconds=round(time.perf_counter() - start))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--tools", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--panels", type=int, default=25)
    ap.add_argument("--first", type=int, default=0, help="first panel index, 1000 and above for pilots")
    ap.add_argument("--designs", nargs="+", choices=panels.DESIGNS, default=list(panels.DESIGNS))
    ap.add_argument("--n", type=int, default=6144)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="+", help="run labels to keep, for pilots")
    ap.add_argument("--explore", action="store_true", help="run the unplanned arms only, into their own --out")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tools = json.loads(args.tools.read_text())
    import mixmogam
    save_json(args.out / f"manifest-{args.first:04d}.json", dict(
        command=sys.argv, started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), mixmogam=mixmogam.__version__,
        git=git_state(ROOT), plan_sha256=digest(ROOT / "benchmarks/programs_plan.md"),
        sources={f: digest(ROOT / "benchmarks" / f) for f in ("programs.py", "program_panels.py")},
        reference={f.name: digest(f) for f in sorted(args.reference.glob("*.np*"))},
        tools={k: dict(name=Path(v[-1] if isinstance(v, list) else v).name,
                       sha256=digest(v[-1] if isinstance(v, list) else v)) for k, v in tools.items()}))
    tasks = [(str(args.reference), tools, str(args.out), d, i, args.n, args.only, args.explore)
             for i in range(args.first, args.first + args.panels) for d in args.designs]
    with ProcessPoolExecutor(args.jobs) as pool:
        for k, (name, note) in enumerate(pool.map(one, tasks), 1):
            print(k, "of", len(tasks), name, note or "kept", flush=True)


if __name__ == "__main__":
    main()
