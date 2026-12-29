"""Time and peak memory by sample size (protocol: programs_plan.md, section Cost).

    python benchmarks/program_cost.py --tools tools.json --out RUN

The panels are those of kvik_scale.py with 20,000 variants, one trait and no
covariates. Every fit is a fresh process with one requested thread, and starts
when the one-minute load is below --max-load. The order rotates between repeats,
and HRATT-HE runs twice in each repeat to show the noise between equal runs.
BOLT-LMM and REGENIE run once per size, after the others. Times cover the whole
process, for LDAK-KVIK and REGENIE both steps. Finished fits are kept in
rows.jsonl, so an interrupted run resumes.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
from _harness import (child_environment, digest, environment_manifest, git_state, measure,  # noqa: E402
                      power_state, save_json, write_csv)
import kvik_scale as kvik  # noqa: E402
from ldak_kvik_comparison import read_table  # noqa: E402
from scale_study import build_calls, build_phenotype  # noqa: E402

SIZES = (1_000, 2_500, 5_000, 10_000, 20_000, 50_000, 100_000)
PANEL = dict(m=20_000, nchr=20, kind="blocks", block_size=100, seed=20261028)
TRAIT = dict(h2=.5, n_qtl=10, n_background=1_000, seed=20261032)
LOCAL = {"HRATT-HE": "hratt-he", "HRATT-REML": "hratt-reml", "BOLT-style inf": "bolt-inf",
         "HRATT-HE again": "hratt-he", "Exact LOCO": "exact"}
EXTERNAL = {"LDAK-KVIK": "ldak", "BOLT-LMM": "bolt", "REGENIE": "regenie"}
EXACT_LIMIT = 5_000


def make_panel(d, n):
    """PLINK files, the trait and its ten large effects, once per size."""
    if (d / "truth.npz").exists():
        return
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    spec = dict(PANEL, n=n)
    calls, _ = build_calls(spec)
    ids = np.array([f"S{i}" for i in range(n)])
    variants = kvik.export_panel(d, spec, calls, ids)
    trait = build_phenotype(calls, None, TRAIT)
    lines = [f"0 {s} {y:.17g}\n" for s, y in zip(ids, trait["y"])]
    (d / "phenotype.txt").write_text("".join(lines))
    (d / "trait.txt").write_text("FID IID trait\n" + "".join(lines))
    count = np.array([int(calls[:, j].sum(dtype=np.int64)) for j in range(calls.shape[1])])
    (d / "model.snps").write_text("\n".join(variants[np.minimum(count, 2*n - count) >= 5]) + "\n")
    np.savez(d / "truth.npz", qtl=trait["qtl"], variant_ids=variants)


def fit(label, case, tools, variants, max_load):
    """Resources per process, p-values in panel order and the program's own word on the fit."""
    if label in LOCAL:
        method = LOCAL[label]
        used = [kvik.run_mixmogam(case, method, 0, max_load=max_load)]
        with np.load(case / f"{method}.npz") as f:
            p = f["p"]
        return used, p, kvik.mixmogam_status(json.loads((case / f"{method}.diagnostics.json").read_text())["result"])

    def call(name, *command):
        return measure([str(c) for c in command], case, env=child_environment(1), max_load=max_load, label=name)

    if label == "LDAK-KVIK":
        used = [call(f"ldak{k}", *tools["ldak"], f"--kvik-step{k}", "ldak", "--bfile", "../panel/geno", "--pheno",
                     "../panel/phenotype.txt", "--max-threads", 1, "--random-seed", 1) for k in (1, 2)]
        found, key, column = read_table(case / "ldak.step2.assoc"), "Predictor", "Wald_P"
        status = kvik.reference_status(case / "ldak1.log")["fit_status"]
    elif label == "BOLT-LMM":
        used = [call("bolt", *tools["bolt"], "--bfile=../panel/geno", "--phenoFile=../panel/trait.txt", "--phenoCol=trait",
                     "--lmmForceNonInf", "--LDscoresUseChip", "--modelSnps=../panel/model.snps", "--numThreads=1",
                     "--statsFile=bolt.stats")]
        found, key, column, status = read_table(case / "bolt.stats"), "SNP", "P_BOLT_LMM", "ok"
    else:
        files = ["--bed", "../panel/geno", "--phenoFile", "../panel/trait.txt", "--qt", "--threads", 1]
        used = [call("regenie1", *tools["regenie"], "--step", 1, *files, "--extract", "../panel/model.snps",
                     "--bsize", 1000, "--out", "fit"),
                call("regenie2", *tools["regenie"], "--step", 2, *files, "--bsize", 400, "--pred", "fit_pred.list",
                     "--out", "regenie")]
        found, key, column, status = read_table(case / "regenie_trait.regenie"), "ID", "LOG10P", "ok"
    at = {v: k for k, v in enumerate(variants)}
    p = np.full(len(variants), np.nan)
    for r in found:
        if r[column] not in ("NA", "nan"):
            p[at[r[key]]] = 10**-float(r[column]) if column == "LOG10P" else float(r[column])
    return used, p, status


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    ap.add_argument("--tools", type=Path, required=True, help="command lines as in programs.py")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    ap.add_argument("--repeats", type=int, nargs=2, default=(3, 5), metavar=("SMALL", "LARGEST"))
    ap.add_argument("--max-load", type=float, default=3.)
    args = ap.parse_args()
    out, tools = args.out.resolve(), json.loads(args.tools.read_text())
    out.mkdir(parents=True, exist_ok=True)
    power_state()
    log = out / "rows.jsonl"
    rows = [json.loads(line) for line in log.read_text().splitlines()] if log.exists() else []
    done = {(r["samples"], r["repeat"], r["program"]) for r in rows}
    hashes = {}
    for n in args.sizes:
        d = out / f"n{n}"
        make_panel(d / "panel", n)
        hashes[n] = {f.name: digest(f) for f in sorted((d / "panel").glob("*.*"))}
        with np.load(d / "panel/truth.npz") as f:
            qtl, variants = f["qtl"], f["variant_ids"]
        ranked = ["LDAK-KVIK", *(k for k in LOCAL if n <= EXACT_LIMIT or k != "Exact LOCO")]
        for repeat in range(args.repeats[n == max(SIZES)]):
            order = ranked[repeat % len(ranked):] + ranked[:repeat % len(ranked)]
            order += ["BOLT-LMM", "REGENIE"] if repeat == 0 else []
            for position, label in enumerate(order):
                if (n, repeat, label) in done or label in EXTERNAL and EXTERNAL[label] not in tools:
                    continue
                case = d / f"{repeat}-{label.replace(' ', '-')}"
                shutil.rmtree(case, ignore_errors=True)
                case.mkdir()
                shutil.copy2(d / "panel/phenotype.txt", case)
                used, p, status = fit(label, case, tools, variants, args.max_load)
                rows.append(dict(
                    samples=n, repeat=repeat, program=label, position=position, status=status,
                    wall_seconds=round(sum(u["wall_seconds"] for u in used), 3),
                    cpu_seconds=round(sum(u["user_seconds"] + u["system_seconds"] for u in used), 3),
                    peak_gib=round(max(u["peak_rss_bytes"] for u in used)/2**30, 4),
                    load=round(max(u["load_average_before"][0] for u in used), 2),
                    waited=round(sum(u["load_wait_seconds"] for u in used)),
                    tested=int(np.isfinite(p).sum()), large_effects_found=int(np.sum(p[qtl] < .05/len(p))),
                    log10p_sum=round(float(-np.log10(np.maximum(p[np.isfinite(p)], 1e-300)).sum()), 3)))
                with open(log, "a") as f:
                    f.write(json.dumps(rows[-1]) + "\n")
                print(time.strftime("%H:%M:%S"), json.dumps(rows[-1]), flush=True)
                shutil.rmtree(case)
    write_csv(out / "measurements.csv", rows)
    save_json(out / "manifest.json", dict(
        command=sys.argv, git=git_state(ROOT), environment=environment_manifest(), max_load=args.max_load,
        panel=PANEL, trait=TRAIT, inputs=hashes, plan_sha256=digest(ROOT / "benchmarks/programs_plan.md"),
        driver_sha256=digest(__file__), tools={k: dict(name=Path(v[-1]).name, sha256=digest(v[-1]))
                                               for k, v in tools.items() if k in EXTERNAL.values()}))


if __name__ == "__main__":
    main()
