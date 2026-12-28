"""Compress a verified validation archive, or recompute tables from the compact records."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import _harness as H
    from .retrospective_validation import CELLS
else:
    import _harness as H
    from retrospective_validation import CELLS


def records(raw):
    """Retain the full 1% null tail for each panel, including all LD ties."""
    seen = set()
    for line in (raw / "ledger.jsonl").read_text().splitlines():
        row = json.loads(line)
        cell, rep = row["cell"], row["rep"]
        path = raw / "runs" / f"{cell}-{rep:03d}.npz"
        if row["input_sha256"] in seen or H.digest(path) != row["output_sha256"]:
            raise ValueError(f"{path}: duplicate panel or output hash mismatch")
        seen.add(row["input_sha256"])
        with np.load(path) as data:
            null, target = data["null"], data["target"]
            if null.shape != (6144,) or null.dtype != bool or len(target) != (0 if cell == "null22" else 32):
                raise ValueError(f"{path}: unexpected panel size")
            if null.sum() != (6144 if cell == "null22" else 2048) or null[target].any():
                raise ValueError(f"{path}: wrong null set")
            row["arms"] = {}
            row["n_null"] = int(null.sum())
            for key in data.files:
                if key in ("null", "target"):
                    continue
                p = data[key]
                if p.shape != null.shape or not np.all((p > 0) & (p <= 1)):
                    raise ValueError(f"{path}: invalid p-values")
                # Give ties at the boundary their fractional share of 32 slots.
                cut = np.partition(p, 31)[31]
                fraction = (32 - (p < cut).sum()) / (p == cut).sum()
                top = (p[target] < cut).sum() + fraction * (p[target] == cut).sum()
                row["arms"][key] = dict(target=p[target].tolist(), top=float(top),
                                        tail=p[null & (p < .01)].tolist())
        yield row


def resampling(n):
    if n < 2 or n % 2:
        raise ValueError("two equal folds required")
    rng = np.random.default_rng(9541)
    weights = np.ones((2001, n), dtype=np.int32)
    for k in (0, 1):
        weights[1:, k::2] = rng.multinomial(n//2, np.full(n//2, 2/n), size=2000)
    return weights


def matched(tails, targets, n_null, weights):
    """Calibrate on the opposite fold, including on every bootstrap draw."""
    n = len(tails)
    estimates = np.zeros((len(weights), 2))
    for k in (0, 1):
        train = np.arange(k, n, 2)
        vals = np.concatenate([tails[i] for i in train])
        idx = np.repeat(train, [len(tails[i]) for i in train])
        order = np.argsort(vals)
        cum = np.cumsum(weights[:, idx[order]], axis=1, dtype=np.int32)
        rank = round(len(train) * n_null * .001)
        if not len(vals) or np.any(cum[:, -1] <= rank):
            raise ValueError("retained null tail cannot determine cutoff")
        cut = vals[order[(cum > rank).argmax(axis=1)]]
        for j in range(1-k, n, 2):
            for col, (values, size) in enumerate(((tails[j], n_null), (targets[j], len(targets[j])))):
                estimates[:, col] += weights[:, j] * np.searchsorted(np.sort(values), cut) / (n*size)
    return estimates


def cell_summary(cell, panels):
    n = 32 if cell == "large22" else CELLS[cell][1]
    if [r["rep"] for r in panels] != list(range(n)):
        raise ValueError(f"incomplete or unordered {cell}")
    weights = resampling(n)
    n_null, = {r["n_null"] for r in panels}
    arms = ["default", "unrelated" if cell == "eur2" else "complete"]
    if cell in ("eur4", "eur22"):
        arms.extend(["half", "unrelated"])
    for arm in arms:
        runs = [r["arms"][arm] for r in panels]
        tails = [np.asarray(r["tail"]) for r in runs]
        targets = np.array([r["target"] for r in runs])
        row = dict(cell=cell, arm=arm, panels=n, null_markers=n*n_null, targets=targets.size)
        measures = dict(reject_01=np.array([len(t) for t in tails])/n_null,
                        reject_001=np.array([(t < .001).sum() for t in tails])/n_null)
        if targets.size:
            measures.update(detect=(targets < .05/6144).mean(axis=1),
                            top32=np.array([r["top"] for r in runs])/32)
            scores = matched(tails, targets, n_null, weights)
            if arm == "default":
                base = scores
            for col, label in enumerate(("matched_null", "matched_power")):
                v = scores[:, col]
                diff = v - base[:, col]
                row[label] = v[0]
                row[label + "_se"] = v[1:].std(ddof=1)
                row[label + "_delta"] = diff[0]
                row[label + "_lo"], row[label + "_hi"] = np.quantile(diff[1:], [.025, .975])
        if arm == "default":
            reference = measures
        for key, x in measures.items():
            diff = x - reference[key]
            row[key] = x.mean()
            row[key + "_se"] = x.std(ddof=1)/np.sqrt(n)
            row[key + "_delta"] = diff.mean()
            row[key + "_delta_se"] = diff.std(ddof=1)/np.sqrt(n)
        yield row


def summarize(path):
    with gzip.open(path / "panels.jsonl.gz", "rt") as file:
        panels = [json.loads(line) for line in file]
    cells = list(CELLS)
    if any(row["cell"] == "large22" for row in panels):
        cells.append("large22")
    if any(row["cell"] not in cells for row in panels):
        raise ValueError("incomplete or extra panels")
    rows, checks = [], []
    for cell in cells:
        subset = [r for r in panels if r["cell"] == cell]
        rows.extend(cell_summary(cell, subset))
        checks.append(dict(cell=cell, **{k: np.mean([r[k] for r in subset])
                          if subset[0].get(k) is not None else None
                          for k in ("ld_short", "ld_medium", "ld_long", "grm_related",
                                    "grm_unrelated", "c", "complete_scale", "cg")},
                          warned_default=sum(bool(r["warnings"]) for r in subset),
                          warned_new=sum(any(v for k, v in r.items() if k.endswith("_warnings"))
                                         for r in subset),
                          scans=sum(len(r["arms"]) for r in subset),
                          cpu_s=sum(r["cpu_s"] for r in subset)))
    for name, table in (("summary", rows), ("diagnostics", checks)):
        with (path / f"{name}.csv").open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=table[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--large-raw", type=Path)
    args = parser.parse_args()
    if args.raw:
        args.directory.mkdir(exist_ok=True, parents=True)
        sources = [args.raw] + ([args.large_raw] if args.large_raw else [])
        data = "".join(json.dumps(row) + "\n" for source in sources for row in records(source))
        (args.directory / "panels.jsonl.gz").write_bytes(gzip.compress(data.encode(), mtime=0))
    summarize(args.directory)
