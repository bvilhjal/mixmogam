"""Verify a marker_validation archive and reproduce tables from compact records."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

if __package__:
    from . import _harness as H
    from .marker_validation import ARMS, CELLS
    from .retrospective_summary import matched, resampling
else:
    import _harness as H
    from marker_validation import ARMS, CELLS
    from retrospective_summary import matched, resampling

ALPHAS = (.01, .001, .0001)
STRATA = ("A", "similar", "B")
NOISE = ("equal", "higher_A", "higher_B")


def compress(p, strata, null, target, mixed):
    """Keep stratum counts, and all values needed to refit mixed-null cutoffs."""
    if p.shape != strata.shape or not np.all((p > 0) & (p <= 1)):
        raise ValueError("invalid p-values")
    take = null if mixed else np.ones_like(null)
    codes = 1-strata[take]
    values = p[take]
    row = dict(n=np.bincount(codes, minlength=3).tolist(),
               hits=[np.bincount(codes[values < a], minlength=3).tolist() for a in ALPHAS])
    if mixed:
        # Split slots at a tied boundary equally, as in retrospective_summary.
        cut = np.partition(p, 31)[31]
        share = (32 - (p < cut).sum()) / (p == cut).sum()
        top = (p[target] < cut).sum() + share * (p[target] == cut).sum()
        row.update(target=p[target].tolist(), top=float(top), tail=values[values < .01].tolist())
    return row


def verify(rows, cells=CELLS):
    indices, seen = {}, set()
    for r in rows:
        key = r["cell"], r["rep"]
        if "error" in r or key in indices or set(r["arms"]) != set(ARMS):
            raise ValueError(f"{key} failed, incomplete or duplicated")
        if key[0] != "pc":
            if r["input_sha256"] in seen:
                raise ValueError(f"{key} reused a panel")
            seen.add(r["input_sha256"])
        indices[key] = r["input_sha256"]
    if set(indices) != {(c, i) for c, n in cells.items() for i in range(n)}:
        raise ValueError("incomplete or unexpected panel set")
    for i in range(cells.get("pc", 0)):
        if indices["continuous", i] != indices["pc", i]:
            raise ValueError("unpaired PC comparison")


def records(raw):
    meta = json.loads((raw / "manifest.json").read_text())
    if H.digest(raw / "strata.npy") != meta["strata"]:
        raise ValueError("strata hash mismatch")
    strata = np.load(raw / "strata.npy")
    rows = [json.loads(s) for s in (raw / "ledger.jsonl").read_text().splitlines()]
    verify(rows)
    for row in rows:
        cell, rep = row["cell"], row["rep"]
        path = raw / "runs" / f"{cell}-{rep:03d}.npz"
        if H.digest(path) != row["output_sha256"]:
            raise ValueError(f"{path} hash mismatch")
        with np.load(path) as data:
            null, target = data["null"], data["target"]
            traits = 3 if cell in ("pc", "persistent") else 6
            if (null.shape != (6144,) or null.dtype != bool or null.sum() != 2048
                    or target.shape != (32,) or len(np.unique(target)) != 32
                    or null[target].any() or any(data[a].shape != (traits, 6144) for a in ARMS)):
                raise ValueError(f"{path} invalid nulls, targets or shape")
            row["results"] = {a: [compress(p, strata, null, target, k >= 3)
                                  for k, p in enumerate(data[a])] for a in ARMS}
        yield row


def calibration(rows, info):
    sizes = np.array([r["n"] for r in rows])
    counts = np.array([r["hits"] for r in rows])
    if np.any(sizes <= 0):
        raise ValueError("empty reference stratum")
    for i, alpha in enumerate(ALPHAS):
        for j, name in enumerate((*STRATA, "all")):
            n, hits = ((sizes[:, j], counts[:, i, j]) if j < 3 else
                       (sizes.sum(axis=1), counts[:, i].sum(axis=1)))
            frac = hits/n
            mean = frac.mean()
            se = frac.std(ddof=1) / np.sqrt(len(frac))
            width = se * t.ppf(.975, len(frac)-1)
            yield dict(**info, stratum=name, alpha=alpha, tests=n.sum(), hits=hits.sum(),
                       rate=mean, se=se, low=mean-width, high=mean+width)


def estimate(label, values):
    low, high = np.quantile(values[1:], [.025, .975])
    return {label: values[0], label+"_low": low, label+"_high": high}


def tables(rows):
    verify(rows)
    rates, power = [], []
    for cell, n in CELLS.items():
        subset = sorted([r for r in rows if r["cell"] == cell], key=lambda r: r["rep"])
        weights = resampling(n)
        for k in range(len(subset[0]["results"]["marker"])):
            scores = {}
            for arm in ARMS:
                info = dict(cell=cell, panels=n, architecture="mixed" if k >= 3 else "null",
                            variance=NOISE[k % 3], arm=arm)
                data = [r["results"][arm][k] for r in subset]
                rates.extend(calibration(data, info))
                if k < 3:
                    continue
                targets = np.array([d["target"] for d in data])
                tails = [np.array(d["tail"]) for d in data]
                result = matched(tails, targets, 2048, weights)
                scores[arm] = result[:, 1]
                row = dict(**info, targets=targets.size, bonferroni=(targets < .05/6144).mean(),
                           top32=np.mean([d["top"] for d in data])/32,
                           **estimate("matched_null", result[:, 0]), **estimate("power", result[:, 1]))
                if arm == "marker":
                    for ref in ARMS[:2]:
                        row.update(estimate("vs_"+ref, scores[arm]-scores[ref]))
                power.append(row)
    return rates, power


def summarize(path):
    compact = path / "panels.jsonl.gz"
    if not compact.exists():
        rows = list(records(path))
        with gzip.open(compact, "xt") as file:
            for row in rows:
                print(json.dumps(row, separators=(",", ":")), file=file)
    else:
        with gzip.open(compact, "rt") as file:
            rows = [json.loads(line) for line in file]
    rates, power = tables(rows)
    H.write_csv(path / "calibration.csv", rates)
    H.write_csv(path / "power.csv", power)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    summarize(parser.parse_args().path)
