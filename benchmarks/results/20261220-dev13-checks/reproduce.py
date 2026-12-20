"""Paired synthetic checks for the 20 December supplement. Run from the repository root."""
from collections import Counter
import csv
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy import stats

import mixmogam
from mixmogam import Genotypes, gwas

M = 960


def panel(seed, linked):
    """Eight target blocks, two per quarter. In the linked design 80 other blocks carry effects."""
    rng = np.random.default_rng(seed)
    n = 384
    ancestry = np.repeat([-1., 1.], n // 2)
    f = rng.uniform(.12, .48, M)
    if linked:
        p = f + ancestry[:, None] * rng.uniform(-.08, .08, M)
        G = np.zeros((n, M), np.int8)
        for _ in range(2):
            h = rng.random(p.shape) < p
            G += np.where(rng.random(p.shape) < .70, h[:, ::5].repeat(5, axis=1), h)
    else:
        G = rng.binomial(2, f, (n, M)).astype(np.int8)
    blocks = np.concatenate([rng.choice(48, 2, replace=False) + 48*k for k in range(4)])
    targets = blocks*5 + rng.integers(5, size=8)
    background = rng.choice(np.setdiff1d(np.arange(M//5), blocks), 80, replace=False) if linked else np.array([], int)
    other = background*5 + rng.integers(5, size=len(background))
    null = ~np.isin(np.arange(M)//5, np.r_[blocks, background])
    z = G.astype(float)
    for part in np.split(z, 2 if linked else 1):
        part -= part.mean(0)
    z /= z.std(0)
    noise = rng.standard_normal(n)
    signal = z[:, targets] @ rng.choice([-1., 1.], 8) * np.sqrt(.038)
    rem = 1 - .038*8
    if linked:
        signal += z[:, other] @ rng.choice([-1., 1.], 80) * np.sqrt(.20/80)
        rem -= .20
    y = (ancestry*.7 if linked else 0) + signal + noise*np.sqrt(rem)
    return G, ancestry[:, None] if linked else None, y, targets, null


def scan(y, gt, X, method):
    fit = gwas(y, gt, X, method=method)
    if not np.isfinite(fit.p).all() or any(
        not np.all(fit.extra.get(k, True)) for k in ('cv_converged', 'loco_converged')
    ):
        raise RuntimeError(f"Incomplete {method} scan")
    return fit


def matched_rows():
    for linked in (False, True):
        for seed in range(128):
            G, X, y, targets, null = panel(seed, linked)
            gt = Genotypes(np.asfortranarray(G), chromosome=np.repeat(np.arange(1, 5), M//4),
                           position=10000*(np.arange(M) % (M//4) + 1))
            for method in ('bolt', 'hratt'):
                p = scan(y, gt, X, method).p
                # Retain enough null order statistics to re-estimate every bootstrap cutoff.
                yield dict(design='linked' if linked else 'independent', seed=seed, method=method,
                           n_null=int(null.sum()), tail=' '.join(map(str, p[null & (p < .02)])),
                           targets=' '.join(map(str, p[targets])))


def rates(rows, weights):
    """Fit the cutoff on even panels, score odd ones, then swap. Row zero is the observed sample."""
    assert [int(r['seed']) for r in rows] == list(range(128))
    n, = {int(r['n_null']) for r in rows}
    null = [np.fromstring(r['tail'], sep=' ') for r in rows]
    target = np.array([np.fromstring(r['targets'], sep=' ') for r in rows])
    assert target.shape == (128, 8)
    detection = np.zeros(len(weights))
    rejection = 0.
    for k in (0, 1):
        train = np.arange(k, 128, 2)
        test = np.arange(1-k, 128, 2)
        p = np.concatenate([null[i] for i in train])
        idx = np.repeat(train, [len(null[i]) for i in train])
        order = p.argsort()
        cum = np.cumsum(weights[:, idx[order]], axis=1)
        rank = round(64*n*.001)
        if np.any(cum[:, -1] <= rank):
            raise ValueError("Insufficient stored null tail")
        cutoff = p[order[np.argmax(cum > rank, axis=1)]]
        hits = (target[None, test, :] < cutoff[:, None, None]).sum(axis=2)
        detection += np.sum(weights[:, test]*hits, axis=1)/(128*8)
        rejection += sum((null[i] < cutoff[0]).sum() for i in test)/(128*n)
    return detection, rejection


def clustered(seed, groups):
    """Sibling pairs share parental haplotypes by block. Targets occupy the last group or last three."""
    rng = np.random.default_rng(seed)
    n = 320
    a = np.repeat([-1., 1.], n//2)
    p = rng.uniform(.12, .48, M) + a[::2, None]*rng.uniform(-.08, .08, M)

    def haplotype():
        h = rng.random(p.shape) < p
        return np.where(rng.random(p.shape) < .70, h[:, ::4].repeat(4, axis=1), h)

    G = np.zeros((n, M), np.int8)
    for _ in range(2):
        G += np.where((rng.random((n, M//4)) < .5).repeat(4, axis=1),
                      haplotype().repeat(2, axis=0), haplotype().repeat(2, axis=0))
    start = np.searchsorted(groups, 4 if groups.max() == 4 else 20)//4
    b = rng.choice(np.arange(start, M//4), 8, replace=False)
    bg = rng.choice(np.setdiff1d(np.arange(M//4), b), 12, replace=False)
    j = np.r_[b, bg]*4 + rng.integers(4, size=20)
    z = G[:, j].astype(float)
    for part in np.split(z, 2):
        part -= part.mean(0)
    z /= z.std(0)
    beta = np.sqrt(np.repeat([.038, .20/12], [8, 12])) * rng.choice([-1., 1.], 20)
    y = a*.7 + z@beta + np.sqrt(.496)*rng.normal(size=n)
    return G, a[:, None], y, j[:8], ~np.isin(np.arange(M)//4, np.r_[b, bg])


def scale_rows():
    with np.load(Path(mixmogam.__file__).parent/'data/hm3_ldpred3.npz') as data:
        counts = np.bincount(data['chr'])[1:23]
    edges = np.rint(np.r_[0, np.cumsum(counts)]/counts.sum()*(M//4)).astype(int)
    layouts = {'four': np.repeat(np.arange(1, 5), [480, 240, 160, 80]),
               'hm3': np.repeat(np.arange(1, 23), np.diff(edges)*4)}
    for seed in range(256, 384):
        panel_data = panel(seed, True)
        for size in (2, 4, 16):
            groups = np.repeat(np.arange(1, size+1), M//size)
            yield from scale_panel(f'equal{size}', seed, groups, panel_data, False)
    for name, groups in layouts.items():
        first = 800 if name == 'four' else 1000
        for seed in range(first, first+64):
            yield from scale_panel(name, seed, groups, clustered(seed, groups), True)


def scale_panel(layout, seed, groups, data, refit):
    G, X, y, targets, null = data
    gt = Genotypes(np.asfortranarray(G), chromosome=groups, position=np.arange(M)+1)
    fit = scan(y, gt, X, 'bolt-inf')
    c, alt = (fit.extra[key] for key in ('calibration_constant', 'calibration_omitted'))
    tests = {'standard': fit.p, 'sensitivity': stats.chi2.sf(fit.f_stat*c/alt, 1)}
    if refit:
        tests['exact'] = scan(y, gt, X, 'exact').p
    for method, p in tests.items():
        yield dict(layout=layout, seed=seed, method=method, n_null=int(null.sum()),
                   false=int((p[null] < .01).sum()), detected=int((p[targets] < .05/M).sum()))


def summarize(directory):
    with (directory/'matched.csv').open() as f:
        matched = list(csv.DictReader(f))
    with (directory/'scale.csv').open() as f:
        scale = list(csv.DictReader(f))
    assert len(matched) == 512 and len(scale) == 1152
    rng = np.random.default_rng(9541)
    weights = np.ones((2001, 128), dtype=int)
    for k in (0, 1):
        weights[1:, k::2] = rng.multinomial(64, np.ones(64)/64, size=2000)
    output = {}
    for design in ('independent', 'linked'):
        trials = output[design] = {}
        estimates = {}
        for method in ('bolt', 'hratt'):
            rows = [r for r in matched if r['design'] == design and r['method'] == method]
            estimates[method], fpr = rates(rows, weights)
            trials[method] = dict(detection=estimates[method][0], rejection=fpr)
        delta = estimates['bolt'] - estimates['hratt']
        trials.update(difference=delta[0], interval=np.quantile(delta[1:], [.025, .975]).tolist())
    for name in ('equal2', 'equal4', 'equal16', 'four', 'hm3'):
        trials = output[name] = {}
        methods = ['standard', 'sensitivity']
        if not name.startswith('equal'):
            methods.append('exact')
        for method in methods:
            rows = [r for r in scale if r['layout'] == name and r['method'] == method]
            seeds = [int(r['seed']) for r in rows]
            fpr = np.array([int(r['false'])/int(r['n_null']) for r in rows])
            hits = np.array([int(r['detected'])/8 for r in rows])
            if method == 'standard':
                assert len(set(seeds)) == len(rows) == (128 if name.startswith('equal') else 64)
                reference, ids = hits, seeds
            assert ids == seeds
            delta = hits - reference
            trials[method] = dict(rejection=fpr.mean(), rejection_se=stats.sem(fpr), detection=hits.mean(),
                                  difference=delta.mean(), difference_se=stats.sem(delta))
    return output


if __name__ == '__main__':
    out = Path(sys.argv[1])
    if not out.exists():
        out.mkdir()
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter('always')
            for name, rows in [('matched', matched_rows()), ('scale', scale_rows())]:
                with (out/f'{name}.csv').open('w', newline='') as f:
                    writer = None
                    for row in rows:
                        if writer is None:
                            writer = csv.DictWriter(f, fieldnames=row, lineterminator='\n')
                            writer.writeheader()
                        writer.writerow(row)
            counts = Counter(re.sub(r"[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?", "#", str(w.message))
                             for w in messages)
            print(json.dumps(counts, indent=2), file=sys.stderr)
    print(json.dumps(summarize(out), indent=2, allow_nan=False))
