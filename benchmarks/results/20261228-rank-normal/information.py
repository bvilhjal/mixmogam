"""How much information rank_normal keeps, as the squared correlation of its result with the covariate-adjusted
Gaussian error that generated the trait. 2,000 people, 8 covariates (sex, a uniform score, six noise columns)."""
import csv, sys
import numpy as np
from mixmogam.phenotypes import rank_normal
N, REPEATS = 2000, 200


def adjusted(v, X):
    Z = np.column_stack([np.ones(len(X)), X])
    return v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]


def draw(rng, kind, size):
    sex, score = (rng.random(N) < .5) * 1., rng.uniform(size=N)
    X, e = np.column_stack([sex, score, rng.normal(size=(N, 6))]), rng.normal(size=N)
    if kind == 'sex differs by (SD)':
        y = e + size * sex
    elif kind == 'SD ratio between sexes':
        y = e * np.where(sex, size, 1)
    elif kind == 'lognormal, sexes differ by factor':
        y = np.exp(.8 * e + np.log(size) * sex)
    else:
        y = np.where(np.arange(N) == 7, size, e)
    return y, X, e


rows = []
for kind, sizes in (('sex differs by (SD)', (0, 1, 2, 3, 4)), ('SD ratio between sexes', (2, 4)),
                    ('lognormal, sexes differ by factor', (2, 7)), ('one person at (SD)', (10, 1e3, 1e6))):
    for size in sizes:
        rng = np.random.default_rng(np.random.SeedSequence([20261228, 7, int(size)]))
        raw, new, top = [], [], []
        for _ in range(REPEATS):
            y, X, e = draw(rng, kind, size)
            t, o = rank_normal(y, X), adjusted(e, X)
            keep = np.arange(N) != 7 if kind.startswith('one') else slice(None)
            raw.append(np.corrcoef(adjusted(y, X)[keep], o[keep])[0, 1] ** 2)
            new.append(np.corrcoef(t[keep], o[keep])[0, 1] ** 2)
            top.append(np.abs(t).max() / t.std())
        rows.append(dict(trait=kind, value=f'{size:g}', kept_raw=round(float(np.mean(raw)), 4), kept_transformed=round(float(np.mean(new)), 4), largest_value_sd=round(float(max(top)), 2)))
        print(rows[-1], flush=True)
with open(sys.argv[1], 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
