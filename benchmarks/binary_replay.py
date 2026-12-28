"""Known-truth check of the binary step 2 changes. See december_replay_plan.md."""
from __future__ import annotations

import hashlib
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.stats import hypergeom

N, M, D, REPS = 1200, 800, 60, 32


def panel(rep, structured):
    """Use a separate stream per draw, keeping every draw paired across revisions."""
    root = np.random.SeedSequence([20261228, rep, int(structured)])
    freq, calls, target, env, mask, rare = map(np.random.default_rng, root.spawn(6))
    p = freq.uniform(.18, .45, 2*M)
    if structured:
        f = freq.beta(49*p, 49*(1-p), (2, 2*M))
        p = f[(np.arange(N) < N//10).astype(int)]
    G = calls.binomial(2, p, (N, 2*M)).astype(np.int8)
    model, common = np.split(G, 2, axis=1)
    j = np.arange(0, M, M//8) + target.integers(M//8, size=8)
    z = common[:, j].astype(float)
    z = (z - z.mean(0)) / z.std(0)
    signal = z @ target.permutation([.2, -.2]*4)
    e = env.normal(size=N)

    def labels(x):
        return (x.argsort().argsort() >= N-D).astype(float)

    missing = common.copy()
    missing[mask.random(common.shape) < .01] = -1
    sparse = np.zeros((N, 64), dtype=np.int8)
    for i, count in enumerate(np.repeat([6, 12, 25, 40], 16)):
        sparse[rare.choice(N, count, replace=False), i] = 1
        if i % 2:
            sparse[mask.choice(N, 12, replace=False), i] = -1
    return model, common, missing, sparse, labels(e), labels(signal + np.sqrt(.68)*e), j


def conditional(G, y):
    """Sum the probability of allocations at least as far from the conditional mean."""
    n = (G >= 0).sum(0)
    d = (G >= 0).T @ y.astype(int)
    k = (G == 1).sum(0)
    obs = (G == 1).T @ y.astype(int)
    t = np.arange(k.max()+1)[:, None]
    far = np.abs(t*n - k*d) >= np.abs(obs*n - k*d)
    return (far * hypergeom.pmf(t, n, k, d)).sum(0)


def run(directory):
    import mixmogam as mm
    from _harness import power_state, save_json, write_csv
    directory.mkdir(parents=True)
    save_json(directory/'environment.json', dict(power=power_state(), source=mm.__file__,
              python=sys.executable, command=sys.argv, version=mm.__version__))
    rows, results = [], {}
    for structured in (False, True):
        for rep in range(REPS):
            data = panel(rep, structured)
            digest = hashlib.sha256()
            for a in data:
                digest.update(a.tobytes())
            model, common, missing, sparse, null, mixed, j = data
            def genotypes(a):
                return mm.Genotypes(a, chromosome=1 + np.arange(a.shape[1])*8//a.shape[1])
            for trait, y in (('null', null), ('mixed', mixed)):
                with warnings.catch_warnings(record=True) as messages:
                    warnings.simplefilter('always')
                    fit = None
                    try:
                        fit = mm.hratt_step1(y, genotypes(model), trait='binary', random_state=0)
                    except (ValueError, RuntimeError, ArithmeticError) as exc:
                        reason = str(exc)
                    for kind, a in [('complete', common), ('missing', missing), ('sparse', sparse)]:
                        if trait == 'mixed' and kind == 'sparse':
                            continue
                        label = f'{int(structured)}_{rep}_{trait}_{kind}'
                        row = dict(structured=structured, replicate=rep, trait=trait, kind=kind,
                                   input_sha256=digest.hexdigest(), key=label, status='failed')
                        rows.append(row)
                        if fit is None:
                            row['error'] = reason
                            continue
                        try:
                            result = mm.hratt_step2(fit, genotypes(a))
                            p, x = result.p, result.extra
                            results[label] = p
                            if p.shape != (a.shape[1],) or not np.all((0 <= p) & (p <= 1)):
                                raise ValueError('incomplete or invalid probability vector')
                            flags = ('cv_converged', 'loco_converged', 'null_converged')
                            ok = all(np.all(x.get(k, True)) for k in flags)
                            row.update(status='ok' if ok else 'not_converged', n=p.size,
                                       z=fit.extra['structure']['z'], exact=x['n_exact'],
                                       approx=x['n_sparse_approx'], spa=x['n_spa'])
                            if trait == 'null':
                                row['rejection'] = np.mean(p < .01)
                            else:
                                row['detection'] = np.mean(p[j] < .05/M)
                            if kind == 'sparse':
                                oracle = conditional(a, y)
                                row.update(oracle_rejection=np.mean(oracle < .01),
                                           max_oracle_error=np.max(np.abs(oracle-p)))
                        except (ValueError, RuntimeError, ArithmeticError) as exc:
                            row.update(status='failed', error=str(exc))
                save_json(directory/f'{int(structured)}_{rep}_{trait}.json', [str(w.message) for w in messages])
            write_csv(directory/'panels.csv', rows)
            print(structured, rep, len(rows), flush=True)
    np.savez_compressed(directory/'p.npz', **results)
    return int(any(r['status'] != 'ok' for r in rows))


if __name__ == '__main__':
    sys.exit(run(Path(sys.argv[1])))
