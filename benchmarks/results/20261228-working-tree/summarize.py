"""Rebuild paired estimates from the compact records, without refitting a model."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import sem

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def write(out, filename, records):
    with (out/filename).open('x', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        w.writeheader()
        w.writerows(records)


def paired(groups, reference, field, prefix):
    """Report differences on the intersection. Never substitute zero for a missing fit."""
    a, b = groups, reference
    keys = sorted(a.keys() & b.keys())
    ans = {prefix+'_pairs': len(keys)}
    if keys:
        x = np.array([float(a[i][field]) for i in keys])
        y = np.array([float(b[i][field]) for i in keys])
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError(f'nonfinite {field}')
        for k, v in (('', x), ('_ref', y), ('_diff', x-y)):
            ans[prefix+k] = v.mean()
            ans[prefix+k+'_se'] = sem(v) if len(keys) > 1 else None
    return ans


def by_replicate(rows, key, expected):
    indexed = {int(r[key]): r for r in rows}
    if len(indexed) != len(rows) or set(indexed) != set(expected):
        raise ValueError(f'missing or duplicate {key}')
    return indexed


def detection():
    """Refit both null quantiles inside each paired bootstrap, including for FPR."""
    rng = np.random.default_rng(9541)
    w = np.ones((2001, 128), int)
    for k in (0, 1):
        w[1:, k::2] = rng.multinomial(64, np.full(64, 1/64), size=2000)
    data = read('dec20/matched.csv')
    if len(data) != 512:
        raise ValueError('incomplete matched run')
    for design in ('independent', 'linked'):
        out = dict(design=design, panels=128)
        est = {}
        for method in ('bolt', 'hratt'):
            rec = by_replicate([r for r in data if r['design']==design and r['method']==method], 'seed', range(128))
            n, = {int(r['n_null']) for r in rec.values()}
            tail = [np.array(r['tail'].split(), float) for r in map(rec.get, range(128))]
            hits = np.array([rec[i]['targets'].split() for i in range(128)], float)
            if hits.shape != (128,8) or not np.all((0 <= hits) & (hits <= 1)):
                raise ValueError('invalid target')
            rates = np.zeros((2, len(w)))
            for k in (0, 1):
                train, test = np.arange(k, 128, 2), np.arange(1-k, 128, 2)
                values = np.concatenate([tail[i] for i in train])
                if not np.all((0 <= values) & (values < .02)):
                    raise ValueError('invalid stored tail')
                ids = np.repeat(train, [len(tail[i]) for i in train])
                order = values.argsort()
                count = np.cumsum(w[:, ids[order]], axis=1)
                rank = round(64*n*.001)
                if np.any(count[:,-1] <= rank):
                    raise ValueError('stored tail too short')
                cutoff = values[order[(count > rank).argmax(1)]]
                for i in test:
                    rates[0] += w[:, i]*np.searchsorted(np.sort(hits[i]), cutoff)/(128*8)
                    rates[1] += w[:, i]*np.searchsorted(np.sort(tail[i]), cutoff)/(128*n)
            est[method] = rates
        for key, rates in [*est.items(), ('bolt_minus_hratt', est['bolt']-est['hratt'])]:
            for label, x in zip(('detection','rejection'), rates):
                name = f'{key}_{label}'
                out[name] = x[0]
                out[name+'_se'] = x[1:].std(ddof=1)
                out[name+'_lo'], out[name+'_hi'] = np.quantile(x[1:], [.025,.975])
        yield out


def calibration():
    data = read('dec20/scale.csv')
    if len(data) != 1152:
        raise ValueError('incomplete calibration run')
    for layout in ('equal2','equal4','equal16','four','hm3'):
        first = {'four':800,'hm3':1000}.get(layout,256)
        seeds = range(first, first + (128 if first==256 else 64))
        for method in (['standard','sensitivity'] + (['exact'] if first!=256 else [])):
            rows = by_replicate([r for r in data if r['layout']==layout and r['method']==method], 'seed',seeds)
            rates = {i:dict(rejection=int(r['false'])/int(r['n_null']), detection=int(r['detected'])/8)
                     for i,r in rows.items()}
            if method == 'standard':
                standard = rates
            out = dict(layout=layout,method=method)
            for metric in ('rejection','detection'):
                out.update(paired(rates, standard, metric, metric))
            yield out


def binary():
    a, b = [read('binary-'+arm+'.csv') for arm in ('after','before')]
    if len(a) != 320 or len(b) != 320:
        raise ValueError('incomplete binary run')
    for design in ('False','True'):
        for trait, metric in [('null','rejection'),('mixed','detection')]:
            def group(data, kind):
                return by_replicate([r for r in data if (r['structured'],r['trait'],r['kind']) ==
                                     (design,trait,kind)], 'replicate', range(32))
            for kind in (['complete','missing','sparse'] if trait=='null' else ['complete','missing']):
                new, old = group(a,kind), group(b,kind)
                for i in new:
                    if new[i]['input_sha256'] != old[i]['input_sha256'] or new[i]['key'] != old[i]['key']:
                        raise ValueError('unpaired binary panels')
                row = dict(structured=design, trait=trait, kind=kind, metric=metric)
                for label, records in [('before',old),('after',new)]:
                    row[label+'_ok'] = sum(r['status']=='ok' for r in records.values())
                    row[label+'_exact'] = sum(int(r['exact']) for r in records.values() if r['status']=='ok')
                ok = lambda g: {i:r for i,r in g.items() if r['status']=='ok'}
                row.update(paired(ok(new), ok(old), metric, 'revised'))
                if kind=='sparse':
                    if any(int(r['exact']) and float(r['z']) > 3 for r in ok(new).values()):
                        raise ValueError('structure guard failed')
                    errors = [float(r['max_oracle_error']) for r in ok(new).values() if int(r['exact'])]
                    if errors:
                        row['worst_exact_error'] = max(errors)
                        if max(errors) > 1e-8:
                            raise ValueError('conditional oracle disagreement')
                elif kind=='missing':
                    row.update(paired(ok(new), ok(group(a,'complete')),metric,'missing'))
                yield row


def external():
    data = read('kvik-panels.csv')
    if len(data) != 384:
        raise ValueError('incomplete quantitative comparison')
    cells = {(c,r,t) for c in ('unstructured','structured','confounded','confounded-pc')
             for r in (0,.8) for t in ('null','mixed')}
    if {(r['cell'],float(r['rho']),r['trait']) for r in data} != cells:
        raise ValueError('missing or unexpected scenario')
    for cell in sorted(cells):
        rows = [r for r in data if (r['cell'],float(r['rho']),r['trait'])==cell]
        groups = {k: by_replicate([r for r in rows if r['method']==k], 'rep',range(1,7))
                  for k in ('exact','bolt-inf','hratt','ldak-kvik')}
        for mode in ('returned','unflagged'):
            for method, records in groups.items():
                def subset(g):
                    return {i:r for i,r in g.items() if r['status']=='ok' and
                            (mode=='returned' or r['fit_status']=='ok')}
                a, b = subset(records), subset(groups['ldak-kvik'])
                row = dict(cell=cell[0],rho=cell[1],trait=cell[2],method=method,subset=mode)
                row.update(paired(a,b,'rejection_0.01','rejection'))
                if cell[2]=='mixed':
                    row.update(paired(a,b,'power_bonferroni','detection'))
                if mode == 'returned':
                    prior = {i: {'rejection_0.01':r['prior_rejection'], 'power_bonferroni':r['prior_detection']}
                             for i,r in a.items()}
                    row.update(paired(a,prior,'rejection_0.01','vs_archive_rejection'))
                    if cell[2]=='mixed':
                        row.update(paired(a,prior,'power_bonferroni','vs_archive_detection'))
                    if cell[0]=='confounded-pc':
                        unadjusted = by_replicate([r for r in data if r['cell']=='confounded' and
                            (float(r['rho']), r['trait'], r['method'])==(cell[1],cell[2],method)],'rep',range(1,7))
                        row.update(paired(a,subset(unadjusted),'rejection_0.01','pc_rejection'))
                        if cell[2]=='mixed':
                            row.update(paired(a,subset(unadjusted),'power_bonferroni','pc_detection'))
                yield row


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True)
    records = list(detection())
    anchor = json.loads((ROOT/'dec20/summary.json').read_text())
    for r in records:
        x = anchor[r['design']]
        np.testing.assert_allclose([r['bolt_minus_hratt_detection'+k] for k in ('','_lo','_hi')],
                                   [x['difference'], *x['interval']], atol=1e-14, rtol=0)
        for method in ('bolt','hratt'):
            for metric in ('rejection','detection'):
                np.testing.assert_allclose(r[method+'_'+metric],x[method][metric],atol=1e-14,rtol=0)
    write(dest,'detection.csv',records)
    layouts = list(calibration())
    for r in layouts:
        x = anchor[r['layout']][r['method']]
        for metric in ('rejection','rejection_se','detection'):
            np.testing.assert_allclose(r[metric],x[metric],atol=1e-14,rtol=0)
    write(dest,'calibration.csv',layouts)
    write(dest,'binary.csv',list(binary()))
    write(dest,'kvik.csv',list(external()))
