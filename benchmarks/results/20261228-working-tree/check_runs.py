"""Audit the raw focused runs and export aligned quantitative panel results."""
import collections
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from summarize import write
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from ldak_kvik_comparison import reference_diagnostics


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def verify_raw(raw, original):
    current = raw/'phensim'
    replay = load(current/'rerun.json')
    assert replay['reused'] == 'inputs only'
    assert load(current/'completion.json') == dict(successful_method_runs=384, failed_method_runs=0)
    env = load(current/'environment.json')
    assert env['ldak_sha256'] == load(original/'environment.json')['ldak_sha256']
    for path, key in replay['reused_sha256'].items():
        assert digest(original/path) == digest(current/path) == key, path
    with (current/'replicates.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['stratum']=='all']
    assert len(rows) == 384
    for r in rows:
        panel = Path(f"rho{float(r['rho']):g}_fst{float(r['fst']):g}_rep{int(r['rep']):02d}")
        case = panel / (r['cell']+'_'+r['trait'])
        method = r['method']
        path = case / (method+'.npz')
        config = load(current/case/'case.json')
        if r['cell']=='confounded-pc':
            assert digest(current/case/'phenotype.txt') == digest(current/panel/('confounded_'+r['trait'])/'phenotype.txt')
        assert r['status']=='ok' and int(r['n_tested'])==int(r['m'])==6000
        with np.load(current/path) as new, np.load(original/path) as old, np.load(current/panel/'truth.npz') as truth:
            p, q = new['p'], old['p']
            for record in (new, old):
                np.testing.assert_array_equal(record['variant_ids'],truth['variant_ids'])
            assert p.shape == q.shape == (6000,) and np.all((0 <= p) & (p <= 1) & (0 <= q) & (q <= 1))
            mixed = r['trait']=='mixed'
            null = truth['null_chromosome'] if mixed else np.ones(6000,bool)
            assert int(r['n_null']) == null.sum()
            assert float(r['rejection_0.01']) == np.mean(p[null] < .01)
            if mixed:
                ids = truth['causal']
                np.testing.assert_array_equal(ids, config['causal'])
                assert ids.size == 10 and not null[ids].any()
                assert float(r['power_bonferroni']) == np.mean(p[ids] < .05/p.size)
            else:
                assert not config['causal']
            positive = (p > 0) & (q > 0)
            r['prior_rejection'] = np.mean(q[null] < .01)
            r['prior_detection'] = np.mean(q[ids] < .05/p.size) if mixed else None
            r.update(identical=np.array_equal(p,q), changed_zeros=np.sum((p==0)!=(q==0)),
                     changed_calls=np.sum((p < .05/6000)!=(q < .05/6000)),
                     max_log10p=np.abs(np.log10(p[positive])-np.log10(q[positive])).max(),
                     fresh_sha256=digest(current/path), prior_sha256=digest(original/path))
            if method == 'ldak-kvik':
                assert r['identical'], path
                log = (current/case/'ldak-step1.log').read_text()
                # The launch version missed upper caps and repeated VB warnings.
                # Preserve the launch fields and audit the original logs.
                r['initial_fit_status'], r['initial_fit_issues'] = r['fit_status'], r['fit_issues']
                r.update(reference_diagnostics(log))
    return rows


def verify_binary(raw):
    def panels(arm):
        with (raw/f'binary-{arm}/panels.csv').open() as f:
            return list(csv.DictReader(f))
    a,b = panels('after'),panels('before')
    checks = collections.defaultdict(collections.Counter)
    with np.load(raw/'binary-before/p.npz') as old, np.load(raw/'binary-after/p.npz') as new:
        assert set(old) == set(new) == {r['key'] for r in a} == {r['key'] for r in b}
        for r in a:
            p,q = new[r['key']],old[r['key']]
            assert p.shape == q.shape == (int(r['n']),)
            assert np.all((0 <= p) & (p <= 1) & (0 <= q) & (q <= 1))
            v = checks[r['structured']+'_'+r['trait']+'_'+r['kind']]
            v.update(tests=p.size, panels=1, changed=int((p!=q).sum()),
                     calls_changed=int(np.sum((p < .05/p.size)!=(q < .05/p.size))),
                     changes_at_01=int(np.sum((p < .01)!=(q < .01))))
            v['max_abs_delta'] = max(v['max_abs_delta'], float(np.max(np.abs(p-q))))
    return checks


def verify_invariants(raw):
    old, new = [load(raw/f'invariants-{arm}.json') for arm in ('before','after')]
    for kind, seeds in [('thin',range(9071,9103)), ('penalties',range(20))]:
        for arm in (old,new):
            assert [r['seed'] for r in arm[kind]] == list(seeds)
        assert [r['inputs'] for r in old[kind]] == [r['inputs'] for r in new[kind]]
    assert all(not r['extra'] and not r['missing'] and r['max_delta_p']<=1e-10 for r in new['thin'])
    assert all(max(r['max_delta'], r['string_order_delta'])<1e-9 for r in new['penalties'])
    assert any(r['corrected_order_max'] > .01 for r in new['penalties'])
    return {k:dict(extra=sum(len(r['extra']) for r in v['thin']),
                   thin_max=max(r['max_delta_p'] for r in v['thin']),
                   numeric_max=max(r['max_delta'] for r in v['penalties']),
                   string_max=max(r['string_order_delta'] for r in v['penalties']),
                   negative_control=sum(r['corrected_order_max']>.01 for r in v['penalties']),
                   thin_flagged=sum(not np.all(r['flags']) for r in v['thin']),
                   penalty_flagged=sum(not all(r[m][f] for m in ['ref','lex'] for f in
                                      ['cv_converged','loco_converged']) for r in v['penalties']))
            for k,v in [('before',old), ('after',new)]}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active.')
    raw, original, dest = map(Path, sys.argv[1:])
    dest.mkdir(parents=True, exist_ok=True)
    records = verify_raw(raw,original)
    audit = dict(binary=verify_binary(raw), stage1=verify_invariants(raw))
    write(dest,'kvik-panels.csv',records)
    with (dest/'audit.json').open('x') as f:
        print(json.dumps(audit,indent=2),file=f)
