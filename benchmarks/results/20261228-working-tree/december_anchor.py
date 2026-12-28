"""Cross-check all 384 fits against the intervening 16 December run."""
import csv
import sys
from pathlib import Path
import numpy as np
from check_runs import digest, load, write

current, anchor, dest = map(Path, sys.argv[1:])
assert __debug__
assert load(current/'environment.json')['ldak_sha256'] == load(anchor/'environment.json')['ldak_sha256']
for name,sha in load(current/'rerun.json')['reused_sha256'].items():
    if not name.endswith('export_check.json'):
        assert digest(anchor/name) == sha == digest(current/name),name

with (anchor/'replicates.csv').open() as f:
    rows = [r for r in csv.DictReader(f) if r['stratum']=='all']
out = []
for r in rows:
    case = Path(f"rho{float(r['rho']):g}_fst{float(r['fst']):g}_rep{int(r['rep']):02d}") / (r['cell']+'_'+r['trait'])
    file = case / (r['method']+'.npz')
    with np.load(current/file) as a, np.load(anchor/file) as b:
        np.testing.assert_array_equal(a['variant_ids'], b['variant_ids'])
        p,q = a['p'], b['p']
        assert np.all((0 <= p) & (p <= 1) & (0 <= q) & (q <= 1))
        assert np.array_equal(p==0,q==0)
        valid = p > 0
        out.append(dict(path=str(file), method=r['method'], archive_sha256=digest(anchor/file),
                        identical=np.array_equal(p,q), max_abs_delta=np.abs(p-q).max(),
                        max_log10p=np.abs(np.log10(p[valid])-np.log10(q[valid])).max(),
                        changed_calls=np.sum((p < .05/p.size)!=(q < .05/p.size)),
                        changes_at_01=np.sum((p < .01)!=(q < .01))))
assert len(set(r['path'] for r in out)) == len(out) == 384
write(dest,'december-parity.csv',out)
for method in sorted({r['method'] for r in out}):
    matches = [r for r in out if r['method']==method]
    print(method, sum(r['identical'] for r in matches),max(r['max_abs_delta'] for r in matches),
          max(r['max_log10p'] for r in matches),sum(r['changed_calls'] for r in matches),
          sum(r['changes_at_01'] for r in matches))
