import os,gzip,hashlib,time
from pathlib import Path
import numpy as np
from collections import defaultdict
V=Path(os.environ['V'])
t=time.time()
f=V/'gencode.v38.annotation.gtf.gz'
for path in sorted([f,*[V/k for k in ['allcounts.csv','sample.tsv','library.tsv','record.json','tail.bin','trends.README']]]):
    with open(path,'rb') as h: print(path.name,path.stat().st_size,hashlib.file_digest(h,'sha256').hexdigest())
# Gene length is the number of distinct exonic bases in the union across transcripts.
ex=defaultdict(set); chrom={}
with gzip.open(f,'rb') as h:
    for s in h:
        if s.startswith(b'#'):continue
        row=s.split(b'\t',8)
        if row[2]!=b'exon':continue
        gid=row[8].split(b'"',2)[1]
        chrom[gid]=row[0].decode()[3:]
        ex[gid].add((int(row[3]),int(row[4])))
def length(exons):
    prev=0; L=0
    for start,end in sorted(exons):
        L+=max(0,end-max(prev,start-1));prev=max(prev,end)
    return L
L={k:length(v) for k,v in ex.items()}
del ex
print('Lengths',len(L),time.time()-t)
with np.load('genotypes.npz') as data:keep=data['keep']
ids=[]; rates=[]; missing=[]
with open(V/'allcounts.csv','rb') as h:
    next(h)
    for line in h:
        gid,count=line.split(b',',1)
        if gid not in L:
            missing.append(gid)
            continue
        x=np.fromstring(count,dtype=np.float64,sep=',')
        assert len(x)==731 and x.min()>=0 and np.isfinite(x).all()
        ids.append(gid); rates.append(x[keep]/L[gid])
print('matched',len(ids),'missing',len(missing),missing[:5])
assert len(ids)==len(set(ids)) and len(missing)<200
y=np.stack(rates)
del rates
y*=1e6/y.sum(0)
assert np.allclose(y.sum(0),1e6)
auto=np.isin([chrom[k] for k in ids],list(map(str,range(1,21))))
ok=auto&((y>=1).mean(1)>=.8)
print('genes on 1..20',auto.sum(),'eligible',ok.sum(),'TPM>=1 in at least 80%')
np.savez('expression.npz',tpm=y[ok],length=np.array([L[k] for k in ids])[ok],gene=np.array(ids,dtype=str)[ok],chrom=np.array([chrom[k] for k in ids])[ok],total=y.sum(0))
print(time.time()-t)
