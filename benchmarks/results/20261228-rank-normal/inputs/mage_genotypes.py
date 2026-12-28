import os,csv,gzip,numpy as np,time,hashlib
from pathlib import Path
V,R=map(Path,(os.environ['V'],os.environ['R']))
def sha(f):
    with open(f,'rb') as h: return hashlib.file_digest(h,'sha256').hexdigest()
t=time.time()
rng=np.random.default_rng(744106)
def meta(file):
    return list(csv.DictReader(open(V/file),delimiter='\t'))
mm={r['sample_coriellID']:r for r in meta('sample.tsv')}
columns=next(csv.reader(open(V/'allcounts.csv')))[1:]
assert set(mm)==set(columns) and len(mm)==len(columns)==731
keep=[i for i,k in enumerate(columns) if mm[k]['sample_kgpID'] not in ['HG00237','NA11919']]
m=[mm[columns[i]] for i in keep]
ids=np.array([i['sample_kgpID'] for i in m])
n=len(ids)
panel=next(R.glob('*.panel'))
p={a[0]:a[1:4] for a in map(str.split,open(panel))}
assert n==len(set(ids))==729 and all([i['population'],i['continentalGroup'],dict(XX='female',XY='male')[i['sex']]]==p[i['sample_kgpID']] for i in m)
cont=np.array([i['continentalGroup'] for i in m])
sex=np.array([i['sex']=='XY' for i in m])
batch=np.zeros((n,17))
for row in meta('library.tsv'):
    batch[ids==row['sample_kgpID'],int(row['batch'])-1]+=int(row['numReads'])
batch/=batch.sum(1,keepdims=True)
groups,a,sz=np.unique(cont,return_counts=True,return_inverse=True)
print('n,groups,sizes,panel',n,groups,sz,sha(panel),flush=True)
rows=[]; gt=[]
for c in [21,22]:
    vcf=next(R.glob(f'ALL.chr{c}.*vcf.gz'))
    print(c,sha(vcf),flush=True)
    with gzip.open(vcf,'rb') as f:
        for line in f:
            if line.startswith(b'#CHROM'):
                samples=line.decode().split()[9:]
                break
        assert set(samples)==set(p)-{'sample'} and len(samples)==2504
        ix=np.array([samples.index(k) for k in ids])*4
        h=np.stack([ix,ix+2],axis=1).ravel()
        prev=0
        pick=rng.random(2000000)<.09
        for j,line in enumerate(f):
            if not pick[j]:continue
            chrom,bp,rs,ref,alt,_,status,info,fmt,gts=line.split(b'\t',9)
            if (status!=b'PASS' or fmt!=b'GT' or ref not in (b'A',b'C',b'G',b'T')
                or alt not in (b'A',b'C',b'G',b'T') or b'VT=SNP' not in info or int(bp)==prev):continue
            prev=int(bp)
            g=np.frombuffer(gts,dtype='u1')
            if len(g)!=4*len(samples):continue
            x=g[h]-48
            if x.max()>1 or not (g[ix+1]==124).all():continue
            z=x[::2]+x[1::2]
            s=int(z.sum())
            if s==0 or s==2*n:continue
            gt.append(z if s<=n else 2-z)
            rows.append((c,prev,rs.decode(),ref.decode(),alt.decode(),int(s>n)))
    print('read',j+1,'cum eligible',len(gt),time.time()-t,flush=True)
G=np.stack(gt); del gt
mac=G.sum(axis=1)
mb=np.select([mac==1,mac<=5,mac<=20,mac<.1*n],[0,1,2,3],default=4)
print('candidates',np.bincount(mb))
# A globally weak-LD score panel. Interleave the five lists to avoid favoring a MAC range.
order=[iter(rng.permutation(np.flatnonzero(mb==k))) for k in range(5)]
def unit(x):
    y=x.astype(float); y-=y.mean(axis=-1,keepdims=True)
    return y/np.linalg.norm(y,axis=-1,keepdims=True)
chosen=[]; X=np.empty((1200,n))
for cycle in range(192):
    for k in rng.permutation(5):
        for i in order[k]:
            x=unit(G[i])
            if ((X[:len(chosen)]@x)**2<.2).all():
                X[len(chosen)]=x; chosen.append(i);break
        else: raise ValueError(k)
print('max test r2',np.max((X[:len(chosen)]@X[:len(chosen)].T-np.eye(len(chosen)))**2))
# Random common SNP per 8 kb bin, remove within 500kb r2 >= .15 and avoid exact test loci
pool=np.flatnonzero(mb==4)
exclude=set(chosen)
bins={}
for i in rng.permutation(pool):
    c,bp=rows[i][:2]
    if i not in exclude: bins[(c,bp//8000)]=i
pc=[]; Z=np.empty((len(bins),n)); a0=0
for key,i in sorted(bins.items()):
    x=unit(G[i]); c,bp=rows[i][:2]
    while a0<len(pc) and (rows[pc[a0]][0]!=c or rows[pc[a0]][1]<bp-500000):a0+=1
    if ((Z[a0:len(pc)]@x)**2<.15).all():
        Z[len(pc)]=x; pc.append(i)
Z=Z[:len(pc)]
lam,U=np.linalg.eigh(Z.T@Z)
PC=U[:,-5:][:,::-1]
print('n PCs SNPs',len(pc),'variance fractions',lam[-5:][::-1]/lam.sum())
g=G[chosen]
v=np.array([g[:,a==k].var(axis=1,ddof=1) for k in range(5)]).T
vafr=v[:,0]
vother=(v[:,1:]@(sz[1:]-1))/(sz[1:]-1).sum()
d=(vafr-vother)/(vafr+vother)
higher=np.select([d>=.3,d<=-.3],[1,-1],default=0)
print('direction non-AFR / similar / AFR',np.array([np.bincount(1+higher[mb[chosen]==k],minlength=3) for k in range(5)]))
print('test chromosome counts',np.unique([rows[i][0] for i in chosen],return_counts=True))
np.savez('genotypes.npz',ids=ids,keep=keep,cont=cont,groups=groups,a=a,sz=sz,batch=batch,sex=sex,PC=PC,G=g,markers=np.array([rows[i] for i in chosen]),pcmarkers=np.array([rows[i] for i in pc]),pcG=G[pc],mac=mac[chosen],mb=mb[chosen],v=v,higher=higher,contrast=d)
print(time.time()-t)
