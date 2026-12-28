import json, sys, hashlib
from pathlib import Path
import numpy as np
import mixmogam, ldpred3
from mixmogam import Genotypes,twostep,_thin
assert Path(mixmogam.__file__).resolve().parents[1] == Path.cwd()
def public_thin(seed):
    # 120 independent pairs in separate 200-kb windows, four chromosomes.
    rng=np.random.default_rng(seed)
    n,m=1000,120
    a=rng.binomial(1,.35,(n,m,2))
    b=np.where(rng.random((n,m,2))<.74,a,rng.binomial(1,.35,(n,m,2)))
    g=np.stack((a.sum(axis=2),b.sum(axis=2)),axis=2).reshape(n,2*m).astype('i1')
    y=g[:,:32]@rng.normal(size=32)+rng.normal(size=n)
    for j in range(0,2*m,2):
        g[rng.choice(n,50,replace=False),j:j+2]=-1
    gt=Genotypes(g,chromosome=np.repeat([1,2,3,4],m//2),
                 position=np.repeat(np.arange(m)*200000,2)+np.tile([1,10],m))
    corr=np.array([np.corrcoef(g[g[:,j]>=0,j:j+2].T)[0,1]**2 for j in range(0,m*2,2)])
    oracle=np.flatnonzero(np.column_stack([np.ones(m,bool),corr<.5]).ravel())
    observed=_thin.thin_variants(gt)
    options=dict(method='hratt',model_snps_h2_check=False,heritability_method='he')
    auto=mixmogam.gwas(y,gt,model_snps='auto',**options)
    explicit=mixmogam.gwas(y,gt,model_snps=oracle,**options)
    np.testing.assert_array_equal(observed,auto.extra['model_snps']['indices'])
    return dict(seed=seed,inputs=identity(g,y),observed=observed.size,oracle=oracle.size,extra=np.setdiff1d(observed,oracle).tolist(),
                missing=np.setdiff1d(oracle,observed).tolist(),max_delta_p=float(abs(auto.p-explicit.p).max()),
                flags=[[ans.extra[k] for k in ('cv_converged','loco_converged')] for ans in [auto,explicit]])
def penalties(seed):
    rng=np.random.default_rng(seed)
    n,m=600,240
    mat=rng.binomial(2,rng.uniform(.08,.47,m),(n,m)).astype('i1')
    who=rng.choice(m,16,replace=False)
    score=mat[:,who]@rng.normal(size=16)
    y=score/score.std()+rng.normal(size=n)
    chr_=np.repeat([1,2,3,10],60)
    # Lexical chromosome file order, keeping positions and within-chromosome order unchanged.
    pos=np.tile(np.arange(60)*1000+1000,4)
    indices=np.arange(m)
    lex=np.argsort(chr_.astype(str),kind='stable')
    factors=rng.choice([.5,1.,2.],m,p=[.15,.7,.15])
    def make(order,string=False):
        return Genotypes(mat[:,order],chromosome=chr_[order].astype(str if string else int),
                         variant_ids=np.array([f'rs{j}' for j in order]),position=pos[order])
    def fit(order,pf=None,string=False):
        kwargs={} if pf is None else {'penalty_factors':pf}
        a=twostep.hratt(y,make(order,string),stage1='ldpred3-lassosum2',stage1_kwargs=kwargs,
                        heritability_method='he',random_state=8,alphas=(-.25,))
        assert a.extra['stage1']=='ldpred3-lassosum2'
        return a.p[np.argsort(order)],{k:a.extra.get(k) for k in ('cv_converged','loco_converged','h2','loco_refit')}
    base,r=fit(indices,factors)
    changed,t=fit(lex,factors[lex])
    fixed,_=fit(lex,factors)
    unweighted,_=fit(indices)
    unweighted_lex,_=fit(lex)
    # Typical numeric file order with text chromosome labels also reorders internally.
    string_sorted,_=fit(lex,factors[lex],True)
    string_natural,_=fit(indices,factors,True)
    diff=np.abs(base-changed)
    j=diff.argmax()
    o=dict(inputs=identity(mat,y,factors),seed=seed,n=n,m=m,ref=r,lex=t,worst=int(j),p=[base[j],changed[j]],max_delta=diff[j],
           delta_above_01=int((diff>.01).sum()),corrected_order_max=np.max(abs(fixed-base)),
           unweighted_max=np.max(abs(unweighted-unweighted_lex)),
           string_order_delta=np.max(abs(string_sorted-string_natural)))
    return o

def identity(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(a.tobytes())
    return h.hexdigest()
out=dict(package=mixmogam.__file__,ldpred3=ldpred3.__file__,version=ldpred3.__version__,thin=[],penalties=[])
for key,f,seeds in [('thin',public_thin,range(9071,9103)),('penalties',penalties,range(20))]:
    for seed in seeds:
        row=f(seed)
        out[key].append(row)
        Path(sys.argv[1]).write_text(json.dumps(out,indent=2,default=lambda x:x.item(),allow_nan=False)+'\n')
        print(key,seed,row.get('max_delta_p',row.get('max_delta')),flush=True)
