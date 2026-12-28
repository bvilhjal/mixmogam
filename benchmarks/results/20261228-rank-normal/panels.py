"""Simulated pedigrees from paired empirical reference strands. No actual phenotypes."""
import numpy as np
from marker_panels import _block

TRAITS=('equal','highA','highB','t5','mixed')
BINS=('singleton','2-5','6-20','21-40','41-204','common')
TARGET=(0,1,2,3,5)

def reference(root):
    with np.load(root/'ref.npz') as data:
        a,pos=data['h'],data['positions']
    b=np.load(root/'other.npy')
    return (a,b),pos

def draw(root,layout,index):
    source,pos=reference(root)
    idx=('continuous','discrete').index(layout)
    founder,*streams=np.random.SeedSequence([20261228, 93274, idx, index]).spawn(7)
    noise,mix,heavy,effects,axis,covar=map(np.random.default_rng,streams)
    p=_block(source,pos,layout,founder,0.)
    G,q,i,j=p['G'],p['ancestry'],p['i'],p['j']
    n,m=G.shape
    assert np.array_equal(q[i],q[j]) and len(i)==512
    a,b=[h.mean(axis=1).ravel() for h in source]
    va,vb=a*(1-a),b*(1-b)
    contrast=(va-vb)/(va+vb)
    mac=G.sum(axis=0)
    flip=mac>n
    mac[flip]=2*n-mac[flip]
    # Count distinct independent carrier families including individual singletons.
    minor=G.copy()
    minor[:,flip]=2-minor[:,flip]
    families=(minor>0).sum(axis=0)-((minor[i]>0)&(minor[j]>0)).sum(axis=0)
    bins=np.searchsorted([1,5,20,40,204],mac)
    bins[mac==0]=-1
    # Reserve 32 independent null windows before observing which targets exist.
    windows=effects.permutation(96)
    null=np.isin(p['window'],windows[:32])
    allowed=~null.copy()
    targets=[]
    for group in TARGET:
        for _ in range(8):
            eligible=np.flatnonzero(allowed & (bins==group))
            if not len(eligible):raise ValueError(f'no candidate {group} left')
            site=effects.choice(eligible)
            targets.append(site)
            allowed[p['window']==p['window'][site]]=False
    targets=np.array(targets)
    bg=np.concatenate([effects.choice(np.flatnonzero((p['window']==w)&(bins==5)),4,replace=False)
                       for w in np.unique(p['window'][allowed])])
    assert len(bg)==96 and not null[np.r_[targets,bg]].any()
    signal=np.zeros(n)
    for sites,s,standardize in [(targets[:32],.7,False),(targets[32:],np.sqrt(.005),True),
                                 (bg,np.sqrt(.25/96),True)]:
        Z=minor[:,sites].astype(float)
        Z-=Z.mean(axis=0)
        if standardize:Z/=Z.std(axis=0)
        signal+=Z @ effects.choice([-s,s],len(sites))
    x=covar.normal(size=n)
    mean=.5*x+.6*(1-2*q)
    def errors(rng,tail=False):
        shared=rng.normal(size=n)
        shared[j]=shared[i]
        e=(rng.standard_t(5,size=n)*np.sqrt(.6)) if tail else rng.normal(size=n)
        return np.sqrt(.2)*shared + np.sqrt(.8)*e
    z=errors(noise)
    A=np.sqrt(1.6-1.2*q)
    B=np.sqrt(.4+1.2*q)
    Y=mean[:,None]+np.column_stack((z,A*z,B*z,A*errors(heavy,True),signal+np.sqrt(.6)*A*errors(mix)))
    u=axis.normal(size=n)
    u[j]=u[i]
    if layout=='continuous':
        axes={'true':q,'r50':q+u/np.sqrt(12),'r10':q+3*u/np.sqrt(12)}
    else:
        corruption=axis.random(n)
        corruption[j]=corruption[i]
        axes={'true':q,'flip10':np.where(corruption<.1,1-q,q),
                        'flip20':np.where(corruption<.2,1-q,q)}
    return dict(**p,axes=axes,Y=Y,x=x,mac=mac,bins=bins,contrast=contrast,families=families,
                null=null,targets=targets,bg=bg,signal=signal)
