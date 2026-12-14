"""Z52b. Verify signed pair algebra under mixtures, imbalance and misspecification."""
import numpy as np
import pandas as pd
from . import microwave_balance_stats as b

SCENARIOS={
    'balanced':dict(skew=0.,gradient=0.),
    'imbalance':dict(gradient=0.),
    'coupled':dict(),
    'zero':dict(center=0.),
    'selection':dict(ref=(4,4,8,1)),
    'shape':dict(side_factor=1.5),
    'weak':dict(fraction=.07),
    'mimic':dict(center=0.,systematic=7.5),
}
STRATEGIES=['main','pooled','ordinary','diagonal','center','sides']
COUNT=1024


def skies(rng,draws,regions=128,size=32,fraction=.60,skew=.30,gradient=-2.,
          center=7.5,systematic=0.,ref=(2,2,4,1),side_factor=1.,noise=8.):
    """A linear one-axis derivative law, stored as G(d) = z[0] - z[1]*d."""
    cells=regions*draws
    shape=(cells,size)
    territory=rng.choice([-1.,1.],size=(cells,1))
    extra=rng.random(shape)<fraction
    sign=rng.random(shape)<(.5+skew*territory)
    p=np.array(ref,dtype=float)/sum(ref)
    group=np.where(extra,~sign,rng.choice(4,size=shape,p=p)).astype(int)
    # Center and additive sign-locked gradients have exactly the same measurement.
    lam=rng.uniform(.4,.6,size=shape)*np.where(group==2,side_factor,1.)
    common=territory*gradient+rng.normal(0.,noise,size=shape)
    s=np.where(group==1,-1.,1.)
    intercept=common+extra*s*lam*(center+systematic)
    slope=lam*s
    # A field has two possible evaluations with the same background gradient.
    binning=(group+4*np.arange(cells)[:,None]).ravel()
    def acc(x=None):
        vals=None if x is None else x.ravel()
        return np.bincount(binning,weights=vals,minlength=4*cells).reshape(cells,4,1).astype(float)
    count=acc()
    total=np.stack([acc(intercept),acc(slope)],axis=-1)
    minus=total[:,2:].copy()
    minus[...,1]*=-1.
    return count,total,minus


def estimate(tab,draws,kind):
    n,z,minus=tab
    if kind=='pooled':
        w=n[:,0]+n[:,1]-.8*n[:,2:].sum(axis=1)
        y=2.*(z[:,0]-z[:,1]-.4*(z[:,2:]-minus).sum(axis=1))
    elif kind in STRATEGIES:
        ref=dict(ordinary='plain',diagonal='main').get(kind,kind)
        w,y=b.local(n,z,minus,b.ALPHA[ref],'B' if kind=='ordinary' else 'all',kind=='diagonal')
    else:
        raise ValueError(kind)
    w=w.reshape(draws,-1)
    y=y.reshape(draws,-1,2)
    value=y.sum(axis=1,keepdims=True)
    d=w.sum(axis=1,keepdims=True)
    valid=((d-w)>1.e-8).all(axis=1)&(d[:,0]>1.e-8)
    k=np.concatenate([value,value-y],axis=1)
    valid&=(abs(k[...,1])>1.e-8).all(axis=1)
    root=np.divide(k[...,0],k[...,1],where=abs(k[...,1])>1.e-8,
                   out=np.full_like(k[...,0],np.nan))
    err=root[:,1:].std(axis=1)*np.sqrt(w.shape[1]-1.)
    return valid,root[:,0],err


def details(case,kind,rep,target):
    valid,x,err=np.concatenate(rep,axis=1)
    v=valid.astype(bool)
    d=x[v]-target
    lo,hi=np.quantile(x[v],[.025,.975])
    return dict(scenario=case,method=kind,draws=len(x),valid=v.sum(),
            target=target,mean=x[v].mean(),median=np.median(x[v]),bias=d.mean(),
            sd=x[v].std(ddof=1),mean_se=err[v].mean(),lo=lo,hi=hi,
            coverage=(abs(d)<=1.96*err[v]).mean(),outside=(abs(x[v])>15.).sum())


def simulate(case,draws=COUNT,seed=3214567):
    settings=SCENARIOS[case]
    strategy={k:[] for k in STRATEGIES}
    rng=np.random.default_rng(seed)
    for i in range(0,draws,32):
        chunk=min(draws-i,32)
        tab=skies(rng,chunk,**settings)
        for k,rep in strategy.items():
            rep.append(np.array(estimate(tab,chunk,k)))
    return [details(case,k,rep,settings.get('center',7.5)) for k,rep in strategy.items()]


if __name__=='__main__':
    rows=[v for k in SCENARIOS for v in simulate(k)]
    b.e.a.h.write('balance_sim',rows)
    print(pd.DataFrame(rows)[['scenario','method','valid','mean','median','bias','sd',
             'mean_se','coverage','outside']].round(3).to_string(index=False))
