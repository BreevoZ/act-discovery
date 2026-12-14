"""Z50c. Stress tests for binary associations under field-dependent contamination."""
import numpy as np
import pandas as pd
from . import microwave_interaction as g

RNG=417235
REPS=1000
CASES=dict(clean=dict(base=.02),null=dict(),injected=dict(theta=-.4),sparse=dict(n=4),
           clustered=dict(correlated=True),excess=dict(excess=True))
METHODS=['truth','pair','pooled','correct','diagonal']


def draw(rng,steps,cells=160,n=18,base=.16,theta=0.,correlated=False,excess=False):
    """Two classes, sky offsets, Gaussian marks and control counts."""
    shape=steps,cells,2,n
    a=np.array([1.,0.])[None,None,:,None]
    region=rng.uniform(-1.,1.,(steps,cells,1,1))
    miss=rng.random(shape)<(.57-.32*a+.09*region)
    noise=rng.normal(size=shape)
    z=1.2*region+.55*a+(1.+theta*a)*miss+noise
    # In A, chance matches are more frequent for high signal within each stratum.
    rate=base*(1.+.8*a*np.tanh(noise))*(1.+.3*region)
    near=rate+(.2*a*(1.+.75*np.tanh(noise)) if excess else 0.)
    assert (near<1.).all()
    empty=miss&(rng.random(shape)>=near)
    count=rng.binomial(8,1.-rate)
    if correlated:
        shared=rng.random(shape)>.5
        count=np.where(shared,8*(rng.random(shape)>=rate),count)
    w=g.weights(empty,count,8)
    pooled=empty/(count.mean(axis=(1,2,3),keepdims=True)/8.)
    return z,dict(truth=miss.astype(float),pair=empty.astype(float),pooled=pooled,
                  correct=w,diagonal=w)


def score(z,m,naive):
    """Vectorized distinct-pair reduction. Region is the sampling unit."""
    v=1.-m
    n=np.full(m.shape[:-1],m.shape[-1],float)
    def mark(x):
        return (x*z).sum(axis=-1)[...,None]
    terms=g.factors(n,m.sum(axis=-1),v.sum(axis=-1),mark(m),mark(v),
                    (m*v).sum(axis=-1),mark(m*v),naive=naive)
    w,p,q,_=g.cross(n,*terms)
    x=(p-q)[:,:,0]
    d=w.sum(axis=1)
    good=(d>w.max(axis=1))&(d>0.)
    y=x.sum(axis=1)
    vals=np.full((len(z),4),np.nan)
    u=d[good,None]-w[good]
    loo=(y[good,None]-x[good])/u
    vals[good,0]=y[good]/d[good]
    vals[good,1]=loo.std(axis=1)*np.sqrt(w.shape[1]-1.)
    vals[good,2]=(w[good]<0.).mean(axis=1)
    vals[good,3]=d[good]**2/(w[good]**2).sum(axis=1)
    return vals


def simulate(reps=REPS):
    rng=np.random.default_rng(RNG)
    rows=[]
    for name,params in CASES.items():
        parts={k:[] for k in METHODS}
        for j in range(0,reps,16):
            z,t=draw(rng,min(16,reps-j),**params)
            for k,v in t.items():
                parts[k].append(score(z,v,k=='diagonal'))
        for method,pieces in parts.items():
            obs=np.concatenate(pieces)
            valid=np.isfinite(obs).all(axis=1)
            x,se,neg,n=obs[valid].T
            target=params.get('theta',0.)
            rows.append(dict(case=name,method=method,draws=reps,valid=valid.sum(),target=target,
                         mean=x.mean(),bias=x.mean()-target,sd=x.std(ddof=1),mean_se=se.mean(),
                         coverage=np.mean(abs(x-target)<=1.96*se),negative=neg.mean(),effective=n.mean()))
    return pd.DataFrame(rows)


def run():
    tab=simulate()
    print(tab[tab.method.isin(['pair','correct'])].to_string(index=False))
    g.h.write('interaction_sim',tab)


if __name__=='__main__':
    run()
