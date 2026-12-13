"""Z17c. How much is lost by testing ten spectral components with few sky regions?"""
from pathlib import Path
import numpy as np
import pandas as pd
from . import velocity_shape as a,profile_sign as s,velocity_shape_simulation as sim
from .compact import signature,write_csv
from .pair_reference import cached

SEED=1196041
REPS=512
DRAWS=1023
GAIN=-.011436
ALPHA=.05


def raw_sums(z,part,width,offset):
    b,n,x=a.group(z,part,width,offset)
    return b,n,a.select(x,'primary','mean','BT').reshape(len(b),2,2,5)


def trial(raw,n,gain,seed,draws=DRAWS):
    """All gains include this one. A compatible fixed projection shortcuts a non-rejection."""
    u,h,v=a.moments(n,raw)
    fit=a.pr.Profile(u,v)
    param=not fit.sets(a.pr.critical(u.shape[1],len(n)))
    z=raw[:,0]-gain*raw[:,1]
    # Use only strict exceedances as a lower count, plus identity draws.
    c,y,same=s.transform(z[:,None],draws,seed,False)
    q=np.sum(y*np.linalg.solve(c,y.T).T,axis=1)
    fixed=np.mean(same|(q>q[0]+1.e-7))
    if fixed>ALPHA:
        return param,False,False,True
    check=s.supremum(raw,draws,seed,tolerance=0)
    if fixed>check['p_high']:
        raise AssertionError('point exceeds envelope')
    return param,check['p_high']<=ALPHA,check['p_low']<=ALPHA,False


def simulate(raw,n,seed,reps=REPS,draws=DRAWS):
    mean,g,_=a.moments(n,raw)
    freq=n/n.sum()
    shape=np.tile(sim.SHAPE[:mean.shape[1]//2],2)
    templates=np.stack([np.stack([v,mean[1]]) for v in (GAIN*mean[1],shape)])
    population=freq[None,:,None,None]*templates[:,None,:,:]
    g=g*np.sqrt(len(n)/(len(n)-1))
    rng=np.random.default_rng(seed)
    counts=np.zeros((2,4),np.int64)
    for i in range(reps):
        eps=g*(2.*rng.integers(0,2,(len(n),1,1),dtype=np.int8)-1.)
        for j,x in enumerate(population):
            counts[j]+=trial(x+eps,n,GAIN,seed+10000+i,draws)
    return counts


def runs(z):
    for p,widths in [(10,[6.,12.,18.,24.]),(2,[6.,24.,36.])]:
        for width in widths:
            b,n,x=raw_sums(z,'all',width,0.)
            raw=x[:,:,:,:p//2].reshape(len(n),2,p)
            seed=SEED+10000*p+int(width)*100
            key=signature(Path(__file__),*[Path(t.__file__) for t in (a,a.pr,s,sim)],
                          b,n,raw,seed,DRAWS,REPS)
            name=a.d.BASE/f'coarse_{p}_{int(width)}.npz'
            def build():
                return dict(totals=simulate(raw,n,seed))
            counts=cached(name,key,build)['totals']
            print(p,width,len(n),'Hotelling, sign lower, upper, shortcut',counts.tolist(),flush=True)
            for row,label in zip(counts,['gain','signed_template'],strict=True):
                h,lo,hi,shortcut=row/REPS
                yield dict(dimension=p,width=width,regions=len(n),scenario=label,seed=seed,
                       reps=REPS,draws=DRAWS+1,hotelling=h,sign_lower=lo,sign_upper=hi,
                       mcse=np.sqrt(lo*(1.-lo)/REPS),shortcut=shortcut)


if __name__=='__main__':
    write_csv(a.OUT/'velocity_shape_coarse.csv',pd.DataFrame(runs(a.d.load('lrg'))))
