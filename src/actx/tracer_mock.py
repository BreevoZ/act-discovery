"""W3b. Falsification examples for cross-half redshift fractions in a changing depth field."""
import numpy as np
import pandas as pd
from .tracer_sky import moments
from .tracer_response import characterize,sky,OUT

NREG=2400
NDIR=420


def catalog(q,depth,weight,rng):
    """Draw A and R counts with population weighted A fraction q, given a total intensity."""
    n=rng.poisson(np.broadcast_to(depth[...,None],(*depth.shape,2)))
    prob=q/(q+weight*(1.-q))
    z=rng.binomial(n,prob[...,None])
    return np.stack([weight*z,n-z],axis=2)[...,None,:]


def simulate(rng,case,n):
    signal=rng.uniform(-np.sqrt(3.),np.sqrt(3.),size=(NDIR,n))
    other=rng.uniform(-np.sqrt(3.),np.sqrt(3.),size=(NDIR,n))
    depth=np.exp(rng.uniform(np.log(.8),np.log(32.),size=signal.shape))
    e=.45+.04*(other if case=='independent' else signal)
    r=.45+.072*signal
    unequal=case in ('marked','marked_null')
    if case=='marked_null':
        e=np.full_like(signal,.45)
        r=e.copy()
    x=catalog(r,depth,1.6 if unequal else 1.,rng)
    y=catalog(e,1.35*depth,.625 if unequal else 1.,rng)
    return np.stack([moments(x,y,k) for k in [0.,3.,8.]],axis=0)


def run(size=NREG):
    rng=np.random.default_rng(6497)
    rows=[]
    for case in ['common','independent','marked','marked_null']:
        vals=np.concatenate([simulate(rng,case,min(80,size-i)) for i in range(0,size,80)],axis=1)
        for v,k in zip(vals,[0.,3.,8.]):
            M,S,w=sky(v[:,None,:,:],np.ones((size,1)))
            rec=characterize(M,S[w>0])
            rows.append(dict(model=case,minimum=k,cells=len(S),directions=NDIR,valid=v[:,0,0].mean(),
                             true_rr=.072**2 if case!='marked_null' else 0.,
                             true_ee=.04**2 if case!='marked_null' else 0.,
                             true_re=.04*.072 if case in ('common','marked') else 0.,**rec))
    return pd.DataFrame(rows)


if __name__=='__main__':
    t=run()
    t.to_csv(OUT/'tracer_mock.csv',index=False,float_format='%.12g')
    print(t[['model','minimum','rr','re','ee','rho','rho_se','det_t']].round(6).to_string(index=False))
