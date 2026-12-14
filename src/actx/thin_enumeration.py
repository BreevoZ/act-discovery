"""Z35. Enumerate all thinnings of a survey polynomial with two distinct endpoints."""
from itertools import product
import numpy as np
import pandas as pd
from .compact import write_csv
from .conditional_data import OUT

SEED=182736
RATES=[.2,.35,.5,.65,.8,.9,1.]


def enumeration(n,p):
    if not 1<=n<=12 or not 0.<p<=1.:
        raise ValueError('enumeration bounds')
    labels=np.array(list(product((0,1),repeat=n)),float)
    k=labels.sum(axis=1)
    w=p**k*(1.-p)**(n-k)
    return np.c_[np.ones(len(w)),labels/p],w


def example(seed,n=7):
    rng=np.random.default_rng(seed)
    m,k=19,5
    raw=rng.normal(size=(n+1,n+1,m))
    center=rng.normal(size=(n+1,n+1,2))
    for a in (raw,center):
        a[np.arange(1,n+1),np.arange(1,n+1)]=0.
    mean=rng.normal(size=(2,m))
    # Each modeled source can illuminate many pixels and each pixel can see many sources.
    source=rng.normal(size=(n,m,k))
    src=source.sum(axis=0)
    sky=np.column_stack([rng.normal(size=m),src@rng.normal(size=k)])
    plane=np.c_[np.ones(m),rng.normal(size=(m,2))]
    weight=np.diag(rng.uniform(.7,1.2,m))
    pi=weight-weight@plane@np.linalg.solve(plane.T@weight@plane,plane.T@weight)
    return raw,center,mean,source,sky,pi


def test_rate(data,p):
    raw,center,mean,source,sky,pi=data
    n=len(source)
    op=raw-center@mean
    if np.any(op[np.arange(1,n+1),np.arange(1,n+1)]):
        raise ValueError('self-pair term')
    allowed=op.sum(axis=(0,1))
    first=np.einsum('ijk,ikp->p',op[1:],source)
    second=np.einsum('ijk,jkp->p',op[:,1:],source)
    full=source.sum(axis=0)
    diag=np.einsum('nki,nkj->ij',source,pi@source)
    b=full.T@pi@sky
    t=1./p-1.
    g=full.T@pi@full+t*diag
    k=allowed@full+t*(first+second)
    beta=np.linalg.solve(g,b)
    v,prob=enumeration(n,p)
    def contract(x):
        return np.einsum('di,dj,ijk->dk',v,v,x)
    w=contract(raw)-contract(center)@mean
    x=np.tensordot(v[:,1:],source,axes=1)
    xo=prob@w
    obs=xo@sky
    kern=np.einsum('d,dm,dmj->j',prob,w,x)
    bb=np.einsum('d,dmi,mf->if',prob,x,pi@sky)
    gram=np.einsum('d,dmi,dmj->ij',prob,x,pi@x)
    result=kern@np.linalg.solve(gram,bb)
    indep=xo@np.tensordot(prob,x,axes=1)
    def err(u,v):
        np.testing.assert_allclose(u,v,rtol=2.e-11,atol=2.e-10)
        return abs(u-v).max()
    return dict(p=p,n=n,states=len(v),signal=obs[0],synthetic=obs[1],
          prediction=result[0],synthetic_prediction=result[1],
          self_anchor=first@beta[:,1],self_neighbor=second@beta[:,1],
          prob_error=err(prob.sum(),1.),gram_error=err(g,gram),b_error=err(b,bb),
          observed_error=err(obs,allowed@sky),projection_error=err(kern,k),
          independent_error=err(indep,allowed@full),prediction_error=err(result,k@beta))


def run():
    rows=[]
    for seed in range(SEED,SEED+8):
        d=example(seed)
        for p in RATES:
            rec=test_rate(d,p)
            if p==1.:
                np.testing.assert_allclose(rec['synthetic'],rec['synthetic_prediction'],atol=1.e-10)
            rows.append(dict(seed=seed,**rec))
    t=pd.DataFrame(rows)
    print(t.filter(like='error').max().to_string())
    write_csv(OUT/'thin_enumeration.csv',t)


if __name__=='__main__':
    run()
