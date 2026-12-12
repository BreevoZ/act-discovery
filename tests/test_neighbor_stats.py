import numpy as np
import pandas as pd
from actx.neighbor_stats import common,weights,refit,SIGNS
from actx.sky_basis import NCOL
from actx.sky_fit import FOLDS


def test_stratum_deletions():
    rng=np.random.default_rng(79313)
    s=np.repeat(np.arange(6),80)
    g=rng.integers(4,size=len(s))
    b=rng.integers(10,size=len(s))
    b[(s==3)&(g==2)]=5
    cells=np.arange(12)
    W=weights(s,g,b,cells)
    for w,deleted in zip(W,np.r_[-1,cells]):
        ref=np.zeros_like(w)
        for j in np.unique(s):
            ids=(s==j)&(b!=deleted)
            n=np.bincount(g[ids],minlength=4)
            if (n==0).any():
                continue
            ref[ids]=1/np.sum(1./n)/n[g[ids]]
        np.testing.assert_allclose(w,ref*4/ref.sum(),atol=1.e-15)
        # Known response to a compact, middle-only perturbation on top of
        # arbitrary strata and additive angular and redshift effects.
        outcome=7.-.057*(g==0)+np.sin(s)+.45*(g%2)-9*(g>=2)
        assert abs(w@(SIGNS[g]*outcome)+.057)<1.e-13


def test_refit_aggregation():
    rng=np.random.default_rng(35349)
    n=65
    k=rng.permutation(n)[:40]
    data=dict(X=rng.normal(size=(n,2,NCOL)),first=rng.integers(NCOL//3,size=n)*3,
              own=rng.uniform(size=(n,2,3)))
    old=data['X'].copy()
    beta=rng.uniform(size=(9,FOLDS,NCOL))
    groups=rng.integers(4,size=len(k))
    w=rng.uniform(size=(9,len(k)))
    f=rng.integers(FOLDS,size=len(k))
    sg=SIGNS[groups]
    top,den=refit(k,data,f,w,sg,beta)
    np.testing.assert_equal(data['X'],old)
    for m in range(len(w)):
        pred=sum((w[m,j]*sg[j])*(data['X'][i]@beta[m,f[j]]) for j,i in enumerate(k))
        own=sum(w[m,j]*(data['own'][i]@beta[m,f[j],data['first'][i]+np.arange(3)])/4.
                for j,i in enumerate(k))
        np.testing.assert_allclose(top[m],pred,atol=1.e-12)
        np.testing.assert_allclose(den[m],own,atol=1.e-12)


def test_ordered_balance():
    a=pd.DataFrame(dict(dv=[5000,5000,23999,24000,24000,11000],q=[1.65,4,4,2,4.3,4],
                        z=.3,mass=.7,other_mass=1.3))
    k,g,s,n=common(a)
    np.testing.assert_equal(k,[0,1,3,4])
    np.testing.assert_equal(g,[0,2,1,3])
    np.testing.assert_equal(s,[0]*4)
    np.testing.assert_equal(n,[1]*4)
