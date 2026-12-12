import numpy as np
import pandas as pd
from actx.matched_rank import rank_weights,Contrast,paired


def literal(g,x):
    a,b=np.triu_indices(len(x),1)
    k=(g[a]==g[b])&(x[a]!=x[b])
    a,b=a[k],b[k]
    weight=2./np.bincount(g)[g[a]]
    s=weight*np.sign(x[a]-x[b])
    return a,b,weight,s


def test_weights_and_ties():
    rng=np.random.default_rng(870)
    for n in range(1,100):
        x=rng.integers(0,5,n)
        g=rng.integers(0,10,n)
        w,d,pairs=rank_weights(g,x)
        a,b,weight,s=literal(g,x)
        assert len(a)==pairs
        np.testing.assert_allclose(d.sum(),weight.sum())
        np.testing.assert_allclose(w,np.bincount(np.r_[a,b],weights=np.r_[s,-s],minlength=n),atol=2.e-13)
        np.testing.assert_allclose(d,np.bincount(np.r_[a,b],weights=np.r_[weight,weight]*.5,minlength=n))
        assert abs(np.bincount(g,weights=w)).max()<1.e-10


def test_cells_and_permutation():
    n=600
    r=np.random.default_rng(891)
    a=pd.DataFrame(dict(ra=r.integers(0,8,n)*15.,dec=np.zeros(n),source=np.ones(n),
                        z=r.integers(0,2,n)*.03+.724,Ngal=r.integers(6,9,n),mass=r.integers(1,8,n)))
    y=pd.DataFrame(dict(A=r.normal(size=n),B=r.normal(size=n),C=a.mass))
    q=Contrast(a)
    f=q.evaluate(y)
    g=q.stratum
    i,j,w,s=literal(g,a.mass.values)
    p=(y.values[i]-y.values[j])*s[:,None]
    np.testing.assert_allclose(f.mean,p.sum(axis=0)/w.sum(),atol=1.e-12)
    assert f.mean[2]>0
    assert q.cells[i].tolist()==q.cells[j].tolist()
    for block,d in enumerate(np.flatnonzero(q.use)):
        z=q.cells[i]==d
        u=(p[z].sum(axis=0)-w[z].sum()*f.mean)/w.sum()
        np.testing.assert_allclose(u,f.scores[block],atol=1.e-12)
    k=r.permutation(n)
    fit=Contrast(a.iloc[k]).evaluate(y.iloc[k])
    np.testing.assert_allclose(fit.cov,f.cov)
    assert np.isfinite(paired(f,'A','B')['p'])



def test_permutation_covariance_exhaustive():
    from itertools import permutations,product
    from actx.matched_inference import permutation
    g=np.array([0,0,0,1,1,1,1,2])
    x=np.array([1,1,2,1,2,3,4,7])
    w=rank_weights(g,x)[0]
    y=np.random.default_rng(97).normal(size=(8,4))
    a=np.stack([np.r_[i,j,0.]@y for i,j in product(permutations(w[:3]),permutations(w[3:7]))])
    np.testing.assert_allclose(permutation(y,w,g),np.cov(a.T,ddof=0),atol=1.e-12)


def test_literal_at_redshift_boundaries():
    from actx.matched_literal import direct_pairs,aggregate
    n=32
    g=np.arange(n)
    a=pd.DataFrame(dict(ra=(g%2)*120.,dec=np.full(n,11.),source=np.ones(n),
        z=np.repeat([.7399,.7400,.7401,.7600],8),Ngal=np.full(n,7),mass=(g%7).astype(float)))
    i,j,w=direct_pairs(a)
    q=Contrast(a)
    fit=q.evaluate(a)
    direct=aggregate(a,a,i,j,w)
    np.testing.assert_allclose(direct.mean,fit.mean,atol=1.e-12)
    np.testing.assert_allclose(direct.cov,fit.cov,atol=1.e-12)

