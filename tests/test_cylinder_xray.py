import numpy as np
import pandas as pd
from actx import cylinder_xray as m


def test_shared_and_multiple_systems():
    v=np.arange(16.).reshape(4,4)+.3
    p=np.ones((2,4))
    i=np.array([0,1,1,2,2])
    j=np.array([3,3,4,3,5])
    stats,leave=m.deletions(v,p,i,j)
    assert stats==dict(distinct=3,pairs=5,galaxies=3,maximum=3)
    for k in range(3):
        keep=np.unique(i[j!=k+3])
        np.testing.assert_allclose(leave[k],v[keep].sum(axis=0)/2.)
    i=np.array([0,1,2])
    j=np.array([0,0,2])
    stats,leave=m.deletions(v,p,i,j)
    np.testing.assert_allclose(leave[0],v[2]/2.)


def test_composite_is_single_score_before_mutual_adjustment():
    rng=np.random.default_rng(612)
    n=300
    tab=pd.DataFrame(dict(chi=1750.+rng.normal(size=n)*50.,kind=rng.integers(0,6,n),
              ra=rng.normal(size=n),dec=rng.normal(size=n)))
    t=rng.uniform(.01,.8,size=(n,9))
    t[:,0]=rng.integers(3,25,n)
    x=rng.normal(size=(n,3))
    x[:,1]+=.7*x[:,0]
    w,p=m.exposure(tab,t,x,'main')
    z=np.column_stack([m.d.design(tab,t,'main'),np.eye(25)[t[:,0].astype(int)]])
    target=x@m.VECTOR
    ref=target-z@np.linalg.pinv(z)@target
    np.testing.assert_allclose(w[:,-1],ref,atol=1.e-9)
    np.testing.assert_allclose(p[-1],ref@ref)


def test_sign_orientation():
    y=np.arange(1.,6)[:,None]*(np.ones((1,4))*m.DIRECTION)
    p=m.signs(y,m.DIRECTION)
    np.testing.assert_allclose(p,1./32.,atol=.003)
