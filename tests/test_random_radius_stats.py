import numpy as np
from actx import random_radius_stats as r


def test_paired():
    rng=np.random.default_rng(71946)
    n=np.array([300,650,0,348,176])
    m=np.array([0,520,842,105,492])
    x=rng.normal(size=(len(n),2,8,3,3))
    y=rng.normal(size=x.shape)
    w,z=r.compare((n,x),(m,y))
    np.testing.assert_array_equal(w[:3:2],0.)
    np.testing.assert_array_equal(z[:3:2],0.)
    want=np.zeros_like(z[0])
    for i in [1,3,4]:
        want+=(x[i]/n[i]-y[i]/m[i])/(1/n[i]+1/m[i])
    np.testing.assert_allclose(want,z.sum(axis=0),atol=1.e-12)
    b,u,d=r.al.matrices(z[w>0],w[w>0])
    np.testing.assert_allclose(b,want/w.sum(),atol=1.e-12)
    v,a=r.compare((m,y),(n,x))
    np.testing.assert_allclose(z,-a,atol=1.e-13)


def test_combine():
    v=np.array([13,17])
    x=dict(block=v,n=np.array([123,400]),audit=np.array([[1,.1,.2,1],[1,.2,.1,1]]))
    y=dict(block=v,n=np.array([200,150]),audit=np.array([[1,.2,.1,1],[0,0.,0.,0]]))
    z=r.combine(x,y)
    np.testing.assert_array_equal(z['n'],[323,550])
    np.testing.assert_array_equal(z['audit'],[[2,.2,.2,2],[1,.2,.1,1]])
