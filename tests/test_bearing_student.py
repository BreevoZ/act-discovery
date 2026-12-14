import numpy as np
from actx import bearing_student as t


def test_quadratic():
    rng=np.random.default_rng(1523)
    a=rng.normal(size=(8,11))
    m=rng.normal(size=(8,8,11))
    m-=m.mean(axis=1,keepdims=True)
    w=next(t.s.signs(8,0))
    f=np.linspace(1.,1.4,11)
    x=t.statistic(w,a,t.quadratic(m),f)
    for j,p in enumerate(w):
        z=np.einsum('g,gmh->mh',p,m)
        direct=(p@a)/np.sqrt((z**2).sum(axis=0)*f)
        np.testing.assert_allclose(x[j],direct,atol=1.e-12)
