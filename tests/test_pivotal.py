import numpy as np
import pandas as pd
from actx.pivotal import intercepts,contrast


def test_one_sided_intercepts():
    from numpy.polynomial.legendre import leggauss
    u,w=leggauss(40)
    h=.2
    for d in [0.,.01]:
        x=d+.5*(h-d)*(1.+u)
        for order in [0,1,2]:
            r=np.r_[1.-x,1.+x]
            y=1.3*(r<1.)+.34+.6*(r-1.)*(order>=1)+(r-1.)**2*(order==2)
            v=intercepts(1,np.zeros(len(r),int),r,np.tile(.5*(h-d)*w,2)*y,order=order,donut=d)
            np.testing.assert_allclose(v,[[1.64,.34]],atol=1.e-12)


def test_pivotal_influence():
    a=pd.DataFrame(dict(ra=[1.,1.,15.,30.],dec=1.))
    y=np.array([[3.,1.],[1.,2.],[4.,3.],[2.,1.]])
    r=contrast(a,y,np.ones(4,bool))
    z=np.array([2.,-1.,1.,1.])
    w=z-z.mean()
    np.testing.assert_allclose(r['estimate'],z.mean())
    np.testing.assert_allclose(r['se']**2,1.5*(w[:2].sum()**2+w[2:]@w[2:])/16.)
