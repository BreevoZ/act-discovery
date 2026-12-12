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


def test_single_count_limit_and_other_entry():
    from actx.count_bound import bound
    a=pd.DataFrame(dict(ra=np.arange(10.,90.,10.),dec=2.,Ngal=[6,6,7,7,7,8,9,10]))
    # Three pairs promoted to six. All survivors appear with one more count inside.
    q=np.array([[1.,1.],[2.,1.],[1.,0.],[0.,0.],[1.,1.],[1.,0.],[0.,1.],[1.,0.]])
    m=np.ones(len(a),bool)
    v=bound(a,q,m,6)
    assert v['remainder']==0. and v['jump']==v['exact_in']==3./8.
    # An additional promotion at count seven cannot be assigned to the six cut.
    q[3,0]+=1.
    v=bound(a,q,m,6)
    np.testing.assert_allclose([v['remainder'],v['ratio']],[1./8.,1./4.])
