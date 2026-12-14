import numpy as np
import pandas as pd
from actx import racs_repeat_center as c


def test_cross_epoch_center_and_region_recompute():
    rng=np.random.default_rng(28)
    n=48
    w=pd.DataFrame(dict(ra=rng.uniform(-.5,.5,n)%360.,dec=rng.uniform(-41.,-40.,n),r1=np.arange(n)))
    x,y=np.exp(2.j*np.pi*rng.random((2,n)))
    h=c.Neighborhood.fit(w,x,y)
    raw=h.accumulate()
    ok,k,split,shared,pooled,m,t=c.score(x,y,raw)
    assert ok.all()
    np.testing.assert_allclose(pooled,(x-m).conj()*(y-t))
    np.testing.assert_allclose(pooled,split+(shared-split)/k)
    assert np.signbit(split.imag).any()
    reg=np.arange(n)%6
    for drop,keep,partial in h.removals(reg,raw):
        exact=h.accumulate(keep[h.ref])
        np.testing.assert_array_equal(keep,reg!=drop)
        for u,v in zip(partial,exact,strict=True):
            np.testing.assert_allclose(u,v,atol=1.e-12)
        result=c.score(x,y,partial)
        for j in range(n):
            products=[]
            for first in range(4):
                for second in range(4):
                    if first==second or min(exact[0][j,first],exact[0][j,second])<2:
                        continue
                    z=x[j]-exact[2][j,first]/exact[1][j,first]
                    u=y[j]-exact[3][j,second]/exact[1][j,second]
                    products.append(z.conjugate()*u)
            np.testing.assert_allclose(np.mean(products),result[2][j],atol=1.e-12)


def test_unsupported_reference_groups():
    x=np.ones(3,complex)
    count=np.array([[1,0,1,1],[1,0,3,1],[2,2,0,0]])
    ok,n,*_=c.score(x,x,(count,count,count+0.j,count+0.j))
    np.testing.assert_array_equal(n,[0,1,2])
    np.testing.assert_array_equal(ok,[False,False,True])
