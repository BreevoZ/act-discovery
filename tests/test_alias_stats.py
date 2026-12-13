import numpy as np
import pandas as pd
from actx import alias_stats as a


def test_moments_and_angular_null():
    gen=np.random.default_rng(413)
    n=25
    y=gen.normal(size=(n,2))
    d=gen.uniform(.1,6.,size=n)
    t,h,j=a.estimate(y,d)
    for i in range(n):
        ok=np.arange(n)!=i
        np.testing.assert_allclose(y[ok].sum(axis=0)/d[ok].sum(),j[i])
        w=np.ones(n)
        w[i]+=1.e-5
        np.testing.assert_allclose((w@y/(w@d)-t)/1.e-5,h[i],atol=1.e-7)
    edges=a.p.ANG
    mass=a.area(edges[:-1],edges[1:])
    for window in a.SHELLS.values():
        v,u=a.angular(mass[None,:,None],window)
        np.testing.assert_allclose(v,u,atol=1.e-17)
    assert np.diff(a.p.DV)@a.CORE_MINUS==0.


def test_injected_pairs():
    n=120
    signal=np.arange(n)%4
    z=np.full(n,1.55)
    r=np.arange(n)*2.
    t=pd.DataFrame(dict(ra=r,dec=0.,z=z,block=np.arange(n)//4,north=1))
    q=pd.DataFrame(dict(ra=r+5./60.,dec=0.,w=1.,
        z=(1+z)*np.exp(-(a.p.LOG[signal]+200.)/a.p.C)-1.))
    mark=np.where(signal==3,3.,-1.)
    v=a.p.pairs(t,mark,q,a.p.FG['desi'])
    inner,outer=a.angular(v['counts'],a.SHELLS['primary'])
    for l in range(4):
        w=a.windows(inner-outer,l)[0]
        np.testing.assert_array_equal(w[:,0],1.)
        np.testing.assert_array_equal(w[:,1],3. if l==3 else -1.)
    np.testing.assert_allclose(inner[:,0],inner[:,1])
