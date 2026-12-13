import numpy as np
import pandas as pd
from actx import transfer_weight as tw, transfer_stats as ts


def test_gain_is_moved_mass():
    a=pd.DataFrame(dict(C=[1,1,4,2,1,6],ntile=[1,1,1,2,2,3],block=11023,
                        tile=[1,1,1,2,2,3],north=True,upper=1,tracer=1,z=.87,fraction=.9))
    k,v=tw.leverage(a)
    np.testing.assert_allclose(v[:,1],[1.,1./3.,0.])
    np.testing.assert_allclose(v[:,2],[1.5,2./9.,0.])
    np.testing.assert_equal(v[:,3],[3,2,0])
    np.testing.assert_equal(v[:,4],[0,0,1])


def test_kitagawa_and_jacobian():
    rng=np.random.default_rng(87)
    n=12
    mass=rng.lognormal(size=n)
    args=[rng.normal(size=(n,3)),rng.normal(size=(n,3)),rng.random(n),rng.random(n)]
    y,h,j=ts.evaluate(mass,*args)
    a,b,q,g=args
    scale=mass@q
    np.testing.assert_allclose(y[2],(mass@a)/scale)
    eps=1.e-5
    for i in range(n):
        delta=np.zeros(n)
        delta[i]=eps
        left=ts.evaluate(mass*(1+delta),*args)[0]
        right=ts.evaluate(mass*(1-delta),*args)[0]
        np.testing.assert_allclose((left-right)/(2.*eps),h[i],atol=2.e-10)
        ok=np.arange(n)!=i
        np.testing.assert_allclose(ts.evaluate(mass[ok],*[x[ok] for x in args])[0],j[i],atol=2.e-13)


def test_equal_transfer():
    p=pd.DataFrame(dict(Amark_gain=[.1,.05,.09,.11],Bmark_gain=[.2,.15,.05,0.],
                   Amark_f=[.4,.05,.18,.77],Bmark_f=[.8,.3,.2,0.],block=np.arange(4),weight=1.))
    b,m,(y,h,j)=ts.matched_effect(p,['f'])
    np.testing.assert_equal(b,[0,1,2])
    np.testing.assert_allclose(m,[.1,.05,.05])
    np.testing.assert_allclose(y,[-.75])
