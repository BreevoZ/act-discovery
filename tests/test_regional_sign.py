import numpy as np
import pytest
from itertools import product
from actx import regional_sign as r


def test_exhaustive_inversion():
    rng=np.random.default_rng(6533)
    for n in range(4,10):
        w=rng.uniform(0.,1.,n)
        w[:2]=0.
        w/=w.sum()
        s=np.array(list(product([-1.,1.],repeat=n)))
        g=rng.normal(size=n)
        g-=g.mean()
        x=rng.normal()
        h=g+x*w
        lo,hi=r.interval(x,s@g,s@w)
        y=r.invert(x,g,w)
        assert y['exact']==1
        for t in np.linspace(-10.,10.,61):
            test=abs(s@(h-t*w))>=abs(x-t)-1.e-11
            np.testing.assert_array_equal(test,(t>=lo)&(t<=hi))
            assert (y['sign_low']<=t<=y['sign_high'])==(test.mean()>.05)
        np.testing.assert_allclose(y['sign_p'],np.mean(abs(s@h)>=abs(x)-1.e-11))
        np.testing.assert_allclose(y['positive_p'],np.mean(s@h>=x-1.e-11))


def test_rare_and_resampled():
    g=np.array([-1.,-.5,.3,.5,.7])
    w=np.array([1.,0.,0.,0.,0.])
    z=r.invert(1.,g,w)
    assert z['sign_low']==-np.inf and z['sign_high']==np.inf
    w=np.ones(25)/25.
    g=np.linspace(-1.,1.,25)
    a=r.invert(.6,g,w,draws=1023)
    b=r.invert(.6,g,w,draws=1023)
    assert a==b and a['exact']==0
    with pytest.raises(ValueError):
        r.invert(.4,g,w*.8)
