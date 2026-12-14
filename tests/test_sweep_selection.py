import numpy as np
from actx import sweep_selection as s


def test_winner_and_sign():
    rng=np.random.default_rng(62596)
    z=rng.normal(size=(181,19))
    slope=rng.normal(size=z.shape)
    obs=rng.normal(size=len(z))
    left,right=s.bounds(z,slope,obs)
    k=np.argmax(abs(z),axis=1)
    sign=np.sign(z[np.arange(len(z)),k])
    for x in np.linspace(-5.,5.,121):
        table=z+(x-obs[:,None])*slope
        chosen=np.argmax(abs(table),axis=1)
        compare=(chosen==k)&(np.sign(table[np.arange(len(z)),k])==sign)
        np.testing.assert_array_equal(compare,(left<x)&(x<right))


def test_known_maximum():
    a=np.array([.3,.4,-.9,.7])
    low,high=s.bounds(a,[0.,0.,1.,0.]*np.ones(4),-.9)
    assert np.isneginf(low)
    np.testing.assert_allclose(high,-.7)
    target=2.*min(s.norm.cdf(-.9)/s.norm.cdf(-.7),1.-s.norm.cdf(-.9)/s.norm.cdf(-.7))
    np.testing.assert_allclose(s.conditional(-.9,1.,low,high),target)
