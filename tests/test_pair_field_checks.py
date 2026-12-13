import numpy as np
import pytest
from actx import pair_field_checks as p


def test_nonlinear_resampling():
    rng=np.random.default_rng(143)
    q=rng.uniform(.1,4.,size=(14,3))
    y=rng.normal(size=(14,3,2,8,3))
    t=rng.normal(size=(14,3,3,2,1,3))
    x=rng.normal(size=(14,3,3,2,1,3,2,8,3))
    data=q,y,t,x
    parts=p.paired(data)
    count=rng.multinomial(14,np.full(14,1/14),size=25)
    result=p.resample(count,parts)
    for m,a in zip(count,result):
        ids=np.repeat(np.arange(len(m)),m)
        expected=p.m.fit(tuple(v[ids] for v in data))
        np.testing.assert_allclose([p.trace(p.s.mode(expected,key)[0]) for key in p.NAMES],
                                   a,atol=1.e-12)
    with pytest.raises(ValueError):
        p.resample(np.zeros_like(count),parts)
    with pytest.raises(ValueError):
        p.resample(-count,parts)


def test_covariance():
    x=np.linspace(-10.,10.,21)
    y=x**2-(x**2).mean()
    np.testing.assert_allclose(p.covariance(x,y),np.cov(x,y)*21,atol=1.e-11)
    np.testing.assert_allclose(p.correlation(x,y),0.,atol=1.e-11)
