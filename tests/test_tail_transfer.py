import numpy as np
import pytest

from actx import tail_transfer as q


def test_sign_rule_is_conjunctive():
    lo = np.array([.03,-.2,.1])
    hi = np.array([.1,-.01,.3])
    assert q.prediction(lo,hi) == 'both'
    assert q.prediction(lo-.04,hi) == 'broad'
    assert q.prediction(lo,hi+.1) == 'small'
    assert q.prediction(lo-.04,hi+.1) == 'none'
    with pytest.raises(ValueError):
        q.prediction(hi,lo)


def test_estimator_at_distinct_masses():
    x = np.zeros((2,2,5))
    x[...,0] = [[3.,7.],[5.,10.]]
    y = np.arange(16.).reshape(2,2,4)
    y[1,1] += np.array([.5, .3, -2., -.3])
    x[...,1:] = x[...,0,None]*y
    d = q.estimate(x.reshape(1,-1),True)[0]
    np.testing.assert_allclose(d[0],[8.,8.,0.,8.,0.,8.])
    np.testing.assert_allclose(d[2],[.5,.3,.2,-2.,-2.3,-.3])
    np.testing.assert_allclose(d[2], d[1]-d[0])
    with pytest.raises(ValueError):
        q.estimate(x.reshape(1,-1),False)
    with pytest.raises(ValueError):
        q.estimate(x.reshape(2,-1),True)
    with pytest.raises(ValueError):
        q.estimate(np.zeros((1,10)),False)


def test_cancellation():
    r = np.random.default_rng(24).normal(size=(9,len(q.q.FIELDS)+1))
    x = q.linear(r)
    for suffix in q.WINDOWS:
        for field in ['cib4','y4']:
            r[:,q.q.FIELDS.index(field+'_'+suffix)+1] += 7.
    np.testing.assert_allclose(q.linear(r),x)
