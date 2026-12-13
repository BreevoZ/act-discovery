import numpy as np
from actx import slice_response_repeat as m


def test_weighted_last_pair():
    x=m.draw(np.random.default_rng(3598),40000,5,2.7)
    assert 10000<len(x)<30000
    assert x.min()>=0. and x.max()<=1.
    np.testing.assert_allclose(x.sum(axis=1),2.7)
    np.testing.assert_allclose(x.mean(axis=0),.54,atol=.01)


def test_independent_quadrature_crosses_knots():
    for n,total in [(3,.753),(3,1.25),(4,2.625),(12,6.)]:
        for lo,hi in [(0.,1.),(.1,.65),(.5,.8)]:
            t=m.quadrature(n,total,lo,hi)
            y=m.s.tail(n,total,[lo,hi])
            np.testing.assert_allclose(t,y[0]-y[1],atol=1.e-10)
