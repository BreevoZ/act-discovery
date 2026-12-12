import numpy as np
import pytest
from numpy.polynomial import chebyshev as ch
from actx.two_center import evaluate,plane_nodes,flat
from actx.kernel_norm import radial_polynomial,positive_angle,positive_area
from actx.sky_shape import gls


def test_angular_roots():
    np.testing.assert_allclose(positive_angle([0.,1.]),1.)
    np.testing.assert_allclose(positive_angle([0.,0.,0.,-1.]),1.)
    np.testing.assert_allclose(positive_angle([0.,0.,1.,0.,0.]),1.)


@pytest.mark.parametrize('p',[1,2,3])
@pytest.mark.parametrize('axis',[True,False])
def test_norm(p,axis):
    rng=np.random.default_rng(949)
    z=rng.uniform(-1,1,120)
    s=rng.uniform(size=120)
    for half in [.5,1.]:
        b=radial_polynomial(half,p,axis)
        expected=evaluate(s,s*.5*(1+z),0.,.25/half**2,p,axis=axis)
        np.testing.assert_allclose(ch.chebval2d(2*s-1,z,b),expected,atol=1.e-11)
    x,y,w=plane_nodes(173,400)
    k=flat(x,y,.5,p,axis=axis)
    area=positive_area(.5,p,axis)
    np.testing.assert_allclose(np.sum(w*k.clip(0)),area,rtol=.0005)
    np.testing.assert_allclose(np.sum(w*(-k).clip(0)),area,rtol=.0005)


def test_gls_response_and_null():
    rng=np.random.default_rng(34996)
    A=rng.normal(size=(6,6))
    C=A@A.T
    V=rng.normal(size=(6,4))
    y=V@np.arange(4)
    n,b,s,q,d,w=gls(y,C,dict(zip('abcd',V.T)))
    np.testing.assert_allclose(w@V,np.eye(4),atol=1.e-11)
    np.testing.assert_allclose(b,np.arange(4),atol=1.e-11)
    np.testing.assert_allclose((w@C@w.T).diagonal(),s*s)
    assert d==2 and q<1.e-18
