from itertools import permutations
import numpy as np
import pytest
from scipy.special import eval_legendre
from actx import quartet_exception as e


def test_zonal_identity_and_axes():
    for l in [4,6,8,10,14]:
        assert abs(e.constants(l)[1])<1.e-14
    for l in e.ORDERS:
        assert e.constants(l)[1]>.1
    for vec,value in [(np.eye(3),1.),(e.D,0.)]:
        for y in e.harmonics(vec).values():
            np.testing.assert_allclose(y,value,atol=2.e-13)
    rng=np.random.default_rng(54648)
    v=rng.normal(size=(144,4))
    x=e.direction(v)
    h=e.harmonics(x)
    for l in e.ORDERS:
        a,k=e.constants(l)
        ref=eval_legendre(l,x).mean(axis=1)-a*eval_legendre(l,x@e.D.T).mean(axis=1)
        np.testing.assert_allclose(h['T' if l==12 else f'T{l}'],ref/k,atol=1.e-13)
    with pytest.raises(ValueError):
        e.direction(np.full((1,4),1.))


def test_arbitrary_exception_circle():
    # Quadrature is exact through degree 36 on a circle with 47 azimuth samples.
    t=np.linspace(0.,2.*np.pi,47,endpoint=False)
    for d in e.D:
        z=np.cross(d,[0.,1.,0.])
        z/=np.linalg.norm(z)
        ring=np.outer(np.cos(t),z)+np.outer(np.sin(t),np.cross(d,z))
        for height in [-.9,-.21,0.,.34,.63,.999]:
            x=ring*np.sqrt(1.-height**2)+height*d
            for value in e.harmonics(x).values():
                assert abs(value.mean())<2.e-13


def test_exchangeable_three_need_no_normality():
    p=e.q.points([.04,.05,.03,359.95],[.01,.02,-.02,.015])
    for label in range(4):
        perm=np.array([x for x in permutations(range(4)) if x[label]==label])
        v=np.array([-1400.,-500.,-499.,110.])[perm]
        h=e.features(v,p[np.tile(np.arange(4),(6,1))])
        for name in ['C','nearest','worst']:
            assert abs(h[name].mean())<1.e-12
        np.testing.assert_allclose(h['T'],h['T'][0],atol=1.e-13)


def test_second_moments_and_uniform_square():
    x=e.direction(np.random.default_rng(490671).normal(size=(110000,4)))
    h=e.harmonics(x)
    for l in e.ORDERS:
        v=h['T' if l==12 else f'T{l}']
        expected=1./((2*l+1)*e.constants(l)[1])
        assert abs(v.mean())<5.*np.sqrt(expected/len(v))
        assert abs((v*v).mean()/expected-1.)<.025
    n=np.histogramdd(e.square(x),bins=(7,7),range=((0.,1.),(0.,1.)))[0]
    assert np.max(abs(n-n.mean()))<5.*np.sqrt(n.mean())
