import numpy as np
import pytest
from actx import racs_gaussian as a


def test_closed_form_and_critical_ratio():
    for b in [.001,.15,1.,2.,a.BEST,10.,800.]:
        want=16.*b/(b+2.)**3*np.array([[2.,b],[b,b*b+2.*b+2.]])
        np.testing.assert_allclose(a.analytic([b,b]),want,atol=1.e-13)
    obs=a.summary(a.analytic([a.BEST]*2))
    assert abs(obs['weight']-a.BOUND)<1.e-12
    assert a.summary(a.analytic([2.,2.]))['weight']==pytest.approx(1.)


def test_affine_covariance_and_nonperiodic_matrix():
    s=a.ellipse(.9,1.4,1.3)
    c=a.ellipse(2.,.5,.2)
    m=np.array([[1.,-.3],[.8,.5]])
    np.testing.assert_allclose(a.stationary(m@s@m.T,m@c@m.T),a.stationary(s,c))
    pos=a.coordinates(12,.48,(.25,-.1))
    f=a.filters(pos,s).reshape(2,-1)
    xy=pos.reshape(-1,2)
    mat=a.gaussian(xy[:,None]-xy[None,:],c)
    np.testing.assert_allclose(a.discrete(s,c,12,.48,(.25,-.1)),f@mat@f.T)


def test_response_to_one_fourier_mode_and_degeneracy():
    k=np.array([.3,-.7])
    s=a.ellipse(.8,1.2,.48)
    pos=a.coordinates(93,.25)
    x=a.filters(pos,s).reshape(2,-1)@np.cos(pos@k).ravel()
    np.testing.assert_allclose(x,a.mode(k@s@k),atol=1.e-11)
    with pytest.raises(ValueError):
        a.summary(a.ring(1.))
    assert a.summary(a.ring(.63))['weight']>1.85
    assert a.summary(a.ring(1.1))['weight']<0.


def test_exact_variance_penalty():
    cov=a.analytic([.67,3.])
    row=a.summary(cov)
    for w in [-1.,0.,1.,3.]:
        u=np.array([w,1.-w])
        assert u@cov@u==pytest.approx(row['minimum']+row['ratio']*(w-row['weight'])**2)
