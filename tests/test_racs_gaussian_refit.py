import numpy as np
from scipy.optimize import least_squares
from actx import racs_gaussian_refit as b


def test_full_jacobian_and_noise_free_recovery():
    rng=np.random.default_rng(713)
    xy=rng.normal(size=(123,2))
    p=np.array([[.17,.1,-.3,1.1,.14,.97]])
    signal,j=b.model(xy,p)
    for i,d in enumerate(np.eye(6)*1.e-6):
        approx=(b.model(xy,p+d)[0]-b.model(xy,p-d)[0])/2.e-6
        np.testing.assert_allclose(j[:,:,i],approx,atol=5.e-10)
    est,v,status=b.solve(xy,signal)
    assert status[0]>0
    np.testing.assert_allclose(est,p,atol=1.e-10)
    np.testing.assert_allclose(v[0],[.17,.17-.5*np.log(1.1*.97-.14**2)])


def test_perturbed_source_independent_fit():
    xy,h,spec,lines,mix,cov,truth=b.setup('hybrid')
    draw=b.noise(np.random.default_rng(1142),43,2,spec,lines,mix)
    base=b.model(xy,b.params(1))[0]
    obs=base+draw/25.
    p,_,ok=b.solve(xy,obs)
    alt=least_squares(lambda q:(b.model(xy,q[None])[0]-obs[0]).ravel(),b.params(1)[0],
                    gtol=1.e-12,ftol=1.e-13,xtol=1.e-12)
    assert alt.success and np.all(ok>0)
    np.testing.assert_allclose(p[0],alt.x,atol=1.e-7)
    _,small,_=b.solve(xy,base+draw/1.e6)
    np.testing.assert_allclose(small*1.e6,draw@h.T,atol=2.e-5)


def test_fft_and_harmonic_covariance():
    for key in b.CASES:
        _,_,_,_,_,exact,truth=b.setup(key)
        np.testing.assert_allclose(exact,truth,atol=2.e-5)
