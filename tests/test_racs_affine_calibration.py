import numpy as np
from scipy.special import expit
from actx import racs_affine_calibration as c


def test_intercept_match_and_slope_ridge():
    x=np.linspace(-6.,5.,191)
    y=expit(-2.1+.4*x)
    for case in ['intercept','slope']:
        a,b=c.fit(x,y,case)
        residual=expit(a+b*x)-y
        np.testing.assert_allclose(residual.sum(),0.,atol=1.e-8)
        if case=='intercept':
            assert b==1.
        else:
            assert .4<b<1.
            assert abs(residual@x+b-1.)<1.e-8


def test_propagation_of_calibration_slope():
    rng=np.random.default_rng(7189)
    x=rng.normal(size=121)
    y=expit(-3.+x*.57)
    fold=np.arange(len(x))%5
    r=rng.normal(size=len(x))*.02
    gain=c.predict(x,y,r,fold,'slope')[0]
    h=1.e-5
    def loss(w):
        eta=np.zeros_like(x)
        for i in range(5):
            mask=fold==i
            a,b=c.fit(x[~mask],y[~mask],'slope')
            eta[mask]=a+b*(x[mask]-w*c.z.BETA*r[mask])
        return 1000.*np.mean(np.logaddexp(0.,eta)-eta*y)
    np.testing.assert_allclose(gain,(loss(-h)-loss(h))/(2.*h),atol=1.e-7)
