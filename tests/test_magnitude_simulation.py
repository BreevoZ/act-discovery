import numpy as np
from scipy.stats import t as student
from actx import magnitude_simulation as m
from actx.inference import holm


def test_stepdown():
    rng=np.random.default_rng(5712)
    z=rng.normal(2.25,1.2,(231,4))
    for n in [13,215]:
        ref=np.array([holm(row)<=.05 for row in student.sf(z,n)])
        np.testing.assert_array_equal(ref,m.rejection(z,n))


def test_spatial_null():
    rng=np.random.default_rng(742)
    s=rng.standard_normal((16,4))
    h=np.repeat(np.arange(4),4)
    scale,ch,mult=m.template(s,h)
    w=scale/scale.sum()
    cov=s.T@s
    for rho in (0.,.2,1.):
        y=m.draw(s,h,16000,rng,'normal',rho)
        z,e,g=m.errors(y,w,h)
        truth=(1+rho*(mult-1))*np.diag(cov)
        np.testing.assert_allclose(z.var(axis=0),truth,rtol=.045)
        assert e.shape==z.shape and g.shape==z.shape
        shift=rng.normal(size=4)
        x,f,k=m.errors(y[:37]+w[:,None]*shift,w,h)
        np.testing.assert_allclose(x,z[:37]+shift,atol=1.e-12)
        np.testing.assert_allclose(e[:37],f,atol=1.e-12)
        np.testing.assert_allclose(g[:37],k,atol=1.e-12)
