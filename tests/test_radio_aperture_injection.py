import numpy as np
from scipy.integrate import quad
from actx import radio_aperture_injection as m


def test_gaussian_normalization_and_null_response_integral():
    for sigma in [.5,2.]:
        r=2.1
        x=1.-np.exp(-.5*(r/sigma)**2)
        assert np.isclose(m.response(r,sigma,0.),x*x/(np.pi*r*r))
        integral=quad(lambda t:2*np.pi*t*m.response(r,sigma,t),0.,24.)[0]
        assert abs(integral)<1.e-10
    a,b=m.expectation(2.1,.5)
    assert a<0<b and a+b<0


def test_native_source_and_continuum_close_on_average():
    x,y,se=m.native(2.1,.7,n=512)
    assert np.all(abs(x-y)<5.*se+.003)
    assert x[0]<0<x[1]
