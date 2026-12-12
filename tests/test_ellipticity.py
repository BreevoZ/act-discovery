import numpy as np
from actx.geometry import modes
from actx.ellipticity import e2_response
from actx.sky_noise import polynomials,correct


def test_shear_response():
    # Check recovery on both the analysis mesh and a finer quadrature.
    assert max_shear_error(40)<.005
    assert max_shear_error(1000)<1.e-5


def max_shear_error(n):
    errors=[]
    r=(np.arange(2*n)+.5)/n
    p=np.exp(1j*np.arange(96)*np.pi/48)
    x=(r[:,None]*p)*np.exp(-1j*.70)
    for s in [.05,.17,.25]:
        e=.0001
        a=.29**2*(1+e)**2+s**2
        b=.29**2*(1-e)**2+s**2
        y=np.exp(-.5*(x.real**2/a+x.imag**2/b))
        c=modes(y)[None]
        for win in [(0,.5),(.3,.8),(0,1.3)]:
            q,apparent,v=e2_response(c,win,s,r)
            errors.append(float(abs((q/v)[0]/(e*np.exp(1j*1.4))-1)))
            assert v[0]<apparent[0]
    return max(errors)


def test_noise_polynomials():
    rng=np.random.default_rng(912)
    data=rng.normal(size=(17,6))+1j*rng.normal(size=(17,6))
    zero=np.zeros((2,*data.shape),complex)
    res=correct(data,zero)
    for key,value in polynomials(data).items():
        np.testing.assert_allclose(res[key],value)
    # If noise is an equal-weight pair +/- n, antithetic debiasing is exact on average.
    noise=rng.normal(size=data.shape)+1j*rng.normal(size=data.shape)
    bank=np.stack([noise,-noise])
    pos,neg=correct(data+noise,bank),correct(data-noise,bank)
    for key,value in polynomials(data).items():
        np.testing.assert_allclose((pos[key]+neg[key])/2,value,atol=1.e-12)
