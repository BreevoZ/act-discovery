import numpy as np
from actx.angular_null import kernel,components,combine,potential,noise_ratio,norm_terms,ring_components
from actx.aperture import H
from actx.measure import R
from actx.geometry import modes
from scipy.special import roots_legendre


def test_rotation_derivative():
    rng=np.random.default_rng(583)
    z=rng.uniform(-1.05,1.05,2000)+1j*rng.uniform(-1.05,1.05,2000)
    d=.6
    eps=2.e-6
    for m in [1,2,3,4,7]:
        df=(potential(d+(z-d)*np.exp(1j*eps),d,m)-potential(d+(z-d)*np.exp(-1j*eps),d,m))/(2*eps)
        np.testing.assert_allclose(df,kernel(z,d,m),atol=2.e-10)


def test_null_on_each_circle():
    # Even a narrow shell straddling the aperture boundary must vanish.
    angle=np.arange(8192)*2*np.pi/8192
    for delta in [.15,.5,1.,1.8,3.]:
        z=delta+np.linspace(0.,1+delta,23)[:,None]*np.exp(1j*angle)
        np.testing.assert_allclose(kernel(z,delta).mean(axis=1),0.,atol=5.e-14)


def test_rotation_covariance_and_noise():
    x,w=roots_legendre(48)
    z=(x[:,None]+1)*.5*np.exp(1j*np.arange(64)*np.pi/32)
    a=1.56
    d=.51
    u=combine(components(z*np.exp(1j*a)),d,a)
    np.testing.assert_allclose(u,kernel(z,d),atol=1.e-14)
    var=(w*(x+1)*np.pi/2)@np.mean(abs(u)**2,axis=1)
    np.testing.assert_allclose(var/norm_terms()[0],noise_ratio(d),rtol=1.e-12)


def test_retains_host_and_rejects_companion():
    angle=np.arange(128)*np.pi/64
    z=R[:,None]*np.exp(1j*angle)/H
    host=np.exp(-3*abs(z)**2)*(1+.6*z.real*z.imag+.4*(z.real**2-z.imag**2))
    v=ring_components(modes(host))
    np.testing.assert_allclose(v[0].imag/v[0].real,.75,atol=1.e-10)
    d=.68
    other=np.exp(-abs(z-d)**2/(2*.19**2))
    u=ring_components(modes(host+other))
    assert abs(u[0]-v[0])>1.e-4
    np.testing.assert_allclose(combine(u,d),v[0],atol=5.e-9)


def test_random_direction_average():
    from actx.null_sky import filters
    rng=np.random.default_rng(40)
    x,y=rng.normal(size=(2,8,3))+1j*rng.normal(size=(2,8,3))
    delta=rng.uniform(.1,1.,8)
    phi=rng.uniform(-np.pi,np.pi,8)
    f=filters(x,y,delta,phi)
    np.testing.assert_allclose(f['reference']['x'],f['random']['x'])
    u=np.stack([np.ones_like(delta),1/delta**2,np.ones_like(delta)],axis=1)
    np.testing.assert_allclose(f['random']['total'],((x.conj()*y).real*u).sum(axis=1))
    np.testing.assert_allclose(f['delta_random']['cross'],f['null']['cross']-f['random']['cross'])
