import numpy as np
from actx.closure import K,NPHI,taper,plane,product,corrected
from actx.geometry import modes
from actx.measure import R


def test_polar_bessel_matches_angular_sum():
    phi=2*np.pi*np.arange(128)/128
    z=R[:,None]*np.exp(1j*phi)
    value=np.exp(-abs(z-.63+.34j)**2/.13)+7.
    c=modes(value,maximum=22)[None]
    got=plane(c)[0]
    q=np.unique(np.r_[K,2*K])
    bg=np.average(value.mean(axis=1)[R>=1.6],weights=R[R>=1.6])
    for j in (0,14,39):
        psi=2*np.pi*j/NPHI
        phase=(z*np.exp(-1j*psi)).real
        w=R*taper(R)
        expected=np.average(np.mean((value-bg)*np.exp(1j*q[:,None,None]*phase),axis=2),weights=w,axis=1)
        np.testing.assert_allclose(got[:,j],expected,atol=1.e-12)


def test_translation_phase_and_cubic_correction():
    rng=np.random.default_rng(98124)
    q=np.unique(np.r_[K,2*K])
    theta=2*np.pi*np.arange(NPHI)/NPHI
    delta=rng.normal(size=(5,2))
    phase=delta@np.array([np.cos(theta),np.sin(theta)])
    shift=np.exp(1j*q[None,:,None]*phase[:,None,:])
    f=rng.normal(size=shift.shape)+1j*rng.normal(size=shift.shape)
    np.testing.assert_allclose(product(shift*f),product(f),atol=5.e-14)
    np.testing.assert_allclose(product(shift*abs(f)),0,atol=5.e-14)
    g=rng.normal(size=(3,*f.shape))+1j*rng.normal(size=(3,*f.shape))
    ok=np.array([[1,1,0,1,0],[0,1,1,1,1],[1,0,1,1,1]],bool)
    ref=2*product(f)-np.nanmean(np.where(ok[...,None],(product(f+g)+product(f-g))/2+product(g),np.nan),axis=0)
    np.testing.assert_allclose(corrected(f,g,ok),ref,atol=1.e-13)
