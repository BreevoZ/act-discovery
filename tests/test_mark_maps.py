import numpy as np
import pytest
from scipy.special import sph_harm_y
from actx.lensing import index_alm,synth,taper,loc
from actx.mark_pressure import aperture
from actx.geometry import vector


def test_lensing_codec_synth():
    rng=np.random.default_rng(749212)
    maximum=13
    ell,m=np.tril_indices(maximum+1,0)
    j=rng.permutation(len(ell))
    ell,m=ell[j],m[j]
    key=ell**2+ell+m+1
    a=rng.normal(size=len(key))+1j*rng.normal(size=len(key))*(m>0)
    a[ell<2]=np.nan
    l,b=index_alm(key,a.real,a.imag,maximum)
    assert np.isfinite(b).all()
    u=loc(rng.uniform(-270,240,100),rng.uniform(-90,90,100))
    z=synth(b,u,maximum,epsilon=1.e-12)
    theory=np.zeros(len(z))
    for e,f,v in zip(ell,m,a):
        if e<2:
            continue
        theory+=np.real(v*sph_harm_y(e,f,u[:,0],u[:,1]))*(2 if f>0 else 1)
    np.testing.assert_allclose(theory,z,atol=1.e-10)
    key[1]=key[0]
    with pytest.raises(ValueError,match='coverage'):
        index_alm(key,a.real,a.imag,maximum)


def test_taper():
    w=taper('main')
    assert w.max()==1. and w.min()==0.
    assert np.all(w[:101]==0.) and np.all(w[200:1001]==1.) and w[1500]==0.
    np.testing.assert_allclose(w[[150,1250]],.5)


def test_aperture_pixels():
    hdr=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
             CRPIX1=1.,CRPIX2=6101.,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=201)
    a=np.array([.023,359.987])
    d=np.array([-50.03,-49.947])
    im=np.zeros((201,43200),dtype='>f4')
    h=np.arange(-100,101)
    im[:,h]=np.random.default_rng(9238).normal(size=(201,len(h)))
    r,b=np.meshgrid(-h/120,h/120-50.)
    y=aperture(a,d,hdr,[im]*3,2)
    edges=[0.,1.5,3.,5.,8.,12.,16.5]
    for j in range(2):
        theta=abs(vector(a[j],d[j],r,b))
        weights=[np.exp(-.5*(theta/s)**2)*(theta<=5.5*s) for s in [.75,1.5,3.]]
        weights+=[(theta>=low)&(theta<high) for low,high in zip(edges,edges[1:])]
        for k,u in enumerate(weights):
            wt=u*np.cos(np.deg2rad(b))
            pred=(im[:,h]*wt).sum()/wt.sum()
            np.testing.assert_allclose(pred,y[j,k],atol=1.e-10,rtol=1.e-10)


def test_sparse_harmonic_window():
    from actx.mark_window import window,cross
    maximum=28
    rng=np.random.default_rng(22241)
    u=loc(rng.uniform(-360,360,210),rng.uniform(-90,90,210))
    w=rng.normal(size=len(u))
    n=(maximum+1)*(maximum+2)//2
    a=rng.normal(size=n)+1j*rng.normal(size=n)
    a[:maximum+1]=a[:maximum+1].real
    b=window(w,u,maximum,epsilon=1.e-12)
    s=w@synth(a,u,maximum,epsilon=1.e-12)
    np.testing.assert_allclose(s,cross(b,a,maximum).sum(),atol=1.e-10)
    # Addition theorem for a single direction.
    v=window(np.ones(1),u[:1],maximum,epsilon=1.e-12)
    np.testing.assert_allclose(cross(v,v,maximum),(2*np.arange(maximum+1)+1)/(4*np.pi),atol=1.e-10)
