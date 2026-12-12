import numpy as np
from scipy.special import eval_legendre
from astropy.coordinates import angular_separation
from actx.tomo_project import compute,impulse,CUTS,EDGES,STEPS,window
from actx.tomo_maps import redshifts,longbands,beam,CAP
from actx.lrg_catalog import Sky
from actx.geometry import ARCMIN


def test_crossing_the_meridian():
    rng=np.random.default_rng(681)
    n=1900
    pts=np.zeros((n,7))
    pts[:,0]=rng.uniform(-2.,2.,n)%360.
    pts[:,1]=rng.uniform(-45.,-42.,n)
    pts[:,2]=rng.uniform(.400001,1.099999,n)
    pts[:,3]=rng.uniform(.9,1.4,n)
    pts[:,4]=rng.integers(1,4,n)
    pts[:,5]=rng.integers(0,3,n)
    pts[:,6]=1.
    ra=np.array([.1,359.8,.0,pts[0,0]])
    dec=np.array([-43.,-44.,-43.3,pts[0,1]])
    z=np.array([.45,.6,.85,.98])
    pts[0,5]=0
    sky=Sky(pts,workers=1)
    scale=rng.random((7,2))*[1.1e-5,-.23e-5]
    r=compute(sky,ra,dec,z,scale)
    check=np.zeros_like(r)
    for i,(a,d,e) in enumerate(zip(ra,dec,z)):
        distance=angular_separation(np.deg2rad(a),np.deg2rad(d),np.deg2rad(pts[:,0]),np.deg2rad(pts[:,1]))/ARCMIN
        k=(distance<EDGES[-1])&(pts[:,5]!=2)
        t=np.searchsorted(EDGES,distance[k],side='right')
        j=redshifts(pts[k,2])
        s=(pts[k,2]-e)/(1.+e)
        u=np.searchsorted(CUTS,abs(s),side='right')
        g=pts[k,5].astype(int)
        v=impulse((2*np.sin(.5*distance[k]*ARCMIN))**2)
        np.add.at(check[i],(j,t,u,(s>=0.).astype(int),g),v*(pts[k,3]*scale[j,g])[:,None])
    np.testing.assert_allclose(check,r,rtol=2.e-8,atol=1.e-9)
    assert r[3,:,0].sum()!=0.


def test_impulse_against_scipy():
    x=np.linspace(0,.00029,51)
    ell=np.arange(CAP+1)
    p=eval_legendre(ell[:,None],1.-x[None,:]*.5)
    direct=longbands()@(p*((2*ell+1)*beam(ell)/(4*np.pi))[:,None])
    np.testing.assert_allclose(impulse(x),direct.T,atol=5.e-8,rtol=1.e-10)
    np.testing.assert_allclose(impulse(x[:1])[0],window()[0])

