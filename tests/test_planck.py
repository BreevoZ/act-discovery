import numpy as np
from scipy.special import sph_harm_y
from actx.lensing import loc,synth,taper
from actx.planck_io import ROT,galactic,verify_rotation
from actx.planck_maps import filters
from actx.scale_fields import beam


def test_galactic():
    ra=np.array([0.,0.,266.4051,192.85948,360.,10.,295.,8.4,170.1])
    dec=np.array([-89.,0.,-28.936175,27.12825,89.,-48.,50.,14.,.1])
    np.testing.assert_allclose(ROT.T@ROT,np.eye(3),atol=2.e-15)
    verify_rotation(ra,dec)
    theta,phi=galactic(ra,dec).T
    assert abs(theta[2]-np.pi/2.)<1.e-5
    assert abs(theta[3])<1.e-6
    assert min(phi[2],2*np.pi-phi[2])<1.e-5


def test_bands():
    b=filters()
    a=np.arange(len(b['long']))
    np.testing.assert_allclose(b['long'],b['middle']+b['low'],atol=1.e-14)
    np.testing.assert_allclose(b['long'],beam(a)*taper('long'))
    assert (b['to400'][400:]==0.).all() and (b['below100'][100:]==0.).all()


def test_synthesis_orientation():
    lmax=83
    a=np.zeros((lmax+1)*(lmax+2)//2,complex)
    u=galactic(np.array([.1,326.,211.,350.]),np.array([5.,42.,-30.,19.]))
    q=np.zeros(len(u))
    for j,m,b in [(4,0,.7),(23,2,2.3-1.j),(36,17,1.j),(83,81,-1.3+.1j)]:
        a[j+m*(2*lmax+1-m)//2]=b
        q+=np.real(b*sph_harm_y(j,m,*u.T))*(1 if m==0 else 2)
    np.testing.assert_allclose(synth(a,u,lmax),q,atol=4.e-8)
