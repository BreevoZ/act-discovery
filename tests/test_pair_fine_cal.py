import numpy as np
import pytest
from actx import pair_fine_cal as c
from scipy import fft


@pytest.mark.parametrize('dec',[0.,17.])
def test_modes(dec):
    ix,b,w,p,d=c.operators(c.N,dec)
    assert p.min()>0.
    np.testing.assert_allclose(p,np.bincount(b,weights=w))
    ell,_=c.cov.band_grid(c.N,dec)
    allowed=(ell<4000.)&(ell>0.)
    np.testing.assert_array_equal(ix[1:],np.flatnonzero(allowed))
    rng=np.random.default_rng(7)
    z=rng.normal(size=ell.shape[:1]*2)
    s=abs(fft.rfft2(z))**2
    q=np.zeros_like(s)
    for k,u in enumerate([1.,1./np.cos(np.deg2rad(dec))]):
        q+=abs(fft.rfft2((np.roll(z,-1,axis=k)-z)*u))**2
    np.testing.assert_allclose(q.ravel()[ix[1:]]/d[1:],s.ravel()[ix[1:]],rtol=1.e-9,atol=2.e-7)


@pytest.mark.parametrize('gradient',[True,False])
def test_transfer(gradient):
    rng=np.random.default_rng(311)
    n=c.N
    y,x=np.indices((n,n))
    good=(x-219)**2+(y-300)**2>20**2
    good[-1,:]=False
    good[:,-1]=False
    win=c.cov.taper(good)
    fields=rng.normal(size=(2,n,n))
    fields[1]=-.138*fields[0]+.18
    val,pop=c.spectra(fields,win,-9.,gradient)
    assert np.min(val[:,0,0])>0.
    np.testing.assert_allclose(val[:,1,0]/val[:,0,0],-.138,atol=1.e-10)
    np.testing.assert_allclose(val[:,1,1]/val[:,0,0],.138**2,atol=1.e-10)
