import numpy as np
import pytest
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from actx import radio_spectrum_data as s


def catalog(ra,dec):
    v=dict(ra=np.array(ra),dec=np.array(dec))
    return cKDTree(s.o.rb.xyz(v['ra'],v['dec'])),v


@pytest.mark.parametrize('shift',s.SHIFT)
def test_reciprocal_shift_against_full_pairwise(shift):
    a=catalog([359.9999,0.006,15.,15.03,92.4],[0.,0.,-38.,-38.,-29.])
    b=catalog((np.array([0.,15.01,15.09,92.4])+shift)%360,[0.,-38.,-38.,-28.999])
    i=np.arange(5)
    j,sep,rec,n=s.match(i,a,b,shift)
    x=SkyCoord(a[1]['ra']+shift,a[1]['dec'],unit='deg')
    y=SkyCoord(b[1]['ra'],b[1]['dec'],unit='deg')
    mat=x[:,None].separation(y[None,:]).arcsec
    np.testing.assert_equal(j,mat.argmin(axis=1))
    np.testing.assert_allclose(sep,mat.min(axis=1),atol=1.e-8)
    np.testing.assert_equal(rec,mat.argmin(axis=0)[j]==i)
    np.testing.assert_equal(rec,[True,False,True,False,True])
    dist=y[:,None].separation(y[None,:]).arcsec
    np.testing.assert_allclose(n,np.sort(dist,axis=1)[j,1],atol=1.e-6)
    if not shift:
        assert s.check(i,a[1],j,b[1],sep)[1]==len(i)


def test_unexamined_neighbors_veto_reverse_pair():
    a=catalog([12.,12.001],[0.,0.])
    b=catalog([12.00099,15.],[0.,0.])
    assert not s.match(np.array([0]),a,b,0.)[2].item()


def test_spectral_index_convention_and_errors():
    f=np.array([60.,30.,220.])
    ind=np.array([-1.,-.48,.2])
    g=f/(1400./843.)**ind
    data=dict(n_flux=f,s_flux=g,n_error=.04*f,s_error=.03*g)
    x,e=s.slope(data,slice(None))
    np.testing.assert_allclose(x,ind)
    np.testing.assert_allclose(e,.05/np.log(1400./843.))
    for area in s.AREAS:
        np.testing.assert_equal(s.order(area,*s.order(area,f,g)),(f,g))
    with pytest.raises(ValueError):
        s.alpha(f,-g)


def test_flux_limits_and_mutual_isolation():
    f=np.array([30.,299.,300.,90.,29.,50.,60.,98.])
    g=np.array([20.,499.,499.,500.,39.,60.,81.,105.])
    np.testing.assert_equal(s.flux(f,g),[1,1,0,0,0,1,1,1])
    near=np.full(len(f),90.01)
    near[5]=90.
    sep=np.full(len(f),15.)
    sep[6]=15.1
    np.testing.assert_equal(s.classify(f,g,near,sep,np.arange(len(f))!=7),[1,1,0,0,0,0,0,0])
