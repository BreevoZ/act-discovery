"""Native spherical annuli compared to independently transformed angles."""
import numpy as np
import pytest
from astropy.coordinates import angular_separation
from actx.selection_rings import Counts,EDGES,ARCMIN


def test_annuli():
    rng=np.random.default_rng(6823)
    ra=np.array([0.,359.997,1.,112.,174.,45.,91.,179.,270.])
    dec=np.array([1.,-1.,.84,89.997,-89.9,-44.,33.,-.01,0.])
    chosen=rng.integers(len(ra),size=3000)
    x=(ra[chosen]+rng.normal(0,.60,size=len(chosen)))%360
    y=np.clip(dec[chosen]+rng.normal(0,.35,size=len(chosen)),-90,90)
    q=rng.lognormal(size=len(chosen))
    grid=Counts(x,y,q)
    out=grid.count(ra,dec,workers=3)
    np.testing.assert_equal(grid.count(ra,dec,workers=1),out)
    angle=angular_separation(*np.deg2rad([ra,dec])[:,:,None],*np.deg2rad([x,y]))/ARCMIN
    for j in range(len(ra)):
        np.testing.assert_allclose(np.histogram(angle[j],EDGES,weights=q)[0],out[j,:,0],atol=1e-10)
        np.testing.assert_equal(np.histogram(angle[j],EDGES)[0],out[j,:,1])
    with pytest.raises(ValueError):
        grid.count(ra,dec,workers=0)
    with pytest.raises(ValueError):
        Counts(x,y,q,[0,2,1])


def test_exclusion_and_duplicates():
    x=np.array([0.,0.,359.99,.1])
    obs=Counts(x,np.zeros(4),np.arange(4.)).count([0.],[0.])[0]
    np.testing.assert_equal(obs[0],[3,3])
    np.testing.assert_equal(obs[3],[3,1])


def test_angular_ratio_derivatives():
    from actx.selection_optical import ratio, value, totals, area
    rng=np.random.default_rng(12907)
    a=rng.normal(size=(27,6))
    a[:,:3]=rng.lognormal(size=(len(a),3))
    y,h,j=ratio(a)
    for i in range(len(a)):
        np.testing.assert_allclose(j[i],value(np.delete(a,i,axis=0).sum(axis=0,keepdims=True))[0],atol=1e-12)
        step=1.e-5
        plus=value((a.sum(axis=0)+step*a[i])[None,:])
        minus=value((a.sum(axis=0)-step*a[i])[None,:])
        np.testing.assert_allclose((plus-minus)[0]/(2*step),h[i],atol=1.e-10)
    assert y[4]==pytest.approx(y[0]+y[3])
    sky=np.broadcast_to(area(EDGES[:-1],EDGES[1:]),(100,3,len(EDGES)-1))
    for window in [(3,10,15,24),(0,1,15,24),(10,15,24,36)]:
        x,b=totals(sky,EDGES,window)
        np.testing.assert_allclose(x,0.,atol=1.e-17)
        np.testing.assert_allclose(b,area(*window[:2]))
