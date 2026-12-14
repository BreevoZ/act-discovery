import numpy as np
import pytest
from actx import radio_mosaic as z


def test_image_coordinates():
    names=np.array(['J0220M40','C1930M32','C0000M28'])
    np.testing.assert_allclose(z.m.image(names),[[35.,292.5,0.],[-40.,-32.,-28.]])
    for key in ['J2260M20','C2440M20','J0030M91','J020M50','M1330M22']:
        with pytest.raises(ValueError):
            z.m.image(np.array([key]))


@pytest.mark.parametrize('jump',[0.,-.07,.21])
def test_step_with_unbalanced_edges_and_slopes(jump):
    rng=np.random.default_rng(298)
    n=2400
    dec=rng.uniform(-40.,-36.,n)
    ra=rng.uniform(0.,360.,n)
    flux=rng.uniform(30.,180.,n)
    x=dec+38.
    y=jump*(x>=0.)+.23*x+.04*abs(x)+np.log(flux/50.)+.3*z.s.region(ra)
    y[np.abs(x)>1.6]+=100.
    v=z.m.Data(np.arange(n),ra,dec,flux,z.s.EDGES,ra,dec,y[:,None],['answer'])
    h,k=z.step(v,-38.,1.5,(12,6))
    assert k==np.sum(abs(x)<1.5)
    np.testing.assert_allclose(h.value,jump,atol=1.e-10)
    np.testing.assert_allclose(h.delete,jump,atol=1.e-10)


def test_pair_deletion_correctly_reuses_absent_region():
    a=z.q.Effect(np.array([1.]),np.array([[.75],[1.2]]),None,np.array([2,3]),None)
    b=z.q.Effect(np.array([.4]),np.array([[.8],[.5]]),None,np.array([3,5]),None)
    key,value,deleted=z.paired([a,b])
    np.testing.assert_equal(key,[2,3,5])
    np.testing.assert_allclose(value,[.7])
    np.testing.assert_allclose(deleted[:,0],[.575,1.,.75])
