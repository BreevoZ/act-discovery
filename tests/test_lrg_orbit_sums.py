import numpy as np
import pandas as pd
import pytest

from actx import lrg_orbit_sums as m


def test_angle_average_has_unit_mass_even_with_rejections():
    valid = np.ones((3,16),bool)
    valid[1,1::2] = False
    valid[2,:] = False
    x = np.tile(np.arange(16.)[None,:,None],(3,1,4))*valid[:,:,None]
    w = m.average(valid,x)
    np.testing.assert_array_equal(w["n_orbit"], [16,8,0])
    np.testing.assert_allclose(w["orbit"][:,0],[7.5,7.,0.])
    np.testing.assert_allclose(w["odd"][:,0],[8.,0.,0.])
    np.testing.assert_allclose(w["even"][:,0],[7.,7.,0.])
    x[1,1,0] = 2.
    with pytest.raises(ValueError):
        m.average(valid,x)


def test_sphere_crosses_seam_and_fixed_radius():
    cra = np.array([.001,359.999,101.])
    cdec = np.array([-32.,10.,21.])
    dist = np.array([2.1,.65,.02])
    theta = np.array([2.,3.,-1.])
    ra,dec = m.o.geo.destination(cra,cdec,dist,theta)
    t = pd.DataFrame(dict(ra=ra,dec=dec,cra=cra,cdec=cdec,r=dist))
    x,y = m.r.rotate(t)
    vector = m.o.geo.vector(cra[:,None],cdec[:,None],x.reshape(3,-1),y.reshape(3,-1))
    np.testing.assert_allclose(vector,dist[:,None]*np.exp(1.j*(theta[:,None]+m.r.DELTA)),atol=1.e-9)
    for ring in x.reshape(3,-1)[:2]:
        assert (ring<1.).any() and (ring>359.).any() and np.all((ring>=0.) & (ring<360.))


def test_constant_and_dipole_quadrature():
    phi = m.r.DELTA
    valid = np.ones((1,len(phi)),bool)
    value = np.stack([np.ones_like(phi), np.cos(phi),np.sin(2*phi),np.cos(7*phi)],axis=1)
    data = m.average(valid,value[None])
    for key in ["orbit","even","odd"]:
        np.testing.assert_allclose(data[key][0],[1.,0.,0.,0.],atol=1.e-14)
