import numpy as np

from actx import lrg_xray_sums as a


def test_projection_recomputes_local_normalization():
    keep = np.array([True,False,True,True,True,False])
    h = np.array([0,0,0,3,3,6])
    c = np.array([2.,10.,1.,3.,4.,5.])
    near = np.array([1,2,3,5])
    w, trunc = a.conditional_weight(keep, h, c, near)
    np.testing.assert_allclose(w,[2./3.,6./7.])
    np.testing.assert_allclose(trunc,[2./3.,1.])


def test_only_accepted_sites_in_contribution_but_all_in_denominator():
    h = np.array([0,0,0,1,1,2])
    g = np.array([0,0,0,1,1,1])
    keep = np.array([True,False,True,True,True,True])
    c = np.array([1.,2.,3.,1.,5.,4.])
    near = np.array([0,1,4])
    spec = np.array([0,1,1],bool)
    shell = np.array([0,0,1])
    dz = np.array([1,1,3])
    field = np.ones((3,4))*3.
    counts, cubes, error = a.summarize(g,3,h,keep,c,near,shell,dz,field,spec,~spec,~spec,spec)
    np.testing.assert_equal(counts,[2,3,0])
    assert error < 1.e-13
    assert cubes[0,0,1,0,1,1] == -1.5
    assert cubes[0,0,1,1,0,0] == 0.
    np.testing.assert_allclose(cubes[1,1,3,0,1,1],2.)
    np.testing.assert_allclose(cubes[1,1,3,5,1,1],1.5)


def test_galactic_coverage():
    ra = np.array([0.,60.,180.,240.])
    dec = np.array([0.,-30.,0.,30.])
    sky = a.SkyCoord(ra,dec,unit="deg").galactic
    i = abs(sky.b.deg)>20.
    np.testing.assert_equal(a.west(ra[i], dec[i]), sky.l.deg[i]>180.)
