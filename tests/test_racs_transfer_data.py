import numpy as np
from actx import racs_transfer_data as c


def test_new_rows_match_published_coordinates():
    ra,dec=c.grid()
    assert len(ra)==19*96
    np.testing.assert_allclose(ra[:5*96:96],[1.875,0.,1.875,0.,1.875])
    np.testing.assert_allclose(dec[[0,96,192]],[-55.57,-53.59,-51.69])


def test_no_change_in_shared_grid_or_pseudo_grid():
    rng=np.random.default_rng(3141)
    ra=rng.uniform(0.,360.,400)
    dec=rng.uniform(-48.,-30.,400)
    q,d,r=c.template(ra,dec)
    w,e,k=c.b.b.template(ra,dec)
    np.testing.assert_allclose(q,w,atol=1.e-10)
    np.testing.assert_allclose(e,d,atol=1.e-10)
    np.testing.assert_equal(r,k+2)
    delta=rng.uniform(-30.,-25.,400)
    x,a,_=c.template(ra,delta,True)
    w,e,k=c.b.b.template(ra,-60.-delta)
    np.testing.assert_allclose(x,w,atol=1.e-10)
    np.testing.assert_allclose(a,e,atol=1.e-10)


def test_adjacent_48_field_row_is_immaterial():
    ra,dec=np.meshgrid(np.linspace(0.,7.5,63),np.linspace(-55.,-48.,59))
    assert c.audit(ra.ravel(),dec.ravel())<1.e-10
    a,u,_=c.template(ra.ravel(),dec.ravel())
    x,y,_=c.template(360.-ra.ravel(),dec.ravel())
    np.testing.assert_allclose(a,-x,atol=1.e-10)
    np.testing.assert_allclose(u,y,atol=1.e-10)
