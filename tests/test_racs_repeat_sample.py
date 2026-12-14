import numpy as np
import pytest
from actx import racs_repeat_sample as a


def test_signed_gaussian_moments():
    # Represent a known beam and an extended source as real second moment matrices.
    beam=np.array([[170.,44.],[44.,211.]])
    source=np.array([[40.,-14.],[-14.,27.]])
    def recover(m):
        s,v=np.linalg.eigh(m)
        return a.moment(np.sqrt(s[1]),np.sqrt(s[0]),np.rad2deg(np.arctan2(v[1,1],v[0,1])))
    t,b=recover(beam)
    u,y=recover(beam+source)
    np.testing.assert_allclose(y-b,(40.-27.)-28.j)
    np.testing.assert_allclose(a.implied(u-t,y-b),np.sqrt(np.linalg.eigvalsh(source)[::-1]))
    np.testing.assert_allclose(a.implied(-3.,5.+0.j),[1.,0.])
    np.testing.assert_allclose(a.unit(np.array([0.,1.j,-3.+4.j])),[0.,1.j,-.6+.8j])
    with pytest.raises(ValueError):
        a.moment(3.,4.,30.)


def test_axis_rotation():
    a1,b1=a.moment(np.array([15.,15.]),[10.,10.],[21.,60.])
    a2,b2=a.moment([15.,15.],[10.,10.],[201.,150.])
    np.testing.assert_allclose(a1,a2)
    np.testing.assert_allclose(b1,b2*[1.,-1.])
