import numpy as np
from astropy.coordinates import SkyCoord
from actx import racs_pair_axes as a


def test_parallel_transport_against_position_angles():
    x=SkyCoord([359.,123.,28.],[-42.,-55.,-31.],unit='deg')
    y=SkyCoord([1.,121.,28.],[-41.,-54.,-30.],unit='deg')
    v=a.transport(x.ra.deg,x.dec.deg,y.ra.deg,y.dec.deg)
    np.testing.assert_allclose(v,np.exp(2.j*(x.position_angle(y)-y.position_angle(x)).rad),atol=1.e-12)
    np.testing.assert_allclose(v*a.transport(y.ra.deg,y.dec.deg,x.ra.deg,x.dec.deg),1.,atol=1.e-12)
    np.testing.assert_allclose(v[-1],1.,atol=1.e-12)
