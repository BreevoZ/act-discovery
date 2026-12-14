import numpy as np
from actx import radio_random_data as r


def test_random_limits_galactic_exclusion_and_half_labels():
    ra=np.r_[np.full(7,180.),266.41]
    dec=np.array([0.,0.,0.,-34.6,0.,23.,0.,-28.94])
    z=np.array([.45,1.05,.449,.8,.7,.7,.71,.6])
    w=np.array([1.,1.,1.,1.,0.,1.,.1,1.])
    use,flow=r.optical(ra,dec,z,w)
    np.testing.assert_equal(use,[0,6])
    np.testing.assert_equal(flow,[8,5,3,2])
    for cap in r.CAPS:
        a=r.halves(cap)
        assert abs(a.mean()-.5)<.005
        np.testing.assert_equal(a,r.halves(cap))
