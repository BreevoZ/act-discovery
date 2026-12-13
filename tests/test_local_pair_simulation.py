import numpy as np
from actx import local_pair_simulation as s


def test_design():
    a=s.draw('mixture',6253)
    b=s.draw('mixture',6253)
    np.testing.assert_array_equal(a,b)
    assert np.all(a[1]>0)
    z=s.summary('mixture',np.stack([a,s.draw('mixture',7129)]))
    assert len(z)==14
    assert z[0]['reference']=='global' and z[6]['reference']=='local'
    np.testing.assert_allclose(a[0,[0,3]],a[0,[6,9]])
    np.testing.assert_allclose(a[0,12:],a[0,[2,5]]-a[0,[8,11]],atol=1.e-12)
