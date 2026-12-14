import numpy as np
import pytest
from actx import racs_mid_replication as r


def test_linear_contrasts_and_empty_bins():
    c=np.array([1,1,2,2,3,4,4,5])
    a=np.array([-.51,-.51,-.5,-.5,.4,-.3,-.3,-.2])
    f=np.array([0,1,0,1,0,0,1,0])
    w,q=r.weights(f,a,c)
    np.testing.assert_allclose(w@f,[1.,1.,1.,0.],atol=1.e-10)
    y=np.array([1.,2.,1.,4.,20.,3.,8.,-5.])
    np.testing.assert_allclose(w@y,[3.,1.,4.,3.])
    assert q[2][1]==2 and q[2][0]==1.
    np.testing.assert_allclose(w[:,[4,7]],0.)


def test_differences_require_identical_objects_and_regions():
    i=np.arange(5)
    z=np.arange(4)
    t=np.ones((5,2))
    case=i,[(12,6,z,t)],['site']
    check=i,[(12,6,z,t*.25)],['site']
    np.testing.assert_allclose(r.diff(case,check)[1][0][-1],.75)
    with pytest.raises(AssertionError):
        r.diff(case,(i[::-1],check[1],check[2]))
    with pytest.raises(AssertionError):
        r.diff(case,(i,[(12,6,z[::-1],t)],check[2]))
