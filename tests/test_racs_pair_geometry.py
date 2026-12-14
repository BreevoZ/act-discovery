import numpy as np
import pytest
from actx import racs_pair_geometry as a


def test_joint_deletions_preserve_group_estimand():
    y=np.arange(21.).reshape(7,3)
    g=np.array([0,0,1,1,2,2,2])
    z=np.arange(7)%2==1
    for flag in [None,z]:
        ids,n,est=a.block(y,g,flag)
        np.testing.assert_array_equal(n,[2,2,3])
        for v,j in zip(est,[-1,*ids],strict=True):
            keep=g!=j
            expected=y[keep].mean(axis=0) if flag is None else (
                y[z&keep].mean(axis=0)-y[~z&keep].mean(axis=0))
            np.testing.assert_allclose(v,expected,atol=1.e-12)
    with pytest.raises(ValueError):
        a.block(y,g,g==0)


def test_radial_cap():
    z=np.array([0.,1.j,4.-3.j])
    np.testing.assert_allclose(a.cap(z,2.),[0.,1.j,1.6-1.2j])
