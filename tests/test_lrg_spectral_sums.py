import numpy as np
import pytest
from actx import lrg_spectral_sums as s


def test_site_and_angle_clearance_both_required():
    index = np.arange(4*16)
    ok = np.r_[True,True,False,True, np.ones(64,bool)]
    ok[4+7:4+16] = False
    ok[4+16+8:4+32] = False
    counts,use,angles = s.paired(ok,index,4)
    np.testing.assert_array_equal(counts,[7,8,16,16])
    np.testing.assert_array_equal(use,[False,True,False,True])
    np.testing.assert_array_equal(np.flatnonzero(angles),np.r_[16:24,48:64])
    v = np.column_stack([np.arange(64.)+i for i in range(4)])
    avg = s.average(v[angles],index[angles]//16,counts,use)
    np.testing.assert_allclose(avg[1],v[16:24].mean(axis=0))
    np.testing.assert_allclose(avg[3],v[48:].mean(axis=0))
    np.testing.assert_array_equal(avg[~use],0.)
    with pytest.raises(ValueError):
        s.average(v,index//16,counts,use)


def test_sparse_angles_in_declination_order():
    rng = np.random.default_rng(190)
    index = rng.permutation(32)[:29]
    valid = np.ones(31,bool)
    count,keep,angles = s.paired(valid,index,2)
    mask = np.bincount(index//16,minlength=2)
    np.testing.assert_array_equal(count,mask)
    assert keep.all() and angles.all()
    index[2] = index[1]
    with pytest.raises(ValueError):
        s.paired(valid,index,2)
