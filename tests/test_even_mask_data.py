"""Mask-selection tests independent of galaxy files."""
import numpy as np
import pytest
from actx import even_mask_data as m


def test_conditional_attrition():
    group=np.array([8,8,1,1,8,1,1,3,2,2])
    label=np.array([1,0,1,1,0,0,0,0,1,1],bool)
    sample=np.array([m.thin(group,label,11005,j) for j in range(1024)])
    np.testing.assert_array_equal(sample[12],m.thin(group,label,11005,12))
    assert any(not np.array_equal(sample[j],m.thin(group,label,31005,j)) for j in range(12))
    for g in np.unique(group):
        subset=group==g
        np.testing.assert_array_equal(sample[:,subset].sum(axis=1),label[subset].sum())
        np.testing.assert_allclose(sample[:,subset].mean(axis=0),label[subset].mean(),atol=.06)
    with pytest.raises(ValueError):
        m.thin(group,label.astype(int),11005,10)


def test_zero_eligible():
    a=m.fit(None,None,None,np.zeros(3,bool),256)
    assert a.shape==(len(m.META)+m.NOBS,) and not a.any()
