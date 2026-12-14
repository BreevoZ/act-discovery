import itertools
import numpy as np
import pytest
from actx import racs_at20_sample as m


def test_missing_bounds_enumerate_all_class_assignments():
    z=np.array([0,0,0,1,1,1,1])
    hit=np.array([True,True,False,True,True,True,False])
    measured=np.array([False,True,True,False,True,False,False])
    compact=np.array([False,True,True,False,False,False,False])
    y=m.events(hit,measured,compact,z)
    np.testing.assert_array_equal(sum(y[k].astype(int) for k in m.CLASS),np.ones(len(z)))
    assert y['unknown'].sum()==3 and y['compact'].sum()==1
    w=np.where(z==1,.25,-1/3.)
    values=[]
    for assignment in itertools.product([False,True],repeat=3):
        found=y['compact'].copy()
        found[y['unknown']]=assignment
        values.append(w@found)
    assert w@y['lower']==pytest.approx(min(values))
    assert w@y['upper']==pytest.approx(max(values))


def test_classification_treats_nonmatch_as_absent():
    y=m.events(np.array([False]),np.array([True]),np.array([True]),np.array([1]))
    assert y['absent'][0] and not y['compact'][0]
    with pytest.raises(ValueError):
        m.events(np.array([True]),np.array([False]),np.array([True]),np.array([1]))
