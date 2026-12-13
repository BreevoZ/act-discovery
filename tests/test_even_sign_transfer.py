import numpy as np
import pytest
from actx import even_sign_transfer as s


def test_indexing_and_absent_groups():
    base=np.arange(6,11)
    i=np.array([8,6,7])
    d=np.array([1.,2.,3.])
    x=np.array([-2.,2.,-1.])
    _,y,n,labels=s.align(base,{'first':(i,d,x),'last':(i+2,d,x)})
    assert labels==['first','last']
    np.testing.assert_array_equal(n[:,0],[2.,3.,1.,0.,0.])
    np.testing.assert_array_equal(y[:,1],[0.,0.,2.,-1.,-2.])
    with pytest.raises(ValueError):
        s.align(base,{'a':(np.array([6,6,7]),d,x)})
    f=s.s.Family(y,n)
    np.testing.assert_array_equal(f.n,[3,3])
