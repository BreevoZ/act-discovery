import numpy as np
from actx import microwave_shift_validation as v


def test_intersection_without_allowed_knots():
    x=np.array([0.,1.,2.])
    lo=np.array([[1.,-2.,1.],[-1.,.5,1.]])
    hi=lo+3.
    np.testing.assert_allclose(v.intersect(x,lo,hi),[[1./3.,2./3.]])
    assert v.intersect(x,np.ones((3,3)),np.ones((3,3)))==[]
    np.testing.assert_allclose(v.intersect(x,-np.ones((2,3)),np.ones((2,3))),[[0.,2.]])


def test_multiple_intersections():
    a=np.array([[-1.,2.,-1.,-1.]])
    np.testing.assert_allclose(v.intersect(np.arange(4.),a,a+4.),[[0.,1./3.],[5./3.,3.]])
