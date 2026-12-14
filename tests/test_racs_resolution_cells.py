import numpy as np
import pytest
from actx import racs_resolution_cells as m


def test_cells_balance_and_recover_fixed_effects():
    rng=np.random.default_rng(7296)
    code=rng.integers(0,25,150)
    z=rng.integers(0,2,len(code))
    z[code==3]=0
    y=rng.normal(size=len(code))
    x=np.column_stack([z,np.eye(25)[code]])
    w,mass,mixed=m.coarsened(code,z)
    np.testing.assert_allclose(w@y,np.linalg.lstsq(x,y,rcond=None)[0][0])
    assert mixed<25 and mass>0.
    np.testing.assert_allclose(np.bincount(code,w),0.,atol=1.e-12)
    np.testing.assert_allclose(w[code==3],0.)
    np.testing.assert_allclose(m.coarsened(code,1-z)[0],-w,atol=1.e-12)


def test_cells_mixed_and_unmixed():
    code=np.array([1,1,1,4,4,6,10])
    z=np.array([1,0,0,1,0,0,1])
    w,mass,count=m.coarsened(code,z)
    assert count==2
    np.testing.assert_allclose(mass,2./3.+.5)
    np.testing.assert_allclose(w,np.array([4.,-2.,-2.,3.,-3.,0.,0.])/7.)
    with pytest.raises(ArithmeticError):
        m.coarsened(code,code>3)


def test_spectral_subsets_and_intercept():
    c=np.r_[np.arange(-3.,2.,.02),m.EDGES]
    parts=m.band_masks(c,'main')
    assert parts['flat'][-2] and not parts['steep'][-2]
    np.testing.assert_array_equal(parts['flat'],parts['band4']|parts['band5'])
    np.testing.assert_array_equal(sum(parts['band'+str(k)] for k in range(6)),1)
    a=np.c_[np.ones(len(c)),c,c**2,np.zeros(len(c)),(c-.5)*5.,c*0.+4.]
    x=m.independent(a)
    np.testing.assert_array_equal(x[:,0],1.)
    assert x.shape[1]==3
