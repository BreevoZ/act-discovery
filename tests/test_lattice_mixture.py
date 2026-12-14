import numpy as np
import pytest
from actx import lattice_mixture as mm


def test_identifiable_component():
    p=np.array([.45,.17,.38])
    q=np.array([.60,.08,.32])
    f=.525
    exp=(1.-f)/9.+f*np.outer(q,p)
    y,x=np.indices(exp.shape).reshape(2,-1)
    design=mm.moments(x,y)
    m=mm.model(exp.ravel()@design)
    np.testing.assert_allclose(m[8:],np.r_[f,p,q,0.,0.,0.],atol=1.e-13)
    bad=exp+.006*np.outer(mm.lc.V,mm.lc.Z)
    z=mm.model(bad.ravel()@design)
    np.testing.assert_allclose(z[8:-3],m[8:-3],atol=1.e-13)
    assert abs(z[-3])>.01
    with pytest.raises(ArithmeticError):
        mm.model(design.sum(axis=0))


def test_transition():
    x=np.r_[np.arange(2,33,3),np.arange(33,84,3)]
    index,value,n=mm.profile(x,84)
    assert index[np.argmax(value)]==33 and value.max()==len(x)
    np.testing.assert_array_equal(n,np.arange(29))
    with pytest.raises(ValueError):
        mm.profile(x,85)
