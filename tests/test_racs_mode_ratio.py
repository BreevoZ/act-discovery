import numpy as np
import pytest
from actx import racs_mode_ratio as m


def test_quadratic_shapes():
    assert m.solve(1.,0.,-1.)==[(-1.,1.)]
    assert m.solve(-1.,0.,1.)==[(-np.inf,-1.),(1.,np.inf)]
    assert m.solve(0.,-2.,4.)==[(2.,np.inf)]
    assert m.solve(0.,0.,0.)==[(-np.inf,np.inf)]
    assert m.solve(1.,0.,1.)==[]
    assert m.solve(1.,2.,1.)==[(-1.,-1.)]
    assert m.combine([(1.,3.),(-1.,.5),(.5,1.),(6.,7.)])==[(-1.,3.),(6.,7.)]


def test_fieller_contains_accepted_nulls():
    rng=np.random.default_rng(971)
    x=np.linspace(-25.,25.,2001)
    for _ in range(90):
        o,p=rng.normal(size=2)
        pair=rng.normal(size=(2,20))
        so,sp=pair.std(axis=1)
        sr=(pair[0]-pair[1]).std()
        sets,cov=m.invert(o,p,so,sp,sr,1.5)
        ok=abs(o-x*p)<=1.5*np.std(pair[0]-x[:,None]*pair[1],axis=1)
        found=np.zeros(len(x),bool)
        for l,u in sets:
            found|=(x>=l)&(x<=u)
        np.testing.assert_array_equal(ok,found)
        np.testing.assert_allclose(cov,np.cov(pair,ddof=0)[0,1])


def test_fraction_is_conditional():
    assert m.fraction([(0.,2.)],1.,3.)==.5
    assert m.fraction([(-np.inf,np.inf)],1.,3.)==1.
    assert np.isnan(m.fraction([(-2.,.5)],1.,3.))
    with pytest.raises(ValueError):
        m.invert(1.,1.,1.,1.,3.,2.)
