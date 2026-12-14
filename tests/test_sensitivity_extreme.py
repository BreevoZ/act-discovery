import numpy as np
import pytest
from actx import sensitivity_extreme as h


def test_bound_first_of_two_crossings():
    curve=h.p.Track(0.,np.array([1.,-.25]),np.array([0.,1.]))
    result=h.earliest(curve,.125,.8)
    assert result['status']=='cross'
    assert result['left']<=result['root']<=result['right']<.5
    assert result['right']-result['left']<=h.TOL_T
    np.testing.assert_allclose(curve.value(result['root']),.125,atol=1.e-13)
    assert h.earliest(curve,.251,.8)['status']=='below'
    with pytest.raises(ValueError):
        h.earliest(curve,-.05,.4)


def test_possible_peak_is_not_silently_dropped():
    curve=h.p.Track(0.,np.array([1.,-.25]),np.array([0.,1.]))
    result=h.earliest(curve,.24,.8,tol=1.)
    assert result['status']=='unresolved'
    assert result['root']<0.
