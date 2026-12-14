import numpy as np
import pytest
from actx import racs_gaussian_envelope as e


def test_continuum_extremizers_and_endpoints():
    s=np.r_[np.linspace(.0001,.99999,101),1.]
    v,h=e.line(s)
    np.testing.assert_allclose(e.envelope(v)[1],h,atol=1.e-12)
    m=np.linspace(e.TOUCH,-.001,101)
    v,h=e.line(m)
    np.testing.assert_allclose(e.envelope(v)[0],h,atol=1.e-12)
    for x in [0.,16.]:
        np.testing.assert_allclose(e.envelope(x),[0.,0.],atol=1.e-13)
    with pytest.raises(ValueError):
        e.envelope(17.)


def test_contact_and_lower_chord_are_attainable():
    s=e.TOUCH
    slope=(1.-s-s*s)/(2.*s*(2.+s))
    assert slope==pytest.approx(-e.H0/(16.-e.V0))
    for share in np.arange(0.,1.,.05):
        v=share*e.V0+(1.-share)*16.
        assert e.envelope(v)[0]==pytest.approx(share*e.H0)


def test_envelope_matches_independent_dense_power_optimization():
    v=np.linspace(.3,15.8,53)
    predicted=np.stack(e.envelope(v),axis=1)
    observed=e.discrete(np.linspace(0.,5.,16385),v)
    np.testing.assert_allclose(observed,predicted,atol=3.e-6)


def test_sharp_weight_ceiling():
    for w in [1.,1.1,2.,8.,100.]:
        v=e.ceiling(w)
        assert 1.+e.envelope(v)[1]/v==pytest.approx(w)
        assert 1.+e.envelope(.99*v)[1]/(.99*v)>w
