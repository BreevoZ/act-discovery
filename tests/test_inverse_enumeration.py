import numpy as np
import pytest
from actx import inverse_enumeration as e


@pytest.mark.parametrize('design',e.DESIGNS)
def test_moments(design):
    a=e.analyze(e.e.example(6823),design)
    assert a['rhs_error']<1.e-10
    if design!='single':
        assert a['g_tuples']<1.e-10 and a['k_tuples']<1.e-10
    else:
        assert a['min_pair']==0. and a['k_tuples']>.01
    if design in ['complete','half','varying']:
        assert a['g_corrected']<1.e-10 and a['k_corrected']<1.e-10
        np.testing.assert_allclose(a['truth'],a['moment_pred'],atol=1.e-10)
    else:
        assert a['g_corrected']>.01 and a['k_corrected']>.01
    if design=='half':
        assert a['g_raw']>1. and a['k_raw']>1. and a['indefinite']>0.
        assert np.isclose(a['singular'],1./128.)


def test_missing_joint_support_and_duplicate_probability():
    draws,p=e.inclusion(4,'mixture')
    q,_,_,pair,triple=e.tuples(draws,p)
    np.testing.assert_allclose(q,[1.,.5,.5,.5,.5])
    np.testing.assert_allclose(np.diag(pair),q)
    assert pair[1,2]>.25
    assert abs(triple[1,2,0]-pair[1,2])<1.e-12
    assert 0.<triple[1,2,2]<pair[1,2]
    with pytest.raises(ValueError):
        e.inclusion(20,'mixture')
    with pytest.raises(ValueError):
        e.inclusion(4,'unexpected')
