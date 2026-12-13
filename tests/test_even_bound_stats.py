import numpy as np
import pytest
from scipy.stats import t
from actx import even_bound_stats as s


def test_bound_accounting_and_negative_result():
    r=s.sensitivity(.040,.01,45,.05,.01,5.)
    low=.040-t.ppf(1.-.05/4.,44)*.01
    assert np.isclose(r['lower'],low)
    assert np.isclose(r['L_point'],.8)
    assert np.isclose(r['common_low'],low/.01)
    assert np.isclose(r['K_remaining'],(low-.005)/5.)
    assert np.isclose(r['p_sensitivity'],t.sf(3.5,44))
    z=s.sensitivity(-.04,.02,45,.05,np.nan,8.)
    assert z['K_low']==z['L_point']==0.
    assert np.isnan(z['common_low'])
    with pytest.raises(ValueError):
        s.sensitivity(.04,.02,45,.002,.003,8.)
