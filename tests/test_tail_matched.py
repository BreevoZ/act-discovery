import numpy as np
import pytest
from actx import tail_matched as a


def test_components_and_scaling():
    x = np.array([.12, -.04])
    sims = x+.025*np.random.default_rng(882).normal(size=(500,2))
    v = a.nonzero(x,sims)
    assert v['upper'] < .001
    ref = a.nonzero(x*1.e-9,sims*1.e-9)
    np.testing.assert_allclose(ref['statistic'],v['statistic'])
    zero = a.nonzero(x*0.,sims-x)
    assert zero['upper'] == zero['boot'] == 1.
    with pytest.raises(ValueError):
        a.nonzero(x,np.ones((6,2)))


def test_overlapping_power_criteria():
    p = np.array([.03,.1,.002,.001])
    cloud = p + np.random.default_rng(82531).normal(size=(750,4))*[.02,.02,.001,.001]
    out = a.injection(p,cloud,trials=20)
    for low,high in zip(out[::2],out[1::2],strict=True):
        assert high['critical'] > low['critical']
        assert high['rejection'] <= low['rejection']
        assert low['trials'] == high['trials'] == 20


def test_order():
    assert a.indices(a.PRIMARY) == [8,9,26,27]
    assert a.b.FIELDS[13] == 'k_mv'
