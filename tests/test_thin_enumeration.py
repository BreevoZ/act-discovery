import numpy as np
import pytest
from actx import thin_enumeration as e


def test_enumerated_expectations():
    data=e.example(63107,6)
    rows=[e.test_rate(data,p) for p in e.RATES]
    assert np.ptp([r['signal'] for r in rows])<2.e-11
    assert np.ptp([r['prediction'] for r in rows])>1.e-4
    assert abs(rows[-1]['synthetic']-rows[-1]['synthetic_prediction'])<1.e-10


def test_self_pair_failure():
    data=e.example(140,3)
    data[0][1,1,0]=2.
    with pytest.raises(ValueError):
        e.test_rate(data,.5)
    q,w=e.enumeration(3,.4)
    np.testing.assert_allclose(w@(q[:,1]*q[:,2]),1.)
    np.testing.assert_allclose(w@(q[:,1]**2),1./.4)
    with pytest.raises(ValueError):
        e.enumeration(14,.4)
