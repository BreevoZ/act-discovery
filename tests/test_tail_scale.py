import numpy as np
import pytest
from actx import tail_scale as b


def test_three_paired_contrasts_close():
    f = b.a.FIELDS
    i = np.arange(24)
    group = i//4
    c = i%4+1.
    maps = np.zeros((len(i), len(f)))
    maps[:, f.index('y4_21')] = c**2
    maps[:, f.index('y4_broad')] = c**2*2
    maps[:, f.index('cib4_21')] = c**2+3.*c
    maps[:, f.index('cib4_broad')] = c**2*2.-c
    maps[:, f.index('triple_21')] = c**2+5.
    maps[:, f.index('triple_broad')] = c**2*2.+5.
    raw = b.tc.reduce(group, 6, group, c, maps)[0]
    out = b.estimate(b.matrix(raw))[0]
    np.testing.assert_allclose(out[1:3,0], [[3.,-1.,4.]]*2)
    np.testing.assert_allclose(out[:3,1], 0., atol=1.e-14)
    np.testing.assert_allclose(out[3,1], [5.,5.,0.])
    np.testing.assert_allclose(out[0], out[5]+out[6], atol=1.e-14)
    with pytest.raises(ValueError):
        b.matrix(raw[:, :-1])
    with pytest.raises(ValueError):
        b.estimate(np.zeros((1, 49)))


def test_maximum_over_all_18():
    d = np.random.default_rng(712).normal(size=(500,3,2,3))
    pt = np.zeros(d.shape[1:])
    se, q, lo, hi = b.simultaneous(pt, d)
    np.testing.assert_allclose(se, d.std(axis=0, ddof=1))
    np.testing.assert_allclose(q, np.sort(np.max(abs(d/se), axis=(1,2,3)))[475])
    np.testing.assert_allclose(lo, -hi)
    with pytest.raises(ValueError):
        b.simultaneous(pt[0], d)
