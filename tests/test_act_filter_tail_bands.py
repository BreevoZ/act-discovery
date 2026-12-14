import numpy as np
import pytest
from actx import act_filter_tail_bands as b


def test_fractional_maximum_matches_enumeration():
    rng=np.random.default_rng(10831)
    for length in [3,4,11,16,72,181]:
        for j in range(5):
            y=np.exp(rng.normal(size=(length,2)))
            for low in [0,1,length//2]:
                r=b.maximum(y,low)
                q,pos=b.brute(y,low)
                np.testing.assert_allclose(r['ratio'],q,rtol=1.e-12)
                assert pos==(r['start'],r['end'])
    with pytest.raises(ValueError):
        b.maximum(np.ones((10,2)),6)


def test_corner_degrees_and_high_tail():
    y=np.ones((104,2))
    y[0,1]=3.
    y[59,1]=4.
    r=b.maximum(y)
    assert r['start']==32 and r['end']==63
    assert b.maximum(y,0)['start']==0
    row=b.f.pd.Series(dict(A=1.,V=.5,margin=b.k.BASE-.5,T=100.,TA=210.))
    assert b.tail_upper(row,5000)<b.tail_upper(row,500)<1.
    with pytest.raises(ValueError):
        b.tail_upper(row,32)
