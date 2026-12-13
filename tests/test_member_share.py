import numpy as np
from actx.member_share import ratio


def test_weak_denominator():
    x=np.r_[2.,-.06,.04,-.05,.07,.0]
    y=np.r_[.001,-.13,.09,.02,.02,0.]
    v=ratio(x,y)
    assert v['interval']=='outside'
    y[0]=10.
    q=ratio(x,y)
    assert q['interval']=='bounded' and q['lower']<.2<q['upper']
    w=ratio(2.*y,y)
    np.testing.assert_allclose(w['se'],0.)
