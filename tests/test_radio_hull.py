import numpy as np
import pytest
from actx import radio_hull_calibration as h


def test_sign_screen_matches_order_statistics_with_injections():
    rng=np.random.default_rng(7794)
    n=22
    m=rng.integers(10,70,n).astype(float)
    y=rng.normal(size=(n,10))*m[:,None]
    y[:,0]+=m*1.8
    direction=np.sign(h.v.contrast(y.sum(axis=0,keepdims=True))/m.sum()+h.SHIFTS)
    z=h.h.z
    seed=62
    use=np.ones_like(direction,bool)
    result=h.single(m,y,direction,use,np.random.default_rng(seed))
    avg,empty=z.means(m,np.column_stack([np.zeros(n),y]),h.SIZE,seed)
    i,j,lo,hi,_=z.limits(avg,empty,[.05/h.p.P])
    np.testing.assert_equal(result,(lo+h.SHIFTS>0.)|(hi+h.SHIFTS<0.))
    assert result.any() and not result.all()
    use=rng.random(size=direction.shape)>.5
    np.testing.assert_equal(h.single(m,y,direction,use,np.random.default_rng(seed)),result&use)
    with pytest.raises(ValueError):
        h.single(m[:5],y[:5],direction,use,rng)


def test_smooth_patterns_cross_ra_and_decay():
    cell=np.arange(60)+15000
    v=h.smooth(cell,.15,12)
    c=v@v.T
    np.testing.assert_allclose(np.diag(c),1.)
    assert c[0,1]>c[0,4]>c[0,15]
    assert .10<c[0,1]<.15
    np.testing.assert_allclose(c[0,-1],c[0,1])
