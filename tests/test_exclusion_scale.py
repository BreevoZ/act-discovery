import numpy as np
import pytest
from actx import exclusion_scale as a


def test_small_coverage_bounds():
    assert a.small_bound(1)==5
    assert a.small_bound(2)==9+7*2
    with pytest.raises(ValueError):
        a.small_bound(3)


def test_angular_symmetry_key():
    g=a.G.equator
    p=a.pair(g+1,g+8,2,12)
    q=a.pair(g-8,g-1,-2,12)
    assert p[1]==q[1] and abs(p[0]-q[0])<1.e-13
    assert a.pair(g-6,g+1,-2,12)[1]!=p[1]


def test_window_and_counterexample():
    from scipy.ndimage import binary_dilation
    y,x=np.mgrid[7490:7511,11:40]
    mask=a.r.distance(a.G,7500,y-7500,x-25)<5.94
    outer=binary_dilation(mask,np.ones((3,3)))&~mask
    q=a.Window(0,[6],y[mask],x[mask],y[outer],x[outer])
    assert q.upper()[0]>=.99
    left=.92
    d,key,p,k,n,_=q.exclude(left)
    assert left<d<.99 and n==6
    ties,gap=q.check(left,d,p,key)
    assert ties>=1 and gap>1.e-10
    with pytest.raises(ArithmeticError):
        q.check(left,d+.1,p,(0,)*5)
    for f in np.linspace(left+1.e-5,d-1.e-5,15):
        assert not np.any((q.edge>=6.*f)&(q.pixel[:,p]<6.*f))
