import numpy as np
from actx import exclusion_radius as a


def test_independent_curvature_and_bounds():
    grid=a.GRID
    for n in [6,12,20]:
        y=np.arange(n,grid.ny-n)
        touch,need,hi=a.bounds(grid,y,n)
        out=list(a.tighten(touch,need,hi,1.-1./n))
        assert out[0][0]=='upper' and out[0][-1]>.99
        assert out[-1][0]=='lower' and .989<out[-1][-1]<.99
        assert all(touch[i]<old and need[i]==val and old<val for _,i,old,val in out[1:])
        np.testing.assert_allclose(a.distance(grid,y,n,0),n,atol=4.e-12,rtol=0.)


def test_multi_rank_constraints():
    need=np.array([.91,.94,.97,.999])
    touch=np.array([.80,.89,.93,.998])
    hi=np.array([1.,1.,1.,.9999])
    seq=list(a.tighten(touch,need,hi,.85))
    assert [v[-1] for v in seq]==[.9999,.91,.94,.97]
