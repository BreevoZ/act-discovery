import numpy as np
from actx import exclusion_verify as v


def test_independent_packing():
    p=np.array([20*128+127,40*128+2],int)
    table=np.full((64,3),1,np.int32)
    x=v.overlaps(p,table,(64,128))
    np.testing.assert_equal(x.sum(),18)
    assert x[21,0]==1 and x.max()==1
    bad=np.array([20*128+127,20*128+1],int)
    q=v.overlaps(bad,table,(64,128))
    assert q.max()==2
    assert v.conflicts(q>0,q,table)==(3,1,1)  # only the middle row fits
    mask=q>0
    mask[20,0]=False
    assert v.conflicts(mask,q,table)[-1]==0


def test_core_distance_table():
    from actx import exclusion_grid as g,exclusion_radius as r
    for n in (6,12,20):
        np.testing.assert_array_equal(v.widths(n),g.disk(r.GRID,.99*n))


def test_compare_periodic_brute_force():
    rng=np.random.default_rng(774)
    h,w=28,35
    table=rng.integers(1,4,size=(h,5),dtype=np.int32)
    for p in [.8,.98,1.]:
        bad=rng.random((h,w))<p
        hit=rng.integers(0,4,size=bad.shape)
        direct=0
        y,x=np.nonzero((hit>=2)&bad)
        for i,j in zip(y,x):
            if i<2 or i>=h-2:
                continue
            full=all(bad[i+k-2,(j+t)%w] for k in range(5)
                     for t in range(-table[i,k],table[i,k]+1))
            direct+=int(full)
        assert v.conflicts(bad,hit,table)[-1]==direct
