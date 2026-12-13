import numpy as np
from actx import pair_simulation as s


def test_borders_and_thinning():
    n=36
    rng=np.random.default_rng(713)
    counts=np.full(n,1500.)
    for k in [1,2,3,4]:
        a=s.children(rng,counts,k,False)
        assert abs(len(a)/counts.sum()-1)<.04
        assert a[:,1:3].min()>=0. and a[:,1:3].max()<s.SPAN
        assert a[:,3].min()>0.
    b=s.children(rng,counts,2,True)
    left=np.sum(b[:,1]<.5*s.SPAN)
    right=len(b)-left
    assert abs(right/left-.37)<.03


def test_draw_and_summary():
    a=s.draw('doublets',121)
    b=s.draw('doublets',121)
    np.testing.assert_array_equal(a,b)
    assert a.shape==(3,2,6)
    assert (a[:,1]>0.).all()
    np.testing.assert_allclose(a[:,0,0],a[:,0,1]+a[:,0,2])
    np.testing.assert_allclose(a[:,0,3],a[:,0,4]+a[:,0,5])
    t=np.stack([a,s.draw('four',1)])
    rows=s.summary('mixed_test',t)
    assert len(rows)==18 and rows[0]['draws']==2


def test_patches_remain_distinct():
    a=s.sample(np.random.default_rng(81532),'independent')
    b=a.sky.block
    assert len(b)==s.REGIONS
    np.testing.assert_array_equal(s.f.cm.merge_blocks(b,6.,0.),b)
