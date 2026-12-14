import numpy as np
from actx import exclusion_certificate as c
from test_exclusion_grid import simulated


def test_alternate_reconstruction():
    grid=c.g.Grid(132,240,66)
    mask=simulated(grid,[(33,237,19.8),(37,12,11.88),(89,19,11.88)])
    z,(ids,code,ip,pix)=c.g.invert(mask,grid,[11.88,19.8])
    ident,ind,idx,dist,outer=c.render(grid,mask,z,batch=13)
    np.testing.assert_array_equal(ident,ids)
    np.testing.assert_array_equal(ind,ip)
    np.testing.assert_array_equal(idx,pix)
    assert dist.max()<.99<=outer.min()
    v,packed,limits=c.extend(z,ind,idx,len(ids))
    depth,proof,owned=c.private(ind,idx,v,len(ids))
    assert np.all(depth>0)
    np.testing.assert_array_equal(owned>0,v)
    assert np.all(depth[proof[v]]==1)


def test_small_constraints():
    rng=np.random.default_rng(372)
    for _ in range(200):
        a=rng.random((11,8))<.33
        if np.any(a.sum(axis=1)==0):
            continue
        low=c.pack(a)
        high=c.greedy(a)
        sub=a[:,high]
        assert (sub.sum(axis=1)>0).all()
        assert (sub[sub.sum(axis=1)==1].sum(axis=0)>0).all()
        assert np.all(a[low].sum(axis=0)<=1)
        all_subsets=((np.arange(256)[:,None]>>np.arange(8))&1)
        covers=(all_subsets@a.T>0).all(axis=1)
        exact=all_subsets[covers].sum(axis=1).min()
        assert len(low)<=exact<=len(high)
