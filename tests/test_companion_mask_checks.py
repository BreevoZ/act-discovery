import numpy as np
from actx import companion_mask_checks as c


def test_disjoint_edges_are_maximal_and_reproducible():
    s=dict(index=np.arange(11),companion=np.array([1,0,3,4,1,0,7,8,6,10,11]),
           speed=np.array([0,0,8000,10000,0,100,0,0,100,2130,6000]))
    k=c.selected_pairs(s)
    assert not k[9] and k[10]
    np.testing.assert_equal(c.selected_pairs(s),k)
    used=np.r_[s['index'][k],s['companion'][k]]
    assert len(np.unique(used))==2*k.sum()
    assert (np.isin(s['index'],used)|np.isin(s['companion'],used)).all()


def test_coarser_geography_preserves_totals_and_partition_sums():
    rng=np.random.default_rng(2478)
    n=800
    b=c.rs.sky_blocks(rng.uniform(0.,360.,n),rng.uniform(-25.,18.,n))
    a=rng.random(n)>.5
    h=c.m.match(b,[],a,~a)
    p=rng.integers(0,5,size=(n,9))
    g=dict(mask=rng.integers(0,16,size=(n,9)),nvss=rng.uniform(0,60000,size=(n,9)),
           required=np.where(p>0,rng.uniform(0,60000,size=(n,9)),65535),kind=p)
    y=c.forms(g)
    for one,two in [('joint','S_only'),('A','B'),('merged','isolated')]:
        np.testing.assert_equal(y[one].astype(int)+y[two],y['required'])
    u=dict(nvss=c.m.contrast(y['nvss']))
    base=c.m.profile(h,u)[0][0]
    x=c.coarse(h,u,6)[0]
    z=c.coarse(h,u,18)[0]
    assert x['blocks']==len(h.mass)>z['blocks']
    np.testing.assert_allclose([x['delta'],z['delta'],x['se']],[base['delta'],base['delta'],base['se']])
