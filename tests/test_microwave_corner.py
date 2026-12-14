import numpy as np
from actx import microwave_corner as c


def test_unbalanced_gradient_is_sum_over_original_sites():
    rng=np.random.default_rng(28643)
    n=250
    block=c.rs.sky_blocks(rng.uniform(0.,360.,n),rng.uniform(-55.,21.,n))
    x,y=rng.integers(0,3,(2,n))
    flag=rng.integers(0,2,n)
    data=rng.normal(size=(n,2,2,4))
    labels=np.column_stack([block,x,y,flag])
    raw=c.o.orient(labels,np.ones(n),data)
    for trim in [False,True]:
        code,count,z=c.select(raw,'miss',trim)
        for k,m in enumerate(code):
            _,_,o,clear=c.o.geometry(np.array([m]))
            u=(x!=1)&(y!=1)&(flag==0)&(block==m)
            for axis in range(2):
                p=u&(clear[0,axis] if trim else True)
                np.testing.assert_equal(p.sum(),count[k,axis].sum())
                np.testing.assert_allclose(z[k,axis],o[0,axis]*data[p,axis].sum(axis=0))


def test_shared_corner_and_counterexample():
    n=40
    node=3*np.arange(n)
    x=node-np.arange(n)%2
    s=c.a.offsets(x)
    np.testing.assert_equal(x+.5-15.*s/30.,node)
    np.testing.assert_equal(x+.5+15.*s/30.,node+s)
    o=np.tile([-1,1],20)
    z=.45*o
    assert np.mean(o*z)>.4
