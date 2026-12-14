import numpy as np
from actx import microwave_uniform_stats as g


def test_uniform_reference_and_extra_component():
    rng=np.random.default_rng(137)
    x=rng.integers(1,8,size=9)
    extra=rng.integers(2,9,size=9)
    counts=np.column_stack([4*x+extra,4*x,x])
    d=g.a.SHIFTS
    base=-d[None]*rng.normal(3.,1.,size=(len(x),1))
    signal=7.5-d
    sums=np.stack([4*x[:,None]*base+extra[:,None]*signal,4*x[:,None]*base,x[:,None]*base],axis=1)
    for key in ['main','center','sides']:
        meta,n,y=g.contrast(counts,sums,g.MODES[key])
        assert meta['valid'] and np.isclose(meta['net'],extra.sum())
        q,err,_=g.summary(n,y)
        np.testing.assert_allclose(q,signal,atol=1.e-12)
        np.testing.assert_allclose(err,0.,atol=1.e-12)
        np.testing.assert_allclose(g.st.roots(q)[1],7.5,atol=1.e-12)
    # Equal baseline removal fails if the conditional image laws differ.
    sums[:,1]*=2.
    a,n,y=g.contrast(counts,sums,g.MODES['main'])
    q,err,_=g.summary(n,y)
    assert np.max(abs(q-signal))>1.


def test_absent_support():
    counts=np.tile([4,4,1],(6,1))
    key,w,y=g.contrast(counts,np.ones((6,3,5)),g.MODES['center'])
    assert key['valid']==0
