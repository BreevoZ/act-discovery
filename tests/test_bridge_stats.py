import numpy as np
from actx.bridge_stats import moments,totals,scores,resample


def test_stratified_influence():
    rng=np.random.default_rng(940)
    cell=rng.integers(8,size=120)
    near=rng.random(len(cell))<.65
    near[cell==7]=True # an unsupported stratum
    w=rng.uniform(.25,3.,len(cell))
    y=rng.normal(size=(len(cell),3))
    o,n,f,weight,s=scores(cell,near,w,y)
    np.testing.assert_allclose(weight[near].sum(),1.)
    np.testing.assert_allclose(weight[~near].sum(),1.)
    np.testing.assert_allclose(np.bincount(cell,weights=np.where(near,weight,-weight)),0.,atol=1.e-14)
    np.testing.assert_allclose(weight[near]@y[near],n)
    np.testing.assert_allclose(weight[~near]@y[~near],f)
    eps=1.e-5
    def estimate(u):
        return totals(moments(cell,near,u,y))[0]
    for i in range(25):
        delta=np.eye(len(w))[i]*eps
        grad=(estimate(w*(1+delta))-estimate(w*(1-delta)))/(2*eps)
        np.testing.assert_allclose(grad,s[i],atol=1.e-10)
    blk=rng.integers(8,size=len(w))
    reps,leave=resample(cell,near,w,y,blk,draws=60)
    assert np.isfinite(reps).all()
    for k,v in enumerate(np.unique(blk)):
        np.testing.assert_allclose(leave[k],estimate(w*(blk!=v)))
