import numpy as np
import pytest
from actx import racs_peak_transfer as t


def test_objective_shift_and_restricted_support():
    grid=np.asarray([[0.,0.],[1.,.5],[1.5,.5]])
    energy=np.array([3.,3.,2.])
    x=t.weights(grid,energy)
    np.testing.assert_allclose(t.weights(grid,energy+15000.),x)
    np.testing.assert_allclose(x[:,0],[.5,.5,0.])
    np.testing.assert_allclose(x[:,1],[1,1,np.e]/(2.+np.array(np.e)))
    prob=np.array([[.1,.2,.3],[.7,.6,.5]])
    avg,_,rows=t.mixture(grid,prob,energy)
    np.testing.assert_allclose(avg[:,0],[.15,.65])
    assert rows[0]['ess']==2 and rows[1]['high_low']>.5


def test_lock_before_southern_labels():
    grid=np.array([*t.b.STATES.values(),(1.25,1.25)])
    rng=np.random.default_rng(11559)
    n=180
    mats=[np.c_[np.ones(n),rng.normal(size=(n,i+1))] for i in range(7)]
    y=rng.integers(2,size=n).astype(float)
    train=np.arange(n)<110
    before=t.learn(mats,y,train,~train,grid,verify=True)
    alt=t.learn(mats,np.where(train,y,1.-y),train,~train,grid)
    for j in [0,2,3]:
        np.testing.assert_array_equal(before[j],alt[j])
    for x,w in zip(before[1],alt[1],strict=True):
        np.testing.assert_array_equal(x,w)
    with pytest.raises(ValueError):
        t.learn(mats,y,train,train,grid)


def test_deletions_affect_both_sets():
    ra=np.tile(np.arange(360),2)
    north=np.arange(len(ra))<360
    tasks=t.tasks(ra,north,{'south':~north,'spt':(~north)&(ra<100)})
    for train,trials in tasks:
        for row,use in trials:
            blocked=t.b.d.s.s.region(ra,row['width'],row['phase'])==row['block']
            assert not ((train|use)&blocked).any()
            np.testing.assert_array_equal(train,north&~blocked)
            assert not (use&north).any()
