from itertools import combinations
import numpy as np
import pytest
from actx import microwave_ratio as r


def test_ratio_minima_and_joint_inequalities():
    rng=np.random.default_rng(524005)
    sky=np.repeat(np.arange(3),8)
    x=np.tile([0,1,0,1,0,1,0,1],3)
    y=np.tile([1,1,0,0,1,1,0,-1],3)
    blank=np.tile([0,0,0,0,1,1,1,1],3).astype(bool)
    a,b=[r.Ratio(sky,k,blank,rng.normal(size=len(x))+2.*blank*(k==0)) for k in (x,y)]
    ids,curve=r.greedy([a,b],3)
    for budget in range(4):
        values=np.array([[a.evaluate(idx),b.evaluate(idx)]
                for k in range(budget+1) for idx in combinations(np.flatnonzero(~blank),k)])
        truth=values.min(axis=0)
        bound=[t.minimum(budget) for t in (a,b)]
        np.testing.assert_allclose([v['estimate'] for v in bound],truth,atol=1.e-12)
        assert np.all([v['lower']<=w+1.e-13 for v,w in zip(bound,truth)])
        chosen=[t.evaluate(ids[:budget]) for t in (a,b)]
        np.testing.assert_allclose(curve[min(budget,len(ids))],chosen,atol=1.e-12)
        best=values.mean(axis=1).min()
        assert truth.mean()<=best+1.e-12 and np.mean(chosen)>=best-1.e-12
    with pytest.raises(ValueError):
        b.minimum(b.kill)


def test_individual_changes():
    rng=np.random.default_rng(2556)
    sky=np.repeat(np.arange(10),25)
    group=rng.integers(-1,2,len(sky))
    empty=rng.random(len(sky))>.5
    z=rng.normal(size=len(sky))
    t=r.Ratio(sky,group,empty,z)
    m=r.Moves(t)
    used=[]
    for _ in range(3):
        v,w=m.values()
        np.testing.assert_allclose(t.evaluate(used),v,atol=1.e-12)
        candidate=np.setdiff1d(np.flatnonzero(~empty),used)
        for i in candidate:
            np.testing.assert_allclose(t.evaluate(used+[i]),w[i],atol=1.e-12)
        used.append(candidate[0])
        m.update(used[-1])
