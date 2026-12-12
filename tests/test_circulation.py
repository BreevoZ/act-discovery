import numpy as np
import pandas as pd
import pytest
from actx.circulation import Circulation,incidence
from actx.balance import Design


def test_cycle_and_forced_edges():
    # Unequal weights on a three-cycle, an outbound edge and an isolated self-loop.
    level=np.array([1,2,2,3,3,1,2,4,4,4])
    i=np.arange(0,len(level),2)
    z=level/100.
    c=Circulation(np.repeat([0,1,2,3,4],2),level,i,i+1,np.array([1.,2.,4.,11.,5.]),z)
    # Geometric mean on the three-cycle is 2, self-loop unchanged before normalizing.
    np.testing.assert_array_equal(c.kept,[True,True,True,False,True])
    np.testing.assert_allclose(c.u,np.array([2.,2.,2.,5.])/11.,atol=5.e-12)
    assert c.meta['dimension']==2 and c.meta['components']==2
    assert c.meta['forced_fraction']==11/23
    with pytest.raises(ValueError,match='cycles'):
        incidence(np.arange(8),i[:4],i[:4]+1)


def test_ties_only():
    c=Circulation(np.repeat([2,4,7],2),np.zeros(6),np.array([0,2,4]),np.array([1,3,5]),
                  np.ones(3),np.zeros(6))
    assert c.meta['dimension']==0
    y=pd.DataFrame(dict(x=[4,2,3,5,7,0]))
    assert c.evaluate(y).mean[0]==pytest.approx(7./3.)


def test_sparse_and_dense_derivatives():
    rng=np.random.default_rng(27)
    b=np.repeat(np.arange(24),80)
    i=np.arange(0,len(b),2)
    j=i+1
    q=rng.normal(size=len(b))
    q[i]+=.5
    x=np.clip(np.floor(3*q+5),0,10).astype(int)
    w=rng.uniform(.2,2.,size=len(i))
    z=rng.random(len(b))+.4*q
    Y=pd.DataFrame(dict(r=q**2,u=q**3,v=np.sin(z)))
    s=Circulation(b,x,i,j,w,z)
    assert s.kept.all()
    a=s.evaluate(Y)
    c=Design(b,i,j,w,np.column_stack([np.eye(11)[x],z])).evaluate(Y)
    np.testing.assert_allclose(c.mean,a.mean,atol=2.e-10)
    np.testing.assert_allclose(c.scores,a.scores,atol=2.e-10)
    for t in [0,4,21]:
        e=1.e-4
        diff=(s.refit(Y.values,t,e)-s.refit(Y.values,t,-e))/(2*e)
        np.testing.assert_allclose(diff,a.scores[t],atol=5.e-10)

