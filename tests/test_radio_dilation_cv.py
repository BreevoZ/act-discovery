import numpy as np
import pytest
from actx import radio_dilation_cv as v


def problem():
    ids=np.tile(np.arange(20),190)
    group=(np.arange(20)//4)
    row=group//2
    cells=row*1000+np.arange(20)
    rng=np.random.default_rng(4540)
    y=rng.binomial(1,.78,len(ids)).astype(float)
    flux=np.exp(rng.uniform(np.log(10.),np.log(499.),len(ids)))
    x=rng.uniform(-.37,.34,len(cells))
    s=v.a.Sample(cells,x,ids,flux,y)
    return s,group


def test_fallback_and_leakage():
    s,g=problem()
    a,b=v.a.problem(s,'main')
    w,u=v.held(b,a,g==4)
    np.testing.assert_equal(u,g==4)
    s.response[g[s.index]==4]=0.
    z,r=v.a.problem(s,'main')
    q,miss=v.held(r,z,g==4)
    np.testing.assert_allclose(w,q,atol=1.e-11)
    np.testing.assert_equal(u,miss)


@pytest.mark.parametrize('case',['main','curve'])
def test_nested_refits_against_repeated_holdouts(case):
    s,g=problem()
    names,m=v.a.problem(s,case)
    keep=np.ones(len(names),bool)
    key,z,deleted,pred,miss=v.folds(m,names,g,keep)
    np.testing.assert_allclose(np.bincount(s.index,pred),m.k)
    for j,k in enumerate(key):
        score=0.
        for other in key:
            if other!=k:
                w,_=v.held(m,names,(g==other)|(g==k),keep)
                _,_,blocks=v.errors(m,w,g==other)
                score+=blocks.sum()
        assert score==pytest.approx(deleted[j],abs=1.e-9)
