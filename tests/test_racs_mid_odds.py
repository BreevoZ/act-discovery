from itertools import combinations
import numpy as np
import pytest
from scipy.stats import nchypergeom_fisher
from actx import racs_mid_odds as m


def test_exact_variates_match_enumerated_assignments():
    a=np.array([5,4,2,2,9])
    b=np.array([3,5,5,1,4])
    hits=np.array([3,7,1,0,13])
    law=m.distribution(a,b,hits)
    for k in [.1,1.,3.,1.e8]:
        v=law.expectation(np.log(k))
        for j,(x,y,h) in enumerate(zip(a,b,hits)):
            counts=np.array([sum(e<y for e in pick) for pick in combinations(range(x+y),h)])
            np.testing.assert_allclose(v[j],np.average(counts,weights=k**counts))
        if k<100.:
            np.testing.assert_allclose(v,nchypergeom_fisher.mean(a+b,b,hits,k),atol=1.e-12)


def test_ratio_for_discordant_pairs():
    n=18
    a=np.ones(n,int)
    k=np.ones(n,int)
    k[:6]=0
    vals,project,audit=m.fit(a,a,a,k)
    np.testing.assert_allclose(vals['log_or'],np.log(2.))
    np.testing.assert_allclose(vals['mantel'],np.log(2.))
    np.testing.assert_allclose(project(-np.log(2.)),-100./3.)
    assert audit['variable']==n
    with pytest.raises(ArithmeticError):
        m.fit(a,a,a,np.zeros_like(k))


def test_outcome_and_flag_symmetries_and_shared_model():
    rng=np.random.default_rng(4778)
    code=np.repeat(np.arange(14),120)
    flag=rng.integers(0,2,len(code))
    band=code%2==0
    y=rng.integers(0,2,len(code))
    v,_,_=m.one(code,flag,y,band,True)
    for f,h in [(flag,1-y),(1-flag,y)]:
        other,_,_=m.one(code,f,h,band,True)
        np.testing.assert_allclose(other,-v,atol=1.e-8)
    with pytest.raises(ValueError):
        m.table(code,flag,y,flag)
