import itertools
import numpy as np
import pandas as pd
import pytest
from actx import companion_mask as m


def test_integer_key_unique_and_overflow():
    a=np.array(list(itertools.product([-2,-1,0,1],range(3),[0,1])))
    assert len(np.unique(m.pack([a[:,0],a[:,1],a[:,2].astype(bool)])))==len(a)
    with pytest.raises(OverflowError):
        m.pack([np.array([0,2**43]),np.array([0,2**32])])
    with pytest.raises(TypeError):
        m.pack([np.arange(5.)])


@pytest.mark.parametrize('survey',[False,True])
def test_weighted_overlap_and_delete_groups_by_enumeration(survey):
    rng=np.random.default_rng(887)
    n=152
    b,f,g,arm=[rng.integers(0,k,size=n) for k in (5,3,2,3)]
    v=rng.normal(size=n)
    w=rng.uniform(.1,3,n) if survey else np.ones(n)
    h=m.match(b,[f,g],arm==0,arm==1,w if survey else None)
    r,t=m.profile(h,dict(y=v))
    raw=np.zeros((5,3))
    for i,j,k in itertools.product(range(5),range(3),range(2)):
        mask=(b==i)&(f==j)&(g==k)
        a,c=mask&(arm==0),mask&(arm==1)
        if a.sum()*c.sum()>0:
            mass=1./(1./w[a].sum()+1./w[c].sum())
            raw[i]+=mass*np.array([1.,np.average(v[a],weights=w[a]),np.average(v[c],weights=w[c])])
    np.testing.assert_allclose(raw,np.c_[h.mass,t[:,:,0]])
    loo=[]
    for i in range(5):
        den,a,c=raw[np.arange(5)!=i].sum(axis=0)
        loo.append((a-c)/den)
    assert np.isclose(r[0]['se'],np.sqrt(4.)*np.std(loo))
    z=m.support(h)
    assert sum(v['near'] for v in z)==(arm==0).sum()
    assert sum(v['projected'] for v in z)==(arm==1).sum()
    assert np.isclose(sum(v['mass'] for v in z),h.mass.sum())


def test_matching_thresholds_and_no_common_support():
    q=pd.DataFrame(dict(ra=np.full(6,93.),dec=np.full(6,-3.),z=[.61]*5+[.68],
                        tile=[1,2,1,11,3,1],deep=[False]*4+[True,False]))
    s=dict(count=np.ones(6,int),angle=np.full(6,5.5),speed=np.array([1500.,5000.,1510.,0.,0.,0.]))
    h=m.design(q,s)
    np.testing.assert_equal(h.row,[0,1])
    assert h.mass[0]==.5
    s['angle'][1]=5.499999
    with pytest.raises(ValueError,match='no overlap'):
        m.design(q,s)


def test_controls_subtract_with_sign_and_unions():
    g=dict(mask=np.array([[15,0,15],[4,5,0]],np.uint8),
           required=np.array([[40000,40001,42000],[40001,2,3]]),nvss=np.full((2,3),20000))
    d=m.outcomes(g,True)
    np.testing.assert_equal(d['pixel'],[1,0])
    np.testing.assert_equal(d['aperture'],[1,1])
    np.testing.assert_equal(d['required'],[1,-1])
    np.testing.assert_equal(d['nvss'],[0,0])
    np.testing.assert_equal(d['both_diff'],[.5,0.])
