from itertools import permutations
import numpy as np
from actx import microwave_exterior as m


def test_permutation_formula_matches_exhaustive_with_duplicates():
    rng=np.random.default_rng(712)
    z=rng.normal(size=(6,4,2))
    y=np.array([0,1,1,0,3,2])
    mean,var=m.exact(z,y)
    all_scores=np.array([m.l.at(z,np.array(a)).sum(axis=0) for a in permutations(y)])
    np.testing.assert_allclose(mean,all_scores.mean(axis=0))
    np.testing.assert_allclose(var,all_scores.var(axis=0))
    q=m.randomize(z,y,np.array([0,0,0,1,2,2]),9999)
    std=q['draws'].std(axis=0)
    np.testing.assert_allclose(q['draws'].mean(axis=0),q['expected'],atol=.012)
    np.testing.assert_allclose(std,q['sd'],rtol=.04)
    assert q['groups']==3 and q['variable']==5 and q['single']==1
    assert m.randomize(z,y,y,101)['variable']==0


def test_exterior_projection_cut_and_column_order():
    rng=np.random.default_rng(736)
    n=70
    d=dict(site=np.arange(n),cosine=rng.uniform(.5,1.,n),orient=rng.choice([-1,1],size=(n,2)),
           cell=np.arange(n)%10,hit=rng.integers(2,size=n)>0,label=np.arange(n)%4,
           profile=rng.normal(size=(n,8,4,4)),valid=np.ones((n,8),bool))
    d['valid'][0,0]=d['valid'][1,5]=False
    a=m.select(d)
    np.testing.assert_equal(a['site'],np.arange(1,n))
    np.testing.assert_equal(m.select(d,8,12)['site'],np.delete(np.arange(n),1))
    z=m.design(a)
    assert [x.shape[-1] for x in z]==[3,7,19]
    for j in range(4):
        b=m.l.features(a['image'][:,j],a['orient'],a['cosine'])
        np.testing.assert_allclose(z[2][:,:,3+4*j:7+4*j],b)
        np.testing.assert_allclose(z[1][:,:,3+j],b[:,:,1])
    d['profile'][:,:,:,:2]=np.nan
    for x,v in zip(z,m.design(m.select(d)),strict=True):
        np.testing.assert_equal(x,v)


def test_conditional_reference_uses_entire_labels_and_fixed_model():
    rng=np.random.default_rng(744)
    d=dict(cell=np.zeros(8),orient=np.ones((8,2)),label=np.arange(8)%4,hit=np.arange(8)>=4)
    z=rng.normal(size=(8,3,4))
    a=m.reference(d,z,7999)
    possible=[]
    for u in permutations(range(4)):
        for v in permutations(range(4)):
            possible.append(m.l.gains(z,np.array(u+v)).mean(axis=0))
    np.testing.assert_allclose(a['expected'],np.mean(possible,axis=0))
    np.testing.assert_allclose(a['sd'],np.std(possible,axis=0))
    d['orient'][:2,0]=-1
    assert len(set(m.strata(d)))==3
