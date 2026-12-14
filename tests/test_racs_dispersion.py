from itertools import combinations
import numpy as np
import pandas as pd
import pytest
from actx import racs_dispersion as m
b=m.b


def sample():
    n=20
    z=np.tile([.23,-.04,.02,.08,.12],4)
    x=np.arange(n)//5
    y=np.tile([1,1,0,0,0],4)
    return pd.DataFrame(dict(y=y,ra=(358.+90.*x+np.arange(n)%5)%360.,code=0,F=49.,
        tile=x+11,p_field=x,lr=z,pk=z,wide=1.,p_wide=1.,sep=0.,D=z,noise=.2,p_noise=.15,
        radius=1.,p_radius=1.5,near=180.,p_near=240.,p_random=.3))


def test_shift_exact_and_all_pairs():
    x=sample()
    z=b.build(x)
    obs=m.terms(z,'within')
    h=x.lr.values
    cross=np.mean([abs(h[i]-h[j]) for i in [0,1] for j in [2,3,4]])
    cc=np.mean([abs(h[i]-h[j]) for i,j in combinations([2,3,4],2)])
    np.testing.assert_allclose(obs['gap'],cross-cc)
    np.testing.assert_allclose(obs['variance'],np.var(h[:2],ddof=1)-np.var(h[2:5],ddof=1))
    x['lr']=x.lr+2.*x.p_field-3.*x.tile
    alt=m.terms(b.build(x),'within')
    for key in ['gap','ec','cc','cap10','variance','signed','both','energy','chord']:
        np.testing.assert_allclose(obs[key],alt[key],atol=1.e-12)
    assert len(z.ec.i)==24 and len(z.cc.i)==12
    assert min(z.phase[0],360.-z.phase[0])<1.e-9


def test_label_permutation_by_enumeration():
    w=sample()
    a=np.array([np.isin(np.arange(5),g) for g in combinations(range(5),2)]).astype(float)
    r=m.shuffle(w.lr.values[:5],2,a)
    assert abs(r.mean())<1.e-12
    z=b.build(w)
    np.testing.assert_allclose(m.terms(z,'main')['gap'],r[0])
    q=m.reference(z,89163,r[0],999)
    assert q['upper']>=.001 and abs(q['mean'])<.02
    with pytest.raises(ValueError):
        m.shuffle(w.lr.values[:5],3,a)


def test_weighted_deletion_direct():
    y=np.arange(10).reshape(5,2)**2
    mass=np.array([10.,3.,4.,9.,2.])
    group=np.array([1,2,1,3,4])
    a,se,d,ids,share=b.jackknife(mass,y,group)
    np.testing.assert_allclose(a,np.average(y,axis=0,weights=mass))
    for row,i in zip(d,ids,strict=True):
        np.testing.assert_allclose(row,np.average(y[group!=i],axis=0,weights=mass[group!=i]))
    np.testing.assert_allclose(se,np.std(d,axis=0)*np.sqrt(3.))
    assert share[0]==.5


def test_exclusion_on_missing_pairs():
    w=sample()
    w.loc[0,'p_field']=99
    z=b.build(w)
    assert z.mass.sum()==7
    assert b.build(w,'within').mass.sum()==6
    with pytest.raises(ValueError):
        b.build(w[w.y==0])

from actx import racs_dispersion_noise as noise


def test_folded_normal_and_zero_boundary():
    w=np.array([.25,.75])
    v=np.array([.001,.005])
    d=noise.expected(w,v,.02)
    assert noise.solve(w,v,d)==pytest.approx(.02)
    assert noise.solve(w,v,.001)==0.
    rng=np.random.default_rng(398)
    draws=np.sqrt(v+.02)*rng.standard_normal((150000,2))
    assert (abs(draws).mean(axis=0)@w)==pytest.approx(d,abs=.0008)


def test_gaussian_pair_equivalence_and_sim():
    w=sample()
    w['p_sigma']=.07*w.F
    z=b.build(w)
    v=noise.variance(w)
    q=noise.equivalent(z,v,np.ones(len(z.mass),bool))
    assert q['extra']>0. and q['common']>0.
    assert abs(q['cc_residual'])+abs(q['ec_residual'])<1.e-10
    for tag in ['fit','shared','independent','equivalent']:
        x,reject=noise.simulations(z,tag,q,859,500)
        assert reject==0
        if tag=='equivalent':
            assert x[:,6].mean()==pytest.approx(q['gap'],abs=.012)
        else:
            assert abs(x[:,6].mean())<.006


def test_reject_selections_and_fixed_offsets():
    rng=np.random.default_rng(138)
    cut=np.array([.10,.5,.8])
    v,n=noise.truncate(rng,np.tile([4.,0.,0.],(100,1)),np.array([.04,.1,.05]),cut)
    assert n>=100 and (abs(v)<=cut).all() and (v[:,0]>.09).all()
    z=b.build(sample())
    x=rng.standard_normal((55,len(z.w)))
    q=noise.moments(x,z)
    np.testing.assert_allclose(q,noise.moments(x+z.w.p_field.values,z),atol=1.e-14)
