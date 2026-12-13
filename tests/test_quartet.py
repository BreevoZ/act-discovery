from itertools import combinations,permutations
import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from actx import quartet as q


def test_cliques_against_spherical_brute_force():
    rng=np.random.default_rng(63429)
    a=SkyCoord([.01,200.,50.],[-20.,72.,-61.],unit='deg')
    p=a[np.repeat(np.arange(len(a)),12)].directional_offset_by(
        rng.random(36)*np.pi*2.,rng.random(36)*4.9*q.ARCMIN)
    d=pd.DataFrame(dict(id=1_000_000_000+np.arange(36),ra=p.ra.deg,dec=p.dec.deg,
                        z=np.expm1((121000.+rng.normal(0.,1050.,36))/q.C)))
    pos,v=q.sphere(d)
    limits=[117700.,130000.]
    obs=q.cliques(pos,v,limits)
    cand=np.array(list(combinations(range(36),4)))
    ds=p[:,None].separation(p[None,:]).arcmin
    dist=np.column_stack([ds[cand[:,a],cand[:,b]] for a,b in combinations(range(4),2)])
    mean=v[cand].mean(axis=1)
    r=np.linalg.norm(v[cand]-mean[:,None],axis=1)
    ok=(dist.min(1)>=1.5)&(dist.max(1)<8.)&(r>0.)&(r<2500.)&(mean>=120200.)&(mean<=127500.)
    assert 10<ok.sum()<500
    np.testing.assert_array_equal(obs,cand[ok])
    y,angles,cost=q.geometry(pos[obs])
    np.testing.assert_allclose(np.sort(angles,axis=1),np.sort(dist[ok],axis=1),atol=1.e-10)
    ra,dec=q.coordinates(y)
    sky=SkyCoord(ra,dec,unit='deg')
    sep=sky[:,None].separation(p[None,:]).arcmin
    count=q.environment(y,mean[ok],pos,v,workers=1)
    a=(sep<10.)
    np.testing.assert_array_equal(count,np.c_[a.sum(axis=1),(a&(abs(mean[ok,None]-v)<2500.)).sum(axis=1)])
    np.testing.assert_array_equal(q.environment(y,mean[ok],pos,v,workers=3),count)
    assert count.min()>=4
    with pytest.raises(ValueError):
        q.sphere(d.assign(id=0))


def test_extreme_cases_and_no_forward_paths():
    p=q.points(np.arange(8)*2./60.,np.zeros(8))
    for v in (np.ones(8),np.arange(8)*4000.,np.arange(8)*1200.,np.arange(8)*10.-20000.):
        assert q.cliques(p,v,[-5000.,30000.]).shape==(0,4)
    assert q.cliques(p[:3],np.arange(3),[0,1]).shape==(0,4)
    np.testing.assert_allclose(q.weight([4,5,6]),[1.,.25,.1])
    with pytest.raises(ValueError):
        q.weight([3,5])
    with pytest.raises(ValueError):
        q.marks(np.zeros((1,4)),np.zeros((1,3)))


def test_permutation_variance_ties_and_kurtosis():
    perm=np.array(list(permutations(range(4))))
    np.testing.assert_allclose(q.CHART@q.CHART.T,np.eye(3))
    for pattern in ([0.,200.,533.,1501.],[1.,1.,1.,4.],[1.,1.,4.,4.],[1.,1.,2.,4.]):
        v=1.e5+np.array(pattern)[perm]
        r=v-v.mean(axis=1)[:,None]
        ss=(r*r).sum(axis=1)
        g=(v@q.CHART.T)**2/ss[:,None]
        np.testing.assert_allclose(g.sum(axis=1),1.)
        for costs in ([1.,2.,3.],[0.,0.,2.],[1.,1.,1.]):
            k=q.marks(v,np.tile(costs,(24,1)))
            for name in ['A','win']:
                assert abs(k[name].mean())<1.e-12
            np.testing.assert_allclose(k['A'].var(),k['var'],atol=1.e-13)
        k=q.marks(v,np.tile([1.,2.,3.],(24,1)))
        moran=2.*(r[:,0]*r[:,1]+r[:,2]*r[:,3])/ss
        np.testing.assert_allclose(k['A'],(3.*moran+1.)/4.,atol=1.e-13)
        np.testing.assert_allclose(4.*(r**4).sum(axis=1)/ss**2,3.-2.*(k['H']+.6))
        d=np.column_stack([(r[:,a]-r[:,b])**2 for a,b in q.EDGES])
        np.testing.assert_allclose((d[:,:3]*d[:,3:]).mean(axis=1)/ss**2-4./15.,k['H'],atol=1.e-13)


def test_relabeling_and_cold_pairs():
    perm=np.array(list(permutations(range(4))))
    p=q.points([-.04,-.04,.04,.04],[.01,-.01,-.01,.01])
    _,_,cost=q.geometry(p[perm])
    k=q.marks(np.array([1.,1.,2.,2.])[perm],cost)
    np.testing.assert_allclose(k['A'],1.)
    np.testing.assert_allclose(k['win'],2./3.)
    np.testing.assert_allclose(k['H'],.4)
    k=q.marks(np.array([1.,1.,1.,2.])[perm],cost)
    np.testing.assert_allclose(k['A'],0.,atol=1.e-14)
    np.testing.assert_allclose(k['H'],-4./15.)
    np.testing.assert_allclose(k['win'],0.,atol=1.e-15)
