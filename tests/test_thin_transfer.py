from dataclasses import replace
import numpy as np
import pytest
from actx import thin_transfer as t


def example(seed=7892):
    n,s,c,d,f=17,4,3,8,4
    rng=np.random.default_rng(seed)
    x=rng.normal(size=(n,48,d))
    y=rng.normal(size=(n,48,f))
    shot=rng.normal(size=(n,15,d))
    size=rng.uniform(.1,2.,size=(n,c))
    size/=size.sum(axis=0)
    change=rng.normal(size=(n,c,2))*.05
    change-=size[:,:,None]*change.sum(axis=0)
    train=(rng.uniform(size=(n,n))>.3).astype(float)
    np.fill_diagonal(train,0.)
    p=t.f.Problem(np.arange(n),train,x.transpose(0,2,1)@x,x.transpose(0,2,1)@y,
       (y*y).sum(axis=1),rng.normal(size=(n,c,d)),rng.normal(size=(n,c,2,d)),
       size,change,rng.normal(size=(n,c,f)),rng.normal(size=(n,c,2,f)))
    raw=rng.normal(size=(n,c,2,d))
    cov=rng.normal(size=(n,s,c,2,d))
    index=np.stack([rng.choice(n,s,replace=False) for _ in range(n)])
    index[::2,-1]=-1
    cov[index<0]=0.
    return t.Joint(p,shot.transpose(0,2,1)@shot,raw,cov,index)


@pytest.mark.parametrize('rate',[.2,.5,.8,1.])
def test_thinning_direction(rate):
    a=example()
    r,info=t.diagnose(a,rate)
    checked=list(t.check(a,rate,r))
    assert len(checked)==8
    assert max(v['derivative_error'] for v in checked)<1.e-8
    np.testing.assert_allclose((r['shared']-r['distinct']).value,r['both'].value/rate)
    np.testing.assert_allclose((r['shared']-r['distinct']).score,r['both'].score/rate)
    if rate==1.:
        sol,original=t.f.diagnose(a.problem)
        np.testing.assert_allclose(info['beta'],sol.beta)
        np.testing.assert_allclose(r['shared'].score,original['prediction_score'])
        np.testing.assert_allclose(r['gain'].score,original['pixel_score'])


def test_direct_cell_pair_sum():
    a=example()
    w=np.linspace(.4,1.3,len(a.problem.block))
    norm=w@a.problem.size
    target=a.raw*w[:,None,None,None]/norm[None,:,None,None]
    for g,line in enumerate(a.which):
        for slot,h in enumerate(line):
            if h>=0:
                target[g]-=w[g]*w[h]*a.cov[g,slot]/norm[:,None,None]**2
    actual,_=a.centered(w)
    np.testing.assert_allclose(actual,target,atol=1.e-12)
    r=replace(a,cov=np.zeros_like(a.cov))
    z,_=t.diagnose(r,.5)
    np.testing.assert_allclose(z['mean_neighbor'].score,0.,atol=1.e-13)
    np.testing.assert_allclose(z['mean_anchor'].value,0.,atol=1.e-13)


def test_injection_no_extra_emission():
    a=example()
    rng=np.random.default_rng(549)
    coeff=rng.normal(size=(a.problem.gram.shape[-1],3))
    z=t.injection(a,coeff)
    r,info=t.diagnose(z,1.)
    np.testing.assert_allclose(info['beta'],np.broadcast_to(coeff,info['beta'].shape),atol=1.e-10)
    np.testing.assert_allclose(r['residual'].score,0.,atol=1.e-12)
    np.testing.assert_allclose(r['residual'].value,0.,atol=1.e-12)
    np.testing.assert_allclose(r['gain'].value,1.,atol=1.e-12)
    np.testing.assert_allclose(r['gain'].score,0.,atol=1.e-12)
    result,_=t.diagnose(z,.5)
    assert (result['gain'].value<1.).all()
    assert abs(result['residual'].value).max()>.1
    for p in [0.,1.2,-.1,float('nan')]:
        with pytest.raises(ValueError):
            t.extra(p)
    with pytest.raises(ValueError):
        z.centered(np.zeros(len(z.problem.block)))


def test_exact_roles_and_sky_templates():
    from actx import thin_inject as inj
    a=example(1823)
    r,_=t.diagnose(a,.35)
    full,_=t.diagnose(a,1.)
    change=inj.a.effects(r,full,.35)
    np.testing.assert_allclose(change['change'].value,change['refit'].value+
           change['reuse_anchor'].value+change['reuse_neighbor'].value,atol=1.e-12)
    table=inj.templates().reshape(t.m.G,t.m.R,-1)
    np.testing.assert_array_equal(table[:,:2,0],inj.AMP)
    np.testing.assert_array_equal(table[:,2:,0],0.)
    np.testing.assert_array_equal(table[:,:,2],table[::-1,:,3])
    assert len(inj.NAMES)==table.shape[-1]
    assert sum(inj.a.primary(name,p) for name in change for p in inj.a.RATES)==2
