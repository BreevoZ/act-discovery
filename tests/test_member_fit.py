import numpy as np
import pytest
from actx import member_fit as f


def toy(noise=True):
    rng=np.random.default_rng(772)
    g,p,c,s=13,6,3,4
    tab=14000+np.arange(g)*4
    shape=(g,35,p)
    x=rng.normal(size=shape)
    coef=rng.normal(size=(p,s))
    y=x@coef+noise*rng.normal(size=(g,35,s))
    points=rng.normal(size=(g,c,35))
    area=rng.normal(size=(g,c,2,35))
    size=rng.uniform(.5,2.,(g,c))
    size/=size.sum(axis=0)
    change=rng.normal(size=(g,c,2))
    change-=change.mean(axis=0)
    return f.Problem(tab,f.training(tab,36.),x.swapaxes(1,2)@x,x.swapaxes(1,2)@y,
            np.square(y).sum(axis=1),points@x,np.einsum('gcjn,gnp->gcjp',area,x),
            size,change,points@y,np.einsum('gcjn,gnp->gcjp',area,y))


def energy(p,w):
    v=f.fit(p,w)
    b=v.beta
    top=(b*(2.*p.xy-p.gram@b)).sum(axis=1)
    return (w@top)/(w@p.power)


def test_derivatives():
    p=toy()
    sol,d=f.diagnose(p)
    w=np.ones(len(p.block))
    y,x=f.evaluate(p,w)
    np.testing.assert_allclose(x,d['prediction'])
    np.testing.assert_allclose(y,d['truth'])
    np.testing.assert_allclose(energy(p,w),d['gain'])
    eps=1.e-5
    for j,axis in enumerate(np.eye(len(w))):
        up,dn=w+eps*axis,w-eps*axis
        hi,lo=f.evaluate(p,up),f.evaluate(p,dn)
        for k,key in enumerate(['truth_score','prediction_score']):
            np.testing.assert_allclose((hi[k]-lo[k])/(2.*eps),d[key][j],atol=2.e-8)
        np.testing.assert_allclose((energy(p,up)-energy(p,dn))/(2.*eps),
                                   d['pixel_score'][j],atol=1.e-9)
    with pytest.raises(ValueError):
        f.fit(p,-w)


def test_exact_linear_injection():
    p=toy(False)
    _,d=f.diagnose(p)
    np.testing.assert_allclose(d['prediction'],d['truth'],atol=1.e-10)
    np.testing.assert_allclose(d['prediction_score'],d['truth_score'],atol=1.e-10)
    np.testing.assert_allclose(d['gain'],1.)
    np.testing.assert_allclose(d['training'],0.,atol=1.e-10)
    for w in np.random.default_rng(39).uniform(.2,1.6,(4,len(p.block))):
        v,x=f.evaluate(p,w)
        np.testing.assert_allclose(v,x,atol=1.e-10)


def test_column_masks():
    for k,(spec,gap,outside) in f.SPECS.items():
        d=f.design(spec)
        assert d.shape[0]==88 and np.linalg.matrix_rank(d)==d.shape[1]
        np.testing.assert_array_less(d.sum(axis=1),1.01)
    assert f.design('coarse').shape[1]==20
    assert f.design('one_z').shape[1]==11
    x=np.array([14000,14059,14010,14008])
    v=f.training(x,24.)
    assert v[0,1]==0. and v[0,2]==1. and v[0,3]==1. and not np.diag(v).any()


def test_nuisance():
    rng=np.random.default_rng(22)
    h=rng.normal(size=(68,10))
    g=f.residualize((h.T@h)[None])[0]
    h[:,3:]+=h[:,:3]@rng.normal(size=(3,7))
    np.testing.assert_allclose(g,f.residualize((h.T@h)[None])[0],atol=1.e-10)


def test_controlled_counts():
    from actx import member_simulation as s
    t=s.truth()
    np.testing.assert_allclose(t[2,[0,-1]],0.,atol=1.e-11)
    assert t[2,1]<0. and t[2,2]>0. and t[2,3]>0.
    np.testing.assert_allclose(s.truth(0.)[2,1],0.,atol=1.e-14)
    v,b,n=s.one(np.random.default_rng(85221))
    assert v.shape==b.shape==t.shape and n.shape==t[0].shape
    assert (b>0.).all() and (n>0.).all()
