import numpy as np
from actx import racs_repeat_axes as r


def pair():
    x=np.array([0,0,1,2,2,3])
    y=np.array([1,2,4,3,5,5])
    return r.a.t.d.Pairs(x,y,np.ones(6),np.zeros(6),np.zeros(6))


def test_local_contrast_rotation_and_exchange():
    p=pair()
    rng=np.random.default_rng(28053)
    x,z=np.exp(1.j*rng.standard_normal((2,6)))
    s,n,d=r.differences(p,x,z)
    np.testing.assert_allclose(s-n,d)
    np.testing.assert_allclose(d,r.differences(p,x+.2j,z-.8)[2])
    np.testing.assert_allclose(d.conj(),r.differences(p,z,x)[2])
    np.testing.assert_allclose(r.products(p,x,x),1.-(x[p.i].conj()*x[p.j]).real)
    # Rotate frames independently at each source and apply the corresponding transport.
    phi=rng.uniform(-2.,2.,6)
    p.alpha=phi[p.i]
    p.beta=phi[p.j]
    frame=np.exp(2.j*phi)
    np.testing.assert_allclose(d,r.differences(p,x*frame,z*frame)[2])
    np.testing.assert_allclose(d,r.products(p,x*frame,z*frame)+1.j*r.products(p,x*frame,-1.j*z*frame))


def test_region_deletions_are_exact():
    p=pair()
    reg=np.array([2,2,4,5,4,8])
    v=np.random.default_rng(3200).normal(size=(len(p.i),6))
    ids,los,h=r.deletes(p,v,reg)
    for key,count,row in zip(ids,los,h,strict=True):
        ok=(reg[p.i]!=key)&(reg[p.j]!=key)
        assert count==len(v)-ok.sum()
        np.testing.assert_allclose(row,v[ok].mean(axis=0),atol=1.e-12)
