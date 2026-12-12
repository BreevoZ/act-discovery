from itertools import permutations
import numpy as np
import pytest
from scipy.sparse import csr_array
from actx.ucenter_kernel import (normalize,responses,centered,sky_kernel,Aperture,linear_variance,
                                  norm2,quadratic)


def exposure(rng,m,n):
    z=rng.uniform(0.,1.,(m,n))<.4
    z[np.arange(m),rng.integers(n,size=m)]=True
    return normalize(csr_array(z.astype(float)))


def test_projected_kernel_exact_variance():
    rng=np.random.default_rng(631)
    m=10
    a,b=exposure(rng,m,4),exposure(rng,m,5)
    x,y=[centered(rng.normal(size=(i,3))) for i in [4,5]]
    w=np.array([.2,.1,.7])
    z,v=sky_kernel([a,b],[x,y],w)
    H=(np.eye(m)-1./m)/m
    A=a.toarray().T@H@a.toarray()
    B=b.toarray().T@H@b.toarray()
    C=a.toarray().T@H@b.toarray()
    J=quadratic(A,np.eye(len(x)))
    L=quadratic(B,np.eye(len(y)))
    np.testing.assert_allclose(J.sum(axis=0),0.,atol=1.e-14)
    np.testing.assert_equal(J.diagonal(),0.)
    np.testing.assert_allclose(Aperture.of(a).norm,(J*J).sum())
    expected=np.stack([(x.T@J@x).diagonal(),(x.T@C@y).diagonal(),(y.T@L@y).diagonal()],axis=1)
    np.testing.assert_allclose(z[:,:3],expected,atol=1.e-12)
    index=rng.integers(3,size=m)
    net=rng.normal(size=m)
    lv=linear_variance(a,x,index,net)
    sim=[]
    for i in permutations(range(len(x))):
        u=x[list(i)]
        l=(a@u)[np.arange(m),index]@net
        r=w@(u.T@J@u).diagonal()
        for h in permutations(range(len(y))):
            q=y[list(h)]
            sim.append([r,w@(u.T@C@q).diagonal(),w@(q.T@L@q).diagonal(),l])
    sim=np.asarray(sim)
    np.testing.assert_allclose(sim.mean(axis=0),0.,atol=1.e-12)
    np.testing.assert_allclose(sim.T@sim/len(sim),np.diag(np.r_[v,lv]),atol=1.e-12)


def test_random_labeling_with_unequal_exposure():
    rng=np.random.default_rng(345)
    n=1400
    z=rng.uniform(.8,1.1,size=n)
    w=.4+rng.random(n)+.5*(z>.94)
    x,s,p,b=responses(z,w,np.array([.83,.91,.95,1.07,1.7]))
    np.testing.assert_allclose(x.mean(axis=0),0.,atol=1.e-12)
    np.testing.assert_equal(s,[True,True,True,True,False])
    np.testing.assert_equal(x[:,-1],0.)
    assert (p[s]>0.).all() and (b[s]>0.).all()
    with pytest.raises(ValueError):
        normalize(csr_array((2,5)))


def test_large_random_projection():
    rng=np.random.default_rng(13885)
    for n in (4,22,104):
        p=exposure(rng,15,n)
        x=centered(rng.normal(size=(n,8)))
        v=Aperture.of(p)
        k=centered(p.toarray())
        G=k.T@k/len(k)
        r=v.auto(np.mean(centered(p@x)**2,axis=0),x)
        np.testing.assert_allclose(r,quadratic(G,x).diagonal(),atol=1.e-12)
        A=quadratic(G,np.eye(n))
        np.testing.assert_allclose(v.norm,(A*A).sum(),atol=1.e-12)
        np.testing.assert_allclose(norm2((G*G).sum(),G.diagonal()),v.norm,atol=1.e-12)
