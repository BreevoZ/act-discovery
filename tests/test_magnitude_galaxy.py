import numpy as np
from actx import magnitude_galaxy as g


def dummies(a):
    return np.eye(len(np.unique(a)))[np.unique(a,return_inverse=True)[1].ravel()]


def test_projector_and_support():
    rng=np.random.default_rng(391)
    for size in [53,221,456]:
        q=rng.uniform(-1.,1.,size)
        h=rng.integers(0,6,size)
        f,use,rank=g.transform(q,h,np.eye(size))
        np.testing.assert_allclose(f,f.T,atol=1.e-13)
        np.testing.assert_allclose(f@f,f,atol=1.e-13)
        assert np.rint(np.trace(f))==rank
        assert not f[~use].any() and not f[:,~use].any()
        assert use.sum()==g.p.m.match(q,h).used_n


def test_lstsq():
    rng=np.random.default_rng(9)
    q=rng.normal(size=610)
    h=rng.integers(0,6,len(q))
    z=rng.uniform(size=len(q))
    a=rng.normal(size=(len(q),4))
    e=np.column_stack([rng.uniform(size=len(q)),a[:,1]])
    w,r,free,k=g.optimal(q,h,z,a,e)
    b,_,_=g.p.project(q,h,z,a,e)
    assert k.sum()<len(k) and free>r.max()
    np.testing.assert_allclose((b*w).sum(axis=0),(b*b).sum(axis=0),atol=1.e-12)
    included=dummies(h[k]*2+(q[k]>0))
    common=dummies(h[k]*100+np.floor(abs(q[k])/.2))
    # Direct galaxy regression with the sign, even bin, z and sign-dependent marks.
    X=np.column_stack([included,common,included*z[k,None],dummies(h[k])*abs(q[k,None]),
                       g.p.signed(q[k],a[k]),g.p.signed(q[k],e[k])])
    y=q[k]-X@np.linalg.lstsq(X,q[k],rcond=1.e-8)[0]
    np.testing.assert_allclose(w[k,-1],y,atol=1.e-11)
    temp=.071*q[k]+X@rng.normal(size=X.shape[1])
    np.testing.assert_allclose(temp@y/(y@y),.071,atol=1.e-11)
    # Variation of the proxy inside each sign/bin offers extra precision.
    assert (w[:,-1]@w[:,-1])>(b[:,-1]@b[:,-1])


def test_unsupported():
    q=np.array([-1.,1.,.27,-.25,3.5])
    h=np.array([0,0,1,1,0])
    w,r,d,k=g.optimal(q,h,q,q[:,None],q[:,None])
    assert not (w.any() or r.any() or d or k.any())
