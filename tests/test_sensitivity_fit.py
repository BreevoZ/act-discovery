import numpy as np
from actx import sensitivity_fit as h


def test_schur_bound_and_diagnostics():
    rng=np.random.default_rng(966)
    n,d,k=5,7,2
    g0=rng.normal(size=(n,4*d,d))
    g=g0.swapaxes(1,2)@g0
    u=.025*rng.normal(size=(n,d,k))
    power=np.full((n,k),1.)
    shot=np.repeat(np.eye(d)[None],n,axis=0)
    args=(g,shot,u,None,None)
    limit=h.with_sky(args,power)
    for j in range(k):
        mat=np.zeros((n,d+1,d+1))
        mat[:,:d,:d]=g
        mat[:,d,:d]=u[:,:,j]
        mat[:,:d,d]=u[:,:,j]
        mat[:,d,d]=power[:,j]
        mat[:,:d,:d]-=limit[j]*shot
        assert abs(np.linalg.eigvalsh(mat).min())<1.e-10
        assert limit[j]<=np.linalg.eigvalsh(g).min()


def test_weighted_curve_and_derivative():
    rng=np.random.default_rng(32173)
    n,d,c,q=17,5,2,2
    def gauss(*shape):
        return rng.normal(size=shape)
    a=gauss(n,2*d,d)
    gram=a.swapaxes(-1,-2)@a
    train=(np.abs(np.arange(n)[:,None]-np.arange(n))>2)*1.
    size=np.full((n,c),1./n)
    motion=gauss(n,c,2)
    motion-=motion.mean(axis=0)
    p=h.f.Problem(np.arange(n),train,gram,gauss(n,d,q),np.full((n,q),4.),
         gauss(n,c,d),gauss(n,c,2,d),size,motion,gauss(n,c,q),gauss(n,c,2,q))
    d0=np.tile(np.eye(d),(n,1,1))
    j=h.t.Joint(p,d0,gauss(n,c,2,d),gauss(n,n,c,2,d),np.tile(np.arange(n),(n,1)))
    for w in [np.ones(n),rng.uniform(.25,2.,n)]:
        obs,power,mat=h.moments(j,w)
        v,coef,eig=h.poly.coefficients(*mat)
        for x in [0.,.15,.6]:
            expected,ref=h.direct(j,w,x)
            np.testing.assert_allclose(obs,expected)
            pred=v+coef@(x/(1.-x*eig))
            np.testing.assert_allclose(pred,ref,atol=1.e-12)
            if np.all(w==1.):
                terms,_=h.changes(j,x)
                h.check(j,x,terms,pred)
