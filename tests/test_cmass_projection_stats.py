import numpy as np
from actx import cmass_projection_stats as p


def synthetic():
    rng=np.random.default_rng(429)
    a=rng.normal(size=(32,80,6))
    a[:,:,4]+=.47*a[:,:,0]
    a[:,:,5]-=.23*a[:,:,0]
    s=a.transpose(0,2,1)@a
    b=np.arange(32)+13001
    return a,b,np.full(32,80),s


def test_projection_and_derivative():
    a,b,n,s=synthetic()
    base=p.stats(b,n,s)
    x=a.reshape(-1,6)
    X=x[:,:4]
    par=X@np.linalg.lstsq(X,x[:,4],rcond=None)[0]
    np.testing.assert_allclose((x[:,4]-par)@X,0.,atol=1.e-11)
    np.testing.assert_allclose(base.value[1],par@x[:,5]/n.sum())
    np.testing.assert_allclose(base.value[3],par@par/(x[:,4]@x[:,4]))
    for j in [0,3,19]:
        shift=np.zeros(len(b))
        shift[j]=1.e-5
        calc=lambda w:p.stats(b,n*w,s*w[:,None,None]).value
        left=calc(1+shift)
        right=calc(1-shift)
        np.testing.assert_allclose((left-right)/(2.e-5),base.score[j],atol=1.e-10)


def test_crossfit_refits():
    a,b,n,s=synthetic()
    f,x,j=p.folds(b,n,s)
    g,h,r=p.folds(b[1:],n[1:],s[1:])
    np.testing.assert_allclose(j[0],h,atol=1.e-13)
    vals=np.zeros(2)
    for i,t in enumerate(a):
        u=np.delete(a,i,axis=0).reshape(-1,6)
        beta=np.linalg.lstsq(u[:,:4],u[:,4:],rcond=None)[0]
        vals+=np.sum((t[:,:4]@beta)*t[:,5:3:-1],axis=0)
    np.testing.assert_allclose(vals/n.sum(),x,atol=1.e-13)


def test_map_addition_invariance_of_mark_fit():
    a,b,n,s=synthetic()
    f=p.stats(b,n,s)
    t=s.copy()
    t[:,:,-1]*=-3.2
    t[:,-1,:]*=-3.2
    g=p.stats(b,n,t)
    np.testing.assert_allclose(g.value[:3],-3.2*f.value[:3],atol=1.e-14)
    np.testing.assert_allclose(g.value[3],f.value[3],atol=1.e-14)
