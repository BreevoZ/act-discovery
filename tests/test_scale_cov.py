import numpy as np
import pandas as pd
from scipy.special import eval_legendre
from actx.scale_cov import basis,design,evaluate,harmonic,independent,gram_covariance,ORDERS
from actx.lensing import loc
from actx.mark_window import modes


def test_covariance_on_discrete_positions():
    r=np.random.default_rng(97344)
    n=260
    b=r.integers(0,15,n)
    x=r.normal(size=(n,2))
    a=pd.DataFrame(dict(ra=21.*b+1.2,dec=np.zeros(n),Ngal=6,source=1,z=.83+.003*x[:,1],
                logM=.1*x[:,0],bcg=11.5+.15*r.normal(size=n)))
    p=loc(a.ra.values,a.dec.values)
    p[:,1]+=r.uniform(-.005,.005,len(p))
    p[:,0]+=r.uniform(-.01,.01,len(p))
    sky=np.array([np.sin(p[:,0])*np.cos(p[:,1]),np.sin(p[:,0])*np.sin(p[:,1]),np.cos(p[:,0])])
    cap=12
    idx,m=modes(cap)
    C=r.uniform(0.,2.,size=cap+1)
    z=np.clip(sky.T@sky,-1.,1.)
    matrix=sum((2*l+1.)/(4*np.pi)*c*eval_legendre(l,z) for l,c in enumerate(C))
    sd=r.uniform(.2,4.,size=n)
    v=pd.DataFrame(r.normal(size=(n,4)))
    for order in ORDERS:
        d=design(a,order)
        f=d.evaluate(v)
        w,g,P,T=basis(a,d)
        D=evaluate(w,g,P,T,np.eye(n))
        np.testing.assert_allclose(D@v.values,np.vstack([f.mean,f.scores]),atol=5.e-12)
        np.testing.assert_allclose((D*sd**2)@D.T,independent(w,g,P,T,sd),atol=5.e-12)
        G=harmonic(w,g,P,T,p,sd,cap=cap,workers=2)
        A=gram_covariance(G,T,C[idx]*m,chunk=7)
        target=(D*sd)@matrix@(D*sd).T
        np.testing.assert_allclose(A,target,atol=1.e-8,rtol=1.e-8)
        np.testing.assert_allclose(A[1:].sum(axis=0),0.,atol=2.e-9)


def test_gaussian_studentization():
    from scipy.stats import t
    from actx.scale_mock import root,tail
    for n in [3,15,55]:
        # Independent equal-variance observations. Score_i=(x_i-xbar)/n.
        G=np.vstack([np.full(n,1./n),(np.eye(n)-1./n)/n])
        R=root(G@G.T)
        for q in [0.,.25,2.,6.5]:
            np.testing.assert_allclose(tail(R,q),2*t.sf(q,n-1),rtol=3.e-11,atol=1.e-13)


def test_dependent_gaussian_scores():
    from actx.scale_mock import tail
    rng=np.random.default_rng(8505)
    k,n=11,9
    A=rng.normal(size=(k+1,n))
    A[0]*=np.sqrt(k)
    A[1:]-=A[1:].mean(axis=0)
    data=rng.normal(size=(120000,n))@A.T
    x=data[:,0]/np.sqrt((data[:,1:]**2).sum(axis=1)*k/(k-1))
    for q in [1.,2.,3.]:
        assert abs((abs(x)>q).mean()-tail(A,q))<.005

