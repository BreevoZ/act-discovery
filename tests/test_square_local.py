import numpy as np
import pandas as pd
from actx import square_local as s


def mock(n=380):
    rng=np.random.default_rng(70671)
    tab=pd.DataFrame(dict(block=1001,ra=2.+rng.normal(size=n),dec=rng.uniform(-3.,3.,n),
                z=.73+rng.normal(size=n)*.04,chi=1700.+30.*rng.normal(size=n),
                kind=rng.integers(0,3,size=n),strict=rng.uniform(size=n)>.2))
    q=rng.normal(size=n)
    opt=s.values(q,dict(diagonal=rng.gamma(2.,1.,size=n),self=rng.normal(size=n)*.002,
                      power=rng.gamma(3.,.6,size=n),local=.5*q+rng.normal(size=n),
                      mass=rng.gamma(5.,1.,size=n)))
    return tab,q,opt


def test_exact_qr_local_recovery_and_basis_change():
    tab,q,p=mock()
    D,X,d,x,S,A,_,_=p.T
    t1=4.*d-3.*x+2.*S+q+np.sign(q)+s.spline(A).sum(axis=1)
    t2=-7.*x+.5*S-q+s.spline(d).sum(axis=1)+.1*A
    t3=2.*D+3.*X+5.*d+7.*x+8.*S+q
    t=np.column_stack([t1,t2,t3])
    g=s.regional(tab,q,p,t,np.ones(len(p),bool),verify=True)
    beta=g['score'][0]/np.diag(g['gram'][0])[:,None]
    np.testing.assert_allclose(beta[6,0],4.,atol=1.e-9)
    np.testing.assert_allclose(beta[7,1],-7.,atol=1.e-9)
    np.testing.assert_allclose(beta[10:,2],[5,7,2,3,7,10,2,3],atol=1.e-8)


def test_overlapping_angular_pairs():
    tab,q,p=mock()
    u,index,rank=s.residual_design(tab,q,p)
    v,quality=s.orthogonal(u,index,verify=True)
    assert rank>5
    for j,(target,controls) in enumerate(s.SPECS.values()):
        cols=sum([index[k] for k in controls],[])
        z=u[:,cols]
        np.testing.assert_allclose(z.T@v[:,j],0.,atol=1.e-9)
        tx=u[:,index[target][0]]
        np.testing.assert_allclose(tx-z@np.linalg.pinv(z)@tx,v[:,j],atol=1.e-9)
        np.testing.assert_allclose(quality[j,3],v[:,j]@v[:,j],atol=1.e-9)


def test_spline_coalesces_ties():
    x=np.repeat([0.,1.],50)
    assert s.spline(x).shape==(100,2)
    assert s.spline(np.ones(50)).shape==(50,1)


def test_standard_perturbation_and_deletion():
    from actx import square_local_stats as v
    rng=np.random.default_rng(299)
    n=rng.integers(30,600,40).astype(float)
    p=rng.uniform(1.,10.,40)
    raw=rng.normal(size=(40,4))
    b,r,L=v.standard(n,p,raw)
    for i in [0,17,39]:
        keep=np.arange(len(n))!=i
        res=v.standard(n[keep],p[keep],raw[keep])[0]
        np.testing.assert_allclose(res,L[i],atol=1.e-12)
        w=np.ones(len(n))
        w[i]+=1.e-5
        alt=v.standard(n*w,p*w,raw*w[:,None])[0]
        np.testing.assert_allclose((alt-b)/1.e-5,r[i],atol=5.e-9)
    z=v.contrasts(np.arange(40),n,p,raw,np.sqrt(n/p))
    np.testing.assert_allclose(z[6],n)
    np.testing.assert_allclose(z[3],(raw*np.sqrt(n/p)[:,None]).sum(axis=0)/n.sum())
