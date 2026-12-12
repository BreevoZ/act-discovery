from itertools import permutations
import numpy as np
import pandas as pd
from actx.proximity import xyz
from actx.cycle import evaluate,ANGLE,GAP,SCALE,COMBINE,ARCMIN
from actx.velocity_proxy import projection


def masked_gradient(B,Y,admit):
    z=np.zeros_like(Y)
    D=B[admit]
    z[admit]=Y[admit]-D@np.linalg.lstsq(D,Y[admit],rcond=None)[0]
    np.testing.assert_allclose(B.T@z,0.,atol=1.e-11)
    return z


def test_cycle_all_variants():
    rng=np.random.default_rng(267)
    n=62
    x=xyz(rng.uniform(-.35,.35,n),rng.uniform(0.,.65,n))
    y=rng.uniform(1000.,1398.,n)
    y[:6]=np.array([1000.,1005.,1005.,1017.,1101.,1188.])
    pivot=1600.
    actual,diagnostics=evaluate(x,y,pivot)
    i,j=np.triu_indices(n,1)
    B=np.eye(n)[i]-np.eye(n)[j]
    u=np.linalg.norm(x[i]-x[j],axis=1)
    gap=y[i]-y[j]
    def kernel(t):
        a=t[:,None]/SCALE
        return np.exp(-.5*a*a)*(abs(a)<=5.)
    f=kernel(u*pivot)
    g=kernel(gap)*gap[:,None]/SCALE
    theta=u>=2.*np.sin(.5*ANGLE*ARCMIN)
    chi=abs(gap)>=GAP
    assert (~theta).any() and (~chi).any()
    all_edges=np.ones(len(i),bool)
    a=[]
    for k,(angle,z) in enumerate([(theta,chi),(all_edges,chi),(theta,all_edges),(all_edges,all_edges)]):
        L=masked_gradient(B,g,z)
        out=B.T@(f*masked_gradient(B,L,angle))
        a.append(out if k==0 else out@COMBINE)
    a.append(B.T@((f*g)*(theta&chi)[:,None])@COMBINE)
    np.testing.assert_allclose(actual,np.column_stack(a),atol=3.e-11)
    np.testing.assert_allclose(actual.sum(axis=0),0.,atol=1.e-11)
    # Reversing radial order reverses the signed weights.
    rev,_=evaluate(x,2500.-y,pivot)
    np.testing.assert_allclose(rev,-actual,atol=4.e-11)
    direct,_=evaluate(x,y,pivot,gap=0.,angle=0.)
    np.testing.assert_allclose(direct[:,:5]@COMBINE,actual[:,7],atol=4.e-11)


def test_cycle_permutation_covariance():
    rng=np.random.default_rng(938)
    n=7
    i,j=np.triu_indices(n,1)
    B=np.eye(n)[i]-np.eye(n)[j]
    t=rng.normal(size=n)
    g=rng.normal(size=(len(i),3))
    h=masked_gradient(B,rng.uniform(.1,2.,size=g.shape)*(B@t)[:,None],rng.random(len(i))>.2)
    l=masked_gradient(B,g,rng.random(len(i))>.17)
    M=np.zeros((n,n,3))
    M[i,j]=l
    M[j,i]=-l
    p=np.asarray(list(permutations(range(n))))
    stat=(h*M[p[:,i],p[:,j]]).sum(axis=1)
    D=(n-1)*(n-2)//2
    np.testing.assert_allclose(stat.mean(axis=0),0.,atol=1.e-12)
    np.testing.assert_allclose(stat.T@stat/len(p),(h.T@h)*(l.T@l)/D,atol=1.e-12)


def test_nuisance_and_injection():
    rng=np.random.default_rng(7879)
    n=1300
    ra=rng.uniform(-3.,3.,n)
    d=pd.DataFrame(dict(ra=ra%360.,dec=rng.uniform(-6.,0.,n),
                          chi=rng.uniform(1100.,2600.,n),kind=rng.integers(0,12,n)))
    v=rng.normal(size=(n,3))
    p,info=projection(d,v)
    background=3.1*d.dec+1.e3*(d.chi//50.)**2-21.*ra+154.*d.kind**3
    y=background.to_numpy()[:,None]+p*np.array([.07,0.,-.91])
    np.testing.assert_allclose((y*p).mean(axis=0),[.07,0.,-.91],atol=5.e-8)
    assert info['rank']>=40

