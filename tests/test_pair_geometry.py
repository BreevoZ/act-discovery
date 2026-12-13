import itertools
from dataclasses import replace
import numpy as np
import pytest
from actx import pair_geometry as p
from actx.quartet import points


def direct(x,weight,mark=None):
    n=len(x)
    t=np.zeros((weight.shape[1],26,26))
    counts=np.zeros(2+weight.shape[1])
    s=np.zeros((2,len(p.STATS)))
    if mark is not None:
        v,y=mark.val.T
        e=np.eye(mark.center.shape[-1])[mark.ix]
        A=e-e.mean(axis=0)
        B=e*y[:,None]-(e*y[:,None]).mean(axis=0)
        h=[]
        for w in mark.windows:
            g=p.grid_matrix(w,e.shape[1])
            d=v[:,None]-v[None,:]
            ge=np.sign(d)*((abs(d)>=w[0])&(abs(d)<w[1]))
            h.append((A@g@A.T,.5*(A@g@B.T+B@g@A.T),e@g@e.T,ge))
    for sel in itertools.combinations(range(n),4):
        u=x[list(sel)]
        dist=np.linalg.norm(u[:,None,:]-u[None,:,:],axis=2)
        ang=2*np.arcsin(dist*.5)/p.ARCMIN
        r=ang[np.triu_indices(4,1)]
        if min(r)<1.5 or max(r)>=8.:
            continue
        splits=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
        c=np.array([(dist[i,j]**2+dist[k,l]**2)/p.ARCMIN**2 for i,j,k,l in splits])
        keep=c<=min(c)+1.e-10
        wt=weight[list(sel)].prod(axis=0)
        counts+=np.r_[1.,keep.sum()>1,wt]
        for match,(a,b,i,j) in zip(keep/keep.sum(),splits):
            m,r=[int((ang[k,l]-1.5)*4) for k,l in [(a,b),(i,j)]]
            t[:,m,r]+=wt*.5*(3.*match-1.)
            t[:,r,m]+=wt*.5*(3.*match-1.)
            if match and mark is not None:
                av=y[list(sel)].mean()
                for ii,jj in [(i,j),(j,i)]:
                    aa,bb,cc,dd=[sel[k] for k in (a,b,ii,jj)]
                    for ib,(f,d,g,ge) in enumerate(h):
                        x0=f[aa,cc]*f[bb,dd]
                        x1=.5*(d[aa,cc]*f[bb,dd]+f[aa,cc]*d[bb,dd])
                        x2=g[aa,cc]*g[bb,dd]
                        x3=ge[aa,cc]*ge[bb,dd]
                        s[ib]+=match*np.array([abs(x2),x0,x1,x2,x2*av,abs(x2)*av,
                                               abs(x3),x3,x3*av,abs(x3)*av])
    return t,counts,s


def example():
    rng=np.random.default_rng(1709)
    x=points(rng.uniform(-.074,.074,26)%360,rng.uniform(-.055,.055,26)+10.)
    y=rng.normal(size=len(x))
    v=rng.integers(0,81,len(x))*125.+rng.integers(0,3,len(x))
    return x,p.Marks.make(v,y,0.)


def test_tuples():
    x,m=example()
    got=p.Edges.make(x).accumulate(marks=m)
    t,c,s=direct(x,np.ones((len(x),1)),m)
    np.testing.assert_allclose(got['angular'],t)
    np.testing.assert_allclose(got['count'],c)
    np.testing.assert_allclose(got['total'],s,atol=1.e-10)
    assert c[0]>400 and s[:,0].min()>30
    wt=np.random.default_rng(9441).uniform(0.,2.,(len(x),4))
    w=p.Edges.make(x).accumulate(wt)
    a,b,_=direct(x,wt)
    np.testing.assert_allclose(w['count'],b)
    np.testing.assert_allclose(w['angular'],a,atol=1.e-10)
    c=p.Edges.make(x,13).accumulate(wt)
    np.testing.assert_allclose(p.coarsen(a,13),c['angular'],atol=1.e-9)


def test_ties_and_orientation():
    x=points(np.array([-.03,-.03,.03,.03]),np.array([-.03,.03,-.03,.03]))
    # Equal RA and Dec spans give a very small spherical curvature correction.
    x[:,:]=np.array([[1.,a*.00055,b*.00055] for a,b in itertools.product([-1.,1.],repeat=2)])
    x/=np.linalg.norm(x,axis=1,keepdims=True)
    v=np.array([0.,750.,1750.,2500.])
    y=np.array([1.,2.,3.,4.])
    t,c,s=direct(x,np.ones((4,1)),p.Marks.make(v,y,0.))
    for k in itertools.permutations(range(4)):
        i=list(k)
        z=p.Edges.make(x[i]).accumulate(marks=p.Marks.make(v[i],y[i],0.))
        assert z['count'][1]==1
        np.testing.assert_allclose(z['angular'],t)
        np.testing.assert_allclose(z['total'],s,atol=1.e-12)


def test_gradient():
    x,m=example()
    a=p.Edges.make(x)
    dd=np.random.default_rng(8029).normal(size=m.center.shape)
    grad=a.accumulate(marks=m)['grad']
    def step(t):
        return a.accumulate(marks=replace(m,center=m.center+t*dd))['total'][:,1:3]
    numeric=(step(.0001)-step(-.0001))/.0002
    analytic=np.column_stack([(grad[:,0]*dd[:,0]).sum(axis=1),
                              (grad[:,1:]*dd).sum(axis=(1,2))])
    np.testing.assert_allclose(numeric,analytic,rtol=1.e-8,atol=1.e-7)


def test_checked():
    x,m=example()
    a=p.Edges.make(x)
    with pytest.raises(ValueError):
        a.accumulate(-np.ones((len(x),1)))
    with pytest.raises(ValueError):
        replace(a,group=np.full_like(a.group,30)).accumulate()
    with pytest.raises(ValueError):
        a.accumulate(marks=replace(m,ix=-np.ones_like(m.ix)))
    empty=p.Edges.make(x[:0]).accumulate()
    assert empty['pairs'].sum()==empty['count'].sum()==0
    assert np.all(p.grid_matrix([750.,2500.,125.],24)[0,[5,6,7,19,20,21]]==[0.,-.5,-1.,-1.,-.5,0.])
