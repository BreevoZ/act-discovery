from itertools import permutations,product
import numpy as np
import pandas as pd
from actx.tracer_pair import partition,indices,equalize,reweight,count,validate,CUTS
from actx.tracer_compare import select,effect
from actx.tracer_nulls import permute,shift,cells
from actx.balance import Design


def test_partition_edges():
    grid=np.arange(80,111,2)/100.
    z0=np.arange(83,110,2)/100.
    center=z0[:,None]
    # Include exact floating-point ties, along with both neighbors.
    delta=(1.+center)*CUTS
    e=np.r_[grid,(center+delta).ravel(),(center-delta).ravel()]
    e=np.r_[e,np.nextafter(e,np.inf),np.nextafter(e,-np.inf)]
    z=np.unique(e[(e>.8)&(e<1.1)])
    idx=np.searchsorted(partition(grid,z0),z,side='right')
    for lo,hi in zip(center-delta,center+delta):
        for a,b in zip(lo,hi):
            inside=((z>a)&(z<b)).astype(int)
            assert np.all(np.diff(inside)[np.diff(idx)==0]==0)
    rng=np.random.default_rng(111)
    g=np.repeat([1,2],len(z))
    x=pd.DataFrame(dict(region=g,z=np.tile(z,2),ra=.2,dec=-1.,w=rng.uniform(.5,3.,size=len(g))))
    c=[x,x.iloc[::2].reset_index(drop=True)]
    q=pd.DataFrame(dict(region=np.repeat([1,2],len(z0)),z=np.tile(z0,2),ra=.5,dec=-1.))
    names,w,_=reweight(c,grid,z0)
    assert names==['balanced']
    v,b=count(q,c,w)
    assert validate(b)<1.e-10
    np.testing.assert_allclose(v[:,3],b,atol=1.e-10)


def test_overlap_weights():
    c=[pd.DataFrame(dict(region=[4,4,7],z=[.1,.2,.2])),
       pd.DataFrame(dict(region=[4,4,7],z=[.2,.3,.2]))]
    inds,m=indices(c,[.15,.25])
    w=[np.array([1.,2.,3.]),np.array([1.,3.,3.])]
    y,n=equalize(inds,m,w)
    np.testing.assert_allclose(y,[[0.,4./3.,3.],[4./3.,0.,3.]])


def test_exposure_and_fraction():
    rng=np.random.default_rng(3204)
    n=600
    q=pd.DataFrame(dict(z=np.repeat(rng.uniform(.82,1.,n//2),2),bcg=rng.uniform(11.,12.,n),
                        logM=rng.uniform(-.2,.2,n)))
    i=np.arange(0,n,2)
    k=np.arange(n)//20
    w=rng.uniform(.25,1.,len(i))
    X=rng.normal(size=(n,2))
    b=np.repeat(rng.uniform(500.,1500.,(n//2,2,2)),2,axis=0)
    b[:,:,1]=b[:,:,0]
    p=b[:,0]/b.sum(axis=1)
    A=rng.uniform(.2,.8,size=(n//2,1))
    f=np.repeat(A,2,axis=0)+np.zeros((n,2))
    f[i,0]+=.01
    f[i,1]-=.007
    y=np.stack([f,1.-f],axis=1)*rng.uniform(1.,40.,size=(n,1,2))
    def estimate(h,values):
        d=Design(k,i,i+1,w*(1.+h*(k[i]==7)),X,averages=True,retain=True)
        return effect(q,values,p,d)
    case,s=estimate(0.,y)
    np.testing.assert_allclose([case['red'],case['elg'],case['gap']],[.01,-.007,.017])
    y+=rng.uniform(.0,.7,size=y.shape)
    case,s=estimate(0.,y)
    plus,_=estimate(.0001,y)
    minus,_=estimate(-.0001,y)
    for name in ('gap','gap_norm','red','red_norm','elg_norm','red_odds','elg_odds'):
        np.testing.assert_allclose((plus[name]-minus[name])/.0002,s[name].iloc[7],atol=1.e-8)
    z=np.zeros((n,4,2,2))
    z[:,2]=y
    z[0,2,:,0]=0.
    b[1,0,1]=0.
    v,g,h=select(q,z,b)
    np.testing.assert_equal(v.logM.values,q.logM.values[2:])
    np.testing.assert_equal(g,y[2:])
    np.testing.assert_equal(h,p[2:])


def test_joint_permutation_covariance():
    key=np.repeat([1,2,3],[3,2,1])[:,None]
    v=np.array([.15,-.05,-.10,.11,-.11,0.])
    y=np.array([[.2,.8],[.7,.1],[.3,.5],[.21,.33],[.5,.5],[1.,0.]])
    C,_=permute(v,key,y,np.random.default_rng(3),16)
    sim=np.array([v@y[list(x+u+(5,))] for x,u in product(permutations(range(3)),permutations([3,4]))])
    np.testing.assert_allclose(C,sim.T@sim/len(sim))
    np.testing.assert_allclose(sim.mean(axis=0),0.,atol=1.e-12)


def test_shift_polar_wrap():
    q=pd.DataFrame(dict(ra=[0.,359.99,25.,131.],dec=[-88.,89.,-.2,11.],z=.941))
    q=q.assign(region=cells(q))
    h=shift(q,np.random.default_rng(4))
    assert np.all(h.ra.between(0.,360.))
    np.testing.assert_equal(q.region.values,h.region.values)
