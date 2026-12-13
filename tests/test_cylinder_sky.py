import numpy as np
import pandas as pd
import pytest
from actx import cylinder_sky as c


def mock():
    rng=np.random.default_rng(3427)
    n=284
    tab=pd.DataFrame(dict(block=2001,chi=2000.+rng.normal(size=n)*100.,kind=rng.integers(1,5,n),
             ra=1.+rng.normal(size=n),dec=rng.normal(size=n),strict=rng.random(n)>.25,
             weight=.02+np.exp(rng.normal(size=n))))
    count=rng.integers(3,20,n)
    t=np.column_stack([count,rng.random(size=(n,8))])
    x=rng.normal(size=(n,3))+t[:,1:2]+.1*count[:,None]
    a=rng.normal(size=(n,5))
    sky=np.column_stack([a,a[:,3]+a[:,4],a[:,3:]])
    return tab,t,x,sky


@pytest.mark.parametrize('case',['main','weighted','rich','core','count'])
def test_weighted_and_count_controls(case):
    tab,t,x,y=mock()
    rng=np.random.default_rng(427)
    z=c.design(tab,t,case)
    count=t[:,0]
    direct=np.column_stack([np.eye(20)[count.astype(int)],z])
    w=tab.weight.values if case=='weighted' else np.ones(len(x))
    parts,r=c.partial(z,x,count,w)
    np.testing.assert_allclose(direct.T@r,0.,atol=1.e-9)
    beta=rng.normal(size=(3,4))
    y=x@beta+direct@rng.normal(size=(direct.shape[1],4))
    y[:,1]=y[:,2]+y[:,3]
    beta[:,1]=beta[:,2]+beta[:,3]
    v=c.fit(tab,t,x,y,case)
    np.testing.assert_allclose(v['score']/v['d'][:,None],beta,atol=1.e-8)
    for j in range(3):
        other=np.delete(x,j,axis=1)
        design=np.column_stack([direct,other])*np.sqrt(w[:,None])
        target=x[:,j]*np.sqrt(w)
        ref=target-design@np.linalg.lstsq(design,target,rcond=1.e-11)[0]
        np.testing.assert_allclose(ref*np.sqrt(w),r[:,j],atol=1.e-8)


def test_sparse_selection_skipped_after_mask():
    tab,t,x,sky=mock()
    z=c.region(tab,t,x,sky,np.arange(len(t))<119,18)
    i=c.CASES.index('outside20')
    assert z['n'][i]==0 and z['n'][0]==len(t)
    assert np.all(z['score'][i]==0.)
    with pytest.raises(ArithmeticError):
        c.partial(c.design(tab,t,'main'),x*0.,t[:,0],np.ones(len(t)))


def test_any_catalog_redshift():
    tab=pd.DataFrame(dict(ra=[0.,30.,12.],dec=[0.]*3,z=[.7,.6,.4]))
    xyz=c.c.points(np.array([0.,359.96,30.01,12.3]),np.zeros(4))
    k=c.cp.Catalogs(xyz,np.array([.2,.71,.2,.4]),np.ones(4),xyz)
    v,clear,pairs=c.catalog_sky(tab,k)
    np.testing.assert_array_equal(v,[[1.,1.,0.],[1.,0.,1.],[0.,0.,0.]])
    np.testing.assert_array_equal(clear,[False,False,False])
    assert len(pairs)==3


def test_marginal_and_empty_area():
    from actx import cylinder_stats as s
    tab,t,x,y=mock()
    exp=np.arange(len(t))
    z=c.region(tab,t,x,y,exp<119,17)
    z={k:np.stack([v]*6) for k,v in z.items()}
    z['block']=np.arange(6)
    n=t[:,0].astype(int)
    b=np.column_stack([np.eye(n.max()+1)[n],c.design(tab,t,'main')])
    r=x-b@np.linalg.lstsq(b,x,rcond=1.e-10)[0]
    p,raw,w=s.extract(z,'marginal')
    np.testing.assert_allclose(raw[0],r.T@y,atol=1.e-8)
    np.testing.assert_allclose(p[0],(r*r).sum(axis=0),atol=1.e-8)
    with pytest.raises(ValueError):
        s.normalized(z,'outside20',0)
