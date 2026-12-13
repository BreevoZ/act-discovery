import numpy as np
import pytest
from itertools import combinations
from actx import radius_balance as b


def test_overlap():
    rng=np.random.default_rng(872)
    lab=rng.integers(17,size=224)
    real=rng.random(len(lab))<.3
    keep=rng.random(len(lab))<.9
    for method in b.SELECTIONS:
        w,count=b.balance(lab,real,keep,method,42)
        assert count>0
        assert (w[~keep]==0.).all()
        np.testing.assert_array_equal(w,b.balance(lab,real,keep,method,42)[0])
        for k in range(17):
            hit=keep&(lab==k)
            a,b0=(hit&real).sum(),(hit&~real).sum()
            expected=a*b0/(a+b0) if a+b0 else 0.
            if method=='matched':
                expected=min(a,b0)
            elif method.startswith('cov_') and min(a,b0)<2:
                expected=0.
            np.testing.assert_allclose(w[hit&real].sum(),expected)
            np.testing.assert_allclose(w[hit&~real].sum(),expected)


def test_pair_covariance():
    rng=np.random.default_rng(513)
    code=np.repeat([0,23,6,1192],[5,3,2,13])
    w=np.repeat([.5,.1,.9,.55],[5,3,2,13])
    x,y=rng.normal(size=(len(code),3)),rng.normal(size=(len(code),6))
    net,power,rank=b.covariance(code,x,w)
    direct=0.
    for k in np.unique(code):
        ids=np.flatnonzero(code==k)
        for i,j in combinations(ids,2):
            direct+=w[i]*np.outer(x[i]-x[j],y[i]-y[j])/(len(ids)-1)
    np.testing.assert_allclose(net.T@y,direct,atol=1.e-12)
    np.testing.assert_allclose((net*x).sum(axis=0),power,atol=1.e-12)
    assert (rank==4).all()
    with pytest.raises(ValueError):
        b.covariance(np.arange(len(code)),x,w)


@pytest.mark.parametrize('n',[77,2001])
def test_weighted_projection(n):
    rng=np.random.default_rng(146)
    x,z=rng.normal(size=n),rng.normal(size=(n,15))
    code=rng.integers(0,13,size=n)
    w=rng.uniform(.02,1.,size=n)
    z[:,0]=code
    z[:,1]=2.*z[:,4]
    basis=np.column_stack([np.eye(13)[code],z])
    net,power,rank=b.absorb(code,z,x,w)
    ref,rd=b.r.remove(np.sqrt(w[:,None])*basis,np.sqrt(w)*x)
    assert rd==rank
    np.testing.assert_allclose(net,np.sqrt(w)*ref,atol=2.e-11)
    np.testing.assert_allclose(power,ref@ref,atol=1.e-10)
    np.testing.assert_allclose(net@basis,0.,atol=1.e-10)


def test_cell_definitions():
    x=np.array(np.meshgrid([.45,.58,.7,.92],[0,1],[0,1,2],range(3,13),
                        [0,3,6,11],[2,5,7,10],[.26,.46,.8])).reshape(7,-1).T
    a=np.zeros((len(x),len(b.FEATURES)))
    a[:,[0,1,3,4,7,8,9]]=x
    assert len(np.unique(b.strata(a,True)))==len(a)
    assert len(np.unique(b.strata(a,False)))==len(a)//6
