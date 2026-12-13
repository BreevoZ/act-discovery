from itertools import combinations,product
import numpy as np
import pytest
from actx import shell_balance as b

k=b.sm


def raw(x):
    return np.array([len(x),x.sum(),x@x])


def test_shells_direct():
    rng=np.random.default_rng(31217)
    def mock(n):
        return np.column_stack([k.xyz(rng.normal(size=n),rng.normal(size=n)),rng.normal(1172.,91.,n)])
    t,s=mock(29),mock(1217)
    label=rng.integers(100,104,len(s))
    keys,a=b.moments(t,s,label)
    for i,row in enumerate(t):
        u,g,e=k.reference(row,s,label)
        sign=row[3]-s[:,3]
        r=row[3]*np.linalg.norm(s[:,:3]-row[:3],axis=1)
        for j,key in enumerate(keys):
            for l,(lo,hi) in enumerate(zip(b.EDGE[:-1],b.EDGE[1:])):
                w=u[:,1:]@k.WEIGHT[1:,l//2]
                for p in range(2):
                    ix=(r>=12.)&(label==key)&(abs(sign)>=lo)&(abs(sign)<hi)&((sign<0)==p)
                    np.testing.assert_allclose(a[i,j,l,p],raw(w[ix]),atol=1.e-13)
    y,cov,usage=k.evaluate(t,s,label)
    kernel=k.WEIGHT.copy()
    kernel[0]=0.
    full=b.coarse(a)
    compare=b.summary(full,np.zeros(full.shape[:-2]))
    np.testing.assert_allclose((y*kernel).sum(axis=(2,3)),compare[:,:2],atol=1.e-12)
    fine=b.summary(a,np.zeros(a.shape[:-2]))
    np.testing.assert_allclose(fine[:,:2],compare[:,:2],atol=1.e-12)
    np.testing.assert_allclose(fine[:,4],compare[:,4],atol=1.e-12)
    # Z19's annulus hits omit the outer angular reference. Z20 m includes it.
    far=[]
    for row in t:
        dx=abs(row[3]-s[:,3])
        r=row[3]*np.linalg.norm(s[:,:3]-row[:3],axis=1)
        far.append(np.count_nonzero((r>=70.)&(dx>=5.)&(dx<70.)))
    np.testing.assert_array_equal(full[...,0].sum(axis=(1,2,3)),usage[:,2,1:].sum(axis=1)+far)


def test_sign_reassignment():
    group=[np.array([.4,.1,-.3,-.6,.34,.51]),np.array([-.3,-.21,-.7,.5,.2])]
    def signs(x,n):
        for plus in combinations(range(len(x)),n):
            mask=np.isin(np.arange(len(x)),plus)
            yield x[mask],x[~mask]
    draws=list(product(signs(group[0],2),signs(group[1],3)))
    t=np.array([[[raw(x),raw(y)] for x,y in row] for row in draws])
    a=b.summary(t[:,None],np.zeros((len(t),1,2)))
    q=a[:,b.FIELDS.index('balanced')]
    np.testing.assert_allclose(q.mean(),0.,atol=1.e-12)
    np.testing.assert_allclose(q.var(),a[:,b.FIELDS.index('variance')],atol=1.e-12)
    f=a[:,b.FIELDS.index('distinct')]
    np.testing.assert_allclose(f.mean(),0.,atol=1.e-12)
    def check(x):
        s=0.
        for i,u in enumerate(x):
            hi=2.*len(u)*(len(group[i])-len(u))/len(group[i])
            for j,v in enumerate(x):
                hj=2.*len(v)*(len(group[j])-len(v))/len(group[j])
                s+=hi*hj*np.mean([a*b1 for k,a in enumerate(u) for l,b1 in enumerate(v) if i!=j or k!=l])
        return s
    for obs,row in zip(f,draws):
        pos,neg=zip(*row)
        assert obs==pytest.approx(check(pos)-check(neg))
    assert abs(a[:,0].mean())>.01


def test_external():
    z=np.array([102.,111.,127.])
    v=np.arange(100.,141.)
    other=np.arange(91.,133.,2)
    lookup={1:np.sort(np.r_[v,other])}
    frac,n=b.external(z,lookup,v,np.ones(len(v)),[1])
    for i,r in enumerate(z):
        for j,(lo,hi) in enumerate(zip(k.EDGE[:-1],k.EDGE[1:])):
            s=r-other
            x=np.sign(s[(abs(s)>=lo)&(abs(s)<hi)])
            assert n[i,0,j]==len(x)
            assert frac[i,0,j]==pytest.approx(x.mean() if len(x) else 0.)
    with pytest.raises(ValueError):
        b.summary(np.zeros((2,1,1,2,3)),np.full((2,1,1),1.5))
