import numpy as np
import pandas as pd
import pytest
from actx import pair_adjoint as a

c=a.cell


def patch(seed=11,n=17):
    rng=np.random.default_rng(seed)
    flag=rng.choice([0,1,2],size=(330,340),p=[.03,.91,.06]).astype(np.uint8)
    values=rng.normal(size=flag.shape+(5,))
    values[flag==0]=np.nan
    return c.Patch(rng.uniform(150,185,(n,2)),rng.uniform(1120,2810,n),
                   -.377,flag,values)


@pytest.mark.parametrize('filt',['edge','broad'])
@pytest.mark.parametrize('channels',[1,3,7])
def test_transpose(filt,channels):
    rng=np.random.default_rng(73)
    cut=patch()
    band=c.rings(np.stack([cut.brute(i) for i in range(len(cut.pos))]))
    scale=rng.normal(size=(len(band),channels,3))
    buf=np.zeros((330,341,channels))
    remask=np.arange(channels)%2==1
    outside=a.p.k.outside(band)
    area=np.where(remask[None,:,None,None],outside[:,None,...,1],band[:,None,...,1])
    coef=a.disk_coeff(scale,area,filt)
    for ind in np.array_split(rng.permutation(len(band)),3):
        a.scatter(cut,ind,coef[ind],buf)
    w=a.finish(buf,cut.flag,remask)
    np.testing.assert_allclose(w.sum(axis=(1,2)),0.,atol=2.e-11)
    result=a.dot(w,cut)
    for j,use in enumerate(remask):
        data=outside if use else band
        forward=np.einsum('nijf,nij,ni,j->f',data[...,3:8],1./data[...,1],
                          scale[:,j],a.al.FILTERS[filt])
        np.testing.assert_allclose(result[j],forward,atol=1.e-10)
    assert not w[:,cut.flag==0].any()


def test_failure():
    cut=patch()
    b=np.zeros((330,341,2))
    t=np.ones((1,16,2))
    for arr in [t*np.nan,t[:,:15],t[:,:,:1]]:
        with pytest.raises(ValueError):
            a.scatter(cut,[0],arr,b)
    with pytest.raises(ValueError):
        a.disk_coeff(np.ones((4,2,3)),np.zeros((4,3,5)))
    cut.pos[0,1]=.1
    with pytest.raises(ArithmeticError):
        a.scatter(cut,[0],t,b)
    with pytest.raises(ValueError):
        a.finish(b,cut.flag,[False])


class Index:
    def __init__(self,val):
        self.val=val

    def measure(self,ra,dec,chi):
        return self.val[ra.astype(int)]


def field(k):
    rng=np.random.default_rng(112+k)
    n=54
    cut=patch(113+k,n)
    band=c.rings(cut.measure())
    val=rng.normal(size=(n,3,5,2,3))
    val[:,:,:,1,:]=1.
    tab=pd.DataFrame(dict(ra=np.arange(n),dec=-12.,chi=cut.chi,q=rng.uniform(.3,2.,n),
            kind=np.arange(n)%4+1,list_id=np.arange(n)%3,z=np.where(np.arange(n)%2,.5,.9)))
    ind=Index(val)
    ans=a.p.blank(k)
    r=a.p.k.outside(band)
    labels=np.zeros((n,3,5,2))
    a.p.record(ans,tab,val,a.p.fields(band,labels),a.p.fields(r,labels),
               a.p.s.fraction(band)>=.95,a.p.s.fraction(r)>=.8)
    return ans,(cut,tab,ind)


@pytest.mark.parametrize('window',a.s.MAIN)
def test_synthetic_forward(monkeypatch,window):
    monkeypatch.setattr(a.p.c,'MIN',1)
    monkeypatch.setattr(a.p,'CHUNK',21)
    objects=[field(i) for i in range(4)]
    z=a.stack([x[0] for x in objects])
    ref=a.design(z,a.s.VARIANTS,window=window)
    direct=[]
    for j,(_,inputs) in enumerate(objects):
        w,count,v=a.render(*inputs,ref,j)
        np.testing.assert_array_equal(count,[18,18,18])
        direct.append(v)
    np.testing.assert_allclose(direct,ref.target,atol=5.e-12)
    np.testing.assert_allclose(np.sum(direct,axis=0),ref.value,atol=5.e-12)
    np.testing.assert_allclose(ref.delta.sum(axis=0),0.,atol=5.e-12)
