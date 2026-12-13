import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import width_union as u


def test_separate_survey_counts():
    a=pd.DataFrame(dict(id=[0,1,2,3],ra=[359.9998,.04,10.,10.],dec=[18.,18.,36.,36.],
                      z=[.51,.517,.61,.62],weight=[.7,3.,1.,1.12]))
    b=pd.DataFrame(dict(id=[0,1,2,3],ra=[.0003,.042,10.04,10.03],dec=[18.,18.,36.,36.],
                      z=[.64,.515,.621,.602],weight=[.6,.5,1.2,1.]))
    d=u.separation(a,b)
    pos=SkyCoord(a.ra,a.dec,unit='deg')
    ref=SkyCoord(b.ra,b.dec,unit='deg')
    truth=pos[:,None].separation(ref[None,:]).arcsec
    np.testing.assert_allclose(d,truth.min(axis=0),atol=1.e-8)
    np.testing.assert_equal(d>3.,[False,True,True,True])
    np.testing.assert_equal(d>10.,[False,False,True,True])
    t=u.w.Neighbors(a).count(a)
    for limit in [3.,10.]:
        k=d>limit
        r=u.combine(a,b,k)
        assert len(r)==len(a)+k.sum() and r.id.is_unique
        counts=u.joint_counts(r,b[k],a,t)
        for i in range(len(a)):
            dv=np.abs(u.c.C*np.log((1+b.z.values)/(1+a.z.values[i])))
            sep=truth[i]/60.
            for j,(l,h) in enumerate(zip(u.w.EDGES[:-1],u.w.EDGES[1:])):
                angular=k&(sep>=l)&(sep<h)
                expected=[angular.sum(),b.weight[angular].sum()]
                for lo in (0.,4500.):
                    m=angular&(dv>=lo)&(dv<lo+1500.)
                    expected.extend([m.sum(),(m&(dv>=lo+750.)).sum(),b.weight[m].sum(),sep[m].sum()])
                np.testing.assert_allclose(counts[i,j],expected,atol=1.e-9)


def test_union_gram_and_level():
    rng=np.random.default_rng(693)
    n=1800
    a=pd.DataFrame(dict(block=np.repeat(np.arange(10),n//10),
                   z=rng.uniform(.5,.65,n),weight=1.,kind=0,tile=0))
    t=np.zeros((n,6,10))
    q=t.copy()
    t[:,1,0]=3
    t[:,1,2]=1
    t[:,1,3]=f=rng.integers(2,size=n)
    q[:,2,0]=nb=rng.integers(2,5,n)
    q[:,2,2]=k=rng.binomial(2,.15+.35*f)
    q[:,2,3]=rng.binomial(k,.3)
    y=.15*f+2*k+rng.normal(size=n)
    data=u.estimate(a,t,q,np.full(n,11),{'y4':y},'main',u.LEVELS)
    for level in u.LEVELS:
        e,_,_,_=u.decode(data[level])
        selected=k>0 if level=='paired' else np.ones(n,bool)
        cond=np.c_[a.block]
        if level in ['projected','both']:
            cond=np.c_[cond,nb]
        if level in ['close','both','paired']:
            cond=np.c_[cond,k]
        ii=np.unique(cond[selected],axis=0,return_inverse=True)[1].ravel()
        z=a.z.values-a.z.mean()
        W=np.c_[np.eye(ii.max()+1)[ii],z[selected],z[selected]**2,f[selected]]
        beta=np.linalg.lstsq(W,y[selected],rcond=None)[0][-1]
        np.testing.assert_allclose(beta,e.value[e.names.index('y4')],atol=1.e-11)
    assert u.decode(data['original'])[0].value[0]>.55
