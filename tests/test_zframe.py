import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from actx.lrg_catalog import Sky
from actx.zframe_counts import exposure,merge,RMAX,VEDGE,ABSOLUTE
from actx.zframe_analysis import wings,quantify,orient,area


def test_v_counts():
    n=3400
    a=pd.DataFrame(dict(ra=[359.99,.2,160.],dec=[.05,-.3,-76.],z=[.66,.68,.81]))
    rng=np.random.default_rng(3791)
    i=rng.integers(len(a),size=n)
    u=a.iloc[i]
    ra=(u.ra.values+rng.normal(size=n)*.7)%360.
    dec=u.dec.values+rng.normal(size=n)*.5
    zg=np.expm1(np.log1p(u.z.values)+rng.uniform(-.18,.18,size=n))
    g=rng.integers(2,size=n)
    w=rng.uniform(.2,3.,size=n)
    rows=np.column_stack([ra,dec,zg,w,g+1,g,w])
    x=merge(Sky(rows).counts(a,edges=RMAX,cuts=ABSOLUTE)[:,:2])[...,1]
    y=np.zeros_like(x)
    for j,(r,d,b) in enumerate(a.itertuples(index=False,name=None)):
        theta=angular_separation(*map(np.deg2rad,[r,d,ra,dec]))*10800./np.pi
        l=np.digitize(theta,RMAX)
        v=np.log((1+zg)/(1.+b))
        k=np.digitize(abs(v),VEDGE)-1
        ok=(k>=0)&(k<len(VEDGE)-1)&(l<len(RMAX))
        np.add.at(y[j],(g[ok],l[ok],k[ok],(v[ok]>=0).astype(int)),w[ok])
    np.testing.assert_allclose(x,y,atol=1.e-13)


def test_exposure():
    z=np.array([.5,.65,.95])
    x=np.sort(np.r_[z,.65,np.random.default_rng(943).uniform(.4,1.1,300)])
    w=1.+np.arange(len(x))
    m=exposure(z,np.log1p(x),np.r_[0.,np.cumsum(w)])
    for q,b in zip(m,z):
        v=np.log((1+x)/(1+b))
        for i,side in enumerate([v<0,v>=0.]):
            np.testing.assert_allclose(q[:,i],np.histogram(abs(v[side]),VEDGE,weights=w[side])[0])


def test_density_normalization():
    n=5
    rng=np.random.default_rng(992)
    m=rng.uniform(.1,2.,size=(n,len(VEDGE)-1,2))
    x=np.zeros((n,2,len(RMAX),len(VEDGE)-1,2))
    a=np.diff(area(np.r_[0.,RMAX]))
    x[:,1]=a[None,:,None,None]*m[:,None]/.27
    x[:,0]=.27*x[:,1]
    e=np.array([-1,1,-1,-1,1])
    v=quantify(*wings(x,.27,m,'field',(.015,.065)),e)
    np.testing.assert_allclose(v['odd'],0.,atol=1.e-14)
    np.testing.assert_allclose(v['back_even'],1.)
    shift=np.column_stack([-e,e])[:,None,None,:]*.02
    x[:,0]*=1.-.1+shift
    v=quantify(*wings(x,.27,m,'field',(.015,.065)),e)
    for k,z in [('odd',.04),('even',-.1),('toward',-.08),('away',-.12)]:
        np.testing.assert_allclose(v[k],z,atol=1.e-14)
    q,h=orient(np.column_stack([v['away'],v['toward']]),np.ones(n))
    np.testing.assert_allclose(q,.04)
    np.testing.assert_allclose(h,-.1)
