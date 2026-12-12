import numpy as np
import pandas as pd
from actx.outer_measure import measure
from actx.outer_pairs import links
from actx.sky_basis import Sources
from actx.bridge_mock import grid,contrast,tube,SIGMA
from actx.bridge_pairs import LIGHT
from actx.gated import evaluate,chord2
from actx.two_center import evaluate as ungated
from actx.geometry import ARCMIN,vector

HDR=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
         CRPIX1=1.,CRPIX2=101.,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=201)


def test_outer_native_vs_numpy():
    rng=np.random.default_rng(349)
    p=pd.DataFrame(dict(ra=[.01,359.9],dec=[-.05,.1],sep=[17.,8.],phi=[.57,-.56],
                        ta=[2.,1.58],tb=[2.3,.9]))
    w=pd.DataFrame(dict(ra=p.ra,dec=p.dec,z=[.46,.3],spec=[1,0],r500=[.51,.59],mass=[.83,.49]))
    src=Sources(w,HDR)
    im=rng.normal(size=(201,43200)).astype('>f4')
    ptr,ix,v,X=measure(p,src,HDR,[im]*3,2)
    for l,(ra,dec,d,phi,a,b) in enumerate(p.values):
        c=d*.5*ARCMIN
        x,y,s,area,pos=grid(ra,dec,d,phi,2.,HDR)
        t=.5/(1+np.cos(c))+np.cos(c)*s
        orig=ungated(s,x*x,4*np.sin(c)**2,np.cos(c)**2,1)
        cut=orig*(t+x>=chord2(c,1.5*a/d))*(t-x>=chord2(c,1.5*b/d))
        kernels=[orig]+[evaluate(s,x,c,a*k/d,b*k/d) for k in [1.,1.5,2.]]
        u=ptr[l]+np.flatnonzero(ix[ptr[l]:ptr[l+1]]==l)[0]
        dist=2*np.arcsin(np.sin(c)*np.sqrt(s))
        frac=dist/(2*c)
        z=frac*np.exp(1j*np.arctan2(y,x))
        signal=tube(z.real,z.imag,.1,SIGMA/d,half=.5)
        for j,k in enumerate(kernels+[cut,kernels[2]*y]):
            np.testing.assert_allclose(v[l,j,2],contrast(k,area,im[pos]),rtol=1.e-12,atol=1.e-12)
            np.testing.assert_allclose(v[l,j,3],contrast(k,area,signal),rtol=1.e-12,atol=1.e-12)
            for m in range(3):
                exponent=src.rows[l,7+m]*dist*dist
                profile=src.rows[l,4+m]*np.exp(-exponent)*(exponent<=5.5**2/2)
                np.testing.assert_allclose(X[u,m,j],contrast(k,area,profile),rtol=1.e-12,atol=1.e-12)


def test_sideband_search():
    rng=np.random.default_rng(35620)
    w=pd.DataFrame(dict(ra=rng.uniform(-.4,.4,200)%360,dec=rng.uniform(-.6,.6,200),z=rng.uniform(.1,.6,200)))
    a,b=np.concatenate([np.column_stack(t) for t in links(w,batch=29)]).T
    dv=LIGHT*np.log1p(w.z.values)
    i,j=np.where((dv[None,:]-dv[:,None]>=24000.)&(dv[None,:]-dv[:,None]<36000.))
    choose=abs(vector(w.ra.values[i],w.dec.values[i],w.ra.values[j],w.dec.values[j]))<=50.
    assert set(zip(a,b))==set(zip(i[choose],j[choose]))
