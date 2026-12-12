"""Observed radial coherence and aligned map panels for the paper."""
import numpy as np
import pandas as pd
from astropy.io import fits
from .fetch import DERIVED,ROOT,raw
from .geometry import destination,car_xy,sample
from .inference import weight,phase,ratio_se
from .measure import read_sample,load,annulus,PRIMARY

EDGES=np.r_[np.arange(0,.801,.1),1.,1.2,1.4,1.6,1.8,2.]


def radial(df,c,key):
    w=weight(df)
    blocks=df.block.values
    rows=[]
    for lo,hi in zip(EDGES,EDGES[1:]):
        a=annulus(c,lo,hi)
        for m,name in enumerate(['monopole']+PRIMARY):
            f=a[:,m]*(phase(df,name).conj() if m else 1.)
            e,se=ratio_se(w*f.real,w,blocks)
            b,sb=ratio_se(w*f.imag,w,blocks)
            rows.append(dict(map=key,template=name,m=m,lo=lo,hi=hi,r=(hi+lo)/2,
                             aligned=e,se=se,cross=b,cross_se=sb))
    return pd.DataFrame(rows)


def maps(df,c):
    """Stack at each pixel, then separate a reflection-odd and a twofold component."""
    step=.04
    x=np.arange(-48,49)*step
    x0,y0=np.meshgrid(x,x)
    r=np.hypot(x0,y0)
    phi0=np.arctan2(y0,x0)
    a=df.RA_XFIT.to_numpy()
    d=df.DEC_XFIT.to_numpy()
    scal=df.theta.to_numpy()
    w=weight(df)
    w=w/w.sum()
    bg=annulus(c,1.5,2)[:,0].real
    results={'x':x}
    with fits.open(raw('y'),memmap=True) as h:
        im=h[0].data
        for m,name in enumerate(PRIMARY[:2],1):
            img=np.zeros_like(x0)
            angle=np.angle(phase(df,name))/m
            for k in range(0,len(df),40):
                s=slice(k,k+40)
                ra,dec=destination(a[s,None,None],d[s,None,None],scal[s,None,None]*r,
                                   angle[s,None,None]+phi0)
                ix,iy=car_xy(h[0].header,ra,dec)
                val=sample(im,ix,iy)*1.e6-bg[s,None,None]
                img+=np.einsum('n,nij->ij',w[s],val)
            if m==1:
                residual=(img-np.rot90(img,2))/2
            else:
                img=(img+np.rot90(img,2))/2
                residual=(img-np.rot90(img))/2
            results[name]=np.where(r<=1.9,img,np.nan)
            results[name+'_res']=np.where(r<=1.9,residual,np.nan)
    np.savez(DERIVED/'maps.npz',**results)


if __name__=='__main__':
    df=read_sample()
    c=load('y',df)
    keys=['y','cib','y_detect','y_cubic']
    pd.concat([radial(df,load(k,df),k) for k in keys]).to_csv(ROOT/'results/radial.csv',index=False,float_format='%.9g')
    maps(df,c)
