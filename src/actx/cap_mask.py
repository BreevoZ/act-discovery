"""Exact CAR disk quality test via cumulative counts of disallowed pixels on each row."""
import numpy as np
from astropy.io import fits
from .fetch import raw
from .geometry import ARCMIN,car_xy


def prefix(im,threshold):
    n,m=im.shape
    if m>=65535:
        raise ValueError('Need wider prefix counter')
    result=np.zeros((n,m+1),np.uint16)
    for j in range(0,n,128):
        x=im[j:j+128]
        np.cumsum(~(x>threshold),axis=1,dtype=np.uint16,out=result[j:j+128,1:])
    return result


def caps(table,header,ra,dec,radius,batch=2048):
    """Min > threshold at all CAR centers within the spherical radius in arcmin."""
    ra,dec,radius=np.broadcast_arrays(ra,dec,radius)
    ny,nx=table.shape[0],table.shape[1]-1
    x,y=car_xy(header,ra,dec)
    step=np.deg2rad(header['CDELT2'])
    dl=abs(np.deg2rad(header['CDELT1']))
    dy=radius*ARCMIN/step
    accept=(y-dy>=0)&(y+dy<=ny-1)
    stride=int(np.ceil(dy.max()))
    offsets=np.arange(-stride,stride+1)
    inds=np.flatnonzero(accept)
    for j in range(0,len(inds),batch):
        take=inds[j:j+batch,None]
        u,v,d,r=x[take],y[take],np.deg2rad(dec[take]),(radius[take]*ARCMIN)
        row=np.rint(v).astype(int)+offsets
        lat=(row-v)*step
        hav=(np.sin(.5*r)**2-np.sin(.5*lat)**2)/(np.cos(d)*np.cos(d+lat))
        half=2*np.arcsin(np.sqrt(np.clip(hav,0.,1.)))/dl
        left=np.ceil(u-half).astype(int)
        end=np.floor(u+half).astype(int)+1
        valid=(abs(lat)<=r)&(hav>=0)&(end>left)
        row=np.clip(row,0,ny-1)
        n1=table[row,left%nx]
        n2=table[row,end%nx]
        # Wrapped intervals include the last segment before column zero.
        count=n2.astype(np.int32)-n1+((left<0)|(end>=nx))*table[row,nx]
        accept[take[:,0]]=~np.any(valid&(count>0),axis=1)&np.any(valid,axis=1)
    return accept


def good_caps(key,ra,dec,radius,threshold=.99):
    with fits.open(raw(key),memmap=True) as hdul:
        hdr=hdul[0].header
        c=prefix(hdul[0].data,threshold)
    return caps(c,hdr,ra,dec,radius)


if __name__=='__main__':
    from .measure import mask_extrema
    rng=np.random.default_rng(905661)
    a=rng.uniform(0.,360.,3000)
    a[:200]=180+rng.normal(0.,.2,200)
    a[200:400]=rng.normal(0.,.2,200)
    d=rng.uniform(-66,27,len(a))
    r=rng.uniform(1.5,56.5,len(a))
    for key in ['mask','inpaint','sources']:
        x=good_caps(key,a,d,r)
        y=mask_extrema(key,a,d,r)[:,0]>.99
        np.testing.assert_array_equal(x,y)
        print(key,len(x),'agree',x.sum(),'clear',flush=True)
