"""Periodic CAR cap checks. Use this module for new samples at the map seam.

The archived cap_mask.caps procedure is retained for historical signed inputs.
"""
import numpy as np
from .geometry import ARCMIN,car_xy


def spans(prefix,row,left,end):
    """Bad pixel counts in unwrapped half-open intervals. Can start on a new turn."""
    nx=prefix.shape[1]-1
    q1,x1=np.divmod(left,nx)
    q2,x2=np.divmod(end,nx)
    return (prefix[row,x2].astype(np.int64)-prefix[row,x1]
             +(q2-q1)*prefix[row,nx].astype(np.int64))


def details(table,header,ra,dec,radius):
    """Native cap. Return corrected and legacy decisions and a specific seam witness."""
    ra,dec,radius=np.broadcast_arrays(ra,dec,radius)
    if (ra.ndim!=1 or not np.isfinite(ra+dec+radius).all() or (radius<=0.).any()
        or (radius>180.).any() or (np.abs(dec)+radius/60.>=89.99).any()):
        raise ValueError('cap query')
    ny,nx=table.shape[0],table.shape[1]-1
    if header['NAXIS1']!=nx or header['NAXIS2']!=ny:
        raise ValueError('prefix geometry')
    x,y=car_xy(header,ra,dec)
    step=np.deg2rad(header['CDELT2'])
    dl=abs(np.deg2rad(header['CDELT1']))
    dy=radius*ARCMIN/step
    inside=(y-dy>=0)&(y+dy<=ny-1)
    lo=int(np.ceil(dy.max(initial=0.)))
    u,v=x[:,None],y[:,None]
    d,r=np.deg2rad(dec[:,None]),radius[:,None]*ARCMIN
    j=np.rint(v).astype(int)+np.arange(-lo,lo+1)
    lat=(j-v)*step
    hav=(np.sin(.5*r)**2-np.sin(.5*lat)**2)/(np.cos(d)*np.cos(d+lat))
    half=2.*np.arcsin(np.sqrt(np.clip(hav,0.,1.)))/dl
    left=np.ceil(u-half).astype(int)
    end=np.floor(u+half).astype(int)+1
    valid=(abs(lat)<=r)&(hav>=0)&(end>left)
    row=np.clip(j,0,ny-1)
    count=spans(table,row,left,end)
    previous=table[row,end%nx].astype(np.int64)-table[row,left%nx]
    previous+=((left<0)|(end>=nx))*table[row,nx]
    # In this domain each cap is smaller than half of a longitude turn.
    extra=valid&(left==nx)&(table[row,nx]>0)
    if (valid&(count!=previous)&~extra).any():
        raise ArithmeticError('unexplained prefix change')
    ok=inside&valid.any(axis=1)
    return (ok&~np.any(valid&(count>0),axis=1),
            ok&~np.any(valid&(previous>0),axis=1),extra.any(axis=1))


def caps(table,header,ra,dec,radius,batch=2048):
    ra,dec,radius=np.broadcast_arrays(ra,dec,radius)
    keep=np.zeros(ra.size,bool)
    for j in range(0,len(keep),batch):
        s=slice(j,j+batch)
        keep[s]=details(table,header,ra.ravel()[s],dec.ravel()[s],radius.ravel()[s])[0]
    return keep.reshape(ra.shape)
