"""Z49. One radio entry per pair, retaining every sign and field identifier."""
import numpy as np
import pandas as pd
from . import radio_flow as f

a,s,p,rp=f.a,f.s,f.ec.p,f.rp


def pairs(tag,control=10.,limit=60.):
    if not 0.<limit<=90.:
        raise ValueError('aperture support')
    t=rp.targets(tag)
    z=rp.data(t,tag,control)
    q=s.project(t,z,radius=control)
    anchor=z['center']
    eligible=(t['mask'].values=='S')&(t.group.values=='single')
    rad=np.hypot(q['west'],q['north'])
    if np.hypot(15.,15.)+limit>p.LIMIT:
        raise ValueError('outside support')
    use=eligible[anchor]&(rad<=limit)
    k=anchor[use]
    obs=z['source'][use]
    pos=t.iloc[k]
    # Recenter the offset from each control using the same west-north basis.
    ra,dec=rp.r.locations(t,'both')
    vec=q['west'][use]+1j*q['north'][use]
    u,v=p.geo.destination(ra[k],dec[k],abs(vec)/60.,np.angle(vec))
    on=z['slot'][use]==0
    u[on],v[on]=z['ra'][use][on],z['dec'][use][on]
    mask_a=s.a.assignment(pos.x.values,pos.y.values)
    flow=f.flow(mask_a,*a.pixel(u,v))
    flux=z['flux'][use]
    if not np.isfinite(flux).all():
        raise ArithmeticError('missing flux')
    cos=np.cos(np.deg2rad(z['dec'][use]))
    dx=z['dra'][use]
    dy=z['ddec'][use]
    size=z['compact'][use].astype(bool)
    # HEASARC NVSS uses seconds of time, SUMSS quotes arcsec.
    err=np.hypot(dx*15.*cos if tag=='nvss' else dx,dy)
    alt=np.hypot(dx*15.*cos if tag=='nvss' else dx*cos,dy)
    if not np.isfinite(err).all():
        raise ArithmeticError('uncertainty field')
    return pd.DataFrame(dict(field=k,source=obs,slot=z['slot'][use],rad=rad[use],flux=flux,
             ra=pos.ra.values,dec=pos.dec.values,lon=pos.lon.values,lat=pos.lat.values,
             err=err,err_alt=alt,compact=size,act=flow[:,4],radio=flow[:,5],delta=flow[:,6],
             sgn=np.where(on,1.,-1./p.NCTRL)))


def combine(g,v):
    out=np.zeros((g.max()+1,)+v.shape[1:])
    np.add.at(out,g,v)
    return out


def index(*keys):
    # Mixed types here are integer codes with exact representation.
    unique,j=np.unique(np.column_stack(keys),axis=0,return_inverse=True)
    return unique,j


def cross(z):
    """Fields (or strata) by faint/bright by (counts and marked totals)."""
    f,h=z[:,0,0],z[:,1,0]
    x,y=z[:,0,1:]*h[:,None],z[:,1,1:]*f[:,None]
    return np.column_stack([f*h,x,y])


def products(sky,stratum,field,faint,weight,marks):
    """Return per-region sums over distinct fields within each stratum."""
    groups,u=index(sky,stratum)
    fields,i=index(u,field)
    values=np.column_stack([np.ones(len(u)),marks])*weight[:,None]
    total=np.zeros((len(fields),2,values.shape[1]))
    np.add.at(total,(i,(~faint).astype(int)),values)
    pooled=combine(fields[:,0],total)
    gross=cross(pooled)
    same=combine(fields[:,0],cross(total))
    cell,b=np.unique(groups[:,0],return_inverse=True)
    by=combine(b,gross-same)
    if not np.isfinite(by).all():
        raise ArithmeticError('product')
    return cell,by,gross[:,0].sum(),same[:,0].sum(),len(groups)


def summarize(by):
    z=np.concatenate([by.sum(axis=0)[None],by.sum(axis=0)-by])
    if z.shape[1]%2==0 or len(z)<=3:
        raise ValueError('dimension')
    if np.any(z[:,0]<=0.):
        raise ArithmeticError('weak denominator')
    f,h=np.split(z[:,1:]/z[:,:1],2,axis=1)
    return np.stack([f,h,f-h],axis=1)
