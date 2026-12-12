"""Optical pair-filter sensitivity on analytic skies and native CAR pixel positions.

No observed intensity maps are used. The raw y files supply WCS and pixel scale only.
"""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.special import ndtr
from astropy.io import fits
from .geometry import car_xy,ARCMIN
from .two_center import plane_nodes,flat,evaluate
from .fetch import ROOT,DERIVED,raw

ORDERS=(1,2,3)
FACTORS=(1.,1.5,2.)
SIGMA=1.6/np.sqrt(8*np.log(2))


def contrast(k,area,field):
    """Positive weighted mean less absolute-negative weighted mean. Exact DC rejection."""
    pos=area*np.maximum(k,0.)
    neg=area*np.maximum(-k,0.)
    weight=pos/pos.sum()-neg/neg.sum()
    return (weight*field).sum()


def tube(x,y,width,beam,half=1.):
    """Uniform finite line segment with perpendicular Gaussian before circular Gaussian blur."""
    s=np.hypot(width,beam)
    ends=ndtr((x+half)/beam)-ndtr((x-half)/beam) if beam else (abs(x)<half)
    return width/s*np.exp(-.5*(y/s)**2)*ends


def blob(x,y,s,beam,ell=0.,ang=0.):
    u=x*np.cos(ang)+y*np.sin(ang)
    v=-x*np.sin(ang)+y*np.cos(ang)
    a,b=s*(1+ell),s*(1-ell)
    r,t=np.hypot(a,beam),np.hypot(b,beam)
    return a*b/(r*t)*np.exp(-.5*((u/r)**2+(v/t)**2))


def response():
    xx,yy,area=plane_nodes(110,320)
    rows=[]
    for factor in FACTORS:
        x=xx*factor
        y=yy*factor
        for p in ORDERS:
            k=flat(xx,yy,1/factor,p=p)
            norm=(area*k.clip(0.)).sum()
            white=np.sqrt((area*k**2).sum())/(norm*factor)
            for sep in [8.,12.,16.,24.,40.]:
                s=2*SIGMA/sep
                def project(im):
                    return contrast(k,area,im)
                out=dict(order=p,factor=factor,sep=sep,norm=norm,white=white)
                for width in [.05,.10,.15,.20,.25,.3,.4,.5,.7,1.]:
                    out['tube_'+str(width)]=project(tube(x,y,width,s))
                    out['blob_'+str(width)]=project(blob(x,y,width,s))
                for width in [.1,.2,.4,.7]:
                    for tag,dx,dy,e in [('round',0,0,0.),('axial_shift',.05,0,0.),
                                        ('transverse_shift',0,.05,0.),('axial_ell',0,0,.2),
                                        ('transverse_ell',0,0,-.2),('combined',.1,.05,.3)]:
                        out[tag+'_'+str(width)]=project(blob(x-1.+dx,y+dy,width,s,e))
                rows.append(out)
    return pd.DataFrame(rows)


@lru_cache(maxsize=2)
def header(key):
    return fits.getheader(raw(key))


def grid(ra,dec,sep,phi,factor,hdr):
    """Native CAR geometry on a cap. Coordinates in units of aperture chord h."""
    cx,cy=car_xy(hdr,ra,dec)
    c=sep*ARCMIN/2
    H=factor*c
    h=2*np.sin(H/2)
    d0=np.deg2rad(dec)
    dra,ddec=np.deg2rad([hdr['CDELT1'],hdr['CDELT2']])
    n=int(np.ceil(np.arcsin(np.sin(H)/np.cos(d0))/abs(dra)))+1
    m=int(np.ceil(H/ddec))+1
    j=np.arange(-m,m+1)[:,None]+round(cy)
    i=np.arange(-n,n+1)[None,:]+round(cx)
    alpha=(i-cx)*dra
    lat=(j-cy)*ddec
    f=2*np.sin(alpha/2)**2
    cd=np.cos(lat+d0)
    s=(4*np.sin(lat/2)**2+2*cd*np.cos(d0)*f)/h**2
    use=s<1
    a,b=np.where(use)
    west=-cd*np.sin(alpha)
    north=np.sin(lat)+cd*np.sin(d0)*f
    x=(west[use]*np.cos(phi)+north[use]*np.sin(phi))/h
    y=(north[use]*np.cos(phi)-west[use]*np.sin(phi))/h
    area=(2*abs(dra)*np.sin(ddec/2)/h**2)*cd[a,0]
    ix=i[0,b]%hdr['NAXIS1']
    iy=j[a,0]
    return x,y,s[use],area,(iy,ix)


def mock_one(ra,dec,sep,phi,factor,key):
    c=sep*ARCMIN/2
    H=factor*c
    h=2*np.sin(H/2)
    x,y,s,area,_=grid(ra,dec,sep,phi,factor,header(key))
    u,v=x*h/c,y*h/c
    beam=SIGMA*ARCMIN/c
    # Exact local coordinates about the right end. The round intensity is
    # a smooth function of sin(angular distance), with a circular Gaussian core.
    vu=u*np.cos(c)-(1-h*h*s/2)*np.sin(c)/c
    nd=vu**2+v**2
    profiles={'constant':np.ones_like(s),'bridge':tube(u,v,.2,beam)}
    for width in [.065,.28]:
        var=width**2+beam**2
        intensity=width**2/var*np.exp(-.5*nd/var)
        profiles['round_'+str(width)]=intensity
        profiles['dipole_'+str(width)]=intensity*vu/np.sqrt(var)
        profiles['quad_'+str(width)]=intensity*(vu**2-v**2)/var
        profiles['shift_'+str(width)]=blob(u-.95,v,width,beam)
        profiles['ell_'+str(width)]=blob(u-1,v,width,beam,.20)
    rows=[]
    for p in ORDERS:
        k=evaluate(s,x*x,h*h,(h/(2*np.tan(c)))**2,p)
        assert np.isfinite(k).all()
        row=dict(order=p,factor=factor,sep=sep,key=key,pixels=len(s),dc_raw=(area*k).sum(),
                 norm=(area*k.clip(0.)).sum())
        for name,im in profiles.items():
            row[name]=contrast(k,area,im)
        rows.append(row)
    return rows


def pixel(seed=88541,n=32):
    rng=np.random.default_rng(seed)
    r=[]
    for sep in [8.,10.,12.,16.,24.,40.]:
        for j in range(n):
            ra,dec,phi=rng.uniform(0,360),rng.uniform(-60,18),rng.uniform(0,2*np.pi)
            for key in ['y','y4']:
                for fac in FACTORS:
                    r+=mock_one(ra,dec,sep,phi,fac,key)
        print('Pixel tests',sep,flush=True)
    raw_data=pd.DataFrame(r)
    raw_data.to_csv(DERIVED/'bridge_mock_pixels.csv',index=False)
    rows=[]
    for group,d in raw_data.groupby(['order','factor','sep']):
        row=dict(zip(['order','factor','sep'],group))
        for field in d.columns[4:]:
            x=d[field]
            row[field+'_mean']=x.mean()
            row[field+'_rms']=np.sqrt((x*x).mean())
            row[field+'_max']=abs(x).max()
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    m=response()
    m.to_csv(ROOT/'results/bridge_transfer.csv',index=False,float_format='%.10g')
    print(m[m.sep==16][['order','factor','white','tube_0.2','tube_0.4','blob_0.2','round_0.2','axial_shift_0.2',
        'axial_ell_0.2','combined_0.2']].round(6).to_string(index=False),flush=True)
    p=pixel()
    p.to_csv(ROOT/'results/bridge_pixels.csv',index=False,float_format='%.10g')
    print(p[p.sep==8.][['order','factor','dc_raw_max','bridge_mean','round_0.065_max',
                        'round_0.28_max','dipole_0.28_max','quad_0.28_max']].round(9).to_string(index=False))


if __name__=='__main__':
    main()
