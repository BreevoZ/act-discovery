"""Z2. Unconstrained DR6.02 temperature, equatorial belt with an exact FITS WCS offset."""
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .range_data import RECORDS,local
from .velocity_aperture import PIVOT,RADII,NG,FOLDER,OUT,atomic,sample,integrate
from .geometry import car_xy
from .fetch import raw


def belt():
    h=RECORDS['bb_header']
    s=RECORDS['bb_equator']
    same=all(h[k]==s[k] for k in ['url','total','etag'])
    w=fits.Header.fromstring(local('bb_header').read_bytes())
    if (not same or h['start']!=0 or 'END'!=local('bb_header').read_text()[
            80*len(w):80*len(w)+3] or w['BUNIT']!='uK' or w['BITPIX']!= -32
            or w['NAXIS']!=2 or w.get('BSCALE',1.)!=1. or w.get('BZERO',0.)!=0.):
        raise ValueError('Unexpected FITS metadata')
    ref=fits.getheader(raw('tsznull'))
    for key in ['CRVAL1','CRVAL2','CRPIX1','CRPIX2','CTYPE1','CTYPE2','CDELT1','CDELT2',
                'NAXIS1','NAXIS2','BUNIT','BITPIX']:
        assert w[key]==ref[key]
    size=w['NAXIS1']*4
    assert h['total']==h['bytes']+w['NAXIS2']*size
    first,a=divmod(s['start']-h['bytes'],size)
    length,b=divmod(s['bytes'],size)
    if (a or b or first<0 or first+length>w['NAXIS2'] or
            local('bb_equator').stat().st_size!=s['bytes']):
        raise ValueError('Range is not an exact CAR belt')
    w['CRPIX2']-=first
    w['NAXIS2']=length
    im=np.memmap(local('bb_equator'),dtype='>f4',mode='r',shape=(length,w['NAXIS1']))
    return w,im


def path(tag):
    return FOLDER/f'blackbody_{tag}.npz'


def read(tag,d):
    with np.load(path(tag)) as f:
        np.testing.assert_equal(f['ids'],d.id)
        np.testing.assert_equal(f['radii'],RADII)
        return f['data']


def measure(tag,h,im):
    start=monotonic()
    d=sample(tag)
    order=np.argsort(d.dec.values,kind='stable')
    ret=np.empty((len(d),len(RADII)))
    _,y=car_xy(h,d.ra.values,d.dec.values)
    margin=min(y.min(),h['NAXIS2']-1.-y.max())*h['CDELT2']*60.
    assert margin>9.5
    errors=[]
    def batch(k,ng):
        v,e=integrate(h,[im],d.ra.values[k],d.dec.values[k],ng=ng)
        return v[:,:,0],e
    for j in range(0,len(d),30000):
        k=order[j:j+30000]
        ret[k],error=batch(k,NG)
        errors.append(error)
        if j%300000==0:
            print(tag,j+len(k),round(monotonic()-start,1),flush=True)
    check=order[np.linspace(0,len(d)-1,5000).astype(int)]
    high,err=batch(check,4*NG)
    delta=ret[check]-high
    atomic(path(tag),ids=d.id.values,data=ret,radii=RADII,check=check,delta=delta)
    for i,r in enumerate(RADII):
        yield dict(survey=tag,radius=r,n=len(ret),margin=margin,mean=ret[:,i].mean(),sd=ret[:,i].std(),
                   area=max(np.max(errors,axis=0)[[i,i+len(RADII)]]),
                   high_area=err[[i,i+len(RADII)]].max(),rms_change=np.sqrt((delta[:,i]**2).mean()),
                   mean_change=delta[:,i].mean(),max_change=abs(delta[:,i]).max())


if __name__=='__main__':
    h,im=belt()
    v=pd.DataFrame([r for tag in PIVOT for r in measure(tag,h,im)])
    v.to_csv(OUT/'blackbody_pixels.csv',index=False,float_format='%.12g')
    print(v[v.radius==2.1].round(6).to_string(index=False))

