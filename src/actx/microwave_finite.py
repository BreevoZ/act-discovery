"""Z53b. Verify center slopes on original WCS by displacing whole normalized means."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import angular_separation
from . import microwave_shift as a
from .compact import signature

m=a.m
rs=a.s.rs
BASE=m.BASE/'finite'
ARCMIN=np.pi/10800.
R=2.
TRIALS=np.array([0.,7.5])
EPS=.20/60.


def projected(u,v,w,ref):
    ra,dec=ref.pixel_to_world_values(u+.5,v+.5)
    x,y=w.world_to_pixel_values(ra,dec)
    np.testing.assert_allclose((x-u-.5+21600.)%43200.-21600.,0.,atol=2.e-9)
    np.testing.assert_allclose(y,v,atol=2.e-9,rtol=0.)
    return np.deg2rad(ra),np.deg2rad(dec)


def fields(u,v,w,ref):
    ra,dec=projected(u,v,w,ref)
    dy,dx=np.mgrid[-8:9,-17:19]
    col=(u[:,None]+dx.ravel())%43200
    row=v[:,None]+dy.ravel()
    lon,lat=np.deg2rad(w.pixel_to_world_values(col,row))
    keep=angular_separation(ra[:,None],dec[:,None],lon,lat)<2.4*ARCMIN
    bound=((abs(dx-.5)>16.)|(abs(dy)>7)).ravel()
    if np.any(keep[:,bound]) or np.any((row[keep]<0)|(row[keep]>=10320)):
        raise ArithmeticError('FITS support')
    i,j=np.nonzero(keep)
    return ra,dec,(row[i,j],col[i,j]),(i,lon[i,j],lat[i,j])


def evaluate(ra,dec,points,data,eps=EPS):
    """Four-point central derivative of weighted mean via great-circle distances."""
    i,x,y=points
    area=np.cos(y)
    h=np.sin(.5*R*ARCMIN)
    def F(dw,dn):
        lon=ra-dw*ARCMIN/np.cos(dec)
        lat=dec+dn*ARCMIN
        theta=angular_separation(lon[i],lat[i],x,y)
        d=np.clip(1.-(np.sin(.5*theta)/h)**2,0.,1.)
        w=area*d**4
        norm=np.bincount(i,w,minlength=len(ra))
        if np.min(norm)<=0.:
            raise ArithmeticError('empty aperture')
        return np.stack([np.bincount(i,w*z)/norm for z in data],axis=1)
    def finite(x,y):
        small=F(x,y)-F(-x,-y)
        large=F(2*x,2*y)-F(-2*x,-2*y)
        return (8.*small-large)/(12.*eps)
    return np.stack([finite(eps,0.),finite(0.,eps)],axis=-1)


def calculate(t,ref,w,img):
    u=t.x.values.astype(int)
    v=t.y.values.astype(int)
    sign=np.array([1,0,-1],int)
    out=np.empty((len(t),len(TRIALS),len(img),2))
    order=np.argsort(v,kind='stable')
    sky=np.empty((len(t),2))
    for i in range(0,len(t),256):
        k=order[i:i+256]
        x,y,idx,p=fields(u[k],v[k],w,ref)
        sky[k]=np.rad2deg(np.column_stack([x,y]))
        z=[scale*im[idx].astype(float) for im,scale in zip(img,m.SCALES,strict=True)]
        for j,d in enumerate(TRIALS):
            ra=x-(d/60.)*ARCMIN*sign[u[k]%3]
            dec=y+(d/60.)*ARCMIN*sign[v[k]%3]
            out[k,j]=evaluate(ra,dec,p,z)
    return dict(gradient=out,position=sky)


def compare(tag,t,flag,out):
    group,j,n=a.records(t,flag)
    old=a.collect(tag)
    np.testing.assert_equal(group,old['group'])
    np.testing.assert_equal(n,old['n'])
    raw=out['gradient']
    assert raw.shape==(len(t),2,4,2) and np.isfinite(raw).all()
    sums=np.zeros((len(group),2,4,2))
    np.add.at(sums,j,raw)
    diff=(sums-old['total'][:,1][:,[10,15],:,1:])/n[:,None,None,None]
    rows=[]
    for j,trial in enumerate(TRIALS):
        for k,name in enumerate(m.MAPS):
            x=diff[:,j,k]
            rows.append(dict(tag=tag,map=name,trial=trial,fields=len(t),groups=len(n),
                     maximum=abs(x).max(),rms=np.sqrt(np.mean(x**2))))
    if np.max(np.abs(diff))>1.e-5:
        raise ArithmeticError(('finite-difference mismatch',rows))
    return rows


def read(tag,read_only=True):
    t,flag=a.sample(tag)
    file=BASE/(tag+'.npz')
    key=signature(Path(__file__),Path(a.__file__),m.pr.DATA/'checksums.json',
                  m.pr.DATA/'sources.json',m.MAPS,m.SCALES,tag,t[['component','x','y']].values,flag)
    if read_only and not file.exists():
        raise ValueError('run microwave_finite first')
    def make():
        m.pr.check_inputs(['sources4']+m.MAPS)
        with ExitStack() as stack:
            opened=[stack.enter_context(fits.open(m.x.raw(name),memmap=True,
                     do_not_scale_image_data=True))[0] for name in ['sources4']+m.MAPS]
            m.x.grid(opened[0].header)
            for item,k in zip(opened[1:],m.MAPS,strict=True):
                m.grid(item.header,k)
            ref,w=WCS(opened[0].header),WCS(opened[1].header)
            d=calculate(t,ref,w,[f.data for f in opened[1:]])
            compare(tag,t,flag,d)
            return d
    d=m.pr.cached(file,key,make)
    if not read_only:
        print(tag,len(t),file.stat().st_size,flush=True)
    return t,flag,d


if __name__=='__main__':
    audit=[]
    for tag in a.q.r.rp.TAGS:
        audit.extend(compare(tag,*read(tag,False)))
    a.h.write('finite_audit',audit)
    print('largest per-group discrepancy',max(k['maximum'] for k in audit),flush=True)
