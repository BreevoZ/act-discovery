"""P3. Masked native CAR scalar moments and angular bands shared by y and kappa."""
import argparse
from contextlib import ExitStack
from time import monotonic
import json
import numpy as np
from astropy.io import fits
import ducc0
from .fetch import DATA,DERIVED,raw
from .lensing import BANDS,VARIANTS,WORKERS,read_alm,taper,synth,loc,path
from .mark_window import modes
from .sky_basis import BEAM
from .geometry import ARCMIN
from .bridge_measure import atomic
from .member_maps import inputs

PRESSURE=['cib4','y4','cib','cib2','tsznull','triple']
MAXIMUM=max(c[-1] for c in BANDS.values())
FOLDER=DERIVED/'angular'


def geom(h):
    assert (h['CTYPE1'],h['CTYPE2'])==('RA---CAR','DEC--CAR') and h['CRVAL2']==0.
    nx,ny=h['NAXIS1'],h['NAXIS2']
    dx,dy=h['CDELT1'],h['CDELT2']
    assert np.isclose(-dx*nx,360.) and dy>0.
    # We reverse both axes into buffers, yielding increasing longitude and colatitude.
    phi=np.deg2rad((h['CRVAL1']+(nx-h['CRPIX1'])*dx)%360.)
    dec=np.deg2rad((np.arange(ny,0,-1)-h['CRPIX2'])*dy)
    assert (abs(dec)<=np.pi/2).all()
    area=2*np.pi/nx*2*np.sin(.5*np.deg2rad(dy))*np.cos(dec)
    return dict(theta=np.pi/2-dec,nphi=np.full(ny,nx,dtype=np.uintp),
                phi0=np.full(ny,phi),ringstart=np.arange(ny,dtype=np.uintp)*nx,ringfactor=area)


def car_alm(h,im,mask,mh,maximum,unit=1.,batch=48):
    """Scalar quadrature with the mask evaluated at science pixels, removing a weighted constant."""
    geometry=geom(h)
    ny,nx=im.shape
    assert all(h[k]==mh[k] for k in ['NAXIS1','NAXIS2','CDELT1','CDELT2','CRPIX1','CRVAL1','CRVAL2'])
    assert (ny,nx)==(h['NAXIS2'],h['NAXIS1'])==mask.shape
    shift=mh['CRPIX2']-h['CRPIX2']
    assert shift in [0.,.5]
    area=geometry['ringfactor'][::-1]
    def ap(i,j):
        m=mask[i:j].astype(float)
        if shift:
            m*=.5
            m[:min(j,ny-1)-i]+=.5*mask[i+1:min(j+1,ny)]
            if j==ny:
                m[-1]=0.
        return m
    num=den=0.
    for i in range(0,ny,batch):
        j=min(i+batch,ny)
        w=ap(i,j)*area[i:j,None]
        num+=np.sum(im[i:j]*w)
        den+=np.sum(w)
    if not np.isfinite(num) or not den>0.:
        raise ValueError('Bad masked monopole')
    mu=num/den
    buf=np.empty((ny,nx),dtype=np.float64)
    for i in range(0,ny,batch):
        j=min(i+batch,ny)
        v=(im[i:j].astype(float)-mu)*unit
        v*=ap(i,j)
        buf[ny-j:ny-i]=v[::-1,::-1]
    b=ducc0.sht.adjoint_synthesis(map=buf.reshape(1,-1),lmax=maximum,spin=0,
                                  nthreads=WORKERS,**geometry)[0]
    if not np.isfinite(b).all() or abs(b[0])>1.e-10*max(1.,abs(b).max()):
        raise ValueError(f'Bad transform monopole {b[0]}')
    return b,mu*unit,den


def masked(key):
    mask='mask4' if key not in ['cib','cib2','y'] else 'mask'
    unit=1. if key=='tsznull' else 1.e6
    with ExitStack() as stack:
        data=stack.enter_context(fits.open(raw(key),memmap=True))[0]
        m=stack.enter_context(fits.open(raw(mask),memmap=True))[0]
        return car_alm(data.header,data.data,m.data,m.header,MAXIMUM,unit)


def coefficients(name,cap,resume=False):
    if name not in PRESSURE:
        support=np.loadtxt(path(name,'filter'))[:cap+1]
        np.testing.assert_array_equal(support[:,0],np.arange(cap+1))
        if not (support[min(t[0] for t in BANDS.values())+1:cap,1]==1.).all():
            raise ValueError('Test band outside released filter')
        ell,b=read_alm(name,cap)
        b*=np.exp(-.5*ell*(ell+1)*(BEAM*ARCMIN)**2)
        return ell,b
    assert cap==MAXIMUM
    hashes=json.loads((DATA/'checksums.json').read_text())
    mask='mask' if name in ('cib','cib2') else 'mask4'
    meta=hashes[name]['sha256']+hashes[mask]['sha256']
    file=FOLDER/f'alm_{name}.npz'
    if resume and file.exists():
        with np.load(file) as z:
            if z['meta']!=meta or z['maximum']!=MAXIMUM:
                raise ValueError('Stale angular coefficients')
            b=z['alm']
    else:
        b,mean,area=masked(name)
        atomic(file,alm=b,maximum=MAXIMUM,mean=mean,area=area,meta=meta)
        print(name,'masked mean',mean,'steradians',area,flush=True)
    ell,_=modes(MAXIMUM)
    return ell,b


def apply(ell,b,band,where):
    f=taper(band)
    valid=ell<len(f)
    # Truncating in m-major order also packs the lower band into m-major order.
    return synth(b[valid]*f[ell[valid]],where,len(f)-1)


def run(keys,resume):
    start=monotonic()
    a,_,_=inputs()
    where=loc(a.ra.values,a.dec.values)
    FOLDER.mkdir(parents=True,exist_ok=True)
    for key in keys:
        ell,b=coefficients(key,MAXIMUM,resume)
        print(key,'coefficients',round(monotonic()-start,1),flush=True)
        data={band:apply(ell,b,band,where) for band in BANDS}
        assert all(np.isfinite(v).all() for v in data.values())
        atomic(FOLDER/(key+'.npz'),ids=a.id.values,**data)
        print(key,'complete',round(monotonic()-start,1),flush=True)


def read(a,names=None):
    result={}
    for k in PRESSURE+VARIANTS if names is None else names:
        with np.load(FOLDER/(k+'.npz')) as z:
            np.testing.assert_equal(a.id.values,z['ids'])
            for b in BANDS:
                result[k+'_'+b]=z[b]
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('keys',nargs='*')
    args=ap.parse_args()
    keys=args.keys or PRESSURE+VARIANTS
    assert set(keys)<=set(PRESSURE+VARIANTS)
    run(keys,args.resume)
