"""Z2b. Small flat-sky band covariance matrices on the released DR6.02 maps."""
from contextlib import ExitStack,contextmanager
from functools import lru_cache
from time import monotonic
import numpy as np
from scipy import fft,ndimage
from scipy.signal.windows import tukey
from astropy.io import fits
from .blackbody import belt,FOLDER,atomic
from .velocity_aperture import raw,maps
from .geometry import ARCMIN

NAMES=['B','Y','T','C','S']
DELTA=.5*ARCMIN
BASE=480
WIDTH=500
NB=34
BANDS=(np.arange(NB)+.5)*WIDTH
SETUPS=[('primary',BASE,False),('mask',BASE,True),('small',BASE//2,False)]
# Direction sectors split about 45 degrees from the two CAR axes.


@contextmanager
def strips():
    """Both rows bracketing a science center must be usable. Mask convention verified in Z1."""
    h,B=belt()
    with ExitStack() as context:
        g,a,u=maps(context,['y4','tsznull','cib4','triple'])
        j=g['CRPIX2']-h['CRPIX2']
        assert j==int(j) and h['CRPIX1']==g['CRPIX1'] and h['CRVAL1']==0.
        j=int(j)
        t=slice(j,j+len(B))
        sky=[B]+[im[t] for im in a]
        masks=[]
        for key in ['mask4','sources4','inpaint4']:
            f=context.enter_context(fits.open(raw(key),memmap=True,do_not_scale_image_data=True))[0]
            for k in ['CRPIX1','CTYPE1','CTYPE2','CDELT1','CDELT2','CRVAL1','CRVAL2','NAXIS1']:
                assert f.header[k]==h[k]
            assert f.header['CRPIX2']==g['CRPIX2']+.5
            assert key=='mask4' or (f.header['BZERO']==-128 and f.header['BSCALE']==1)
            masks.append(f.data[j:t.stop+1])
        assert all(im.shape==B.shape for im in sky)
        assert all(im.shape==(len(B)+1,B.shape[1]) for im in masks)
        yield h,sky,np.r_[1.,u],masks


def validity(masks,y,x,holes):
    ys=slice(y.start,y.stop+1)
    a=masks[0][ys,x]>.99
    if holes:
        for m in masks[1:]:
            a&=m[ys,x]==128
    return a[:-1]&a[1:]


@lru_cache(maxsize=6)
def coords(n):
    k=np.linspace(-1.,1.,n)
    Z=np.stack([np.ones((n,n)),np.broadcast_to(k,(n,n)),np.broadcast_to(k[:,None],(n,n))])
    b=tukey(n,.3)
    return Z.reshape(3,-1),np.outer(b,b)


def taper(good,edge=20.):
    """Apodize valid areas on the inside. Twenty pixels = ten arcmin along Dec."""
    w=coords(len(good))[1]
    if good.all():
        return w
    r=np.minimum(ndimage.distance_transform_edt(good)/edge,1.)
    return (.5-.5*np.cos(np.pi*r))*w


def band_grid(n,dec):
    ky=fft.fftfreq(n,DELTA/(2.*np.pi))[:,None]
    kx=fft.rfftfreq(n,DELTA*np.cos(np.deg2rad(dec))/(2.*np.pi))[None,:]
    return np.hypot(ky,kx),abs(ky)>kx


@lru_cache(maxsize=48)
def operators(n,dec):
    ell,vertical=band_grid(n,dec)
    index=np.minimum(NB,(ell/WIDTH).astype(int)).ravel()+vertical.ravel()*(NB+1)
    weight=np.full(ell.shape,2.)
    weight[:,0]=1.
    if n%2==0:
        weight[:,-1]=1.
    # /N^2 for Parseval. The second normalization comes from the window.
    return index,(weight/(n*n)).ravel()


def transform(v,w):
    """Remove weighted planar modes, apodize and return normed real-map DFT."""
    d,n,_=v.shape
    z,_=coords(n)
    r=v.reshape(d,-1)
    a=w.ravel()
    zw=z*a
    trend=np.linalg.solve(zw@z.T,zw@r.T).T
    win=a/np.linalg.norm(a)
    t=((r-trend@z)*win).reshape(d,n,n)
    return fft.rfft2(t,workers=1).reshape(d,-1)


def spectra(v,w,dec):
    u=transform(v,w)
    index,weight=operators(len(w),dec)
    c=np.empty((2,NB,len(u),len(u)))
    for i,t in enumerate(u):
        for j in range(i+1):
            dot=(t.real*u[j].real+t.imag*u[j].imag)*weight
            sums=np.bincount(index,weights=dot,minlength=2*(NB+1)).reshape(2,-1)
            c[:,:,i,j]=c[:,:,j,i]=sums[:,:NB]
    if not np.isfinite(c).all():
        raise ValueError('Non-finite spectra')
    return c


def split(y,x):
    """Four disjoint folds. Each contiguous group spans two by two 4-degree tiles."""
    return 2*((y//(2*BASE))%2)+((x//(2*BASE))%2)


def filename(name):
    return FOLDER/f'ilc_cov_{name}.npz'


def read(name='primary'):
    with np.load(filename(name)) as f:
        np.testing.assert_equal(f['maps'],NAMES)
        np.testing.assert_equal(f['bands'],BANDS)
        return {k:f[k] for k in f.files}


def run(tag,n,holes):
    start=monotonic()
    with strips() as (h,sky,u,masks):
        ny,nx=sky[0].shape
        assert not (ny%n or nx%n)
        rows=[]
        for j in range(0,ny,n):
            y=slice(j,j+n)
            dec=(j+.5*n-ny*.5)/120.
            for i in range(0,nx,n):
                x=slice(i,i+n)
                good=validity(masks,y,x,holes)
                if good.mean()<.80:
                    continue
                w=taper(good)
                if (w*w).mean()<.24:
                    continue
                v=np.stack([np.asarray(m[y,x],float)*r for m,r in zip(sky,u)])
                c=spectra(v,w,dec)
                rows.append(dict(y=j,x=i,dec=dec,fold=split(j,i),weight=(w*w).sum(),
                                 clean=good.mean(),power=c))
            if not j%BASE:
                print(tag,j,len(rows),round(monotonic()-start,1),flush=True)
    atomic(filename(tag),maps=NAMES,bands=BANDS,n=n,
           **{k:np.array([r[k] for r in rows]) for k in rows[0]})


if __name__=='__main__':
    for config in SETUPS:
        run(*config)

