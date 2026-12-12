"""Z2c. Exact aperture transpose and reusable galaxy × microwave cross moments in CAR charts."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from scipy import fft
from scipy.signal.windows import tukey
from .sky_basis import F64,compile_local
from .geometry import car_xy
from .velocity_aperture import sample,OUT,FOLDER,atomic,read,NG,RADII,radii_in_radians,nodes
from .velocity_proxy import load,PIVOT
from .blackbody import read as read_b
from .ilc_cov import strips,band_grid,NAMES,DELTA

STEP=50
GRID=np.arange(0.,33001.,STEP)
CHARTS={'main':(640,2),'fine':(480,3)}
MODES=['signed','mean']


@lru_cache(maxsize=1)
def native():
    lib=compile_local('ilc_adjoint')
    lib.scatter.argtypes=[ct.c_int]*5+[F64]*5+[ct.c_double,F64]
    lib.scatter.restype=ct.c_int
    lib.products.argtypes=[ct.c_int]*4+[F64]*5
    lib.products.restype=ct.c_int
    return lib


def scatter(positions,score,n,radii=RADII,ng=NG):
    g=np.ascontiguousarray(positions,float)
    z=np.ascontiguousarray(score,float)
    h=len(radii)
    if (z.ndim!=2 or g.shape!=(len(z),3) or not (0<len(z) and 1<=z.shape[1]<=12) or
            not (1<=h<=8 and .5<=np.min(radii)<=np.max(radii)<=10.) or
            not (1<=ng<=128 and 64<=n<=2048) or np.abs(g[:,2]).max()>.6 or
            g[:,:2].min()<=0. or g[:,:2].max()>=n or not np.isfinite(g).all() or
            not np.isfinite(z).all()):
        raise ValueError('Invalid chart input')
    a=np.zeros((z.shape[1],h,n,n))
    status=native().scatter(len(z),h,len(a),ng,n,g,radii_in_radians(radii),*nodes(ng),z,DELTA,a)
    if status:
        raise ValueError('Chart identity or bounds failure '+str(status))
    return a


def products(a,b,dec):
    """Each array ends in two real space axes. Returned sum over ell equals matrix product."""
    n=a.shape[-1]
    if a.shape[-2:]!=(n,n) or b.shape[-2:]!=(n,n) or n>2048 or abs(dec)>25.:
        raise ValueError('Invalid chart')
    ell,_=band_grid(n,dec)
    bin_index=np.ascontiguousarray(ell/STEP)
    norm=np.full(ell.shape,2./(n*n))
    norm[:,0]*=.5
    if n%2==0:
        norm[:,-1]*=.5
    def dft(t):
        v=fft.rfft2(np.asarray(t,float).reshape(-1,n,n),workers=1)
        return np.ascontiguousarray(v).view(float)
    x,y=dft(a),dft(b)
    z=np.zeros((len(x),len(y),len(GRID)))
    status=native().products(ell.size,len(x),len(y),len(GRID),bin_index,norm,x,y,z)
    if status:
        raise ValueError('Bad harmonic grid '+str(status))
    return z.reshape(*a.shape[:-2],*b.shape[:-2],len(GRID))


def center(block):
    """Longitude and latitude of the 6-degree geographic cell midpoint."""
    j,i=divmod(block,1000)
    dec=6*j-87.
    m=max(1,int(np.rint(np.cos(np.deg2rad(dec))*60.)))
    return 360.*(i+.5)/m,dec,360./m


def patches(h,sky,u,block,n,pieces,ra,dec):
    """Choose chart center at geographic subcell center and pad, including periodic RA."""
    lon,lat,width=center(block)
    midx,midy=car_xy(h,lon,lat)
    nx,ny=h['NAXIS1'],h['NAXIS2']
    x,y=car_xy(h,ra,dec)
    dx=(x-midx+nx/2)%nx-nx/2
    dy=y-midy
    c=width*120./pieces
    d=720./pieces
    ix=np.floor(dx/c+.5*pieces).astype(int)
    iy=np.floor(dy/d+.5*pieces).astype(int)
    if min(ix.min(),iy.min())<0 or max(ix.max(),iy.max())>=pieces:
        raise ValueError('Positions outside their declared block')
    edge=64
    taper=tukey(n,2.*edge/(n-1))
    for k in np.unique(ix+pieces*iy):
        by,bx=divmod(k,pieces)
        mask=ix+pieces*iy==k
        x0=int(np.rint(midx+(bx+.5-.5*pieces)*c-.5*(n-1)))
        y0=int(np.rint(midy+(by+.5-.5*pieces)*d-.5*(n-1)))
        j=y0+np.arange(n)
        i=(x0+np.arange(n))%nx
        # Where the downloaded strip ends put a half-cosine taper inside its edge.
        apod=.5-.5*np.cos(np.pi*np.clip(np.minimum(j,ny-1-j)/36.,0.,1.))
        weights=np.outer(taper*apod,taper)
        g=np.c_[midx+dx[mask]-x0,y[mask]-y0,np.deg2rad(dec[mask])]
        if (g[:,:2].min()<edge+20 or g[:,:2].max()>n-1-edge-20 or
                min(y[mask].min(),ny-1-y[mask].max())<55):
            raise ValueError('Insufficient margin')
        a=np.empty((len(sky),n,n))
        ids=np.ix_(np.clip(j,0,ny-1),i)
        for l,v in enumerate(sky):
            a[l]=np.asarray(v[ids],float)*u[l]*weights
        angle=(y0+.5*(n-1)+1.-h['CRPIX2'])*h['CDELT2']
        yield mask,g,a,angle


def filename(tag,layout='main'):
    return FOLDER/f'cross_{tag}_{layout}.npz'


def measure(tag,maps,layout='main',workers=5,radii=RADII):
    start=monotonic()
    h,sky,u,_=maps
    n,pieces=CHARTS[layout]
    d=sample(tag)
    p=load(tag,d)
    z=np.column_stack([p['score'][:,0],np.ones(len(d))])
    blocks=p['block']
    count=p['n']
    groups=d.groupby('block').indices
    ra,dec=d.ra.values,d.dec.values
    spec=np.zeros((len(blocks),len(MODES),len(radii),len(sky),len(GRID)))
    native()
    def work(j):
        group=blocks[j]
        ids=groups[group]
        for m,g,a,angle in patches(h,sky,u,group,n,pieces,ra[ids],dec[ids]):
            s=scatter(g,z[ids[m]],n,radii=radii)
            spec[j]+=products(s,a,angle)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for j,_ in enumerate(pool.map(work,range(len(blocks)))):
            if not j%30:
                print(tag,layout,j,len(blocks),round(monotonic()-start,1),flush=True)
    # Exact transpose check against independently computed, all-multipole apertures.
    ind=[RADII.tolist().index(x) for x in radii]
    b=read_b(tag,d)[:,ind]
    v=read(tag,d)[:,ind]
    direct=np.zeros(spec.shape[:-1])
    for j,r in enumerate(blocks):
        k=groups[r]
        sky0=np.stack([b[k],v[k,:,2],v[k,:,0],v[k,:,1],v[k,:,3]],axis=-1)
        direct[j]=np.einsum('ij,ikl->jkl',z[k],sky0)
    diff=(spec.sum(axis=-1)-direct)/count[:,None,None,None]
    np.testing.assert_allclose(diff,0.,atol=3.e-10)
    if not np.isfinite(spec).all():
        raise ValueError('Bad Fourier results')
    atomic(filename(tag,layout),block=blocks,n=count,radii=radii,grid=GRID,names=NAMES,
           modes=MODES,cross=spec)
    for j,name in enumerate(NAMES):
        yield dict(survey=tag,chart=layout,field=name,regions=len(blocks),n=len(d),
               elements=diff[...,j].size,max_error=abs(diff[...,j]).max(),
               rms_error=np.sqrt(np.mean(diff[...,j]**2)))


def cross(tag,layout='main'):
    with np.load(filename(tag,layout)) as f:
        np.testing.assert_equal(f['names'],NAMES)
        np.testing.assert_equal(f['modes'],MODES)
        np.testing.assert_equal(f['grid'],GRID)
        return {k:f[k] for k in f.files}


def main():
    with strips() as maps:
        rows=[r for tag in PIVOT for r in measure(tag,maps)]
        rows.extend(measure('lrg',maps,'fine',radii=[2.1]))
    df=pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv(OUT/'ilc_adjoint.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

