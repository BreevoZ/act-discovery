"""Z3b. Large-scale and deflection-weighted small-scale gradients at galaxy and control points."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from scipy import fft
from scipy.signal.windows import tukey
from .geometry import car_xy,ARCMIN
from .sky_basis import F64,compile_local
from .sky_shifts import load,RA,NEAR,PIVOT,sample,FOLDER,OUT,atomic
from .ilc_cov import strips,DELTA
from .ilc_stack import calibration,center,GRID

OFFSET=RA[:NEAR]
LOW=['T','B','cool']
MAIN=['B','Y','T','C','qT','qB','qCT','closure']
SUB=['B','Y','T','qT']
LABELS=['g'+k for k in LOW]+MAIN+['lo_'+k for k in SUB]+['hi_'+k for k in SUB]
LAYOUT={'main':(960,2),'fine':(864,3)}
FOLD=FOLDER/'gradients'


@lru_cache(maxsize=1)
def native():
    f=compile_local('gradients').gather
    f.argtypes=[ct.c_int,ct.c_int]+[F64]*4
    f.restype=ct.c_int
    return f


def gather(im,x,y):
    if im.shape!=(len(im),len(im)) or x.shape!=y.shape or x.ndim!=1:
        raise ValueError('Invalid chart')
    out=np.empty(len(x))
    rc=native()(len(x),len(im),np.ascontiguousarray(im,float),x,y,out)
    if rc:
        raise ValueError('Chart sampling error '+str(rc))
    return out


def rise(x,a,b):
    w=np.clip((x-a)/(b-a),0.,1.)
    return .5-.5*np.cos(np.pi*w)


def band(l,a,b,c,d):
    return rise(l,a,b)*(1.-rise(l,c,d))



def wave(n,dec):
    factor=DELTA/(2.*np.pi)
    ky=fft.fftfreq(n,factor)[:,None]
    kx=fft.rfftfreq(n,factor*np.cos(np.deg2rad(dec)))[None,:]
    return kx,ky,np.hypot(kx,ky)


def samples(v,x,y,dec,coef):
    """Native spectra before differentiation, outputs complex west + i north."""
    n=v.shape[1]
    kx,ky,l=wave(n,dec)
    B,Y,T,C=fft.rfft2(v,workers=1)
    a=band(l,200.,500.,1200.,1800.)
    b=band(l,200.,400.,850.,1300.)
    def interp(name):
        return np.interp(l,GRID,coef[name])
    q=interp('q')
    scale=(3500./np.maximum(l,1.))**2
    hi=scale*band(l,2200.,2900.,4500.,5500.)
    lo=hi*(1.-rise(l,3200.,3800.))
    high=scale*band(l,4500.,5500.,8000.,10000.)
    dx,dy=(1j*ARCMIN*k for k in (kx,ky))
    def gradient(z):
        def comp(k):
            return gather(fft.irfft2(z*k,s=(n,n),workers=1,overwrite_x=True),x,y)
        return comp(dx)+1j*comp(dy)
    out=np.empty((len(x),len(LABELS)),np.complex64)
    def save(i,z):
        out[:,i]=gradient(z)
    for i,z in enumerate([a*T,a*B,b*T]):
        save(i,z)
    def high_fields():
        yield B
        yield Y
        yield T
        yield C
        yield T*q
        yield B*q
        yield T*interp('q_C')
        yield B-interp('p')*Y-interp('gamma')*T
    for j,z in enumerate(high_fields(),len(LOW)):
        save(j,z*hi)
    i=len(LOW)+len(MAIN)
    for window in [lo,high]:
        for z in [B,Y,T,T*q]:
            save(i,z*window)
            i+=1
    assert i==len(LABELS) and np.isfinite(out).all()
    return out


def select():
    rows=[]
    for t,tag in enumerate(PIVOT):
        d=sample(tag)
        f,s=load(tag,d)
        # Include a secondary sample passing the footprint but having source clearance of 3.7'.
        good=(f[:,:NEAR]==2)&(s[:,:NEAR]>0)&(np.abs(d.dec.values[:,None])<18.5)
        keep=good[:,0]&(good[:,1:].sum(axis=1)>=4)
        code=np.where(good,s[:,:NEAR],0)
        a=d.loc[keep,['id','block','ra','dec','z','north']].copy()
        a['tracer']=t
        for i in range(NEAR):
            a['mask'+str(i)]=code[keep,i]
        rows.append(a)
    return pd.concat(rows,ignore_index=True)


def path(block,layout='main'):
    return FOLD/f'{layout}_{block}.npz'


def check(p,block,d,layout):
    np.testing.assert_equal(p['block'],block)
    np.testing.assert_equal(p['labels'],LABELS)
    np.testing.assert_equal(p['offset'],OFFSET)
    np.testing.assert_equal(p['layout'],layout)
    for k in ('id','tracer'):
        np.testing.assert_equal(p[k],d[k].values)


def pieces(d,b,h,sky,u,n,parts):
    """Subdivide the original cell. Every control uses the same chart as its central galaxy."""
    lon,lat,width=center(b)
    midx,midy=car_xy(h,lon,lat)
    nx,ny=h['NAXIS1'],h['NAXIS2']
    x,y=car_xy(h,d.ra.values,d.dec.values)
    dx=(x-midx+nx*.5)%nx-nx*.5
    dy=y-midy
    c=width*120./parts
    r=720./parts
    ix=np.floor(dx/c+.5*parts).astype(int)
    iy=np.floor(dy/r+.5*parts).astype(int)
    if min(ix.min(),iy.min())<0 or max(ix.max(),iy.max())>=parts:
        raise ValueError('Block assignment failure')
    w=tukey(n,2.*72/(n-1))
    valid=d[['mask'+str(i) for i in range(NEAR)]].values>0
    for k in np.unique(ix+parts*iy):
        by,bx=divmod(k,parts)
        row,col=np.nonzero((ix+parts*iy==k)[:,None]&valid)
        x0=int(np.rint(midx+(bx+.5-.5*parts)*c-.5*(n-1)))
        y0=int(np.rint(midy+(by+.5-.5*parts)*r-.5*(n-1)))
        j=y0+np.arange(n)
        i=(x0+np.arange(n))%nx
        apod=rise(np.minimum(j,ny-1-j),0.,72.)
        weights=np.outer(w*apod,w)
        gx=np.ascontiguousarray(midx+dx[row]-x0-OFFSET[col]*2.)
        gy=np.ascontiguousarray(y[row]-y0)
        margin=min(gx.min(),gy.min(),n-1-gx.max(),n-1-gy.max())*.5
        if margin<74. or min(y[row].min(),ny-1-y[row].max())<170.:
            raise ValueError('Insufficient window for local gradients')
        ids=np.ix_(np.clip(j,0,ny-1),i)
        v=np.empty((4,n,n))
        for l in range(4):
            v[l]=np.asarray(sky[l][ids],float)*u[l]*weights
        angle=(y0+.5*(n-1)+1.-h['CRPIX2'])*h['CDELT2']
        yield row,col,v,gx,gy,angle,margin


def collect(layout='main',workers=5,resume=False):
    start=monotonic()
    d=select()
    FOLD.mkdir(exist_ok=True)
    groups=d.groupby('block').indices
    block=np.array(sorted(groups))
    coef,_=calibration(block)
    n,parts=LAYOUT[layout]
    native()
    with strips() as (h,sky,u,_):
        def one(j):
            b=block[j]
            df=d.iloc[groups[b]]
            c={k:v[j] for k,v in coef.items()}
            filename=path(b,layout)
            if resume and filename.is_file():
                with np.load(filename) as p:
                    check(p,b,df,layout)
                    return dict(layout=layout,block=b,n=len(df),evaluated=int(p['count']),margin=float(p['margin']))
            z=np.zeros((len(df),NEAR,len(LABELS)),np.complex64)
            margin=1.e6
            count=0
            for row,col,v,x,y,ang,m in pieces(df,b,h,sky,u,n,parts):
                z[row,col]=samples(v,x,y,ang,c)
                margin=min(margin,m)
                count+=len(row)
            flags=df[['mask'+str(i) for i in range(NEAR)]].values.copy()
            assert count==(flags>0).sum()
            atomic(filename,id=df.id.values,tracer=df.tracer.values,block=b,layout=layout,count=count,
                   offset=OFFSET,labels=LABELS,z=z,margin=margin,flags=flags,north=df.north.values,redshift=df.z.values)
            return dict(layout=layout,block=b,n=len(df),evaluated=count,margin=margin)
        rows=[]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for j,row in enumerate(pool.map(one,range(len(block)))):
                if j%10==0:
                    print(layout,j,len(block),round(monotonic()-start,1),flush=True)
                rows.append(row)
    v=pd.DataFrame(rows)
    print(v.sum(numeric_only=True),v.margin.min(),round(monotonic()-start,1))
    v.to_csv(OUT/f'gradients_{layout}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--layout',choices=list(LAYOUT),default='main')
    cli.add_argument('--resume',action='store_true')
    cli.add_argument('--workers',type=int,choices=range(1,9),default=5)
    collect(**vars(cli.parse_args()))

