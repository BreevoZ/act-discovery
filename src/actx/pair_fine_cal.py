"""Z32b. Windowed ACT covariance in 8-degree charts with multiple mask treatments."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
from scipy import fft
from . import pair_fine as f
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

a=f.a
cov=f.d.cov
N=960
STEP=N//2
METHODS=['footprint','mask','gradient']
BASE=a.BASE/'fine_calibration'
NB=f.NB


@lru_cache(maxsize=3)
def operators(n,dec):
    k,u=f.grid(n,n,dec)
    u[0]=0.
    indices=np.flatnonzero(k<NB)
    count=f.sums(k,u)[:NB]
    if count.min()<=0.:
        raise ArithmeticError('empty mode bin')
    d=np.sin(np.pi*fft.rfftfreq(n))**2/np.cos(np.deg2rad(dec))**2
    z=4.*(d[None,:]+np.sin(np.pi*fft.fftfreq(n))[:,None]**2)
    z[0,0]=1.
    return indices,k[indices],u[indices],count,z.ravel()[indices]


def spectra(v,w,dec,grad=False):
    n=len(w)
    idx,key,wt,pop,dx=operators(n,dec)
    out=np.zeros((NB,len(v),len(v)))
    for axis in ([1,2] if grad else [0]):
        a0=(np.roll(v,-1,axis=axis)-v) if grad else v
        if axis==2:
            a0/=np.cos(np.deg2rad(dec))
        u=cov.transform(a0,w)[:,idx]
        norm=wt/dx if grad else wt
        for i,x in enumerate(u):
            for j in range(i+1):
                y=u[j]
                prod=norm*(x.real*y.real+x.imag*y.imag)
                out[:,i,j]+=f.sums(key,prod)[:NB]
                out[:,j,i]=out[:,i,j]
    if not np.isfinite(out).all():
        raise ArithmeticError('nonfinite spectra')
    return out,pop


def tile(inputs,x,y):
    h,sky,unit,masks=inputs
    def read(m,extra=0):
        return a.cell.cut(m,y,y+N+extra,x,x+N)
    start=read(masks[0],1)>.99
    footprint=start[:-1]&start[1:]
    if footprint.mean()<.80:
        return None
    row=dict(x=x,y=y,dec=(y+(N-1)*.5+1.-h['CRPIX2'])/120.)
    for t in masks[1:]:
        start&=read(t,1)==128
    holes=start[:-1]&start[1:]
    grad=footprint&np.roll(footprint,-1,axis=0)&np.roll(footprint,-1,axis=1)
    grad[-1,:]=False
    grad[:,-1]=False
    sky0=None
    ans=np.zeros((len(METHODS),NB,5,5))
    norm=np.zeros(len(METHODS))
    for i,valid in enumerate([footprint,holes,grad]):
        if valid.mean()<.80:
            continue
        t=cov.taper(valid)
        if (t*t).mean()<.24:
            continue
        if sky0 is None:
            sky0=np.empty((len(sky),N,N))
            for j,(m,u) in enumerate(zip(sky,unit)):
                sky0[j]=read(m)
                sky0[j,~footprint]=0.
                sky0[j]*=u
        ans[i],pop=spectra(sky0,t,row['dec'],i==2)
        norm[i]=np.square(t).sum()
    if norm.max()==0.:
        return None
    if norm[0]==0.:
        raise ArithmeticError('window subset')
    return dict(**row,power=ans,weight=norm,pop=pop)


def version():
    return signature(Path(__file__),Path(f.__file__),Path(cov.__file__),
        Path(a.cell.__file__),Path(cov.belt.__code__.co_filename),
        a.p.s.so.ss.range_data.MANIFEST,a.p.survey.signature_base(),N,STEP,NB,METHODS)


def validate(z):
    if not all(np.isfinite(x).all() for x in z.values()):
        raise ArithmeticError('nonfinite calibration')
    if (z['weight'][:,0].min()<=0. or z['pop'].min()<=0.
        or len(np.unique(z['y']*43200+z['x']))!=len(z['x'])):
        raise ArithmeticError('tile support')
    np.testing.assert_array_equal(z['power'],z['power'].swapaxes(-1,-2))
    if np.linalg.eigvalsh(z['power']).min()<-1.e-8:
        raise ArithmeticError('covariance psd')


def collect(read_only=True):
    stamp=version()
    outputs=[]
    clock=monotonic()
    with cov.strips() as inputs,ThreadPoolExecutor(max_workers=4) as pool:
        h=inputs[0]
        ny,nx=h['NAXIS2'],h['NAXIS1']
        if (ny,nx)!=(4800,43200):
            raise ValueError('coordinate frame')
        ys=range(0,ny-N+1,STEP)
        files=[BASE/f'{y:04d}.npz' for y in ys]
        if any(not path.exists() for path in files):
            if read_only:
                raise ValueError('run pair_fine_cal first')
            a.p.s.verify()
        for y,path in zip(ys,files):
            def build():
                def work(x):
                    return tile(inputs,x,y)
                rows=[r for r in pool.map(work,range(0,nx,STEP)) if r is not None]
                if not rows:
                    return {'rows':0}
                z=stack(rows)
                validate(z)
                print('calibration',y,len(rows),(z['weight']>0.).sum(axis=0),
                      round(monotonic()-clock,1),flush=True)
                return dict(rows=len(rows),**z)
            q=cached(path,signature(stamp,y),build)
            if q.pop('rows')>0:
                outputs.append(q)
    z={k:np.concatenate([d[k] for d in outputs]) for k in outputs[0]}
    validate(z)
    return z


def select(z,kind):
    i=METHODS.index(kind)
    ok=z['weight'][:,i]>0.
    return dict(weight=z['weight'][ok,i],x=z['x'][ok],y=z['y'][ok],dec=z['dec'][ok],
                power=z['power'][ok,i],pop=z['pop'][ok])


if __name__=='__main__':
    z=collect(False)
    print('usable',dict(zip(METHODS,(z['weight']>0.).sum(axis=0))))
