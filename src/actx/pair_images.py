"""Native-pixel forward maps and aligned images of each supported WH24 field."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .geometry import ARCMIN,car_xy
from .bridge_measure import pairs,atomic
from .bridge_stats import stats
from .sky_basis import compile_local,F64,basis
from .sky_fit import fold,KEYS
from .sky_predict import observations,same,split
from .sky_projection import chunks,coeff
from .surroundings import wh_table
from .fetch import ROOT,DERIVED,raw

GRID=np.linspace(-1.,1.,81)
HERE=Path(__file__).parent
FIELDS=['observed','endpoints','associated','other']


def grid():
    x,y=np.meshgrid(GRID,GRID)
    r=np.hypot(x,y)
    use=(r<=.9+1.e-12)
    w=np.where(r>0,r,1.)
    return use,np.column_stack([r[use],(x/w)[use],(y/w)[use]])


@lru_cache(maxsize=1)
def engine():
    lib=compile_local('pair_images',{'pair_polynomials.hpp':coeff(),
                                     'radial.hpp':(HERE/'radial.hpp').read_text(),
                                     'aperture_inc.hpp':(HERE/'sky_aperture.cpp').read_text()})
    f=lib.images
    i,d=ct.c_int,ct.c_double
    idx=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    img=np.ctypeslib.ndpointer(dtype=np.dtype('>f4'),ndim=2,flags='C_CONTIGUOUS')
    buf=np.ctypeslib.ndpointer(dtype=np.float32,flags='C_CONTIGUOUS')
    f.argtypes=[i,F64,idx,F64,img,i,i,d,d,i,F64,buf,F64,i]
    f.restype=i
    return f


def images(p,hdr,im,ptr,rows,nodes,workers=5):
    x,y=car_xy(hdr,p.ra.values,p.dec.values)
    d=np.deg2rad(p.dec.values)
    c=p.sep.values*ARCMIN/2
    geo=np.ascontiguousarray(np.column_stack([x,y,d,c,p.phi.values]),dtype=float)
    assert ptr.shape==(len(p)+1,) and ptr[0]==0 and np.all(np.diff(ptr)>=0)
    assert rows.shape==(ptr[-1],11) and np.all(np.isfinite(rows))
    assert nodes.shape==(len(nodes),3) and np.isfinite(nodes).all()
    assert np.isfinite(geo).all() and np.all(np.abs(d)+2*c<np.pi/2)
    assert np.all((c>0)&(c<.02))
    assert im.shape==(hdr['NAXIS2'],hdr['NAXIS1'])
    step=np.deg2rad([hdr['CDELT1'],hdr['CDELT2']])
    out=np.empty((len(p),4,len(nodes)),dtype=np.float32)
    ref=np.zeros((len(p),6,4))
    problem=engine()(len(p),geo,ptr,rows,im,*im.shape,*step,len(nodes),nodes,out,ref,workers)
    if problem or not np.isfinite(out).all() or not np.isfinite(ref).all():
        raise ArithmeticError(f'Image sampling failed at {problem} positions')
    return out,ref


def summarize(v,r,w,near):
    """Keep the unsymmetrized weighted sky. Constant removed for display only."""
    out=np.zeros((2,4,len(r)))
    for g,use in enumerate([near,~near]):
        ids=np.flatnonzero(use)
        for j in range(0,len(ids),500):
            b=ids[j:j+500]
            out[g]+=np.einsum('i,ijk->jk',w[b],v[b])
    mean=out[:,:,r>=.75].mean(axis=-1,keepdims=True)
    return out-mean,mean


def main(label='spec'):
    start=monotonic()
    p=pairs(label)
    obs=observations(p,KEYS[0],label)
    _,s=stats(p,obs)
    take=s['keep']
    use,nodes=grid()
    n=take.sum()
    t=DERIVED/f'pair_images_{label}.npy'
    v=np.lib.format.open_memmap(t,mode='w+',shape=(n,4,len(nodes)),dtype=np.float32)
    ref=np.empty((n,6,4))
    f=fold(p.ra.values)
    beta=np.load(DERIVED/'sky_fit.npz')['baseline'][:,:,0]
    w=wh_table()
    cursor=0
    with fits.open(raw(KEYS[0]),memmap=True) as hdu:
        hdr,im=hdu[0].header,hdu[0].data
        src=basis(w,hdr)
        for num,(part,digest,begin,b) in enumerate(chunks(p,label)):
            with np.load(part) as a:
                if a['meta']!=digest:
                    raise ValueError('Stale source indices')
                counts=a['count']
                right=take[begin:begin+len(b)]
                i=begin+np.repeat(np.arange(len(b)),counts)
                j=a['id'][take[i]]
                i=i[take[i]]
            if not len(i):
                continue
            ptr=np.r_[0,counts[right].cumsum()]
            masks=split(p,w,i,j)
            rows=src[j]
            index=rows[:,3].astype(int)[:,None]+np.arange(3)
            rows[:,4:7]*=beta[f[i,None],index]
            rows[:,3]=np.where(masks[0],1,np.where(masks[1]|masks[2],2,3))
            sl=slice(cursor,cursor+right.sum())
            v[sl],ref[sl]=images(b[right],hdr,im,ptr,rows,nodes)
            cursor=sl.stop
            if num%32==0:
                print('Images',cursor,'of',n,round(monotonic()-start,1),'seconds',flush=True)
    assert cursor==n
    v.flush()
    with np.load(DERIVED/f'sky_pred_{label}.npz') as z:
        same(p,z)
        c=z['comp'][take]
        check=np.stack([obs[take],c[:,0],c[:,1]+c[:,2],c[:,3]],axis=-1)
    error=ref-check
    np.testing.assert_allclose(ref,check,atol=2.e-11,rtol=1.e-11)
    report=pd.DataFrame([dict(field=name,count=n,maximum_error=np.abs(error[:,:,k]).max(),
                              rms_error=np.sqrt(np.mean(error[:,:,k]**2))) for k,name in enumerate(FIELDS)])
    print(report.to_string(index=False))
    report.to_csv(ROOT/f'results/forward_check_{label}.csv',index=False,float_format='%.9g')
    values,mean=summarize(v,nodes[:,0],s['weight'],s['near'])
    atomic(DERIVED/f'aligned_{label}.npz',ida=p.ida.values[take],idb=p.idb.values[take],
           grid=GRID,use=use,values=values,mean=mean,weight=s['weight'],near=s['near'])


if __name__=='__main__':
    main()
