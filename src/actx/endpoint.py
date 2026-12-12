"""How much of the pair excess might be produced by noncircular endpoints?"""
import argparse
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .bridge_measure import pairs,atomic
from .bridge_stats import stats
from .fetch import ROOT,DERIVED,raw
from .geometry import ARCMIN,car_xy
from .sky_basis import compile_local,F64,SHAPE,MCUT,ZCUT,WIDTH,BEAM
from .sky_projection import coeff
from .sky_fit import fold,KEYS
from .sky_predict import observations
from .sky_jack import coefficients,covariance

GRID=[(0.,0.)]
GRID+=[(d,0.) for d in [-.30,-.15,-.05,.05,.15,.30]]
GRID+=[(0.,e) for e in [-.40,-.22,-.10,.10,.22,.40]]
GRID+=[(.05,.1),(.15,.2),(-.1,.2)]
NAMES=['d_shift','d_shear','half_dd_shift']+['change' if d or e else 'base' for d,e in GRID]
HERE=Path(__file__).parent


@lru_cache(maxsize=1)
def engine():
    lib=compile_local('endpoint',{'pair_polynomials.hpp':coeff(),
                                  'radial.hpp':(HERE/'radial.hpp').read_text(),
                                  'aperture_inc.hpp':(HERE/'sky_aperture.cpp').read_text()})
    f=lib.endpoints
    i,d=ct.c_int,ct.c_double
    f.argtypes=[i,F64,F64,i,F64,i,i,d,d,F64,i]
    f.restype=i
    return f


def profiles(p,beta):
    """In units of each member's own capped angular scale."""
    f=fold(p.ra.values)
    out=[]
    for s in ['a','b']:
        z,m,t,flag=(p[k+s].values for k in ['z','mass','t','spec'])
        j=np.ravel_multi_index((flag,np.searchsorted(ZCUT,z,side='right'),
                                np.searchsorted(MCUT,m,side='right')),SHAPE[:-1])
        b=beta[f[:,None],j[:,None]*3+np.arange(3)]
        theta=np.minimum(t,20.)
        intrinsic=np.broadcast_to(WIDTH**2,(len(p),3))
        a=b*(m*(.3*(1+z)**3+.7))[:,None]*intrinsic
        out.append(np.column_stack([theta*ARCMIN,(BEAM/theta)**2,intrinsic,a]))
    return np.ascontiguousarray(np.stack(out,axis=1))


def simulate(hdr,p,prof,grid=GRID,workers=5):
    x,y=car_xy(hdr,p.ra.values,p.dec.values)
    d=np.deg2rad(p.dec.values)
    c=p.sep.values*ARCMIN/2
    geo=np.ascontiguousarray(np.column_stack([x,y,d,c,p.phi.values]),dtype=float)
    prof=np.ascontiguousarray(prof,dtype=float)
    pert=np.ascontiguousarray(grid,dtype=float)
    assert prof.shape==(len(p),2,8) and np.all(prof[:,:,:5]>0)
    assert pert.shape==(len(grid),2) and np.all(pert[0]==0) and np.all(abs(pert)<1.)
    assert np.isfinite(geo).all() and np.isfinite(prof).all()
    assert np.all(np.abs(d)+2*c<np.pi/2) and np.all((c>0)&(c<.02))
    values=np.zeros((len(p),3+len(grid),6))
    step=np.deg2rad([hdr['CDELT1'],hdr['CDELT2']])
    code=engine()(len(p),geo,prof,len(grid),pert,hdr['NAXIS2'],hdr['NAXIS1'],*step,values,workers)
    if code!=0 or not np.isfinite(values).all():
        raise ValueError(f'Invalid endpoint integral {code}')
    return values


def run(b,workers):
    with np.load(DERIVED/'sky_fit.npz') as f:
        prof=profiles(b,f['baseline'][:,:,0])
    hdr=fits.getheader(raw(KEYS[0]))
    start=monotonic()
    out=[]
    for j in range(0,len(b),2000):
        sl=slice(j,j+2000)
        out.append(simulate(hdr,b.iloc[sl],prof[sl],workers=workers))
        if j%10000==0:
            print('Simulated',j+len(out[-1]),'of',len(b),'seconds',round(monotonic()-start,1),flush=True)
    atomic(DERIVED/'endpoint.npz',ida=b.ida.values,idb=b.idb.values,grid=GRID,data=np.concatenate(out))


def main(workers,reuse):
    p=pairs()
    _,s=stats(p,observations(p,KEYS[0]))
    b=p[s['keep']]
    if not reuse:
        run(b,workers)
    with np.load(DERIVED/'endpoint.npz') as z:
        assert np.array_equal(z['ida'],b.ida.values) and np.array_equal(z['idb'],b.idb.values)
        assert np.array_equal(z['grid'],GRID)
        data=z['data']
    with np.load(DERIVED/'sky_jack.npz') as z:
        obs=z['residual']
        cells=z['cells']
    # Remove the unperturbed (round) map from every finite perturbation.
    data[:,4:]-=data[:,3:4]
    weight=coefficients(s,s['block'],cells)
    near=s['near']
    rows=[]
    flat=data.reshape(len(b),-1)
    n=(weight[:,near]@flat[near]).reshape(len(weight),-1,6)
    u=-(weight[:,~near]@flat[~near]).reshape(len(weight),-1,6)
    for k,(name,(shift,shear)) in enumerate(zip(NAMES,[(np.nan,np.nan)]*3+GRID)):
        for j in range(6):
            a=n[:,k,j]
            side=u[:,k,j]
            shared=a-side
            residual=obs[:,j]-a
            se=np.sqrt(covariance(np.column_stack([a,shared,residual])).diagonal())
            row=dict(variant=name,shift=shift,shear=shear,filter=['pair','axis'][j//3],order=j%3+1,
                     near=a[0],side=side[0],shared=shared[0],near_se=se[0],shared_se=se[1],
                     rms_near=np.sqrt(weight[0,near]@(data[near,k,j]**2)),
                     max_abs=np.max(abs(data[:,k,j])))
            if name=='change':
                row.update(remaining=residual[0],remaining_se=se[2])
            rows.append(row)
    df=pd.DataFrame(rows)
    df.to_csv(ROOT/'results/endpoint_response.csv',index=False,float_format='%.11g')
    print(df[df['filter']=='pair'].pivot(index=['variant','shift','shear'],columns='order',values='near').round(8).to_string())


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--reuse',action='store_true')
    a=ap.parse_args()
    main(a.workers,a.reuse)
