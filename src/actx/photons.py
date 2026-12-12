"""Native eROSITA aperture operators. Output columns are linear and factorial moments."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .catalog import table,id_match
from .measure import read_sample
from .geometry import vector
from .aperture import compensate,H,NR
from .cutouts import get_path,load,coords
from .fetch import DERIVED

CONFIG={
    'baseline': {},
    'no_mask': dict(mask=0.),
    'larger_mask': dict(mask=1.4),
    'smaller_mask': dict(mask=.7),
    'detect': dict(center='detect'),
    'opt': dict(center='opt'),
    'bcg': dict(center='bcg'),
    'compact': dict(h=1.),
    'wide': dict(h=1.6),
    'narrow_bins': dict(nr=12),
}
FWHM=np.sqrt(8*np.log(2.))


def centers(a,center='xfit'):
    b=a.copy()
    if center in ('opt','bcg'):
        with table('opt') as t:
            j=id_match(b.DETUID,t['DETUID'])
            b['cra']=t['RA_'+center.upper()][j].astype(float)
            b['cdec']=t['DEC_'+center.upper()][j].astype(float)
    elif center in ('detect','xfit'):
        b['cra'],b['cdec']=(a.RA,a.DEC) if center=='detect' else (a.RA_XFIT,a.DEC_XFIT)
    else:
        raise ValueError(center)
    valid=b.cra.between(0,360)&b.cdec.between(-90,90)
    b['center_shift']=np.inf
    t=b.loc[valid]
    b.loc[valid,'center_shift']=abs(vector(t.RA_XFIT.values,t.DEC_XFIT.values,t.cra.values,t.cdec.values))/t.theta.values
    return b


def measurement(i,b,mask=1.,h=H,nr=NR,return_pixels=False):
    record=dict(index=i,DETUID=b.DETUID,center_shift=b.center_shift)
    if not np.isfinite(b.center_shift) or b.center_shift>.5:
        return {**record,'reason':'center'}
    n,e,w,p,r=load(i,b)
    # Point positions are relative to XFIT, and the mask stays fixed on the sky.
    v,area=coords(w,n.shape,b.cra,b.cdec,b.theta)
    if b.center_shift==0:
        z=v
    else:
        z,_=coords(w,n.shape,b.RA_XFIT,b.DEC_XFIT,b.theta)
    use=abs(v)<h
    covered=e>=b.EXP*.5
    visible=covered.copy()
    if mask>0:
        extent=max(h,2.) if return_pixels else h
        for pt,rad in zip(p,mask*r):
            if abs(pt)<(extent+b.center_shift)*b.theta+rad:
                visible &= abs(z*b.theta-pt)>rad
    record.update(n_photon=int(n[use].sum()),n_used=int(n[use&visible].sum()),
                  n_pixels=int(use.sum()),n_masked=int((use&~visible).sum()),
                  n_points=len(p),exposure_mean=np.mean(e[use])/b.EXP)
    sigma=.5/(FWHM*b.theta)
    idx,k,info=compensate(v,area,visible,sigma,h,nr)
    record.update(info)
    if idx is None:
        return record
    if return_pixels:
        return record,(idx,k,v,area,n,e,visible)
    counts=n.flat[idx]
    hit=counts>0
    counts=counts[hit].astype(float)
    kernel=k[hit]*(b.EXP/e.flat[idx[hit]].astype(float)/b.CTS500)[:,None]
    amp=counts@kernel
    self_pairs=(kernel.T*counts)@kernel
    for j in range(4):
        record[f'm{j}']=amp[j]
        for l in range(j+1):
            record[f'bias{j}{l}']=self_pairs[j,l]
    return record


def analyze(obj):
    i,b,settings=obj
    return measurement(i,b,**settings)


def process(a,label,workers=1,available=False):
    conf=CONFIG[label].copy()
    b=centers(a,conf.pop('center','xfit'))
    items=[(i,r,conf) for i,r in b.iterrows() if not available or get_path(i).exists()]
    if workers==1:
        rows=list(map(analyze,items))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows=list(pool.map(analyze,items,chunksize=8))
    t=pd.DataFrame(rows)
    if not available:
        assert np.array_equal(t.DETUID,a.DETUID)
    out=DERIVED/('photons_'+label+('_partial' if available else '')+'.csv')
    t.to_csv(out,index=False)
    print(label,'processed',len(t),t.reason.value_counts().to_dict(),flush=True)
    return t


def read(a,label='baseline'):
    t=pd.read_csv(DERIVED/f'photons_{label}.csv',float_precision='round_trip')
    assert np.array_equal(t.DETUID,a.DETUID)
    return t


def moments(t,a,hew=.5):
    """Return X, RX, A and B in the notation of protocol D."""
    s2=(hew/(FWHM*a.theta.to_numpy()))**2
    col=lambda k:t[k].to_numpy()
    x=col('m0')+1j*col('m1')
    u=col('m2')+s2*col('m3')
    A=abs(x)**2-col('bias00')-col('bias11')
    B=u*x.conj()-((col('bias20')-1j*col('bias21'))+s2*(col('bias30')-1j*col('bias31')))
    return x,u,A,B


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('variants',nargs='+',choices=sorted(CONFIG))
    p.add_argument('--workers',default=3,type=int,choices=range(1,9))
    p.add_argument('--available',action='store_true')
    args=p.parse_args()
    a=read_sample()
    for label in args.variants:
        process(a,label,args.workers,args.available)
