"""V6. Count DESI galaxies symmetrically in log(1+z) around alternative redshift origins."""
from time import monotonic
import argparse
import numpy as np
import pandas as pd
from .tomo_maps import catalog,weight,DEPTHS,DEPTH
from .initial_pairs import table
from .matched_analysis import basic
from .lrg_catalog import Sky,area,coverage,atomic,DERIVED

RMAX=np.array([.2,3.,8.,15.,30.,60.])
VEDGE=np.r_[np.arange(0,81,5),90,100,120,150]/1000.
# For u=dz/(1+z), the two redshift wings have different edges at the same |v|.
ABSOLUTE=np.unique(np.r_[-np.expm1(-VEDGE[1:]),np.expm1(VEDGE[1:])])
BATCH=1200
FOLDER=DERIVED/'zframe'


def parents():
    a=table()
    q=a[basic(a)&a.ref.between(.51,.95)].copy().reset_index(drop=True)
    q['e']=np.log1p(q.z.values)-np.log1p(q.ref.values)
    q['abs_e']=abs(q.e)
    q['e2']=q.e**2
    q['sign_e2']=q.e*q.abs_e
    q['ze']=q.e*(q.z-.7)
    return q


def frame(a,source):
    return (a.ref if source=='ref' else a.z).values


def merge(x):
    """Combine absolute u bins into the desired pair of v wings, with no redshift interpolation."""
    shape=x.shape
    v=np.empty(shape[:3]+(len(VEDGE)-1,)+shape[4:])
    for s,sign in enumerate([-1,1]):
        cuts=sign*np.expm1(sign*VEDGE[1:])
        index=np.searchsorted(ABSOLUTE,cuts)
        np.testing.assert_array_equal(ABSOLUTE[index],cuts)
        for j,(lo,hi) in enumerate(zip(np.r_[0,index[:-1]+1],index+1)):
            v[:,:,:,j,s,:]=x[:,:,:,lo:hi,s,:].sum(axis=3)
    return v


def exposure(z,rz,cumulative):
    """Whole-survey weighted expectations for each θ-independent v interval and side."""
    v=np.log1p(z)
    y=[]
    for sign in [-1.,1.]:
        w=v[:,None]+sign*VEDGE[None,:]
        i=np.searchsorted(rz,w,side='left' if sign>0 else 'right')
        # Exactly coincident redshifts are assigned to the positive interval only.
        if sign<0:
            i[:,0]=np.searchsorted(rz,v,side='left')
        y.append(sign*np.diff(cumulative[i],axis=1))
    return np.stack(y,axis=-1)


def expectations(a,rows,sky):
    good=rows[:,5]==1
    randoms=rows[good]
    order=np.argsort(randoms[:,2])
    z=np.log1p(randoms[order,2])
    survey_area=(rows[:,5]!=0).sum()/DEPTH
    for choice in DEPTHS:
        sums=np.r_[0.,weight(randoms,choice)[order].cumsum()]
        ratio=sky.totals[0,choice]/sky.totals[1,choice]
        assert abs(sums[-1]-sky.totals[1,choice])<1.e-8*sums[-1]
        for source in ['ref','wh']:
            v=exposure(frame(a,source),z,sums)*ratio/survey_area
            atomic(FOLDER/f'exposure_{source}_{choice}.npz',mean=v,ids=a.id.values,
                   base=frame(a,source),vedge=VEDGE,ratio=ratio,survey_area=survey_area)


def load(a,source='ref',choice=1):
    file=FOLDER/f'exposure_{source}_{choice}.npz'
    with np.load(file) as z:
        np.testing.assert_array_equal(z['ids'],a.id.values)
        np.testing.assert_array_equal(z['base'],frame(a,source))
        np.testing.assert_array_equal(z['vedge'],VEDGE)
        mean=z['mean']
        ratio=z['ratio'].item()
    x=np.empty((len(a),2,len(RMAX),len(VEDGE)-1,2))
    for i in range(0,len(a),BATCH):
        h=a.iloc[i:i+BATCH]
        with np.load(FOLDER/f'{source}_{i:06d}.npz') as q:
            verify(h,q,source)
            x[i:i+len(h)]=q['x'+str(choice)]
    return x,ratio,mean


def verify(a,q,source):
    np.testing.assert_equal(a.id.values,q['ids'])
    np.testing.assert_equal(frame(a,source),q['base'])
    np.testing.assert_equal(VEDGE,q['edges'])
    np.testing.assert_equal(RMAX,q['radius'])


def run(resume):
    start=monotonic()
    a=parents()
    rows=catalog()
    sky=Sky(rows)
    FOLDER.mkdir(exist_ok=True)
    print('Targets',len(a),flush=True)
    expectations(a,rows,sky)
    del rows
    print('Exposures computed',round(monotonic()-start,1),flush=True)
    for tag in ['ref','wh']:
        for i in range(0,len(a),BATCH):
            h=a.iloc[i:i+BATCH]
            f=FOLDER/f'{tag}_{i:06d}.npz'
            if resume and f.exists():
                with np.load(f) as z:
                    verify(h,z,tag)
                continue
            centers=h.assign(z=frame(h,tag))
            u=sky.counts(centers,edges=RMAX,cuts=ABSOLUTE)
            np.testing.assert_allclose(coverage(u,RMAX),h[['guard8','guard30']].values)
            v=merge(u[:,:2])
            atomic(f,ids=h.id.values,base=centers.z.values,edges=VEDGE,radius=RMAX,
                   **{'x'+str(k):v[...,k] for k in DEPTHS})
            if i%(BATCH*10)==0:
                print(tag,i,round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--resume',action='store_true')
    run(p.parse_args().resume)
