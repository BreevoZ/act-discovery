"""Z6. Survey randoms and galaxies on one convergence footprint, reduced by tile class."""
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from . import dipole_maps as maps, selection_planck as sp, dipole_regions as r
from . import velocity_data as vd, local_response as lr, planck_io as pr
from .compact import signature,write_npz,write_csv
from .fetch import raw

BASE=vd.FOLDER/'compact'/'randoms'
SAMPLES=['random','lrg','elg']
CAPS=['ngc','sgc']
FOOT=['act','external']
SCHEMES=['unit','published','exact']
KEYS=['block','tile','upper']
CHANNELS={'act':['mv_low','tt_low','pol_low','curl_low','diff_low','mv_long'],
          'external':['MV_low','TT_low','PP_low','MV_long','MV_mf']}
MAX_CENTERS=160000


def sample(tag,cap):
    name='lrg_'+cap+'_random' if tag=='random' else tag+'_'+cap
    with fits.open(raw(name),memmap=True) as f:
        d=f[1].data
        z=d['Z'].astype(float)
        dec=d['DEC'].astype(float)
        w=d['WEIGHT'].astype(float)
        lo,hi=vd.DOMAIN['elg' if tag=='elg' else 'lrg']
        ok=(abs(dec)<75.)&(w>0)&(z>lo)&(z<hi)
        a=pd.DataFrame(dict(ra=d['RA'][ok].astype(float),dec=dec[ok],z=z[ok],weight=w[ok],
                  C=d['WEIGHT_COMP'][ok].astype(float),ntile=d['NTILE'][ok].astype(np.int16),
                  fraction=d['FRAC_TLOBS_TILES'][ok].astype(float)))
    if not np.isfinite(a.values).all() or (a.C<=0).any() or (a.ntile<1).any():
        raise ValueError('invalid catalog')
    a['block']=vd.cells(a)
    a['upper']=(a.z>=(1.2 if tag=='elg' else .8)).astype(np.int8)
    a['tile']=np.minimum(a.ntile,3).astype(np.int8)
    a['tracer']=SAMPLES.index(tag)
    a['north']=cap=='ngc'
    return a.sort_values('block',kind='stable',ignore_index=True)


def batches(d):
    """Never split a 6 degree block. All strata live inside a single block and cap."""
    b=d.block.to_numpy()
    cuts=np.r_[0,np.flatnonzero(b[1:]!=b[:-1])+1,len(d)]
    i=0
    while i<len(cuts)-1:
        j=max(i+1,np.searchsorted(cuts,cuts[i]+MAX_CENTERS,side='right')-1)
        yield d.iloc[cuts[i]:cuts[j]]
        i=j


def bundle(a,w,data):
    take=w[:,0]>0
    a=a.loc[take]
    if not len(a):
        return np.empty((0,3),np.int64),np.empty((0,3,len(data)+1))
    keys,indices=np.unique(a[KEYS].to_numpy(dtype=np.int64),axis=0,return_inverse=True)
    v,_,_,_=lr.strata(a)
    cases=[np.ones(len(a)),a.weight.values,v-1.]
    result=np.zeros((len(keys),len(cases),len(data)+1))
    for j,u in enumerate(cases):
        result[:,j,0]=np.bincount(indices,u)
        for k,field in enumerate(data.values()):
            result[:,j,k+1]=np.bincount(indices,u*field[take])
    np.testing.assert_allclose(result[:,2,0],0.,atol=5.e-7)
    result[:,2,0]=result[:,0,0]
    return keys,result


def sightlines(a,foot,sky):
    if foot=='external':
        ix=(abs(a.dec)>25.).to_numpy(copy=True)
        ix[ix]=pr.buffer(a.ra.values[ix],a.dec.values[ix])>2.5
        a=a.loc[ix]
    if not len(a):
        return a,None,None
    if foot=='act':
        mask=maps.valid(sky['act'],maps.L.loc(a.ra.values,a.dec.values))
        a=a.loc[mask]
        if not len(a):
            return a,None,None
        # sp.coords returns Galactic angles. Use direct RA,Dec for the ACT reconstruction.
        ra=a.ra.values[:,None]+r.g.OFFSET[None,:]/(60.*np.cos(np.deg2rad(a.dec.values))[:,None])
        dec=np.broadcast_to(a.dec.values[:,None],ra.shape)
        where=maps.L.loc(ra.ravel(),dec.ravel())
        good=maps.valid(sky['act'],where)
        if not good[::len(r.g.OFFSET)].all():
            raise ValueError('inconsistent position indexing')
    else:
        where=sp.coords(a)
        good=pr.mask(where)
    w=r.weights(good.reshape(len(a),-1))
    return a,w,where


def evaluate(d,sky,foot):
    a,w,where=sightlines(d,foot,sky)
    labels=CHANNELS[foot]
    if w is None or not w[:,0].any():
        return np.empty((0,3),np.int64),np.empty((0,3,1+2*len(labels)))
    ix=np.flatnonzero(w)
    coords=where[ix]
    data={}
    for name in labels:
        key,band=name.split('_')
        if foot=='act':
            v=maps.field(sky['act'],key,band,coords)
        else:
            c,n=sky['external'][name]
            v=pr.synth(c,coords,n,epsilon=1.e-8)
        y=np.zeros_like(w)
        y.flat[ix]=v
        data[name]=r.pair(w,y)
        data[name+'_ctrl']=r.pair(-w[:,1:],y[:,1:])
    return bundle(a,w,data)


def signature_key():
    return signature(*(Path(x.__file__) for x in [maps,sp,pr,r,lr,vd,maps.L]),
          Path(__file__),maps.MANIFEST,Path('data/checksums.json'),r.g.OFFSET,
          *(pr.FOLDER/(k+'.npz') for k in ['mask','dat_MV','mf_MV','dat_TT','dat_PP','act_parent']))


def run():
    start=monotonic()
    key=signature_key()
    sky=None
    rows=[]
    for tag in SAMPLES:
        for cap in CAPS:
            d=sample(tag,cap)
            print('Z6',tag,cap,len(d),round(monotonic()-start,1),flush=True)
            for j,a in enumerate(batches(d)):
                ident=signature(key,tag,cap,j,*[a[k].values for k in a])
                target=BASE/f'{tag}_{cap}_{j:03d}.npz'
                if not target.exists():
                    if sky is None:
                        sky=dict(act=maps.release(),external=sp.maps())
                        checks=maps.validate(sky['act'])
                        truth=pd.read_csv(vd.OUT/'dipole_map_checks.csv')
                        np.testing.assert_allclose(checks.max_abs.values,truth.max_abs.values,atol=2.e-10)
                    blob={}
                    for foot in FOOT:
                        k,v=evaluate(a,sky,foot)
                        blob[foot+'_keys']=k
                        blob[foot+'_data']=v
                    write_npz(target,ident=ident,**blob)
                with np.load(target,allow_pickle=False) as z:
                    if str(z['ident'])!=ident:
                        raise ValueError('stale random lensing checkpoint')
                    for foot in FOOT:
                        k=z[foot+'_keys'];v=z[foot+'_data']
                        if not np.isfinite(v).all() or not np.isin(k[:,0],a.block).all():
                            raise ValueError('invalid sky region')
                        rows.append(dict(tag=tag,cap=cap,batch=j,footprint=foot,original=len(a),
                             kept=int(v[:,0,0].sum()),groups=len(k),key=ident))
                if j%10==0:
                    print(tag,cap,j,len(a),round(monotonic()-start,1),flush=True)
            del d
    manifest=pd.DataFrame(rows)
    write_csv(vd.OUT/'random_lensing_manifest.csv',manifest)
    return manifest


def read(manifest,foot):
    keys=['exposure']+[x for k in CHANNELS[foot] for x in [k,k+'_ctrl']]
    parts=[]
    for row in manifest.loc[manifest.footprint==foot].itertuples():
        target=BASE/f'{row.tag}_{row.cap}_{row.batch:03d}.npz'
        with np.load(target,allow_pickle=False) as z:
            if str(z['ident'])!=row.key:
                raise ValueError('cache mismatch')
            t=pd.DataFrame(z[foot+'_keys'],columns=KEYS)
            if t.empty:
                continue
            v=z[foot+'_data']
            for j,name in enumerate(SCHEMES):
                info=t.assign(tag=row.tag,cap=row.cap,scheme=name,n=v[:,0,0].astype(int))
                parts.append(pd.concat([info,pd.DataFrame(v[:,j],columns=keys)],axis=1))
    return pd.concat(parts,ignore_index=True),keys[1:]


if __name__=='__main__':
    run()
