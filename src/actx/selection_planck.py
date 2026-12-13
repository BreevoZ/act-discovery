"""Z5a. Out-of-ACT DESI DR1 completeness contrasts in Planck PR4 data."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import dipole_regions as r, dipole_marks as dm, dipole_mass as m
from . import planck_io as pr, velocity_data as vd, local_response as lr
from .compact import signature,write_npz,write_csv

OUT=vd.OUT
ROOT=vd.FOLDER/'compact'/'external'
BATCH=32
SHIFTS=[0]+[s*d for d in (5,10,15,20) for s in (-1,1)]
SCIENCE=['MV_low','MV_long','MV_conservative','TT_low','PP_low','MV_mf','MV_ctrl']
BOOT=65536


def select():
    rows=[]
    for t,tag in enumerate(r.TAGS[:2]):
        d=vd.catalog(tag)
        d=d[(abs(d.dec)>25)&(abs(d.dec)<75)].copy()
        d['tracer']=t
        d['block']=vd.cells(d)
        sep=pr.buffer(d.ra.values,d.dec.values)
        d=d[sep>2.5]
        rows.append(d.loc[d.groupby('block').id.transform('size')>=r.MIN])
    a=pd.concat(rows,ignore_index=True).sort_values('block',ignore_index=True,kind='stable')
    return dm.enrich(a)


def coords(d,shift=0):
    lat=d.dec.values
    ra=(d.ra.values[:,None]+shift+r.g.OFFSET[None,:]/(60.*np.cos(np.deg2rad(lat))[:,None]))%360.
    dec=np.broadcast_to(lat[:,None],ra.shape)
    return pr.galactic(ra.ravel(),dec.ravel())


def window(key):
    if key=='conservative':
        return r.g.band(np.arange(401),40,100,300,400)
    return pr.taper(key)


def maps():
    result={}
    for name in SCIENCE[:-1]:
        tag,key=name.split('_')
        f=window(key if key!='mf' else 'low')
        ell,v=pr.coefficients(tag,len(f)-1,source='mf' if key=='mf' else 'dat')
        result[name]=(v*f[ell],len(f)-1)
    return result


def pair(alm,where,w):
    ix=np.flatnonzero(w)
    vals=pr.synth(alm[0],where[ix],alm[1],epsilon=1.e-8)
    if not np.isfinite(vals).all():
        raise ValueError('invalid Planck field')
    out=np.zeros_like(w)
    out.flat[ix]=vals
    return r.pair(w,out),r.pair(-w[:,1:],out[:,1:])


def evaluate(d,sky):
    rows=[]
    base=None
    for shift in SHIFTS:
        where=coords(d,shift)
        mask=pr.mask(where).reshape(len(d),-1)
        if base is None:
            base=mask.copy()
        w=r.weights(mask&base)
        ok=w[:,0]>0
        if ok.sum()<r.MIN:
            continue
        mv,ctrl=pair(sky['MV_low'],where,w)
        data={'MV_low':mv[ok]}
        if shift==0:
            for k in SCIENCE[1:-1]:
                data[k]=pair(sky[k],where,w)[0][ok]
            data['MV_ctrl']=ctrl[ok]
            data['MV_plus_mf']=data['MV_low']+data['MV_mf']
            data['MV_minus_mf']=data['MV_low']-data['MV_mf']
            data['MV_center']=data['MV_low']+data['MV_ctrl']
            it=lr.parts(d.loc[ok],data)
        else:
            it=lr.contrasts(d.loc[ok],data,schemes=['exact'])
        rows.extend(part.assign(shift=shift) for part in it)
    return pd.concat(rows,ignore_index=True) if rows else pd.DataFrame(columns=["block"])


def run():
    start=monotonic()
    a=select()
    b=np.unique(a.block.values)
    print('external candidates',len(a),len(b),flush=True)
    parts=[]
    spec=signature(Path(__file__),Path(lr.__file__),Path(dm.__file__),Path(r.__file__),
              Path(vd.__file__),Path(pr.__file__),Path('data/checksums.json'),
              *(pr.FOLDER/(k+'.npz') for k in ['mask','dat_MV','mf_MV','dat_TT','dat_PP','act_parent']))
    sky=maps()
    for j in range(0,len(b),BATCH):
        blocks=b[j:j+BATCH]
        d=a[a.block.isin(blocks)]
        key=signature(spec,blocks,*[d[k].values for k in d])
        dest=ROOT/f'{j:04d}.npz'
        if not dest.exists():
            table=evaluate(d,sky)
            write_npz(dest,key=key,block=blocks,table=m.pack(table))
        with np.load(dest,allow_pickle=False) as z:
            if str(z['key'])!=key:
                raise ValueError('stale Planck measurement')
            np.testing.assert_array_equal(z['block'],blocks)
            table=m.unpack(z['table'])
        if not table.block.isin(blocks).all():
            raise ValueError('bad geography')
        if not table.empty:
            parts.append(table)
        print('Planck',j+len(blocks),len(b),len(d),dest.stat().st_size,round(monotonic()-start,1),flush=True)
    return pd.concat(parts,ignore_index=True)


if __name__=='__main__':
    run()
