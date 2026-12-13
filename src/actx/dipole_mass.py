"""Z4b. Mask-matched convergence, control and dipole summaries, without map extraction."""
from pathlib import Path
import io
from time import monotonic
import numpy as np
import pandas as pd
from . import dipole_regions as r, dipole_maps as maps, dipole_marks as dm
from . import gradients as g, planck_io as pr
from . import lensing as L
from .compact import signature,write_npz,write_csv

FOLDER=g.FOLDER/'compact'/'convergence'
BATCH=24
PRIMARY=[k+'_low' for k in maps.KEYS]
JOINT=['mv_long','pr4_long','pr4_mf']
MAIN=PRIMARY+[k+'_main' for k in maps.KEYS]+['mv_long']
BOTH=['B','T']


def scattered(x,ix,shape):
    y=np.zeros(shape,float)
    y[ix]=x
    return y


def field_values(sky,a):
    ok=r.eligible(a)
    ix=np.nonzero(ok)
    lon=(a.ra.values[ix[0]]+g.OFFSET[ix[1]]/60.)%360.
    lat=a.dec.values[ix[0]]
    where=L.loc(lon,lat)
    clean=maps.valid(sky,where)
    act=ok.copy()
    act[ix]=clean
    act[r.weights(act)[:,0]==0]=False
    take=act[ix]
    loc=where[take]
    at=np.nonzero(act)
    values={}
    for name in MAIN:
        key,band=name.split('_')
        x=maps.field(sky,key,band,loc)
        values[name]=scattered(x,at,ok.shape)
    gal=pr.galactic(lon[take],lat[take])
    joint=act.copy()
    joint[at]=pr.mask(gal)
    joint[r.weights(joint)[:,0]==0]=False
    use=joint[at]
    for key,src in [('pr4_long','dat'),('pr4_mf','mf')]:
        ell,v=pr.coefficients('MV',source=src)
        p=L.synth(v*L.taper('long')[ell],gal[use],600,epsilon=1.e-8)
        values[key]=scattered(p,np.nonzero(joint),ok.shape)
    return values,act,joint


def submask(mask,window):
    if window=='nominal':
        return mask
    if window=='symmetric':
        flags=mask[:,1:].reshape(len(mask),-1,2)
        both=mask.copy()
        both[:,1:]=np.repeat(flags.all(axis=2),2,axis=1)
        return both
    if window=='far':
        return mask&((abs(g.OFFSET)>=36.)|(g.OFFSET==0.))
    raise ValueError(window)


def dipoles(z):
    a=z[:,:,g.LABELS.index('gT')].astype('c16')
    return {k:-(a.conj()*z[:,:,g.LABELS.index(k)]).real for k in BOTH}


def summarize(a,sky):
    values,act,joint=field_values(sky,a)
    obs=[]
    marks=[]
    for block,ix in a.groupby('block').indices.items():
        d=a.iloc[ix]
        gval=dipoles(r.chart(block,d))
        for sample,mask,names in [('act',act,MAIN),('joint',joint,JOINT)]:
            data={k:values[k][ix] for k in names}|gval
            for window in (['nominal','symmetric','far'] if sample=='act' else ['nominal']):
                w=r.weights(submask(mask[ix],window))
                use=names+BOTH if window=='nominal' else PRIMARY+BOTH
                y={k:r.pair(w,data[k]) for k in use}
                if window=='nominal':
                    y|={k+'_ctrl':r.pair(-w[:,1:],data[k][:,1:]) for k in use}
                parts=r.SPLITS if window=='nominal' else r.CAPS
                for row in r.reduce_frame(d,w,y,parts):
                    obs.append(dict(sample=sample,window=window,**row))
                if sample=='act' and window=='nominal':
                    v={k:y[k] for k in PRIMARY+['mv_main','mv_long','B','T','mv_low_ctrl','pol_low_ctrl']}
                    marks.extend(dm.reduce(d,w,v))
    return pd.DataFrame(obs),pd.DataFrame(marks)


def pack(df):
    return np.frombuffer(df.to_csv(index=False).encode(),dtype=np.uint8)


def unpack(buf):
    return pd.read_csv(io.BytesIO(buf.tobytes()),float_precision='round_trip')


def run():
    start=monotonic()
    frame=dm.enrich(r.centers())
    frame=frame.reset_index(drop=True)
    cells=np.unique(frame.block)
    chunks=[cells[i:i+BATCH] for i in range(0,len(cells),BATCH)]
    specs=signature(Path(__file__),Path(maps.__file__),Path(dm.__file__),Path(r.__file__),
                    Path(pr.__file__),Path(L.__file__),Path(g.__file__),g.OFFSET,
                    maps.MANIFEST,Path('data/checksums.json'),Path('data/range_checksums.json'),
                    g.OUT/'gradient_cells.csv',*(pr.FOLDER/k for k in ('mask.npz','dat_MV.npz','mf_MV.npz')))
    sky=None
    for j,b in enumerate(chunks):
        a=frame[frame.block.isin(b)]
        h=signature(specs,b,*[a[k].values for k in a])
        target=FOLDER/f'chunk_{j:03d}.npz'
        if not target.exists():
            if sky is None:
                sky=maps.release()
                checks=maps.validate(sky)
                write_csv(g.OUT/'dipole_map_checks.csv',checks)
                print(checks.to_string(index=False),flush=True)
            obs,marks=summarize(a,sky)
            write_npz(target,key=h,blocks=b,obs=pack(obs),marks=pack(marks))
        with np.load(target,allow_pickle=False) as z:
            np.testing.assert_equal(z['blocks'],b)
            if str(z['key'])!=h:
                raise ValueError('stale convergence checkpoint')
            for name in ['obs','marks']:
                t=unpack(z[name])
                if not set(t.block).issubset(set(b)):
                    raise ValueError('unexpected summary geography')
        print('ACT batch',j+1,len(chunks),len(a),target.stat().st_size,round(monotonic()-start,1),flush=True)
    return len(chunks)


def collect():
    n=run()
    tables={'obs':[],'marks':[]}
    for j in range(n):
        with np.load(FOLDER/f'chunk_{j:03d}.npz',allow_pickle=False) as z:
            for k in tables:
                tables[k].append(unpack(z[k]))
    return tuple(pd.concat(rows,ignore_index=True) for rows in tables.values())


if __name__=='__main__':
    run()
