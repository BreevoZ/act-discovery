"""Z47. In-memory radio tables and small signed pair lists, all rows eligible."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from . import radio_inputs as files,registration as r
from .compact import signature,write_csv
p=r.p
BASE=p.BASE.parent/'radio'
TAGS=('nvss','sumss')
DEG={'nvss':-34.5,'sumss':-35.5}
META=('ra','dec','flux','error','dra','ddec','compact')
RADII=[p.FIRST,7.,18.]


def write(key,tab):
    write_csv(p.OUT/('radio_'+key+'.csv'),pd.DataFrame(tab))


def catalog(tag):
    """The HEASARC positions are degrees. Flux is integrated, in mJy.

    Preserve zero-based file order. Compact is a proxy from the major-axis
    flag, not part of the primary selection. Keep positional error units
    as published, including seconds of time for NVSS RA.
    """
    if tag not in TAGS:
        raise ValueError('survey')
    return parse(tag,files.path(tag))


def parse(tag,path):
    with gzip.open(path,'rb') as f:
        fields=[]
        for line in f:
            if line.strip()==b'<DATA>':
                break
            if line.startswith(b'field['):
                fields.append(line.split(b']',1)[0][6:].decode('ascii'))
        else:
            raise ValueError('missing header')
        if len(fields)!={'nvss':26,'sumss':21}[tag] or len(set(fields))!=len(fields):
            raise ValueError('schema')
        flux='flux_20_cm' if tag=='nvss' else 'int_flux_36_cm'
        i=[fields.index(k) for k in ('ra','dec',flux,flux+'_error','ra_error','dec_error')]
        marker=fields.index('limit_major_axis' if tag=='nvss' else 'major_axis')
        value=b'<' if tag=='nvss' else b''
        batches=[]
        pending=[]
        for line in f:
            if line.strip()==b'<END>':
                break
            data=line.rstrip(b'\r\n').split(b'|')
            if len(data)!=len(fields)+1 or data[-1] or not data[0]:
                raise ValueError(('row',len(batches)*8192+len(pending)))
            pending.append([data[j] or b'nan' for j in i]+[int(data[marker].strip()==value)])
            if len(pending)==8192:
                batches.append(np.array(pending,float))
                pending.clear()
        else:
            raise ValueError('missing terminator')
        if f.read().strip():
            raise ValueError('trailing content')
        if pending:
            batches.append(np.array(pending,float))
    values=np.concatenate(batches)
    u,d=values[:,:2].T
    if np.any(~np.isfinite(values[:,:2])) or np.any((u<0.)|(u>360.)|(abs(d)>90.)):
        raise ValueError('nonfinite or invalid position')
    return dict(zip(META,values.T))


def select(frame,tag):
    if tag not in TAGS:
        raise ValueError(tag)
    side=frame.dec>=DEG[tag] if tag=='nvss' else frame.dec<DEG[tag]
    shape=((frame['mask']=='S')&frame.group.isin([*p.c.AXES,'diagonal','corner']))|(
           (frame['mask']=='I')&(frame.group=='single'))
    return frame[side&shape&(frame.lat.abs()>20.)].reset_index(drop=True)


def targets(tag):
    return select(p.c.components()[0],tag)


def extract(t,a,radius):
    i,s,j,w=p.pair(t.ra.values,t.dec.values,a['ra'],a['dec'],shift=radius)
    if radius!=p.FIRST:
        # Compare on-center pairs too. Alternate lists are never used as independent skies.
        if not (s==0).any():
            raise ArithmeticError('no on-center hits')
    return dict(center=i.astype(np.int32),slot=s.astype(np.int8),source=j.astype(np.int32),
        **{k:v[j] for k,v in a.items()})


def data(t,tag,radius=p.FIRST,source=None):
    if radius not in RADII:
        raise ValueError('control distance')
    file=BASE/f'{tag}_{int(radius)}.npz'
    stamp=signature(Path(__file__),Path(files.__file__),Path(p.__file__),Path(r.__file__),
        Path(p.c.__file__),Path(p.geo.__file__),Path(p.robustness.__file__),tag,files.FILES[tag],
        t.component.values,t.ra.values,t.dec.values,radius)
    if source is None and not file.exists():
        raise ValueError('run radio_pairs first')
    return p.c.x.pr.cached(file,stamp,lambda:extract(t,source,radius))


def run():
    BASE.mkdir(exist_ok=True,parents=True)
    frame,_=p.c.components()
    counts=[]
    support=[]
    for tag in TAGS:
        key=files.path(tag)
        digest,total=files.validate(key,tag)
        source=catalog(tag)
        t=select(frame,tag)
        entries=len(source['ra'])
        counts.append(dict(tag=tag,rows=entries,bytes=key.stat().st_size,stream=total,sha256=digest,
           ra_min=source['ra'].min(),ra_max=source['ra'].max(),dec_min=source['dec'].min(),
           dec_max=source['dec'].max(),finite_flux=np.isfinite(source['flux']).sum(),
           compact=int(source['compact'].sum()),selected=len(t)))
        print(tag,entries,len(t),flush=True)
        primary=None
        for radius in RADII:
            z=data(t,tag,radius,source)
            good=z['slot']==0
            if primary is None:
                primary={k:v[good] for k,v in z.items()}
            else:
                for k in z:
                    np.testing.assert_array_equal(z[k][good],primary[k])
            for name in [*p.c.AXES,'diagonal','corner','inpaint']:
                keep=(t['mask']=='I').values if name=='inpaint' else ((t['mask']=='S')&(t.group==name)).values
                take=keep[z['center']]
                ix=z['source'][take&good]
                support.append(dict(tag=tag,group=name,radius=radius,fields=keep.sum(),
                        pairs=take.sum(),on=len(ix),distinct_on=np.unique(ix).size,
                        covered=np.unique(z['center'][take]).size))
    write('catalogs',counts)
    write('support',support)


if __name__=='__main__':
    run()
