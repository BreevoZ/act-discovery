"""Z14b. Dedicated ELG checkpoint, constructed only from Z1 and original surveys."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from . import quartet_data as d,quartet as q
from .compact import signature,write_npz,write_csv
from .fetch import raw,sha,DATA

TAG='elg'
LIMITS=(.8,1.6)
VD=d.vd
VA=d.va


def dependency():
    return signature(TAG,LIMITS,d.source_key(TAG),DATA/'checksums.json',DATA/'sources.json',
             Path(__file__),*(Path(m.__file__) for m in [q,d,VA,VD,d.cap_mask,d.geometry,d.conditional_data]),
             Path(VA.__file__).with_suffix('.cpp'))


def verify(new):
    checks=json.loads((DATA/'checksums.json').read_text())
    files=['elg_ngc','elg_sgc']+(d.MASKS+VA.COLUMNS if new else [])
    for name in files:
        if sha(raw(name))!=checks[name]['sha256']:
            raise ValueError('unexpected input '+name)


def sample(north,ref=None):
    if north:
        a=ref[ref.dec>25.].copy()
        a['block']=VD.cells(a)
        a=a[a.groupby('block').id.transform('size')>=300].reset_index(drop=True)
    else:
        a=VD.sample(TAG)
    if (len(a)!=(507529 if north else 1364799) or
        a.z.min()<=LIMITS[0] or a.z.max()>=LIMITS[1]):
        raise ValueError('ELG survey selection changed')
    return a


def candidates(a,north):
    x,v=q.sphere(a)
    row=q.cliques(x,v,q.C*np.log1p(LIMITS))
    if len(row)!=(32498 if north else 159837):
        raise ValueError('candidate count')
    avg,r=q.means(v[row])
    y,_,_=q.geometry(x[row])
    ra,dec=q.coordinates(y)
    return dict(row=row,xyz=y,avg=avg,ra=ra,dec=dec)


def build():
    p=candidates(sample(False),False)
    d.mask({TAG:p})
    print('ELG centroid clearance',p['cut'],flush=True)
    ref=VD.catalog(TAG)
    env=q.environment(p['xyz'],p['avg'],*q.sphere(ref))
    del ref
    t=dict(row=p['row'],cut=p['cut'],strict=p['strict'],env=env,**d.measure(p))
    d.validate(t)
    return t


def run():
    key=dependency()
    new=not d.path(TAG).exists()
    verify(new)
    if new:
        arrays=build()
        write_npz(d.path(TAG),ident=key,digest=signature(*arrays.values()),**arrays)
        del arrays
    out=d.read(TAG,key)
    t=pd.DataFrame(d.report(TAG,out,key))
    write_csv(d.OUT/'elg_quartet_photometry.csv',t)
    print(t.loc[t.channel=='y4',['radius','kept','n_check','mean','sd','rms','peak']])


if __name__=='__main__':
    run()
