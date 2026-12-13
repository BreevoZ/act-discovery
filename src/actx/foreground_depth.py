"""Sensitivity to mixed NTILE neighborhoods in the foreground-pair test."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
from . import foreground_pairs as f,foreground_stats as fstats
from .compact import signature,write_npz,write_csv
from .dipole_mass import pack,unpack
from .geometry import ARCMIN
from .robustness import xyz

ROOT=f.ROOT.parent/'foreground_depth'


def majority(ntile):
    x=np.minimum(ntile,3)
    best=np.zeros(len(x),int)
    for k in [1,2,3]:
        best[(x==k).sum(axis=1)>=4]=k
    return best


def nearby(a,cap,rng):
    with fits.open(f.cd.raw('lrg_'+cap+'_random'),memmap=True) as h:
        source=h[1].data
        train=rng.random(len(source))<.5
        ra,dec=(source[k].astype(float) for k in ['RA','DEC'])
        tree=cKDTree(xyz(ra[train],dec[train]))
        dist,idx=tree.query(f.vectors(a),k=6,workers=5)
        ntile=source['NTILE'][train].astype(int)
        best=majority(ntile[idx])
        return np.where(dist[:,-1]<2*np.sin(2.5*ARCMIN),best,0),np.column_stack([ra[~train],dec[~train]])


def run():
    start=monotonic()
    base=signature(Path(__file__),Path(f.__file__),Path(f.sr.__file__),Path(f.sr.__file__).with_suffix('.cpp'),
                   Path(f.vd.__file__),Path(f.cd.__file__),Path('data/checksums.json'))
    lrg=None
    tables=[];support=[]
    seeds=np.random.SeedSequence(38165).spawn(len(f.CAPS))
    for j,cap in enumerate(f.CAPS):
        dest=ROOT/(cap+'.npz')
        key=signature(base,cap)
        if not dest.exists():
            if lrg is None:
                lrg=f.vd.catalog('lrg')
            a=f.catalog(cap)
            tile,rnd=nearby(a,cap,np.random.default_rng(seeds[j]))
            seen,actual=f.counterpart(a,lrg[lrg.north==(cap=='ngc')])
            selected=(tile>0)&(seen==1)
            b=a.assign(ntile=tile,seen=seen)
            b=b[(b.ntile>0)&(b.seen>=0)].reset_index(drop=True)
            ids,dist=f.pairing(b)
            rows=[]
            for k in [1,2,3]:
                keep=selected&(tile==k)
                rows.append(dict(cap=cap,class_id=k,parent=len(a),available=int((tile==k).sum()),
                         counterparts=int(keep.sum()),agreement=np.mean(np.minimum(actual[keep],3)==k),
                         pairs=int(np.sum((dist<=f.RADII['main'])&(b.ntile.values[ids[:,0]]==k)))))
            meta=pd.DataFrame(rows)
            print(meta.to_string(index=False),flush=True)
            arrays,checks=f.reduce(b,ids,dist,cap,rnd)
            write_npz(dest,key=key,checks=pack(checks),support=pack(meta),**arrays)
            del rnd
        with np.load(dest,allow_pickle=False) as z:
            if str(z['key'])!=key:
                raise ValueError('stale foreground sensitivity')
            tables.append(unpack(z['checks']))
            support.append(unpack(z['support']))
        print(cap,dest.stat().st_size,round(monotonic()-start,1),flush=True)
    write_csv(f.vd.OUT/'foreground_depth_balance.csv',pd.concat(tables,ignore_index=True))
    write_csv(f.vd.OUT/'foreground_depth_support.csv',pd.concat(support,ignore_index=True))
    fstats.report(ROOT,'foreground_depth_profiles.csv',primary=False)


if __name__=='__main__':
    run()
