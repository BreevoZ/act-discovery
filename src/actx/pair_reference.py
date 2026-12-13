"""Z16. Angular reference of LRG randoms under the data selection, with per-cell weights."""
from time import monotonic
from pathlib import Path
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from . import pair_geometry as pg,disjoint_data as d,cap_mask,geometry,conditional_data as cd
from . import measure
from .fetch import raw,DATA,sha
from .compact import signature,write_npz

vd=d.vd
BASE=vd.FOLDER/'compact'/'pair_reference'
RANDOMS=['lrg_ngc_random','lrg_sgc_random']
LAYERS=['survey','flat','unit']
SEED=608421
RATE=.12


def check_inputs(names):
    meta=json.loads((DATA/'checksums.json').read_text())
    for name in names:
        if sha(raw(name))!=meta[name]['sha256']:
            raise ValueError('source mismatch '+name)


def version():
    modules=[pg,vd,cap_mask,geometry,cd,d.q,d,measure]
    return signature(Path(__file__),*[Path(m.__file__) for m in modules],
           Path(pg.__file__).with_suffix('.cpp'),DATA/'checksums.json',
           DATA/'sources.json',SEED,RATE)


def cached(path,key,builder):
    """Fail on stale or corrupt existing files. No large random or galaxy tuple lists."""
    if path.is_symlink():
        raise ValueError('symlinked summary')
    if not path.exists():
        record={k:np.asarray(v) for k,v in builder().items()}
        write_npz(path,version=key,digest=signature(*record.values()),**record)
    with np.load(path,allow_pickle=False) as z:
        a={k:z[k] for k in z.files if k not in ('version','digest')}
        if str(z['version'])!=key or signature(*a.values())!=str(z['digest']):
            raise ValueError('summary mismatch '+path.name)
    return a


def randoms():
    check_inputs(RANDOMS)
    rng=np.random.default_rng(SEED)
    frames=[]
    for name in RANDOMS:
        with fits.open(raw(name),memmap=True) as hdul:
            t=hdul[1].data
            i=np.flatnonzero(rng.random(len(t))<RATE)
            z=t['Z'][i]
            j=i[(z>.4)&(z<1.1)&(t['WEIGHT'][i]>0.)]
            tile=t['NTILE'][j].astype(int)
            level=2*(np.minimum(tile,3)-1)+(t['FRAC_TLOBS_TILES'][j]>=.9)
            frames.append(pd.DataFrame(dict(ra=t['RA'][j].astype(float),
                      dec=t['DEC'][j].astype(float),level=level)))
    a=pd.concat(frames,ignore_index=True)
    if not np.isfinite(a.values).all() or a.level.min()<0:
        raise ValueError('random input')
    a['block']=vd.cells(a)
    return a


def checked_mask(a):
    ident=signature(version(),a.ra.values,a.dec.values)
    def build():
        check_inputs(d.d.MASKS)
        k=np.ones(len(a),bool)
        for name in d.d.MASKS:
            h,g=vd.grid(name)
            radius=vd.WIDE if name=='mask4' else vd.RADIUS
            k[k]=vd.check(h,g,a.loc[k],radius)
            del g
            print('mask',name,k.sum(),flush=True)
        return dict(n=len(a),bits=np.packbits(k))
    archive=cached(BASE/'random_center.npz',ident,build)
    if archive['n']!=len(a) or len(archive['bits'])!=(len(a)+7)//8:
        raise ValueError('sample')
    return np.unpackbits(archive['bits'],count=len(a)).astype(bool)


def classes(a):
    z=(np.minimum(a.tile.values%10,3)-1)*2+(a.kind.values-a.tile.values==20)
    if np.any(z<0) or np.any(z>5):
        raise ValueError('class')
    return z


def depth_weights(data,rnd):
    if not len(rnd) or not len(data) or min(data)<0 or min(rnd)<0 or max(data)>5 or max(rnd)>5:
        raise ValueError('invalid region')
    a=np.bincount(data,minlength=6)
    b=np.bincount(rnd,minlength=6)
    ratio=len(data)/len(rnd)
    w=(a+100.*ratio)/(b+100.)
    u=w[rnd]
    u*=len(data)/u.sum()
    out=np.column_stack([u,np.full(len(rnd),ratio),np.ones(len(rnd))])
    np.testing.assert_allclose(out.sum(axis=0),[len(data),len(data),len(rnd)])
    return out,np.column_stack([a,b,np.bincount(rnd,weights=u,minlength=6)])


def collect(galaxy,rnd):
    b=np.unique(galaxy.block.values)
    values=[]
    rg=rnd.groupby('block').indices
    gg=galaxy.groupby('block').indices
    if any(k not in rg for k in b):
        raise ValueError('randoms missing a data region')
    x=d.q.points(rnd.ra.values,rnd.dec.values)
    level=classes(galaxy)
    for k in b:
        ii=rg[k]
        wt,depth=depth_weights(level[gg[k]],rnd.level.values[ii])
        z=pg.Edges.make(x[ii]).accumulate(wt)
        values.append(dict(angular=z['angular'],pairs=z['pairs'],count=z['count'],depth=depth,
                           peak=wt.max(axis=0)))
    return dict(block=b,**{k:np.stack([v[k] for v in values]) for k in values[0]})


def reference(galaxy,tag='high',place='act'):
    if tag not in ('low','high') or place not in ('act','north'):
        raise ValueError('area')
    ident=signature(version(),tag,place,galaxy.id.values,galaxy.block.values,classes(galaxy))
    def build():
        a=randoms()
        if place=='act':
            use=checked_mask(a)
        else:
            use=a.dec>25.
        keep=a.loc[use & a.block.isin(galaxy.block)].reset_index(drop=True)
        return collect(galaxy,keep)
    result=cached(BASE/f'{place}_{tag}.npz',ident,build)
    b,size=np.unique(galaxy.block,return_counts=True)
    np.testing.assert_array_equal(result['block'],b)
    np.testing.assert_allclose(result['depth'].sum(axis=1)[:,[0,2]],np.column_stack([size,size]))
    if not (result['pairs']>0).all() or not (result['count'][:,0]>0).all():
        raise ValueError('inadequate random region')
    print('randoms',place,tag,len(b),'centers',result['depth'][:,:,1].sum(),
          'quartets',result['count'][:,0].sum(),'weight max',result['peak'][:,0].max(),
          'uncovered',result['depth'][:,:,0][result['depth'][:,:,1]==0].sum(),flush=True)
    return result


if __name__=='__main__':
    start=monotonic()
    reference(d.d.sample('high')[0])
    print('seconds',round(monotonic()-start,1))
