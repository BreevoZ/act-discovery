"""Z8a. Optical and lensing features on an independent grid and on DESI positions."""
from pathlib import Path
from time import monotonic
import json
import numpy as np
import pandas as pd
from . import random_lensing as rl, selection_rings as rings, conditional_data as cd
from .compact import signature, write_npz, write_csv
from .fetch import DATA, raw, sha
from .geometry import ARCMIN

BASE = rl.vd.FOLDER/'compact'/'cmass_prediction'
OUT = rl.vd.OUT
NGRID = 2000000
EDGES = np.array([0,5,10,15,24,36],float)
TAGS = {'elg_high':('elg',1.2,1.6),'lrg_high':('lrg',.9,1.1),'lrg_overlap':('lrg',.45,.68)}
FEATURES = [q+str(j) for q in ('x','plain') for j in range(4)]


def fields(foot):
    names = FEATURES + [k.lower() for k in rl.CHANNELS[foot]]
    return names+[k+'_ctrl' for k in names]


def grid(n=NGRID):
    i = np.arange(n,dtype=float)
    d = pd.DataFrame(dict(ra=(i*180.*(3.-np.sqrt(5.)))%360.,
                          dec=np.rad2deg(np.arcsin(2.*((i+.5)/n)-1.))))
    d = d.loc[np.abs(d.dec)<75.].copy()
    d['block'] = rl.vd.cells(d)
    return d.sort_values('block',kind='stable',ignore_index=True)


def source(tag):
    if tag=='grid':
        return grid()
    name,lo,hi=TAGS[tag]
    pieces=[]
    for cap in rl.CAPS:
        a=rl.sample(name,cap)
        pieces.append(a[(a.z>lo)&(a.z<hi)].copy())
    d=pd.concat(pieces,ignore_index=True)
    return d[d.groupby('block').ra.transform('size')>=300].sort_values(
                       'block',kind='stable',ignore_index=True)


def feature(count):
    # Arrays are weighted and ordinary counts in disjoint sky rings.
    if count.shape[1:]!=(5,2):
        raise ValueError('annuli')
    area=np.diff(np.sin(EDGES*ARCMIN/2.)**2)
    y=count[:,:-1,:]-count[:,-1:,:]*(area[:-1]/area[-1])[None,:,None]
    return np.concatenate([y[:,:,0],y[:,:,1]],axis=1)


def optical(a,w,reference):
    i,j=np.nonzero(w)
    offs=rl.r.g.OFFSET
    ang=a.dec.values
    v=(a.ra.values[i]+offs[j]/(60.*np.cos(np.deg2rad(ang[i]))))%360.
    f=np.empty((len(i),len(FEATURES)))
    density=np.empty(len(a))
    for start in range(0,len(i),180000):
        pos=slice(start,start+180000)
        c=reference.count(v[pos],ang[i[pos]])
        take=(j[pos]==0)
        density[i[pos][take]]=c[take,:,1].sum(axis=1)
        f[pos]=feature(c)
    xp=f[j==0]
    out=np.empty_like(xp)
    for h in range(f.shape[1]):
        out[:,h]=np.bincount(i,weights=f[:,h]*w[i,j],minlength=len(a))
    return out,xp-out,density


def lensing(foot,sky,coords,w):
    n=len(rl.CHANNELS[foot])
    delta=np.empty((len(w),n))
    control=np.empty_like(delta)
    ix=np.flatnonzero(w)
    y=np.zeros_like(w)
    for k,name in enumerate(rl.CHANNELS[foot]):
        if foot=='act':
            code,band=name.split('_')
            v=rl.maps.field(sky[foot],code,band,coords)
        else:
            c,lmax=sky[foot][name]
            v=rl.pr.synth(c,coords,lmax,epsilon=1.e-8)
        y.flat[ix]=v
        delta[:,k]=rl.r.pair(w,y)
        control[:,k]=y[:,0]-delta[:,k]
    return delta,control


def reduce(a,x,density,tag):
    """No fitted coefficients. Store grid scatter or galaxy weighted sums by 6° cell."""
    if len(x)!=len(a) or not np.isfinite(x).all():
        raise ValueError('feature matrix')
    b=a.block.values
    if np.any(np.diff(b)<0):
        raise ValueError('grid not ordered')
    ids=np.r_[0,1+np.flatnonzero(b[1:]!=b[:-1]),len(b)]
    if tag!='grid':
        v,_,active,_=rl.lr.strata(a)
        z=np.column_stack([np.ones(len(a)),a.weight.values,v-1.])
    result=[]
    for l,h in zip(ids[:-1],ids[1:]):
        d=x[l:h]
        if len(d)<300:
            continue
        row=dict(block=b[l],n=h-l,coverage=density[l:h].mean())
        if tag=='grid':
            u=d.mean(axis=0)
            e=d-u
            result.append(dict(**row,mean=u,scatter=e.T@e))
        else:
            wt=z[l:h]
            if abs(wt[:,2].sum())>1.e-7:
                raise ValueError('crossing assignment stratum')
            result.append(dict(**row,exposure=wt.sum(axis=0),active=active[l:h].sum(),sums=wt.T@d))
    return result


def observe(d,sky,foot,tag,reference):
    a,w,where=rl.sightlines(d,foot,sky)
    if w is None:
        return []
    valid=w[:,0]>0
    active=(a.block.map(a[valid].groupby('block').size()).fillna(0)>=300).to_numpy()
    valid=valid & active
    if not valid.any():
        return []
    a=a.loc[valid]
    w=w[valid]
    if not np.all(w[:,0]==1.):
        raise ValueError('invalid pair')
    ix=np.flatnonzero(w)
    coords=where.reshape(-1,w.shape[1],2)
    coords=np.ascontiguousarray(coords[valid].reshape(-1,2)[ix])
    delta,ctrl,density=optical(a,w,reference)
    k,v=lensing(foot,sky,coords,w)
    x=np.column_stack([delta,k,ctrl,v])
    return reduce(a,x,density,tag)


def reference_sample():
    t=cd.spectra('cmass')
    return rings.Counts(t.ra.values,t.dec.values,t.w.values,EDGES)


def dependencies():
    keys=[f'{k}_{cap}' for k in ['cmass','lrg','elg'] for cap in rl.CAPS]
    checks=json.loads((DATA/'checksums.json').read_text())
    for key in keys:
        if sha(raw(key))!=checks[key]['sha256']:
            raise ValueError('catalog digest '+key)
    return signature(Path(__file__),Path(cd.__file__),Path(rings.__file__),
                     Path(rings.__file__).with_suffix('.cpp'),rl.signature_key(),NGRID,EDGES)


def check(table,tag,foot):
    dim=len(fields(foot))
    k=len(table['n'])
    if k==0:
        return
    if (not all(np.isfinite(a).all() for a in table.values()) or
        (table['n']<300).any() or len(np.unique(table['block']))!=k):
        raise ValueError('damaged summaries')
    if tag=='grid':
        m=table['scatter']
        if m.shape!=(k,dim,dim) or table['mean'].shape!=(k,dim):
            raise ValueError('scatter layout')
        np.testing.assert_allclose(m,m.swapaxes(1,2),atol=1.e-10)
        if np.diagonal(m,axis1=1,axis2=2).min()<-1.e-10:
            raise ValueError('negative scatter')
    else:
        np.testing.assert_allclose(table['n'],table['exposure'][:,0])
        np.testing.assert_allclose(0.,table['exposure'][:,2],atol=1.e-7)
        if table['sums'].shape!=(k,3,dim):
            raise ValueError('galaxy layout')


def run():
    start=monotonic()
    key=dependencies()
    rows=[]
    sky=ref=None
    for tag in ['grid',*TAGS]:
        d=source(tag)
        print('CMASS feature candidates',tag,len(d),round(monotonic()-start,1),flush=True)
        for j,batch in enumerate(rl.batches(d)):
            path=BASE/f'{tag}_{j:03d}.npz'
            ident=signature(key,tag,j,*[batch[x].values for x in batch])
            if not path.exists():
                if sky is None:
                    sky=dict(act=rl.maps.release(),external=rl.sp.maps())
                    rl.maps.validate(sky['act'])
                    ref=reference_sample()
                group={}
                for foot in rl.FOOT:
                    records=observe(batch,sky,foot,tag,ref)
                    if records:
                        for k in records[0]:
                            group[foot+'__'+k]=np.array([row[k] for row in records])
                    else:
                        group[foot+'__n']=np.empty(0,dtype=np.int64)
                write_npz(path,ident=ident,**group)
            with np.load(path,allow_pickle=False) as f:
                if str(f['ident'])!=ident:
                    raise ValueError('stale predictor checkpoint')
                for foot in rl.FOOT:
                    t={k.split('__')[1]:f[k] for k in f.files if k.startswith(foot+'__')}
                    check(t,tag,foot)
                    rows.append(dict(tag=tag,footprint=foot,batch=j,candidates=len(batch),
                              selected=t['n'].sum(),cells=len(t['n']),ident=ident))
            print(tag,j,[int(v['selected']) for v in rows[-2:]],round(monotonic()-start,1),flush=True)
    manifest=pd.DataFrame(rows)
    write_csv(OUT/'cmass_manifest.csv',manifest)
    return manifest


def data(manifest,tag,foot):
    parts=[]
    for row in manifest[(manifest.tag==tag)&(manifest.footprint==foot)].itertuples():
        path=BASE/f'{tag}_{row.batch:03d}.npz'
        with np.load(path,allow_pickle=False) as f:
            if str(f['ident'])!=row.ident:
                raise ValueError('batch identity')
            part={k.split('__')[1]:f[k] for k in f.files if k.startswith(foot+'__')}
            check(part,tag,foot)
            if len(part['n']):
                parts.append(part)
    merged={k:np.concatenate([v[k] for v in parts]) for k in parts[0]}
    check(merged,tag,foot)
    return merged


if __name__=='__main__':
    run()
