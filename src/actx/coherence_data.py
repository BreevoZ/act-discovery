"""Z11. Reduce matched grid, convergence and aperture measurements to compact moments."""
from time import monotonic
from contextlib import ExitStack
from pathlib import Path
import json
import numpy as np
import pandas as pd
from . import coherence as c, cmass_moments as cm, velocity_aperture as va
from . import cap_mask,transfer_weight
from .compact import write_npz,signature,write_csv
from .fetch import DATA,raw,sha

cg,rl=cm.cg,cm.cg.rl
BASE=rl.vd.FOLDER/'compact'/'coherence'
OUT=cg.OUT
RADIUS=np.array([3.,6.,10.])
PLACES=['act','external','gas','clear']
MKEYS=['mask4','inpaint4','sources4',*va.COLUMNS]


def fields(place):
    if place in rl.FOOT:
        f=[q.lower() for q in rl.CHANNELS[place]]
        return f+[q+'_ctrl' for q in f]
    return [f'{name}_{int(r)}' for r in RADIUS for name in va.COLUMNS]


def acquire(table,foot,sky,d):
    eligible=cm.mask(table,'main')
    cells=table['block'][eligible]
    a,w,where=rl.sightlines(d.loc[d.block.isin(cells)],foot,sky)
    valid=w[:,0]>0
    centers=a.loc[valid]
    np.testing.assert_array_equal(np.unique(centers.block),cells)
    np.testing.assert_array_equal(centers.groupby('block',sort=True).size(),table['n'][eligible])
    w=w[valid]
    coords=np.ascontiguousarray(where.reshape(-1,w.shape[1],2)[valid].reshape(-1,2)[np.flatnonzero(w)])
    return centers,w,coords


def verify_earlier(table,foot,centers,counts,y):
    # Z8 stored the paired and control fields, and no individual sky positions.
    e=cm.mask(table,'main')
    columns=len(cg.fields(foot))//2
    h=np.eye(columns)
    mat=np.concatenate([h,h])
    a=c.original(counts)
    f=np.c_[a,y[:,:columns-8]]
    limits=np.r_[0,table['n'][e].cumsum()]
    means=np.add.reduceat(f,limits[:-1],axis=0)/np.diff(limits)[:,None]
    np.testing.assert_allclose(means,table['mean'][e]@mat,rtol=1.e-8,atol=2.e-9)
    reference=mat.T@table['scatter'][e]@mat
    v=[]
    for j,(l,r) in enumerate(zip(limits[:-1],limits[1:])):
        if (centers.block.values[l:r]!=table['block'][e][j]).any():
            raise ValueError('centers reordered')
        g=f[l:r]-means[j]
        v.append(g.T@g)
    np.testing.assert_allclose(v,reference,rtol=2.e-8,atol=4.e-6)
    control=y[:,columns-8:]
    a=np.add.reduceat(control,limits[:-1],axis=0)/np.diff(limits)[:,None]
    np.testing.assert_allclose(a,table['mean'][e,columns+8:],rtol=1.e-8,atol=2.e-9)
    density=np.add.reduceat(counts[:,:7].sum(axis=1),limits[:-1])/np.diff(limits)
    np.testing.assert_allclose(table['coverage'][e],density,atol=1.e-12)
    return np.max(np.abs(np.asarray(v)-reference))


def verified_inputs():
    index=json.loads((DATA/'checksums.json').read_text())
    for name in MKEYS:
        if sha(raw(name))!=index[name]['sha256']:
            raise ValueError('raw file checksum '+name)


def cleared(centers):
    ok=np.ones(len(centers),bool)
    strict=ok.copy()
    for name in MKEYS[:3]:
        h,t=rl.vd.grid(name)
        broad=rl.vd.check(h,t,centers,15.)
        strict&=broad
        ok&=broad if name=='mask4' else rl.vd.check(h,t,centers,3.7)
        del t
    if np.any(strict&~ok):
        raise ValueError('clearance order')
    return ok,strict


def thermal(centers,ok):
    ra,dec=centers.ra.values,centers.dec.values
    ids=np.flatnonzero(ok)
    order=ids[np.argsort(dec[ids],kind='stable')]
    y=np.empty((len(ra),len(RADIUS),len(va.COLUMNS)))
    y.fill(np.nan)
    errors=[]
    with ExitStack() as stack:
        h,im,units=va.maps(stack)
        for i in range(0,len(order),18000):
            idx=order[i:i+18000]
            f,err=va.integrate(h,im,ra[idx],dec[idx],radii=RADIUS)
            y[idx]=f*units
            errors.append(err)
        check=order[np.linspace(0,len(order)-1,min(len(order),2048)).astype(int)]
        high,err=va.integrate(h,im,ra[check],dec[check],radii=RADIUS,ng=4*va.NG)
        delta=y[check]-high*units
    rms=np.sqrt(np.mean(delta**2,axis=0))
    relative=rms/np.std(y[check],axis=0)
    stats=dict(max_area=np.max(errors),fine_area=np.max(err),
               max_relative_rms=relative.max(),checked=len(check))
    if not np.isfinite(relative).all() or relative.max()>.002:
        raise ValueError(('pixel integration',stats))
    return y.reshape(len(ra),-1),stats


def pack(centers,table,n,x,y,ok):
    t=c.moments(centers.block.values,n,x,y,ok)
    ix=np.searchsorted(table['block'],t['block'])
    np.testing.assert_array_equal(table['block'][ix],t['block'])
    t['cover']=table['coverage'][ix]
    t['original']=np.array([len(centers),ok.sum()])
    return t


def check(t,place):
    p=len(fields(place))+len(c.NAMES)
    shape=(len(t['block']),p,p)
    if (not all(np.isfinite(v).all() for v in t.values()) or
        not np.all(np.diff(t['block'])>0) or (t['cover']<30.).any() or
        np.any(t['n']<t['small_n']) or np.any(t['active']>t['n'])):
        raise ValueError('damaged association summary')
    for key in ['scatter','small']:
        g=t[key]
        if g.shape!=shape or np.min(np.linalg.eigvalsh(g))<-1.e-7:
            raise ValueError('invalid scatter')
        np.testing.assert_allclose(g,g.swapaxes(1,2),atol=1.e-10)


def read(path,key,place):
    with np.load(path,allow_pickle=False) as z:
        t={k:z[k] for k in z.files if k not in ('ident','digest')}
        if str(z['ident'])!=key or str(z['digest'])!=signature(*t.values()):
            raise ValueError('inconsistent association checkpoint '+str(path))
    check(t,place)
    return t


def store(path,key,place,t):
    t={k:np.asarray(v) for k,v in t.items()}
    check(t,place)
    write_npz(path,ident=key,digest=signature(*t.values()),**t)


def dependencies():
    modules=[c,cm,cg,va,cap_mask,transfer_weight]
    return signature(Path(__file__),*(Path(m.__file__) for m in modules),
        *(Path(m.__file__).with_suffix('.cpp') for m in [c,va]),rl.signature_key(),
        OUT/'cmass_manifest.csv',RADIUS)


def run():
    start=monotonic()
    key=dependencies()
    result={}
    manifest=pd.read_csv(OUT/'cmass_manifest.csv')
    sample=d=None
    for foot in rl.FOOT:
        table=cg.data(manifest,'grid',foot)
        roles=['act','gas','clear'] if foot=='act' else ['external']
        paths={p:BASE/(p+'.npz') for p in roles}
        keys={p:signature(key,p,*table.values()) for p in roles}
        missing=[p for p in roles if not paths[p].exists()]
        if missing:
            if sample is None:
                cg.dependencies()
                sample=c.Sample(cg.cd.spectra('cmass'))
                d=cg.grid()
            if foot=='act':
                a=rl.maps.release() if foot in missing else transfer_weight.mask_only()
                if foot in missing:
                    rl.maps.validate(a)
                sky={foot:a}
                del a
            else:
                sky={foot:rl.sp.maps()}
            centers,w,coords=acquire(table,foot,sky,d)
            counts=sample.count(centers)
            n,x=c.observations(counts)
            print(foot,len(centers),'grid/optical',round(monotonic()-start,2),flush=True)
            if foot in missing:
                delta,ctrl=cg.lensing(foot,sky,coords,w)
                y=np.c_[delta+ctrl,ctrl]
                discrepancy=verify_earlier(table,foot,centers,counts,y)
                print(foot,'Z8 max error',discrepancy,round(monotonic()-start,2),flush=True)
                t=pack(centers,table,n,x,y,np.ones(len(n),bool))
                store(paths[foot],keys[foot],foot,dict(t,z8_error=discrepancy))
            del sky,w,coords,counts
            if set(missing)&{'gas','clear'}:
                verified_inputs()
                ok,strict=cleared(centers)
                print('clear',ok.sum(),strict.sum(),round(monotonic()-start,2),flush=True)
                y,stats=thermal(centers,ok)
                print('integration',stats,round(monotonic()-start,2),flush=True)
                for place,keep in [('gas',ok),('clear',strict)]:
                    if place in missing:
                        t=pack(centers,table,n,x,y,keep)
                        store(paths[place],keys[place],place,dict(t,**stats))
        for p in roles:
            t=read(paths[p],keys[p],p)
            result[p]=t
            print(p,t['n'].sum(),len(t['block']),round(monotonic()-start,2),flush=True)
    return result


def audit(items):
    rows=[]
    for place,t in items.items():
        rows.append(dict(footprint=place,grid=t['original'][0],valid=t['original'][1],
            blocks=len(t['block']),n=t['n'].sum(),strata=t['groups'].sum(),support=t['active'].sum(),
            mean_count=t['gals'].sum()/t['n'].sum(),max_count=t['peak'].max(),
            mean_score=t['companions'].sum()/t['n'].sum(),pair_incidence=round(t['pairs'].sum()),
            small=t['small_n'].sum(),**{k:v.item() for k,v in t.items() if not v.ndim}))
    write_csv(OUT/'coherence_sample.csv',pd.DataFrame(rows))


if __name__=='__main__':
    audit(run())
