"""Centroid quality cuts, occupancy and measured ACT apertures for Z13."""
from contextlib import ExitStack
from time import monotonic
from pathlib import Path
import json
import numpy as np
import pandas as pd
from . import quartet as q, companion_width as w, cap_mask, geometry, conditional_data
from . import velocity_data as vd,velocity_aperture as va
from .fetch import DATA,sha,raw
from .compact import signature,write_npz,write_csv

RADII=np.array([2.1,3.,4.5])
MASKS=['mask4','inpaint4','sources4']
BASE=vd.FOLDER/'compact'/'quartet'
OUT=w.OUT


def sample(tag,aperture=False):
    source=w.tracer(tag)
    a=vd.sample(source)
    lo,hi=w.LIMITS[tag]
    j=(a.z>lo)&(a.z<hi)
    y=va.read(source,a)[j.values,1,2] if aperture else None
    if aperture and (va.RADII[1]!=2.1 or va.COLUMNS[2]!='y4'):
        raise ValueError('Z1 order')
    return a.loc[j].reset_index(drop=True),y


def path(tag):
    return BASE/(tag+'.npz')


def source_key(source):
    return signature(vd.path(source),va.path(source))


def keys(tags):
    src={source:source_key(source) for source in sorted(set(map(w.tracer,tags)))}
    modules=[q,vd,va,cap_mask,geometry,conditional_data]
    key=signature(Path(__file__),*[Path(m.__file__) for m in modules],
                  Path(va.__file__).with_suffix('.cpp'),DATA/'checksums.json',
                  DATA/'sources.json',RADII,va.COLUMNS,MASKS)
    return {tag:signature(key,tag,w.LIMITS[tag],src[w.tracer(tag)]) for tag in tags}


def verify(tags):
    checks=json.loads((DATA/'checksums.json').read_text())
    surveys={w.tracer(t) for t in tags}
    files=MASKS+va.COLUMNS+[s+'_'+x for s in sorted(surveys) for x in ('ngc','sgc')]
    for name in files:
        if sha(raw(name))!=checks[name]['sha256']:
            raise ValueError('input mismatch '+name)
    return len(files)


def find(tag):
    a,_=sample(tag)
    x,v=q.sphere(a)
    row=q.cliques(x,v,q.C*np.log1p(w.LIMITS[tag]))
    if not len(row):
        raise ValueError('no candidates')
    avg,r=q.means(v[row])
    y,_,_=q.geometry(x[row])
    ra,dec=q.coordinates(y)
    return dict(row=row,xyz=y,avg=avg,ra=ra,dec=dec)


def mask(allpos):
    """Read each mask just once. A center with stricter clearance must pass both cuts."""
    allsky=pd.concat([pd.DataFrame(dict(ra=p['ra'],dec=p['dec'])) for p in allpos.values()],
                     ignore_index=True)
    ids=np.cumsum([0]+[len(p['ra']) for p in allpos.values()])
    accept=np.ones((len(allsky),3),bool)
    strict=np.ones(len(allsky),bool)
    for j,name in enumerate(MASKS):
        h,t=vd.grid(name)
        wide=vd.check(h,t,allsky,9.5)
        strict&=wide
        accept[:,j]=wide if j==0 else vd.check(h,t,allsky,7.)
        del t
    ok=accept.all(axis=1)
    if np.any(strict&~ok):
        raise ValueError('inconsistent centroid masks')
    for (tag,p),lo,hi in zip(allpos.items(),ids[:-1],ids[1:]):
        good=ok[lo:hi]
        for name in list(p):
            p[name]=p[name][good]
        p['strict']=strict[lo:hi][good]
        p['cut']=np.r_[hi-lo,accept[lo:hi].sum(axis=0),good.sum(),p['strict'].sum()]


def count(tag,p):
    source=w.tracer(tag)
    a=vd.catalog(source)
    lo,hi=w.LIMITS[tag]
    a=a[(a.z>lo)&(a.z<hi)]
    x,v=q.sphere(a)
    env=q.environment(p['xyz'],p['avg'],x,v)
    if (env[:,1]<4).any() or (env[:,0]<env[:,1]).any():
        raise ValueError('incomplete centroid counts')
    return env


def measure(p):
    ra,dec=p['ra'],p['dec']
    order=np.argsort(dec,kind='stable')
    y=np.empty((len(ra),len(RADII),len(va.COLUMNS)))
    error=[]
    with ExitStack() as stack:
        h,im,units=va.maps(stack)
        for i in range(0,len(y),12000):
            ix=order[i:i+12000]
            out,err=va.integrate(h,im,ra[ix],dec[ix],radii=RADII)
            y[ix]=out*units
            error.append(err)
        check=order[np.linspace(0,len(y)-1,min(len(y),2400)).astype(int)]
        ref,high=va.integrate(h,im,ra[check],dec[check],radii=RADII,ng=va.NG*4)
    return dict(phot=y,area=np.max(error,axis=0),ref_area=high,check=check,delta=y[check]-ref*units)


def validate(t):
    i=t['row']
    n=len(i)
    a,b,c,d,e,f=t['cut']
    if (i.shape!=(n,4) or n<1 or n!=e or np.any(np.diff(i,axis=1)<=0) or i.min()<0 or
        len(np.unique(i,axis=0))!=n or min(b,c,d)<n or max(b,c,d)>a or
        t['strict'].shape!=(n,) or f!=t['strict'].sum() or
        t['phot'].shape!=(n,3,4) or t['env'].shape!=(n,2) or
        np.any(t['env'][:,0]<t['env'][:,1]) or t['env'].min()<4 or
        any(not np.isfinite(x).all() for x in t.values()) or
        t['check'].min()<0 or t['check'].max()>=n or
        t['delta'].shape!=(len(t['check']),3,4)):
        raise ValueError('invalid quartet file')


def read(tag,key):
    with np.load(path(tag),allow_pickle=False) as a:
        t={k:a[k] for k in a.files if k not in ('ident','digest')}
        if str(a['ident'])!=key or str(a['digest'])!=signature(*t.values()):
            raise ValueError('stale or corrupt quartet file')
    validate(t)
    return t


def report(tag,t,key):
    cut=t['cut']
    stamp=signature(*t.values())
    for i,r in enumerate(RADII):
        for j,k in enumerate(va.COLUMNS):
            y=t['phot'][:,i,j]
            change=t['delta'][:,i,j]
            yield dict(tag=tag,radius=r,channel=k,candidates=cut[0],passes_mask=cut[1],
                       passes_inpaint=cut[2],passes_sources=cut[3],kept=cut[4],strict=cut[5],
                       n_check=len(change),mean=y.mean(),sd=y.std(),shift=change.mean(),
                       rms=np.sqrt(np.mean(change**2)),peak=np.max(np.abs(change)),
                       area=max(t['area'][i],t['area'][i+len(RADII)]),ident=key,
                       digest=stamp)


def run():
    start=monotonic()
    dep=keys(w.LIMITS)
    missing=[tag for tag in dep if not path(tag).exists()]
    def info(*args):
        print(*args,round(monotonic()-start,1),flush=True)
    if missing:
        info('verified raw inputs',verify(missing))
        pos={tag:find(tag) for tag in missing}
        info('candidates',*[len(v['row']) for v in pos.values()])
        mask(pos)
        for tag,p in pos.items():
            info(tag,p['cut'])
            env=count(tag,p)
            t=dict(row=p['row'],cut=p['cut'],strict=p['strict'],env=env,**measure(p))
            validate(t)
            write_npz(path(tag),ident=dep[tag],digest=signature(*t.values()),**t)
            del t
            info('saved',tag)
    out=[]
    for tag,key in dep.items():
        t=read(tag,key)
        out.extend(report(tag,t,key))
        info('verified',tag,t['cut'])
    table=pd.DataFrame(out)
    write_csv(OUT/'quartet_photometry.csv',table)
    print(table.loc[(table.radius==4.5)&(table.channel=='y4'),['tag','kept','mean','sd','shift','rms','peak']])


if __name__=='__main__':
    run()
