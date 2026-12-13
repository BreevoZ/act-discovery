"""Z12b. Disjoint-area X-ray prediction and independent-redshift checks."""
from time import monotonic
from pathlib import Path
from dataclasses import dataclass
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from . import width_moments as wm, catalog, coherence as c,coherence_stats as cs
from .geometry import ARCMIN
from .compact import write_npz,signature
from .fetch import raw,sha,DATA

w,cm=wm.w,cs.cm
BASE=w.BASE/'detections'
OUT=w.OUT
PLACES=['north','act','overlap']
VARIANTS=['main','far','one','wide']
REFS=['xray','opt','act']
NORTH={'cmass':61932,'low':24582,'high':33317}


@dataclass
class Sources:
    points: np.ndarray
    z: np.ndarray
    phot: np.ndarray
    score: np.ndarray

    def __post_init__(self):
        if (not np.isfinite(self.z+self.score).all() or
            not all(len(v)==len(self.points) for v in (self.z,self.phot,self.score))):
            raise ValueError('catalog coverage')
        self.tree=cKDTree(self.points)


def catalogs():
    manifest=json.loads((DATA/'checksums.json').read_text())
    for key in REFS:
        if sha(raw(key))!=manifest[key]['sha256']:
            raise ValueError('source file changed')
    with catalog.table('xray') as t,catalog.table('opt') as o:
        idx=catalog.id_match(t['DETUID'],o['DETUID'])
        np.testing.assert_array_equal(o['DETUID'][idx],t['DETUID'])
        x=Sources(c.points(t['RA_XFIT'],t['DEC_XFIT']),t['BEST_Z'].astype(float),
                  o['Z_LAMBDA_CORR'][idx].astype(float),t['EXT_LIKE'].astype(float))
    with catalog.table('act') as t:
        a=Sources(c.points(t['RADeg'],t['decDeg']),t['redshift'].astype(float),
                  np.full(len(t),np.nan),t['fixed_SNR'].astype(float))
    return x,a


def matches(a,ref,act=False):
    """One incidence per selected galaxy, even with several candidate systems."""
    p=c.points(a.ra.values,a.dec.values)
    hits=ref.tree.query_ball_point(p,2.*np.sin(5.*ARCMIN/2),workers=4,return_sorted=True)
    count=np.fromiter(map(len,hits),dtype=np.int64,count=len(hits))
    i=np.repeat(np.arange(len(a)),count)
    j=np.concatenate(hits).astype(np.int64)
    dist=2.*np.arcsin(np.linalg.norm(p[i]-ref.points[j],axis=1)*.5)/ARCMIN
    within=dist<3.
    z=a.z.values[i]
    def hit(k):
        return (np.bincount(i[k],minlength=len(a))>0).astype(float)
    value=dict(any3=hit(within),any1p5=hit(dist<1.5),any5=hit(dist<5.),
               best=hit(within&(np.abs(z-ref.z[j])<.03*(1.+z))))
    value['unmatched_z']=value['any3']-value['best']
    if not act:
        good=np.isfinite(ref.phot[j])&(ref.phot[j]>0)
        value['photo']=hit(within&good&(np.abs(z-ref.phot[j])<.03*(1.+z)))
        value['extent']=hit(within&(ref.score[j]>=10.))
        v=np.zeros(len(a))
        for sign in (-1.,1.):
            ra=a.ra.values+sign/np.cos(np.deg2rad(a.dec.values))
            u=c.points(ra%360.,a.dec.values)
            v+=.5*(ref.tree.query(u,workers=4)[0]<2.*np.sin(3.*ARCMIN/2))
        value['shifted']=v
    return value,i[within],j[within]


def west(d):
    coord=SkyCoord(d.ra.values,d.dec.values,unit='deg').galactic
    return (coord.l.deg>180.)&(np.abs(coord.b.deg)>20.)


def north(tag):
    source=w.tracer(tag)
    r=w.vd.catalog(source)
    l,h=w.LIMITS[tag]
    r=r[(r.z>l)&(r.z<h)]
    a=r[r.dec>25.].copy()
    u=c.C*np.log1p(a.z.values)
    a=a[(u>=c.C*np.log1p(l)+6000.)&(u<=c.C*np.log1p(h)-6000.)]
    a=a[west(a)].copy()
    if len(a)!=NORTH[tag]:
        raise ValueError('precheck mismatch')
    a['block']=w.vd.cells(a)
    a=a[a.groupby('block').id.transform('size')>=300]
    return a.sort_values('block',kind='stable',ignore_index=True),r


def slope(g):
    # Only the linear probability slope. The outcome variance may vanish in a deletion.
    v=cs.residuals(g)
    a=v.swapaxes(-1,-2)@g@v
    return a[...,0,1]/a[...,0,0]


def estimate(v):
    g=v.scatter.sum(axis=0)
    cs.condition(g)
    value=slope(g)
    h=slope(g+1j*1.e-20*v.scatter).imag/1.e-20
    d=slope(g-v.scatter)
    np.testing.assert_allclose(h.sum(),0.,atol=1.e-8)
    if not np.isfinite(d).all():
        raise ValueError('leave-one fit')
    mask=v.n>0
    return cm.Estimate(v.block,mask,mask,['slope'],np.array([value]),h[:,None],d[:,None])


def fits(a,features,out,hit_rows,hit_ids,variant):
    g,f,x=w.controls(a,features,far=variant=='far',wide=variant=='wide')
    k=g[:,2:].sum(axis=1)
    keep=(k==1) if variant=='one' else (k>0)
    fit=wm.gram(g,f,x,np.column_stack(list(out.values())),keep)
    count=fit.data.copy()
    count.update(sources=len(np.unique(hit_ids[keep[hit_rows]])),pairs=keep[hit_rows].sum(),
                 galaxies=len(a),close=k[keep].sum(),wing=f[keep].sum())
    arrays={name:np.asarray(value) for name,value in count.items()}
    p=len(fit.order)
    h,d,b,sign=[],[],[],[]
    for j,name in enumerate(out):
        ix=list(range(p+1))+[p+1+j]
        v=cs.View(fit.blocks,fit.n,fit.variance[:,ix][:,:,ix])
        e=estimate(v)
        h.append(e.score[:,0])
        d.append(e.deleted[:,0])
        b.append(e.value[0])
        sign.append(cs.sign_check(v,seed=802692) if name in ['any3','shifted'] else np.nan)
    arrays.update(block=fit.blocks,n=fit.n,fields=np.asarray(list(out)),score=np.column_stack(h),
                  deleted=np.column_stack(d),value=np.array(b),sign=np.array(sign),
                  incidences=np.array([v[keep].sum() for v in out.values()]))
    return arrays


def decode(t):
    b,n=t['block'],t['n']
    names=t['fields'].tolist()
    h,v,d=t['score'],t['value'],t['deleted']
    if (v.shape!=(len(names),) or h.shape!=(len(b),len(names)) or d.shape!=h.shape or
        not np.isfinite(h+d).all() or not np.isfinite(v).all() or np.any(np.diff(b)<=0) or
        n.sum()!=t['centers'] or t['incidences'][0]>t['pairs'] or t['sources']>t['pairs']):
        raise ValueError('bad X-ray regression')
    e=cm.Estimate(b,n>0,n>0,names,v,h,d)
    return e,n,t['incidences'],t['sign'],{k:a.item() for k,a in t.items() if a.ndim==0}


def load(path,key):
    with np.load(path,allow_pickle=False) as z:
        t={k:z[k] for k in z.files if k not in ['ident','digest']}
        if str(z['ident'])!=key or str(z['digest'])!=signature(*t.values()):
            raise ValueError('X-ray checkpoint mismatch')
    return decode(t)


def run():
    start=monotonic()
    key=signature(Path(__file__),Path(wm.__file__),Path(cs.__file__),Path(catalog.__file__),
                  *(raw(src) for src in REFS),DATA/'checksums.json')
    data={}
    sky=None
    for tag in w.LIMITS:
        token=signature(key,w.key(tag))
        for place in PLACES:
            need=True
            for variant in (VARIANTS if place=='north' else ['main']):
                ident=signature(token,place,variant)
                dest=BASE/f'{tag}_{place}_{variant}.npz'
                if not dest.exists():
                    if need:
                        if sky is None:
                            sky=catalogs()
                        if place=='north':
                            a,r=north(tag)
                        else:
                            a,r,_=w.population(tag)
                            if a.dec.max()>=20.:
                                raise ValueError('disjoint declination check')
                            if place=='overlap':
                                a=a[west(a)].reset_index(drop=True)
                        counts=w.Neighbors(r).count(a)
                        del r
                        matched=matches(a,sky[int(place=='act')],place=='act')
                        need=False
                    t=fits(a,counts,*matched,variant)
                    decode(t)
                    write_npz(dest,ident=ident,digest=signature(*t.values()),**t)
                e=load(dest,ident)
                if place=='act':
                    with np.load(w.BASE/f'{tag}_main.npz',allow_pickle=False) as z:
                        for name in ['eligible','centers','groups','active','ss','close','wing']:
                            np.testing.assert_allclose(z[name],e[-1][name],atol=2.e-10)
                data[tag,place,variant]=e
                print(tag,place,variant,int(e[1].sum()),len(e[1]),round(monotonic()-start,1),flush=True)
            if not need:
                del a,counts,matched
    return data


if __name__=='__main__':
    run()
