"""W3e. Repeat with different redshift ranges and survey samples on fixed geographic masses."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .proximity_pairs import measure,setup,concat,atomic,FOLDER,native,SETS,optical
from .proximity_stats import project,read,ratio_stats,INTERVALS,OUT,SCALES,FILTERS,KEYS
from .edge_classes import decorate
from .edge_class_stats import describe
from .tracer_pair import reweight
from .edge_robust import diff,covariance

CUT=[.001,.002,.005,.01,.02,.05]


def variants(c,tag):
    pivot=.94 if tag=='desi' else .8
    yield 'lower',[d.z.values<pivot for d in c]
    yield 'upper',[d.z.values>=pivot for d in c]
    if tag=='desi':
        yield 'common_z',[d.z.values<1. for d in c]
        yield 'deep',[d.deep.values for d in c]
        yield 'shallow',[~d.deep.values for d in c]
    else:
        yes=np.ones(len(c[1]),bool)
        yield 'footprint',[c[0].simple.values==0,yes]
        yield 'new_red',[c[0].kind.values==0,yes]


def subset(c,cut,tag,z0,blocks,minimum=250):
    v=[x.loc[k].copy().reset_index(drop=True) for x,k in zip(c,cut)]
    lo,hi=SETS[tag][2:]
    grid=np.arange(round(100*lo),round(100*hi)+1,2)/100.
    for label in ['balanced','raw']:
        _,w,_=reweight(v if label=='balanced' else [d.assign(w=1.) for d in v],grid,z0)
        for d,y in zip(v,w):
            d[label]=y[:,0]
    groups=[d.groupby('region').indices for d in v]
    n=np.array([[len(idx.get(b,[])) for idx in groups] for b in blocks])
    keep=np.flatnonzero(n.min(axis=1)>=minimum)
    def work(k):
        g=[d.iloc[i[blocks[k]]] for d,i in zip(v,groups)]
        if any(d.balanced.sum()==0. for d in g):
            return None
        f=measure(g)
        if np.max(abs(f['gram']@(f['cov']@FILTERS)-FILTERS))>2.e-9:
            return None
        return f
    vals=[]
    use=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for k,y in zip(keep,pool.map(work,keep)):
            if y is not None:
                vals.append(y)
                use.append(k)
    return np.array(use,int),concat(vals) if vals else None,n


def run(a,tag):
    start=monotonic()
    native()
    q,c,z0=setup(a,tag,decorate=decorate)
    base=read(tag)
    pooled=[project(base,j)[0] for j in range(2)]
    rows=[]
    for case,cut in variants(c,tag):
        ok,f,count=subset(c,cut,tag,z0,base['block'])
        print(tag,case,len(ok),round(monotonic()-start,1),flush=True)
        info=dict(survey=tag,case=case,red=count[ok,0].sum(),elg=count[ok,1].sum(),
                  supported=len(ok),rejected=len(base['n'])-len(ok))
        if len(ok)<10:
            rows.append(dict(**info,status='limited'))
            continue
        n=base['n'][ok]
        archive={}
        for j,weight in enumerate(['main','raw']):
            z,_=project(f,j)
            archive[weight]=z
            for high in CUT:
                k=INTERVALS.index((0.,high))
                ix=[SCALES.index(t) for t in KEYS[tag]]
                row=dict(**info,weight=weight,high=high,**describe(z[:,0,k,:],n))
                try:
                    r,h=diff(z[:,ix,k,:],n)
                    s,v=diff(pooled[j][ok][:,ix,k,:],n)
                    row.update(**r,original=s['gap'],original_se=s['se'],change=r['gap']-s['gap'],
                               change_se=np.sqrt(covariance(h-v)),status='ok')
                except ValueError:
                    row.update(status='nonpositive')
                rows.append(row)
        atomic(FOLDER/f'proximity_{tag}_{case}.npz',n=n,block=base['block'][ok],
               scales=SCALES,intervals=np.array(INTERVALS),**archive)
    return rows


if __name__=='__main__':
    a=optical()
    f=pd.DataFrame(r for t in SETS for r in run(a,t))
    f.to_csv(OUT/'proximity_cuts.csv',index=False,float_format='%.12g')
    print(f[(f.high==.01)&(f.weight=='main')][['survey','case','supported','gap','se','change','change_se']].round(4).to_string(index=False))
