"""Geographic uncertainty and registered families for quartet means and slopes."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import quartet_fit as f,cluster_partition as cp
from .compact import write_csv
from .inference import holm

d,cm=f.d,f.cm
TARGET=[f.Y,'act',f.T]
SIZES=dict(pairing=3,shape=3,pressure=3,clusters=3,shape_response=6,temperature=6)
SEED=805742


def family(variant,model,mark,quantity):
    if variant=='main':
        if model=='mean':
            if quantity=='A':
                return 'pairing'
            if quantity=='H':
                return 'shape'
        elif model=='full' and quantity in TARGET:
            if quantity==f.T:
                return 'temperature'
            if mark=='H':
                return 'shape_response'
            if mark=='A':
                return 'pressure' if quantity==f.Y else 'clusters'
    return 'diagnostic'


def signs(null,seed=SEED,draws=65535):
    rng=np.random.default_rng(seed)
    cutoff=abs(null.sum(axis=0))*(1.-1.e-12)
    count=np.zeros(len(cutoff),int)
    for start in range(0,draws,1024):
        s=rng.integers(0,2,(min(1024,draws-start),len(null)),dtype=np.int8)
        count+=(np.abs((2*s-1)@null)>=cutoff).sum(axis=0)
    return (count+1.)/(draws+1.)


def put(tables,keys,e,null,leverage):
    main=keys['variant']=='main'
    keep=f.MARKS if keys['model']=='mean' else TARGET
    stable=[k for k in keep if k in e.names]
    detail=main and keys['model']!='strata'
    ids=[e.names.index(k) for k in stable]
    ps=signs(null[:,ids]) if detail else np.full(len(ids),np.nan)
    sig=dict(zip(stable,ps))
    for row in cm.describe(e,keys):
        k=row['quantity']
        name=family(keys['variant'],keys['model'],keys['mark'],k)
        tables['values'].append(dict(**row,family=name,sign_p=sig.get(k,np.nan)))
    if detail:
        tables['geography'].extend(cm.describe(e.subset(stable),keys,True))
        for i,b in enumerate(e.block):
            row=dict(**keys,block=b,leverage=leverage[i])
            for k,j in zip(stable,ids):
                for label,mat in [('score',e.score),('deleted',e.deleted),('null',null)]:
                    row[label+'_'+k]=mat[i,j]
            tables['regions'].append(row)


def evaluate(tables,t,row,tag,variant):
    sel=f.subset(t,variant)
    a=t[sel]
    w=a.density.to_numpy() if variant!='equal' else np.ones(len(a))
    key=dict(tag=tag,variant=variant)
    counts=dict(**key,**f.metadata(a,row[sel],w))
    tables['counts'].append(counts)
    if a.block.nunique()<6:
        counts['skip']='fewer than six cells'
        return
    e,z,m=f.location(a.block.values,w,a[f.MARKS].to_numpy(),f.MARKS)
    counts.update(cells=len(e.block),largest=m.max()/m.sum(),eff_cells=m.sum()**2/(m@m))
    put(tables,dict(**key,model='mean',mark='none'),e,z,m/m.sum())
    if variant in ('within','away','thirdH1','thirdH2','thirdH3'):
        return
    output=[k for k in f.DEPEND if a[k].max()>a[k].min()]
    counts['constant']=' '.join(k for k in f.DEPEND if k not in output)
    features=['A','H']
    try:
        moment=f.moments(f.group(a,variant),w,a[f.CONTROLS].to_numpy(),
                         a[features].to_numpy(),a[output].to_numpy(),f.CONTROLS,features,output)
    except f.Sparse as exc:
        counts['skip']=str(exc)
        return
    counts.update(moment.meta)
    for mark in features:
        for model in (['full','strata'] if variant=='main' else ['full']):
            specs=dict(**key,model=model,mark=mark)
            try:
                e,z,lev,diag=moment.solve(mark,model=='full')
            except f.Sparse as exc:
                counts['skip_'+mark+'_'+model]=str(exc)
                continue
            if model=='full':
                counts.update({mark+'_'+k:v for k,v in diag.items()})
            put(tables,specs,e,z,lev)


def adjust(values):
    t=pd.DataFrame(values)
    t['tail']=np.nan
    t['adjusted']=np.nan
    for name,n in SIZES.items():
        take=t.family==name
        if take.sum()>n:
            raise ValueError('oversized family')
        v=t.loc[take]
        raw=student.sf(v.t,v.df) if name=='pairing' else v.p.to_numpy()
        t.loc[take,'tail']=raw
        x=np.ones(n)
        x[:len(v)]=np.where(np.isfinite(raw),raw,1.)
        t.loc[take,'adjusted']=holm(x)[:len(v)]
        if len(v)<n:
            print('incomplete family',name,len(v),n)
    return t


def run():
    tables={k:[] for k in ['counts','values','geography','regions']}
    cat=cp.Catalogs.read()
    for tag,key in d.keys(d.w.LIMITS).items():
        t,row=f.observation(tag,d.read(tag,key),cat)
        for variant in f.VARIANTS:
            evaluate(tables,t,row,tag,variant)
        print(tag,len(t),len(np.unique(row)),flush=True)
    v=adjust(tables['values'])
    tables['values']=v
    for name,entries in tables.items():
        write_csv(d.OUT/f'quartet_{name}.csv',pd.DataFrame(entries))
    print(v.loc[v.family!='diagnostic',['tag','mark','quantity','family','value','se',
                't','p','adjusted','sign_p']].to_string(index=False))


if __name__=='__main__':
    run()
