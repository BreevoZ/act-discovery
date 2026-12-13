"""Z15b. Northern optical disjoint sign transfer with no ACT fields or cuts."""
import json
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.stats import t as student
from scipy.spatial import cKDTree
from . import disjoint_stats as s,exception_stats as es,elg_quartet_data as ed
from .fetch import DATA,raw,sha
from .compact import write_csv

d,g,q,cm=s.d,s.d.g,s.d.q,s.cm
TAGS=d.TAGS
SEED=49141
METRICS=['S','balance','active']


def sample(tag):
    if tag=='elg':
        frame=ed.sample(True,ed.VD.catalog('elg'))
    else:
        frame=es.northern_sample(tag)
    return assemble(frame,d.LIMITS[tag])


def assemble(a,limits):
    x,v=q.sphere(a)
    lo,hi=q.C*np.log1p(limits)
    n=cKDTree(x).query_ball_point(x,2.*np.sin(5.*d.ARCMIN),return_length=True,workers=4)
    return SimpleNamespace(x=x,v=v,block=a.block.values,n=n,edge=(v>=lo+6250.)&(v<=hi-6250.))


def variants(band):
    return [k for k in d.variants(band) if k not in ('outside','strict')]


def count(a,band):
    edges=g.graph(a.x,a.v,g.WINDOWS[band])
    keys=variants(band)
    out=np.zeros((31000,len(keys),2))
    members=np.zeros(len(a.v))
    nt=tied=0
    for t in g.stream(a.x,edges,batch=3500):
        nt+=len(t.row)
        tied+=np.sum(t.split>1)
        np.add.at(members,t.row,t.norm[:,None])
        b=d.measure.sky_blocks(*q.coordinates(t.center))
        v=a.v[t.row]
        gap=abs(v[:,0]+v[:,1]-v[:,2]-v[:,3])*.5
        j=np.searchsorted([1000.,2500.,6000.],gap,side='right')
        w=dict(all=np.ones(len(v)),wide=t.minimum>=2.5,
               local=(a.block[t.row]==b[:,None]).all(axis=1),
               density=(10./a.n[t.row].mean(axis=1))**2,edge=a.edge[t.row].all(axis=1))
        w.update({k:j==i for i,k in enumerate(d.GAPS)})
        if band=='near':
            m=((v[:,1::2]-v[:,::2])>=1500.).sum(axis=1)
            w.update(lower=m==0,upper=m==2,mixed=m==1)
        if list(w)!=keys:
            raise ValueError('order')
        d.aggregate(out,b,t.w,w)
    use=out[:,0].sum(axis=1)>0.
    z=out[use]
    for group in [d.GAPS]+([d.PAIRS] if band=='near' else []):
        np.testing.assert_allclose(z[:,[keys.index(k) for k in group]].sum(axis=1),z[:,0],atol=1.e-8)
    np.testing.assert_allclose(members.sum(),4.*z[:,0].sum())
    meta=dict(population=len(a.v),edges=len(edges),nrow=nt,ties=tied,
        members=np.sum(members>0.),peak_incidence=members.max(),peak_weight=members.max()/members.sum())
    return np.where(use)[0],z,meta


def parameters(b,tot,area):
    i=tot.sum(axis=1)>0
    if i.sum()<6:
        raise ValueError('too few populated cells to estimate regional uncertainty')
    def score(t):
        return (t[...,:1]-t[...,1:2])/(t[...,:1]+t[...,1:2])
    e=s.estimate(b[i],tot[i],['S'],score)
    h=s.rates(b,tot[:,:,None],area)
    return dict(S=e,balance=h.subset(['balance']),active=h.subset(['active']))


def sign(tot):
    return s.qs.signs((tot[:,0]-tot[:,1])[:,None],SEED)[0]


def evaluate(tag,a,o):
    area=np.unique(a.block,return_counts=True)
    store={}
    red={}
    for band in g.WINDOWS:
        b,z,meta=count(a,band)
        n=z[:,0].sum()
        print(tag,band,len(a.v),z[:,0].sum(axis=0),flush=True)
        for j,name in enumerate(variants(band)):
            key=dict(tag=tag,band=band,variant=name)
            t=z[:,j]
            vals=parameters(b,t,area)
            store[band,name]=vals
            p,m=t.sum(axis=0)
            o['counts'].append(dict(**key,**(meta if not j else {}),terms=p+m,plus=p,minus=m,
                  share=(p+m)/n,total_part=(p-m)/n,peak=t.sum(axis=1).max()/(p+m)))
            for k,w in vals.items():
                for row in cm.describe(w,key):
                    row['sign_p']=sign(t) if j==0 and k=='S' else np.nan
                    o['values'].append(row)
                if not j:
                    o['geography'].extend(cm.describe(w,key,True))
        idx=store[band,'all']['balance'].block
        aligned=np.zeros((len(idx),3))
        aligned[np.searchsorted(idx,b),:2]=z[:,0]
        aligned[np.searchsorted(idx,area[0]),2]=area[1]
        red[band]=(idx,aligned)
        for k,(p,m,exposure) in zip(idx,aligned):
            o['regions'].append(dict(tag=tag,band=band,block=k,plus=p,minus=m,population=exposure))
    for name in variants('far'):
        key=dict(tag=tag,band='near_minus_far',variant=name)
        for metric in METRICS:
            w=s.diff(store['near',name][metric],store['far',name][metric])
            w.names=[metric]
            if name=='all':
                o['geography'].extend(cm.describe(w,key,True))
            row=next(cm.describe(w,key))
            if metric=='balance' and name=='all':
                t=np.zeros((len(w.block),2))
                for label,scale in [('near',1.),('far',-1.)]:
                    block,z=red[label]
                    t[np.searchsorted(w.block,block)]+=scale*z[:,:2]
                row['sign_p']=sign(t)
            o['values'].append(row)


def adjust(o):
    v=pd.DataFrame(o['values'])
    allsky=v.variant=='all'
    sign=(v.quantity=='S')&((v.band=='far')|((v.band=='near')&(v.tag!='elg')))&allsky
    target=(v.tag=='high')&(v.band=='near_minus_far')&(v.quantity=='balance')&allsky
    v['family']='diagnostic'
    for label,sel,n in [('positive',sign,7),('primary',target,1)]:
        assert sel.sum()==n
        v.loc[sel,'family']=label
        v.loc[sel,'adjusted']=s.holm(student.sf(v.loc[sel,'t'],v.loc[sel,'df']))
    print(v.loc[sign|target,['tag','band','quantity','value','se','t','adjusted','sign_p']].to_string(index=False))
    o['values']=v
    k=['tag','band','quantity']
    x=pd.read_csv(d.OUT/'disjoint_values.csv')
    cols=k+['value','se','df']
    a=v.loc[allsky,cols].merge(x.loc[x.variant=='all',cols],on=k,validate='one_to_one',suffixes=('_north','_act'))
    # In the original area the near minus far contrast of exposure is also retained.
    if len(a)!=36:
        raise ValueError('incomplete pair')
    a['delta']=a.value_north-a.value_act
    a['se']=np.hypot(a.se_north,a.se_act)
    a['df']=a.se**4/(a.se_north**4/a.df_north+a.se_act**4/a.df_act)
    a['p']=2.*student.sf(abs(a.delta)/a.se,a.df)
    o['comparison']=a


def run():
    verify=json.loads((DATA/'checksums.json').read_text())
    for tracer in ['cmass','elg','lrg']:
        for suffix in ('_ngc','_sgc'):
            name=tracer+suffix
            if sha(raw(name))!=verify[name]['sha256']:
                raise ValueError('survey mismatch')
    o={k:[] for k in ['counts','values','geography','regions']}
    for tag in TAGS:
        evaluate(tag,sample(tag),o)
    adjust(o)
    for name,f in o.items():
        write_csv(d.OUT/f'disjoint_north_{name}.csv',pd.DataFrame(f))


if __name__=='__main__':
    run()
