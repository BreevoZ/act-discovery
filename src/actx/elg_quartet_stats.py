"""Transfer checks of Z13 and Z14 statistics on DESI emission-line galaxies."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import elg_quartet_data as ed,exception_stats as s
from .compact import write_csv
from .inference import holm

q,f,b,cm,d=s.q,s.f,s.b,s.cm,s.d
SEED=714263
VARS=s.BANDS+s.OTHER+['deep','clean_center','clean_members','zlo','zhi','separated']
ALL=s.NAMES+['cap25','p_cap25','p_pair25','p_triple25']
TEST=['B','T','C']
EXTRA=['deep','clean_center','clean_members','zlo','zhi','separated']


def extra(t,a,row):
    v=q.C*np.log1p(a.z.to_numpy())
    u=v[row]
    z=a.z.to_numpy()[row]
    center=np.expm1(t.avg.to_numpy()/q.C)
    t['deep']=a.deep.to_numpy()[row].all(axis=1)
    t['clean_center']=(center<=1.28)|(center>=1.36)
    t['clean_members']=(abs(z-1.32)>=.01).all(axis=1)
    t['zlo']=center<1.1
    t['zhi']=center>=1.1
    t['separated']=np.diff(np.sort(u,axis=1),axis=1).min(axis=1)>=5.
    return s.augment(a,row,b.augment(t,u))


def act():
    a=ed.sample(False)
    if d.va.RADII[1]!=2.1 or d.va.COLUMNS[2]!='y4':
        raise ValueError('aperture ordering')
    ys=d.va.read('elg',a)[:,1,2]
    data=d.read(ed.TAG,ed.dependency())
    t,row=f.assemble(a,ys,ed.LIMITS,data,b.cp.Catalogs.read())
    return extra(t,a,row),row


def north():
    ref=ed.VD.catalog(ed.TAG)
    a=ed.sample(True,ref)
    p=ed.candidates(a,True)
    row=p['row']
    x,v=q.sphere(a)
    y,dist,cost=q.geometry(x[row])
    avg,r=q.means(v[row])
    t=pd.DataFrame(dict(ra=p['ra'],dec=p['dec'],avg=avg,R=r))
    t['block']=ed.VD.cells(t)
    t['local']=(a.block.values[row]==t.block.values[:,None]).all(axis=1)
    t['edge0']=dist.min(axis=1)
    t['N'],t['m']=q.environment(y,avg,*q.sphere(ref)).T
    t['density']=q.weight(t.m)
    for k,z in q.marks(v[row],cost).items():
        t[k]=z
    return extra(t,a,row),row


def means(o,t,row,place,cache):
    for variant in VARS:
        m=t[variant] if variant in EXTRA else b.select(t,variant)
        ok=np.broadcast_to(m,(len(t),))
        if variant in s.BANDS+['r1']:
            k=dict(tag='elg',place=place,variant=variant)
            s.density(o,t.loc[ok],k)
        shapes=['all','pair25']
        if variant in s.BANDS:
            shapes+=['triple25','pair15','pair20']
        for pattern in shapes:
            key=dict(place=place,variant=variant,pattern=pattern)
            keep=ok&s.shape(t,pattern)
            a=t[keep]
            w=np.ones(len(a)) if variant=='equal' else a.density.to_numpy()
            use=ALL if pattern=='all' else s.NAMES[:4]
            e,z,mass=f.location(a.block.to_numpy(),w,a[use].to_numpy(),use)
            cache[place,variant,pattern]=e
            _,j,count=np.unique(row[keep].ravel(),return_inverse=True,return_counts=True)
            share=np.bincount(j,weights=np.repeat(w,4))/(4.*w.sum())
            meta=dict(**key,n=len(w),spectra=len(count),repeats=count.max(),peak_member=share.max(),
                mass=w.sum(),eff=w.sum()**2/(w@w),regions=len(e.block),largest=mass.max()/mass.sum(),
                average_m=np.average(a.m,weights=w),near_equal=np.average(~a.separated,weights=w))
            o['counts'].append(meta)
            sign={}
            if variant in s.BANDS and pattern in ['pair25','all']:
                diag=['B','T','A','cap25'] if pattern=='all' else ['C']
                o['geography'].extend(cm.describe(e.subset(diag),key,True))
                for name in diag:
                    j=e.names.index(name)
                    k=dict(**key,quantity=name)
                    target=b.PREDICT[variant] if name=='B' else 0.
                    if place=='pooled':
                        sign[name]=s.qs.signs((z[:,j]-target*mass)[:,None],SEED)[0]
                    for g,block in enumerate(e.block):
                        o['regions'].append(dict(**k,block=block,mass=mass[g],
                            total=z[g,j],score=e.score[g,j],deleted=e.deleted[g,j]))
            for r in cm.describe(e,key):
                o['values'].append(dict(**r,sign_p=sign.get(r['quantity'],np.nan)))


def differences(cache):
    from .companion import diff
    for v in s.BANDS:
        for name in ['B','T','A','C','cap25']:
            p='pair25' if name=='C' else 'all'
            e=diff(cache['north',v,p].subset([name]),cache['act',v,p].subset([name]))
            yield from cm.describe(e,dict(variant=v,contrast='north_minus_act',field=name))
        for p in ['triple25','pair15','pair20']:
            e=diff(cache['pooled',v,'pair25'].subset(['C']),cache['pooled',v,p].subset(['C']))
            yield from cm.describe(e,dict(variant=v,contrast='pair25_minus_'+p,field='C'))


def thermal(o,t):
    for mark in TEST:
        mask=s.shape(t,'pair25' if mark=='C' else 'all')
        a=t[mask]
        w=a.density.to_numpy()
        freq=int(a.act.sum())
        keys=dict(mark=mark)
        rec=dict(mark=mark,n=len(a),matches=freq,systems=a.loc[a.act>0,'which'].nunique(),
             areas=a.loc[a.act>0,'block'].nunique())
        o['fit'].append(rec)
        cols=[k for k in f.DEPEND if a[k].min()<a[k].max()]
        try:
            h=f.moments(f.group(a,'main'),w,a[f.CONTROLS].to_numpy(),a[[mark]].to_numpy(),
                        a[cols].to_numpy(),f.CONTROLS,[mark],cols)
            rec.update(h.meta)
            e,_,_,diag=h.solve(mark)
            rec.update(diag)
        except f.Sparse as exc:
            rec['reason']=str(exc)
            continue
        o['response'].extend(cm.describe(e,keys))
        keep=[name for name in [f.Y,'act',f.T] if name in cols]
        o['response_geo'].extend(cm.describe(e.subset(keep),keys,True))


def adjust(o):
    v=pd.DataFrame(o['values'])
    use=(v.place=='pooled')&v.variant.isin(s.BANDS)&(
        ((v.pattern=='all')&v.quantity.isin(['T','B']))|((v.pattern=='pair25')&(v.quantity=='C')))
    if use.sum()!=6:
        raise ValueError('family')
    a=v[use]
    target=np.where(a.quantity=='B',a.variant.map(b.PREDICT),0.)
    tail=student.sf((a.value-target)/a.se,a.df)
    v.loc[use,'target']=target
    v.loc[use,'positive_p']=tail
    v.loc[use,'adjusted']=holm(tail)
    print(v.loc[use,['variant','quantity','value','se','target','adjusted','sign_p']].to_string(index=False))
    o['values']=v
    r=pd.DataFrame(o['response'])
    sel=r.quantity.isin([f.Y,'act'])
    p=r.loc[sel,'p'].to_numpy()
    allp=np.ones(6)
    allp[:len(p)]=np.where(np.isfinite(p),p,1.)
    r.loc[sel,'adjusted']=holm(allp)[:len(p)]
    o['response']=r
    print(r.loc[sel,['mark','quantity','value','se','adjusted']].to_string(index=False))


def run():
    ed.verify(False)
    o=s.output()
    cache={}
    a,j=act()
    thermal(o,a)
    n,k=north()
    if len(np.intersect1d(a.block,n.block)):
        raise ValueError('overlap')
    keep=list(dict.fromkeys(ALL+['R','m','block','density','local','edge0','height','az',
             'p_pair15','p_pair20','p_pair25','p_triple25']+EXTRA))
    joint=pd.concat([a[keep],n[keep]],ignore_index=True)
    means(o,a,j,'act',cache)
    means(o,n,k,'north',cache)
    means(o,joint,np.vstack([j,k+int(j.max())+1]),'pooled',cache)
    o['differences']=list(differences(cache))
    adjust(o)
    for name,t in o.items():
        write_csv(d.OUT/f'elg_quartet_{name}.csv',pd.DataFrame(t))


if __name__=='__main__':
    run()
