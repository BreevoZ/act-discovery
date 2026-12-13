"""Z14. Departures from exchangeability and symmetric triple residuals."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import quartet_exception as e,quartet_bound as b,quartet_stats as qs
from .compact import write_csv
from .inference import holm

q,f,cm,d=b.q,b.f,b.cm,b.d
NAMES=['A','C','nearest','worst','H','P6','B']+e.MAIN
BANDS=['main','r3']
OTHER=['equal','rich','isolated','local','wide','r1','r2']
TEST=['T','C']
SEED=81613
BINS=9


def northern_sample(tag):
    ref=d.vd.catalog(d.w.tracer(tag))
    lo,hi=d.w.LIMITS[tag]
    t=ref[(ref.z>lo)&(ref.z<hi)&(ref.dec>25.)].copy()
    t['block']=d.vd.cells(t)
    return t[t.groupby('block').id.transform('size')>=300].reset_index(drop=True)


def augment(a,row,t):
    x,v=q.sphere(a)
    radial=v[row]
    mean,r=q.means(radial)
    np.testing.assert_allclose(mean,t.avg,atol=1.e-10)
    np.testing.assert_allclose(r,t.R,atol=1.e-10)
    extra=e.features(radial,x[row])
    np.testing.assert_allclose(extra['C'],1.5*t.win,atol=1.e-12)
    return pd.concat([t,pd.DataFrame(extra)],axis=1)


def observed(tag,cat,key):
    t,row=b.act(tag,key,cat)
    a=augment(d.sample(tag)[0],row,t)
    n,ix=b.north(tag)
    z=augment(northern_sample(tag),ix,n)
    if len(np.intersect1d(a.block,z.block)):
        raise ValueError('geographic overlap')
    # Check exact populations against the preceding run.
    cnt=pd.read_csv(d.OUT/'bound_counts.csv')
    val=pd.read_csv(d.OUT/'bound_values.csv')
    for name,g in [('act',a),('north',z)]:
        def get(tab):
            return tab[(tab.tag==tag)&(tab.place==name)&(tab.variant=='main')]
        if get(cnt).obs.item()!=len(g):
            raise ValueError('population change')
        for k in ['B','A','p_pair25']:
            m=np.average(g[k],weights=g.density)
            np.testing.assert_allclose(m,get(val).set_index('quantity').loc[k,'value'],atol=1.e-10)
    return a,z


def compact(a):
    names=NAMES+['R','m','block','density','local','edge0','height','az',
                 'p_pair15','p_pair20','p_pair25','p_triple25']
    return a[names]


def shape(t,name):
    return np.ones(len(t),bool) if name=='all' else (t['p_'+name].to_numpy()==1.)


def density(o,a,k):
    # Nine by nine exact uniform probability cells on the reduced angular domain.
    i,j=np.minimum((a[['height','az']].to_numpy()*BINS).astype(int),BINS-1).T
    w=a.density.to_numpy()
    index=i*BINS+j
    z=np.arange(BINS**2)
    freq=np.bincount(index,minlength=len(z))
    mass=np.bincount(index,weights=w,minlength=len(z))
    gid=np.unique(a.block,return_inverse=True)[1]
    per=np.zeros((gid.max()+1,len(z)))
    np.add.at(per,(gid,index),w)
    p=mass/mass.sum()
    err=(per-per.sum(axis=1,keepdims=True)*p)/mass.sum()
    se=np.sqrt((err**2).sum(axis=0)*len(per)/(len(per)-1))
    np.testing.assert_allclose(p.sum(),1.)
    for h in z:
        o['directions'].append(dict(**k,height=h//BINS,az=h%BINS,bins=BINS,observed=freq[h],
                                weight=mass[h],ratio=p[h]*len(z),se=se[h]*len(z)))


def means(o,tag,place,t):
    for variant in BANDS+OTHER:
        if place!='pooled' and variant not in BANDS:
            continue
        keep=np.broadcast_to(b.select(t,variant),(len(t),))
        if variant in BANDS or variant=='r1':
            density(o,t[keep],dict(tag=tag,place=place,variant=variant))
        shapes=['all','pair25']
        if variant in BANDS:
            shapes+=['pair15','pair20','triple25']
        for pattern in shapes:
            k=dict(tag=tag,place=place,variant=variant,pattern=pattern)
            a=t[keep&shape(t,pattern)]
            w=np.ones(len(a)) if variant=='equal' else a.density.to_numpy()
            names=NAMES if pattern=='all' else NAMES[:4]
            if a.block.nunique()<6:
                raise ValueError('insufficient coverage')
            g,z,m=f.location(a.block.to_numpy(),w,a[names].to_numpy(),names)
            o['counts'].append(dict(**k,obs=len(w),mass=w.sum(),eff=w.sum()**2/(w@w),
                                   largest=w.max()/w.sum(),peak_area=m.max()/m.sum(),regions=len(g.block)))
            diag=(variant in BANDS and pattern in ('all','pair25'))
            which='T' if pattern=='all' else 'C'
            j=names.index(which)
            flip=qs.signs(z[:,j:j+1],SEED)[0] if diag and place=='pooled' else np.nan
            for r in cm.describe(g,k):
                r['sign_p']=flip if r['quantity']==which else np.nan
                o['values'].append(r)
            if diag:
                o['geography'].extend(cm.describe(g.subset(TEST if pattern=='all' else ['C']),k,True))
                if place=='pooled':
                    for h,key in enumerate(g.block):
                        o['regions'].append(dict(**k,quantity=which,block=key,mass=m[h],
                            total=z[h,j],score=g.score[h,j],deleted=g.deleted[h,j]))


def response(o,tag,t):
    for mark,pattern in [('T','all'),('C','pair25')]:
        for name in ['main','strict','outside']:
            a=t.loc[f.subset(t,name)&shape(t,pattern)]
            k=dict(tag=tag,variant=name,mark=mark)
            cols=[field for field in f.DEPEND if a[field].max()>a[field].min()]
            record=dict(**k,eligible=len(a),mass=a.density.sum())
            o['fit'].append(record)
            try:
                fit=f.moments(f.group(a,name),a.density.to_numpy(),a[f.CONTROLS].to_numpy(),
                       a[[mark]].to_numpy(),a[cols].to_numpy(),f.CONTROLS,[mark],cols)
                record.update(fit.meta)
                est,_,_,diag=fit.solve(mark)
            except f.Sparse as exc:
                record['reason']=str(exc)
                continue
            record.update(diag)
            o['response'].extend(cm.describe(est,k))
            if name=='main':
                o['response_geo'].extend(cm.describe(est.subset([x for x in [f.Y,'act',f.T] if x in cols]),k,True))


def adjust(o):
    v=pd.DataFrame(o['values'])
    main=(v.place=='pooled')&v.variant.isin(BANDS)
    v['family']='descriptive'
    v['adjusted']=np.nan
    for k,pattern in [('C','pair25'),('T','all')]:
        subset=main&(v.quantity==k)&(v.pattern==pattern)
        a=v.loc[subset]
        assert len(a)==6
        v.loc[subset,'family']=k
        raw=student.sf(a.t,a.df) if k=='C' else a.p.to_numpy()
        v.loc[subset,'adjusted']=holm(raw)
    o['values']=v
    z=pd.DataFrame(o['response'])
    use=(z.variant=='main')&z.quantity.isin([f.Y,'act'])
    p=z.loc[use,'p'].to_numpy()
    full=np.ones(12)
    full[:len(p)]=np.where(np.isfinite(p),p,1.)
    z.loc[use,'adjusted']=holm(full)[:len(p)]
    o['response']=z
    print(v.loc[v.family!='descriptive',['tag','variant','quantity','value','se','t','adjusted','sign_p']].to_string(index=False))
    print(z.loc[use,['tag','mark','quantity','value','se','adjusted']].to_string(index=False))


def output():
    return {k:[] for k in ['values','counts','geography','regions','directions','fit','response','response_geo']}


def run():
    cat=b.cp.Catalogs.read()
    o=output()
    for tag,key in d.keys(d.w.LIMITS).items():
        a,z=observed(tag,cat,key)
        response(o,tag,a)
        g,h=compact(a),compact(z)
        means(o,tag,'act',g)
        means(o,tag,'north',h)
        means(o,tag,'pooled',pd.concat([g,h],ignore_index=True))
        print(tag,len(g),len(h),flush=True)
        del a,z,g,h
    adjust(o)
    for name,t in o.items():
        write_csv(d.OUT/f'exception_{name}.csv',pd.DataFrame(t))


if __name__=='__main__':
    run()
