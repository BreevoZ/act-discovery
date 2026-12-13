"""Z16a. Observational tests of a two-pair projection on high-redshift LRGs."""
from time import monotonic
import numpy as np
import pandas as pd
from . import pair_fit as f,pair_reference as r,companion as co,measure
from .compact import write_csv
from .ratios import fieller
from .inference import holm

cm,d,g=f.cm,r.d,f.g
BANDS=list(g.WINDOWS)
TAGS=['res_sign','res_pressure']


def load(tag='high',place='act'):
    start=monotonic()
    if place=='act':
        key=d.keys([tag])
        for band in BANDS:
            d.read(tag,band,key[tag,band])
        a,y=d.population(tag)
    elif place=='north':
        from .exception_stats import northern_sample
        r.check_inputs(['lrg_ngc','lrg_sgc'])
        a=northern_sample(tag)
        y=np.zeros((len(a),4))
    else:
        raise ValueError('unknown area')
    ref=r.reference(a,tag,place)
    x,v=d.q.sphere(a)
    print(place,tag,'read',len(a),round(monotonic()-start,2),flush=True)
    return a,x,v,y,ref


def observed(data,tag='high',col=2,step=125.,phase=0.,mask=None):
    a,x,v,y,ref=data
    if mask is None:
        mask=np.ones(len(x),bool)
    origin=d.q.C*np.log1p(d.LIMITS[tag][0])
    o=f.prepare(x[mask],v[mask],y[mask,col],a.block.values[mask],origin,step=step,phase=phase)
    print('spectra',len(o.marks.ix),'pairs',len(o.left),'quartets',int(o.sky.count.sum()),
          'cell peak',round(o.sky.count.max()/o.sky.count.sum(),4),flush=True)
    return o


def angular(o,ref):
    ix=np.searchsorted(ref['block'],o.sky.block)
    np.testing.assert_array_equal(ref['block'][ix],o.sky.block)
    z={name:f.Angular(o.sky.block,ref['pairs'][ix,j],ref['angular'][ix,j],ref['count'][ix,j+2])
       for j,name in enumerate(r.LAYERS)}
    z['angles']=o.sky
    return z


def group(o,which=0):
    b=o.sky.block
    if which==0:
        return measure.held_out(b)
    return np.random.default_rng(98287+which).random(len(b))<.5


def fits(o,ref,index=0,nb=g.DEFAULT,which=None):
    refs=angular(o,ref)
    if which is not None:
        refs={k:refs[k] for k in which}
    out={}
    fold=group(o,index)
    for i,name in enumerate(BANDS):
        fit=f.fit(o,fold,i,refs,k=nb)
        out.update({(k,name):est for k,est in fit.items()})
        z=fit[next(iter(fit))].subset(f.CORE)
        print(name,nb,'fold',index,'U,P,R,V,P,R',z.value.round(7),flush=True)
    return out


def difference(a,b,names):
    def diff(x,y):
        return {k:x[...,i]-y[...,i] for i,k in enumerate(names)}
    return co.combine(a.subset(names),b.subset(names),diff)


def fraction(e,key):
    h=e.subset(['pred_sign','sign'])
    c,n,df=cm.covariance(h)
    x,y=h.value
    typ,l,rgt=fieller(x,y,c,df+1)
    return dict(**key,num=x,den=y,se_num=np.sqrt(c[0,0]),se_den=np.sqrt(c[1,1]),cov=c[0,1],
                value=x/y if y else np.nan,interval=typ,low=l,high=rgt,regions=n)


def regional(o,ref,res):
    b=o.sky.block
    fold=group(o)
    n=o.hist[:,0].sum(axis=1)
    rows=[]
    for j,k in enumerate(b):
        for i,band in enumerate(BANDS):
            row=dict(block=k,band=band,fold=int(fold[j]),spectra=n[j],
               pairs=o.sky.pairs[j].sum(),quartets=o.sky.count[j],
               random_centers=ref['depth'][j,:,1].sum(),random_quartets=ref['count'][j,0],
               no_class=ref['depth'][j,:,0][ref['depth'][j,:,1]==0].sum(),
               **dict(zip(g.STATS,o.total[j,i])))
            e=res['survey',band]
            for key in f.CORE:
                u=e.names.index(key)
                row['score_'+key]=e.score[j,u]
                row['fixed_drop_'+key]=e.deleted[j,u]
            rows.append(row)
    return rows


def display_geometry(o,ref):
    fold=group(o)
    out=[]
    for name,t in angular(o,ref).items():
        x=t.coarsen(g.DEFAULT)
        a=x.pairs[~fold].sum(axis=0)
        b=x.pairs[fold].sum(axis=0)
        T=x.angular.sum(axis=0)
        for i,j in np.ndindex(T.shape):
            out.append(dict(reference=name,i=i,j=j,lower_i=1.5+.5*i,lower_j=1.5+.5*j,
                       pair_first=a[i],pair_second=b[j],angular=T[i,j],
                       scaled=T[i,j]/a[i]/b[j],quartets=x.count.sum()))
    return out


def report(o,ref,res):
    out={k:[] for k in ['values','geography','fraction','comparison']}
    for name,_ in angular(o,ref).items():
        for band in BANDS+['near_minus_far']:
            if band in BANDS:
                e=res[name,band]
                if name!='survey':
                    u=difference(e,res['survey',band],['pred_sign','pred_pressure'])
                    out['comparison'].extend(cm.describe(u,dict(reference=name,band=band)))
            else:
                e=difference(res[name,'near'],res[name,'far'],f.CORE)
            key=dict(reference=name,band=band)
            out['values'].extend(cm.describe(e,key))
            out['geography'].extend(cm.describe(e.subset(f.CORE),key,True))
            out['fraction'].append(fraction(e,key))
    out['regions']=regional(o,ref,res)
    out['geometry']=display_geometry(o,ref)
    v=pd.DataFrame(out['values'])
    primary=(v.reference=='survey')&v.band.isin(BANDS)&v.quantity.isin(TAGS)
    if primary.sum()!=4:
        raise ValueError('tests')
    v['primary']=primary
    v.loc[primary,'adjusted']=holm(v.loc[primary,'p'].to_numpy())
    print(v.loc[(v.reference=='survey')&v.quantity.isin(f.CORE),
                ['band','quantity','value','se','t','p','adjusted']].to_string(index=False))
    out['values']=v
    for name,t in out.items():
        write_csv(d.OUT/f'pair_projection_{name}.csv',pd.DataFrame(t))


def run():
    start=monotonic()
    data=load()
    o=observed(data)
    ref=data[-1]
    print('ready',round(monotonic()-start,2),flush=True)
    res=fits(o,ref)
    report(o,ref,res)
    print('total seconds',round(monotonic()-start,2),flush=True)


if __name__=='__main__':
    run()
