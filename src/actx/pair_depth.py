"""Z16e. Depth transfer, unequal regional precision, and paired sensitivity checks."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import pair_depth_data as d
from .compact import write_csv
from .inference import holm

p,cm,f=d.p,d.cm,d.f
OUT=p.d.OUT
BANDS=p.BANDS+['near_minus_far']
CHANGES={'deep_minus_other':('deep','other'),'cap90_minus_all':('cap90','all'),
         'density_minus_all':('density','all')}


def unequal(a,b):
    if np.intersect1d(a.block,b.block).size or a.names!=b.names:
        raise ValueError('Welch requires disjoint arms with common variables')
    x,_,i=cm.covariance(a)
    y,_,j=cm.covariance(b)
    x,y=x.diagonal(),y.diagonal()
    err=np.sqrt(x+y)
    df=(x+y)**2/(x*x/i+y*y/j)
    return err,df


def compare(tag,fits):
    for band in BANDS:
        est={name:fits[name,band] for name in d.VARIANTS}
        for name,(a,b) in CHANGES.items():
            est[name]=p.difference(est[a],est[b],f.CORE)
        for name,e in est.items():
            for row in cm.describe(e,dict(tag=tag,band=band,sample=name),True):
                row['error']='joint'
                if name=='deep_minus_other' and row['width']==6.:
                    err,df=unequal(est['deep'],est['other'])
                    i=f.CORE.index(row['quantity'])
                    t=row['value']/err[i]
                    row.update(error='welch',df=df[i],se=err[i],t=t,p=2*student.sf(abs(t),df[i]))
                yield row


def support(tag,t,variants,fits):
    for name,w in variants.items():
        a=t.loc[w>0].copy()
        a['weight']=w[w>0]
        for band in p.BANDS:
            e=fits[name,band]
            np.testing.assert_array_equal(a.index,e.block)
            a[band+'_weighted']=a[band]*a.weight
            a[band+'_fraction']=a[band+'_weighted']/a[band+'_weighted'].sum()
            for j,key in enumerate(f.CORE):
                a[band+'_'+key]=e.score[:,j]
        yield a.reset_index().assign(sample=name,tag=tag)


def summarize(t):
    for (tag,name),group in t.groupby(['tag','sample']):
        for band in p.BANDS:
            w=group[band+'_fraction']
            yield dict(tag=tag,sample=name,band=band,cells=len(group),galaxies=group['count'].sum(),
                  mean_z=np.average(group.z_mean,weights=group['count']),
                  mean_multi=np.average(group.multi,weights=group['count']),
                  W=group[band].sum(),weighted=group[band+'_weighted'].sum(),
                  effective=1./w.dot(w),peak=w.max(),largest_three=w.nlargest(3).sum())


def validate(rows):
    index=['band','quantity']
    fields=['value','se','t']
    for tag,table in zip(d.TAGS,['local_pair','pair_transfer']):
        old=pd.read_csv(OUT/f'{table}_values.csv')
        if tag=='low':
            old=old[(old.tag==tag)&(old.place=='act')]
        sub=old[(old.partition=='main')&(old.reference=='survey')&(old.kind=='local')]
        check=sub[sub.quantity.isin(f.CORE)].set_index(index)[fields].sort_index()
        measured=rows[(rows.tag==tag)&(rows['sample']=='all')].set_index(index)[fields].sort_index()
        if len(check)!=len(BANDS)*len(f.CORE) or not check.index.equals(measured.index):
            raise ValueError('full sample reference')
        np.testing.assert_allclose(check,measured,rtol=3.e-9,atol=2.e-11)


def adjust(a):
    a=a.copy()
    a['family']='diagnostic'
    for field in p.TAGS:
        index=(a.band=='near')&(a['sample']=='deep_minus_other')&(a.quantity==field)
        z=a[index]
        if len(z)!=2 or set(z.tag)!=set(d.TAGS):
            raise ValueError('wrong multiplicity')
        tail=student.sf(z.t,z.df) if field=='res_sign' else z.p.to_numpy()
        a.loc[index,'family']=field
        a.loc[index,'tail']=tail
        a.loc[index,'adjusted']=holm(tail)
    return a


def run():
    values=[]
    regions=[]
    for tag in d.TAGS:
        t,variants,fits=d.measures(tag)
        values.extend(compare(tag,fits))
        regions.extend(support(tag,t,variants,fits))
    v=pd.DataFrame(values)
    a=adjust(v[v.width==6.])
    validate(a)
    r=pd.concat(regions,ignore_index=True)
    print(a.loc[a.family!='diagnostic',['tag','quantity','value','se','t','df','tail','adjusted']]
          .to_string(index=False))
    for key,table in [('values',a),('geography',v),('regions',r),('support',pd.DataFrame(summarize(r)))]:
        write_csv(OUT/f'pair_depth_{key}.csv',table)


if __name__=='__main__':
    run()
