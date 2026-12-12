"""W1. Conditional angular comparison of tracer redshift composition at fixed WH24 count."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .conditional_data import TRACERS,NEW,OUT,cells
from .conditional_counts import load,optical
from .matched_analysis import holm
from .matched_literal import direct_pairs
from .balance import build
from .ratios import fieller

RINGS={'center':(0.,.2),'inner':(.2,3.),'outer':(3.,8.),'first':(8.,15.),
       'second':(15.,30.),'field':(8.,30.),'far':(30.,60.)}
BASE=(.01,.05,.065,np.inf)


def design(q,ordering='logM',style='spline',extra=None,restriction=None,condition=True,retain=False):
    q=q.reset_index(drop=True)
    if extra is None:
        extra=['sz','sb' if ordering=='logM' else 'sm']
    source=q.source.values+10*q.spec.values
    key=q.assign(source=source,mass=q[ordering].values)
    p=direct_pairs(key,condition)
    for col in ['spec','source','region']+(['Ngal'] if condition else []):
        np.testing.assert_equal(q[col].values[p[0]],q[col].values[p[1]])
    return build(q,ordering,style=style,extra=extra,positions=p,restriction=restriction,
                 averages=True,retain=retain)


def window(thresholds,left,right):
    if not 0.<=left<right:
        raise ValueError('Invalid interval')
    ii=[np.flatnonzero(thresholds==v).item() for v in [left,right]]
    return slice(*ii)


def score(a,r,near,remote):
    v=near+remote
    p=np.divide(near,v,out=np.zeros_like(v,dtype=float),where=v>0.)
    ap=(1.-p)*a
    rp=p*r
    ex=p*(1.-p)*(a+r)
    return dict(d=ap-rp,ex=ex,signal=a,remote=r,near_part=ap,ref_part=rp,p=p,
                total=a+r,informed=(ex>0.).astype(float))


def components(counts,ring='field',u=BASE,side='both'):
    x,b,angles,cuts=counts
    j=window(np.r_[0.,angles],*RINGS[ring])
    u0,u1,r0,r1=u
    if u1>r0:
        raise ValueError('Overlapping spectral bands')
    edges=np.r_[0.,cuts,np.inf]
    g=window(edges,u0,u1)
    v=window(edges,r0,r1)
    s={'both':slice(None),'front':slice(0,1),'back':slice(1,2)}[side]
    return score(x[:,j,g,s].sum(axis=(1,2,3)),x[:,j,v,s].sum(axis=(1,2,3)),
                 b[:,g,s].sum(axis=(1,2)),b[:,v,s].sum(axis=(1,2)))


def covariance(scores):
    return scores.T@scores*len(scores)/(len(scores)-1)


def estimate(d,y):
    """Use one fitted comparison for a signed numerator and its average exposure."""
    v=pd.DataFrame(y)
    diff=d.evaluate(v)
    level=d.evaluate(v,average=True)
    np.testing.assert_equal(diff.block,level.block)
    i,j=v.columns.get_loc('d'),v.columns.get_loc('ex')
    m,s=diff.mean[i],level.mean[j]
    if s<=0.:
        raise ValueError('Spectra have no leverage')
    scores=np.column_stack([diff.scores[:,i],level.scores[:,j]])
    V=covariance(scores)
    z=m/s
    dz=(scores[:,0]-z*scores[:,1])/s
    uncertainty=np.sqrt(covariance(dz))
    G=len(scores)
    kind,lo,hi=fieller(m,s,V,G)
    se=np.sqrt(V[0,0])
    if not se>0.:
        raise ValueError('Degenerate geographic variance')
    stat=m/se
    row=dict(value=m,se=se,t=stat,p=student.cdf(stat,G-1),exposure=s,exposure_se=np.sqrt(V[1,1]),
             norm=z,norm_se=uncertainty,kind=kind,lo=lo,hi=hi,blocks=G,largest=np.max(abs(dz))/uncertainty,
             effective=(dz@dz)**2/np.sum(dz**4))
    fields=[]
    for k,name in enumerate(v):
        fields.append(dict(field=name,estimate=diff.mean[k],se=diff.se[k],average=level.mean[k],
                           average_se=level.se[k],high=level.mean[k]+.5*diff.mean[k],
                           low=level.mean[k]-.5*diff.mean[k]))
    sk=pd.DataFrame(dict(block=diff.block,score=scores[:,0],denominator=scores[:,1],
                         norm_score=dz,total=d.total))
    return row,fields,sk


def optcols(q):
    return {k:q[k].values for k in ['logM','bcg','Ngal','spec','z','source','zmag','w1mag','logR']}


def run():
    a=optical()
    results=[]
    profiles=[]
    support=[]
    scores=[]
    for tag in TRACERS:
        q,x=load(a,tag)
        np.testing.assert_equal(q.region.values,cells(q))
        d=design(q)
        y=components(x)
        row,fields,s=estimate(d,{**y,**optcols(q)})
        results.append(dict(survey=tag,**row))
        profiles.extend(dict(survey=tag,**r) for r in fields)
        scores.append(s.assign(survey=tag))
        support.append(dict(survey=tag,**d.meta))
        print(tag,d.meta['support'],d.meta['pairs'],row,flush=True)
        del q,x,d,y
    r=pd.DataFrame(results)
    r['holm_4']=np.nan
    k=r.survey.isin(NEW)
    assert int(k.sum())==4
    r.loc[k,'holm_4']=holm(r.loc[k,'p'].values)
    print(r[['survey','value','se','norm','norm_se','t','p','holm_4']].to_string(index=False))
    for name,table in [('primary',r),('support',support),('scores',pd.concat(scores,ignore_index=True)),
                       ('fields',profiles)]:
        pd.DataFrame(table).to_csv(OUT/f'conditional_{name}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
