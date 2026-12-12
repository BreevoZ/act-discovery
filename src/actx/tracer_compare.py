"""W3a. Paired tracer contrasts on exactly the same WH24 objects and angular support."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .tracer_pair import SETS,COLORS,ALT,load,anchors,optical,OUT
from .conditional_analysis import design,covariance,fieller,holm
from .conditional_margin import statistic,ratio_fit
from .conditional_checks import merge_blocks
from .trace_distance import distance

RINGS=dict(field=slice(2,4),first=slice(2,3),second=slice(3,4),far=slice(4,5),outer=slice(1,2))


def select(q,x,b,ring='field',minimum=0.,sub=None):
    y=x[:,RINGS[ring]].sum(axis=1)
    ok=(y.sum(axis=1)>minimum).all(axis=1)&(b>0.).all(axis=(1,2))
    if sub is not None:
        ok&=sub
    p=b[ok,0]/b[ok].sum(axis=1)
    return q[ok].reset_index(drop=True),y[ok],p


def effect(q,y,p,d):
    z=anchors(q.z.values)
    np.testing.assert_equal(z[d.i],z[d.j])
    np.testing.assert_allclose(p[d.i],p[d.j],rtol=1.e-11,atol=1.e-12)
    W=y.sum(axis=1)
    val=y[:,0]/W
    f=d.evaluate(pd.DataFrame(val,columns=COLORS))
    g=d.evaluate(pd.DataFrame(p*(1.-p),columns=COLORS),average=True)
    np.testing.assert_equal(f.block,g.block)
    norm=f.mean/g.mean
    ns=(f.scores-norm*g.scores)/g.mean
    s=pd.DataFrame(f.scores,columns=COLORS)
    s[['red_norm','elg_norm']]=ns
    s[['red_scale','elg_scale']]=g.scores
    s['block']=f.block
    s['weight']=d.total
    s['gap']=s.red-s.elg
    s['gap_norm']=s.red_norm-s.elg_norm
    n=len(s)
    se=np.sqrt(covariance(s.gap.values))
    gap=f.mean[0]-f.mean[1]
    t=gap/se if se>0 else np.nan
    kind,l,h=fieller(*f.mean,f.cov,n)
    case=dict(**d.meta,dm=d.net@q.logM.values,dB=d.net@q.bcg.values,dz=d.net@q.z.values,
              gap=gap,se=se,t=t,p=2.*student.sf(abs(t),n-1),gap_norm=norm[0]-norm[1],
              norm_se=np.sqrt(covariance(s.gap_norm.values)),kind=kind,lo=l,hi=h,
              ratio=f.mean[0]/f.mean[1] if f.mean[1] else np.nan,
              corr=f.cov[0,1]/np.prod(f.se) if np.prod(f.se)>0 else np.nan,
              effective=(s.gap.values@s.gap.values)**2/(s.gap**4).sum() if se>0 else np.nan)
    v={}
    for j,k in enumerate(COLORS):
        case.update({k:f.mean[j],k+'_se':f.se[j],k+'_scale':g.mean[j],k+'_norm':norm[j],
                     k+'_norm_se':np.sqrt(covariance(ns[:,j])),k+'_exposure':d.degree@W[:,j]*.5,
                     k+'_avg':d.degree@val[:,j]*.5,k+'_p':d.degree@p[:,j]*.5})
        v[k],v[k+'_v']=statistic(y[:,0,j],y[:,1,j],d.i,d.j)
    r,u=ratio_fit(d,pd.DataFrame(v))
    for k in COLORS:
        case.update({k+'_odds':r.loc[k,'norm'],k+'_odds_se':r.loc[k,'norm_se']})
        s[k+'_odds']=u[k].values
    case.update(odds_gap=r.loc['red','norm']-r.loc['elg','norm'],
                odds_se=np.sqrt(covariance(u.red.values-u.elg.values)))
    return case,s


def measure(q,x,b,ring='field',minimum=0.,sub=None,kwargs=None):
    v,y,p=select(q,x,b,ring,minimum,sub)
    if kwargs is None:
        kwargs={}
    if kwargs.get('restriction') in ['near','far']:
        near=kwargs['restriction']=='near'
        kwargs=dict(kwargs,restriction=lambda i,j:(distance(v,i,j)<60.)==near)
    d=design(v,retain=True,**kwargs)
    f,h=effect(v,y,p,d)
    f.update(eligible=len(q) if sub is None else sub.sum())
    return f,h


def cases(q,x,b,tag,a):
    for k in RINGS:
        yield k,(q,x,b),dict(ring=k)
    for name in ('raw','native','unique')+(('deep',) if tag=='desi' else ()):
        yield name,load(a,tag,weight=name),{}
    for label in ALT:
        yield label,load(a,tag,label),{}
    cuts={'raw_m':dict(style='raw',extra=[]),'B_at_m':dict(ordering='bcg'),
          'brightness':dict(extra=['sz','sb','zmag','w1mag']),
          'radius':dict(extra=['sz','sb','logR']),'near_pair':dict(restriction='near'),
          'far_pair':dict(restriction='far')}
    for name,kwargs in cuts.items():
        yield name,(q,x,b),dict(kwargs=kwargs)
    for bound in (3.,10.,20.):
        yield 'weight_above_'+str(int(bound)),(q,x,b),dict(minimum=bound)
    low=q.z.values<(sum(SETS[tag][2:])*.5)
    subs=dict(lower=low,upper=~low,spec=q.spec.values==1,photo=q.spec.values==0,
              N67=q.Ngal.values<=7,N8=q.Ngal.values>=8)
    for k,sub in subs.items():
        if sub.sum()>=1500 and q.region.values[sub].size:
            yield k,(q,x,b),dict(sub=sub)


def broad(case,s):
    for width in (6.,12.,18.,24.,36.):
        for offset in ([0.] if width==6. else [0.,width/2]):
            k=merge_blocks(s.block.values,width,offset)
            v=s.groupby(k)[['gap','red','elg','weight']].sum()
            if len(v)<2:
                continue
            C=covariance(v.values)
            se=np.sqrt(C[0,0])
            t=case['gap']/se
            kind,left,right=fieller(case['red'],case['elg'],C[1:3,1:3],len(v))
            yield dict(width=width,offset=offset,groups=len(v),largest=v.weight.max(),se=se,t=t,
                       p=2.*student.sf(abs(t),len(v)-1),kind=kind,lo=left,hi=right)


def main():
    start=monotonic()
    a=optical()
    rows=[]
    scores=[]
    geo=[]
    for tag in SETS:
        q,x,b=load(a,tag)
        for k,args,kwargs in cases(q,x,b,tag,a):
            r,s=measure(*args,**kwargs)
            rows.append(dict(survey=tag,case=k,**r))
            if k=='field':
                print(tag,pd.Series(r)[['n','pairs','support','red','red_se','elg','elg_se','gap','t','p',
                                      'red_norm','elg_norm','ratio','kind','lo','hi']].to_string(),flush=True)
                geo.extend(dict(survey=tag,**rec) for rec in broad(r,s))
            scores.append(s.assign(survey=tag,case=k))
        print(tag,round(monotonic()-start,1),flush=True)
    f=pd.DataFrame(rows)
    ok=f.case=='field'
    assert ok.sum()==2
    f.loc[ok,'holm']=holm(f.loc[ok,'p'].values)
    for key,v in dict(comparison=f,scores=pd.concat(scores),geography=pd.DataFrame(geo)).items():
        v.to_csv(OUT/f'tracer_{key}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
