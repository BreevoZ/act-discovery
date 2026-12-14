"""Z116. A fixed prediction derivative with matched and worst-case missing scores."""
import numpy as np
from scipy.special import expit
from scipy.stats import t
from . import racs_affine_sample as a,racs_prediction_noise as theory

BETA=1.200-3.167/a.d.RATIO
SCALE=1000.*BETA**2*theory.effect_limit(1.)[1]/4.
RHO=80.
LIMIT=SCALE/RHO**2
TERMS=['benchmark','lower','upper','matched','change','forecast','event','label','prob','ratio','level']
PRIMARY=['north','south']


def probability(w,shift=0.):
    alpha=np.log(w.mid_peak.values/w.p1.values)/a.d.RATIO
    eta=-2.511+1.200*np.log(w.p1.values/50.)+3.167*(alpha+.7)+shift
    return eta,expit(eta)


def contributions(w,center=.034,clip=.05,match=None,response=None,shift=0.):
    g=w.found.values if match is None else np.asarray(match,bool)
    y=w.act.values.astype(float) if response is None else np.asarray(response,float)
    eta,p=probability(w,shift)
    r=np.clip(w.R.values-center,-clip,clip)
    multiplier=1000.*BETA*r
    raw=multiplier*(p-y)
    cap=1000.*abs(BETA)*clip
    if not (np.isfinite(raw[g]).all() and (abs(raw[g])<=cap+1.e-10).all()):
        raise ValueError('unbounded outcome')
    delta=-.5*BETA*r
    change=1000.*(np.logaddexp(0.,eta)-np.logaddexp(0.,eta+delta)+y*delta)
    if np.any(change[g]>.5*raw[g]+1.e-9):
        raise ValueError('convexity')
    lower=np.where(g,raw,-cap)
    upper=np.where(g,raw,cap)
    v=np.column_stack([lower-LIMIT,lower,upper,raw,change,multiplier*p,
           -multiplier*y,y,p,r,w.R.values])
    v[~g,3:]=0.
    return v,g


def estimate(v,g):
    if not g.any():
        raise ValueError('empty')
    q=v.sum(axis=0)
    q[:3]/=len(g)
    q[3:]/=g.sum()
    np.testing.assert_allclose(q[3],q[5]+q[6],atol=1.e-11)
    return q


def critical(value):
    return np.sqrt(SCALE/value) if value>0. else np.nan


def analyze(w,area,case,**opt):
    values,g=contributions(w,**opt)
    central=estimate(values,g)
    account=dict(area=area,case=case,n=len(w),n_found=g.sum(),missing=(~g).sum())
    main=[]
    grid=[]
    delete=[]
    allstats=[]
    for width,phase in a.d.s.GRID:
        lab=a.d.s.s.region(w.ra.values,width,phase)
        ids=np.unique(lab)
        if len(ids)<3:
            raise ValueError('too few regions')
        masked=np.stack([estimate(values[lab!=i],g[lab!=i]) for i in ids])
        df=len(ids)-1
        sd=masked.std(axis=0)*np.sqrt(df)
        span=t.isf(.0125,df)*sd
        allstats.append([sd,central-span,central+span,masked.min(axis=0),masked.max(axis=0)])
        meta=dict(**account,width=width,phase=phase,regions=len(ids))
        for i,k in enumerate(TERMS[:5]):
            grid.append(dict(**meta,term=k,value=central[i],se=sd[i],low=central[i]-span[i],
                      high=central[i]+span[i]))
        if case=='main':
            delete.extend(dict(**meta,block=k,lost=(lab==k).sum(),benchmark=r[0],
                 lower=r[1],upper=r[2],matched=r[3]) for k,r in zip(ids,masked,strict=True))
    stats=np.array(allstats)
    for i,term in enumerate(TERMS):
        tab=stats[:,:,i]
        main.append(dict(**account,term=term,primary=int(case=='main' and i==0 and area in PRIMARY),
          value=central[i],se=tab[:,0].max(),low=tab[:,1].min(),high=tab[:,2].max(),
          min_delete=tab[:,3].min(),max_delete=tab[:,4].max()))
    lower=main[1]
    cap=1000.*abs(BETA)*opt.get('clip',.05)
    sens=[]
    eff=1./np.sqrt(np.mean(w.snr.values[g]**(-2)))
    for rho in [40.,60.,RHO,100.,150.,200.,eff,eff/1.5,eff/2.]:
        bound=SCALE/rho**2
        sens.append(dict(**account,rho=rho,proxy=eff,bound=bound,beta=BETA,cap=cap,
              need=critical(lower['value']),need_low=critical(lower['low']),
              low=lower['low']-bound,estimate=lower['value']-bound,
              change_points=max(0.,lower['low']-bound)*len(w)/(2.*cap)))
    return dict(main=main,grid=grid,delete=delete,sensitivity=sens)


def variants(w):
    found=w.found.values
    for key,options in [
        ('main',{}),('zero',dict(center=0.)),('lower',dict(center=.02)),('upper',dict(center=.05)),
        ('small_clip',dict(clip=.025)),('large_clip',dict(clip=.1)),
        ('tight',dict(match=found&(w.sep.values<=3.))),
        ('component',dict(match=w.back.values&(w.sep.values<=10.))),
        ('match20',dict(response=w.act_distance.values<=20.)),
        ('match60',dict(response=w.act_distance.values<=60.)),
        ('displaced',dict(response=w.off.values)),
        ('logit_down',dict(shift=-.5)),('logit_up',dict(shift=.5))]:
        yield key,w,options
    for key,g in [('resolved',w.flag==1),('unresolved',w.flag==0),('simple',w.simple),
                  ('complex',~w.simple),('tight_mid',w.mid_sep<=3.),('bright',w.flux>=80.),
                  ('old_cut',w.found&(w.t1/w.p1<1.12)),('snr150',w.found&(w.snr>=150.))]:
        yield key,w[g],{}


def run():
    v,*_=a.collect()
    out=[]
    for area in PRIMARY:
        w=v[v[area]].reset_index(drop=True)
        for case,tab,opt in variants(w):
            result=analyze(tab,area,case,**opt)
            out.append(result)
    print('beta',BETA,'stationary limit at rho 80',LIMIT)
    for key in out[0]:
        rows=[r for o in out for r in o[key]]
        if key=='main':
            x=a.pd.DataFrame(rows)
            if x.primary.sum()!=2:
                raise ValueError('number of tests')
            print(x[x.case=='main'].round(5).to_string(index=False))
        a.write(key,rows)


if __name__=='__main__':
    run()
