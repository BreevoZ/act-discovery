"""Z34c. Paired fractions and sensitivity of the changes in prediction."""
import numpy as np
import pandas as pd
from . import member_mark_stats as m
from .ratios import fieller
from .compact import write_csv

a,s,f=m.a,m.s,m.f
CASES=m.CASES


def ratio(x,y):
    if not np.isfinite(x+y).all() or y[0]==0.:
        raise ValueError('fraction')
    g=len(x)-1
    e=np.stack([x[1:],y[1:]])
    cov=e@e.T*g/(g-1.)
    alpha=x[0]/y[0]
    kind,lo,hi=fieller(x[0],y[0],cov,g)
    return dict(groups=g,numerator=x[0],numerator_se=np.sqrt(cov[0,0]),
       denominator=y[0],denominator_se=np.sqrt(cov[1,1]),cov=cov[0,1],
       share=alpha,se=s.se(x[1:]-alpha*y[1:])/abs(y[0]),interval=kind,
       lower=lo if np.isfinite(lo) else np.nan,upper=hi if np.isfinite(hi) else np.nan)


def compute(lib,outside):
    pred={}
    gain={}
    keys=list(a.SUBSETS) if not outside else ['base',a.FULL]
    keys+=['U','shuffle','N','UN','UF','UNFH','WN']
    for name in keys:
        _,d=f.diagnose(lib.problem(name))
        pred[name]=a.vector(d)
        gain[name]=a.saved(d)
        if name=='base':
            pred['observed']=a.observed(d)
    parts={}
    for k,u in a.partition(lib,pred):
        for (name,term),v in u.items():
            if term=='partial':
                parts[k,name]=v
    if not outside:
        parts['orders','L']=a.attributed(pred)['L']
        parts['pixel','L']=a.attributed(gain)['L']
    return pred,gain,parts


def fractions(block,results):
    for outside,(pred,gain,parts) in enumerate(results):
        terms=[('response',key,pred[key],pred['observed']) for key in
                      ['base','U','N','UN','UF','UNFH',a.FULL,'WN']]
        for (key,attr),num in parts.items():
            if key=='pixel':
                terms.append(('orders_pixel',attr,num[:,None],(gain[a.FULL]-gain['base'])[:,None]))
            else:
                model=a.FULL if key=='orders' else key
                terms.append((key,attr,num,pred[model]-pred['base']))
        for width,off,label in m.labels(block):
            for target,key,x,y in terms:
                v=m.rebin(x,label)
                w=m.rebin(y,label)
                for i,case in enumerate(CASES if v.shape[1]>1 else ['pixels']):
                    if i and width!=6:
                        continue
                    for field in s.PRIMARY:
                        j=s.FIELDS.index(field)
                        yield dict(target=target,attribute=key,case=case,field=field,
                            outside=outside,width=width,offset=off,**ratio(v[:,i,j],w[:,i,j]))


def diagnostics(block,results):
    raw=[]
    def measures(pred):
        return dict(local=pred['U']-pred['shuffle'],companions=pred['UN']-pred['UF'],
                 prediction=pred['UN'],residual=pred['observed']-pred['UN'])
    def case(data,which):
        return data[:,CASES.index(which)]
    initial=measures(results[0][0])
    refit=measures(results[1][0])
    for key,x in initial.items():
        y=refit[key]
        for label,z in [('deep',case(x,'deep')-case(x,'main')),
                        ('strict',case(x,'strict')-case(x,'main')),
                        ('high',case(x,'high')-case(x,'low')),
                        ('mask',case(x,'mask5')-case(x,'select5')),
                        ('refit_mask',case(y,'mask5')-case(x,'mask5')),
                        ('both',case(y,'mask5')-case(x,'select5'))]:
            raw.append((dict(target=key,difference=label),z))
    for _,row in m.grids('stability',raw,block):
        yield row


def run():
    ref,z=m.p.collect()
    results=[compute(a.Library.load(ref,z,q),q) for q in (False,True)]
    t=pd.DataFrame(fractions(ref.blocks,results))
    u=pd.DataFrame(diagnostics(ref.blocks,results))
    print(t.query("field=='y4' and case in ['main','pixels'] and width==6 and outside==0")[
        ['target','attribute','share','se','interval','lower','upper']].to_string(index=False))
    print(u.query("field=='y4' and width==6")[['target','difference','value','se']].to_string(index=False))
    write_csv(m.OUT/'member_share.csv',t)
    write_csv(m.OUT/'member_stability.csv',u)


if __name__=='__main__':
    run()
