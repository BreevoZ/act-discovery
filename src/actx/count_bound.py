"""S1b. Test whether one count could account for the observed boundary excess."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .pivotal import analyze,result,masks,apply
from .pivotal_analysis import SELECT,PATH,OUT,selections,fraction,inputs
from .inference import holm


def bound(a,q,k,th,**kw):
    # Both terms use the same overall number of targets, including N=threshold.
    assert a.Ngal.values[k].min()>=th
    v=np.column_stack([q,q[:,0]*(a.Ngal.values==th)])
    u=analyze(a,v,k,**kw)
    d=result(u,[1.,-1.,0.])
    excess=result(u,[1.,-1.,-1.])
    r=fraction(a,v[:,0]-v[:,1]-v[:,2],v[:,0]-v[:,1],k,**kw)
    return dict(threshold=th,n=k.sum(),exact_n=int(((a.Ngal.values==th)&k).sum()),blocks=u['blocks'],
                inside=u['avg'][0],outside=u['avg'][1],jump=d['estimate'],jump_se=d['se'],
                exact_in=u['avg'][2],exact_se=np.sqrt(u['cov'][2,2]),
                remainder=excess['estimate'],se=excess['se'],t=excess['t'],p=t.sf(excess['t'],u['blocks']-1),
                max_frac=excess['max_frac'],ratio=r['ratio'],kind=r['set95'],left=r['ratio_lo'],right=r['ratio_hi'])


def main():
    a,p=inputs()
    b=masks(a,p)
    with np.load(PATH) as file:
        np.testing.assert_equal(a.id.values,file['ids'])
        actual={k:file[k] for k in ['primary','separated','tight','remote','negative']}
    records=[]
    for key,q in actual.items():
        for th in range(6,26):
            k=selections(a,key,th)
            records.append(dict(window=key,**bound(a,q,k,th)))
    df=pd.DataFrame(records)
    df.to_csv(OUT/'bound_curves.csv',index=False,float_format='%.12g')
    tests=df[df.window.isin(['primary','separated'])&df.threshold.isin(SELECT)].copy()
    tests['holm_4']=holm(tests.p)
    print(tests.round(6).to_string(index=False),flush=True)
    tests.to_csv(OUT/'bound_primary.csv',index=False,float_format='%.12g')
    checks=[]
    for key in ['primary','separated']:
        q=actual[key]
        for name,mask,y,opt in [('narrow',None,apply(p,b[key],h=.1),{}),
                                ('raw',None,apply(p,b[key],'raw'),{}),('net',None,apply(p,b[key],'net'),{}),
                                ('quadratic',None,apply(p,b[key],order=2),{}),('wide',None,q,dict(width=12.)),
                                ('shift',None,q,dict(offset=3.)),('spec',a.spec==1,q,{}),
                                ('photo',a.spec==0,q,{}),('lo_z',a.z<=.70,q,{}),('hi_z',a.z>.70,q,{}),
                                ('i',a.source==1,q,{}),('no_i',a.source==2,q,{})]:
            for th in SELECT:
                k=selections(a,key,th)
                if mask is not None:
                    k&=mask.values
                checks.append(dict(window=key,variant=name,**bound(a,y,k,th,**opt)))
    pd.DataFrame(checks).to_csv(OUT/'bound_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
