"""S1. Estimate discontinuities for the full optical selection and a raised member threshold."""
import numpy as np
import pandas as pd
from .pivotal_pairs import inputs,atomic,DERIVED
from .pivotal import masks,apply,contrast,weights,intercepts,analyze
from .angular_analysis import OUT
from .inference import holm
from .ratios import fieller

SELECT=[6,10]
ALL=['primary','negative','all']
SPEC=['tight','adjacent','separated','precise','front','back','remote']
PATH=DERIVED/'pivotal_primary.npz'


def selections(a,key,threshold):
    k=a.selected.values&(a.Ngal.values>=threshold)
    if key in SPEC:
        k&=np.isfinite(a.ref.values)
    return k


def fraction(a,num,denom,keep,**kw):
    v=analyze(a,np.column_stack([num,denom]),keep,**kw)
    x,y=v['avg']
    kind,lo,hi=fieller(x,y,v['cov'],v['blocks'])
    return dict(ratio=x/y if y else np.nan,set95=kind,ratio_lo=lo,ratio_hi=hi,
                num=x,den=y,den_se=np.sqrt(v['cov'][1,1]),den_t=y/np.sqrt(v['cov'][1,1]))


def diff(v):
    return v[:,0]-v[:,1]


def basic(a,p,bins):
    v={key:apply(p,bins[key]) for key in ALL+SPEC}
    primary=[]
    results=[]
    ratios=[]
    for th in SELECT:
        for key,q in v.items():
            k=selections(a,key,th)
            r=dict(threshold=th,window=key,**contrast(a,q,k))
            results.append(r)
            if key in ['primary','separated']:
                primary.append(r)
            ratios.append(dict(threshold=th,window=key,kind='jump_inside',n=k.sum(),
                               **fraction(a,diff(q),q[:,0],k)))
        k=selections(a,'separated',th)
        for key in ['all','precise','primary']:
            ratios.append(dict(threshold=th,window='separated',kind='share_'+key,n=k.sum(),
                               **fraction(a,diff(v['separated']),diff(v[key]),k)))
        for key in ['tight','separated','adjacent']:
            if key=='tight':
                np.testing.assert_allclose(v[key]+v['separated']+v['adjacent'],v['precise'],atol=1.e-11)
    atomic(PATH,ids=a.id.values,**v)
    out=pd.DataFrame(primary)
    out['holm_4']=holm(out.p)
    out.to_csv(OUT/'pivotal_primary.csv',index=False,float_format='%.12g')
    print(out[['threshold','window','n','blocks','inside','outside','estimate','se','t','p','holm_4']].round(6).to_string(index=False),flush=True)
    pd.DataFrame(results).to_csv(OUT/'pivotal_stats.csv',index=False,float_format='%.12g')
    pd.DataFrame(ratios).to_csv(OUT/'pivotal_fractions.csv',index=False,float_format='%.12g')
    return v


def run_variants(a,p,bins,v):
    rows=[]
    for key in ['primary','separated','negative','remote']:
        masks0=[selections(a,key,j) for j in SELECT]
        d=apply(p,bins[key])
        tests=[('base',d),('raw',apply(p,bins[key],'raw')),('deep',apply(p,bins[key],'deep')),
               ('no_imaging',apply(p,bins[key],'no_imaging')),('random',apply(p,bins[key],'random')),
               ('net',apply(p,bins[key],'net')),('donut',apply(p,bins[key],donut=.005)),
               ('quadratic',apply(p,bins[key],order=2))]
        for h in [.05,.075,.10,.15,.25]:
            tests.append((f'h{h:.3f}',apply(p,bins[key],h=h)))
        for tag,q in tests:
            for t,k in zip(SELECT,masks0):
                rows.append(dict(variant=tag,threshold=t,window=key,**contrast(a,q,k)))
        for tag,subset in [('photo',a.spec==0),('spec',a.spec==1),('i',a.source==1),
                           ('no_i',a.source==2),('matched',a.match),('photo_match',(a.spec==0)&a.match),
                           ('spec_only',(a.spec==1)&~a.match),('strict',a.ratio<=.7),
                           ('high_z',a.z>.70),('low_z',a.z<=.7),('north',a.dec>=20.),('south',a.dec<20.),
                           ('high_mass',a.mass>=1.),('low_mass',a.mass<1.),
                           ('strict_guard',(a.guard8>=.8)&(a.guard30>=.85))]:
            for t,k in zip(SELECT,masks0):
                rows.append(dict(variant=tag,threshold=t,window=key,**contrast(a,d,k&subset.values)))
        for tag,opt in [('wide_blocks',dict(width=12.)),('shift_grid',dict(offset=3.))]:
            for t,k in zip(SELECT,masks0):
                rows.append(dict(variant=tag,threshold=t,window=key,**contrast(a,d,k,**opt)))
    pd.DataFrame(rows).to_csv(OUT/'pivotal_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    a,p=inputs()
    bins=masks(a,p)
    v=basic(a,p,bins)
    run_variants(a,p,bins,v)
