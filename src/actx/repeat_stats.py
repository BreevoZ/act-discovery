"""W4b. Blind template projection and controls using regional scores on the observed surveys."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .edge_profile import covariance,groups,vector,holm,omnibus
from .repeat_measure import load
from .repeat_forecast import metric,WEIGHT,SCALES,SAMPLES,OUT


def projection(y,terms,V,bias,n,weighting='information'):
    f,c,info=metric(terms,V,bias)
    s=info.copy()
    if weighting=='count':
        s=n.astype(float)
    elif weighting=='equal':
        s=np.ones(len(n))
    elif weighting!='information':
        raise ValueError('Unknown region weights')
    w=s/s.sum()
    h=c/info[:,None]
    raw=(y*h).sum(axis=1)
    u=(f['no_velocity']*h).sum(axis=1)
    local=raw-u
    a=w@local
    z=w*(local-a)
    err=np.sqrt(covariance(z))
    se_zero=np.sqrt(covariance(w*(raw-w@raw)))
    removed=a-z/(1.-w)
    return dict(groups=len(n),galaxies=n.sum(),amplitude=a,se=err,t0=a/err,t1=(a-1.)/err,
                zero=-w@u,measured=w@raw,signal_se=se_zero,t_signal=w@raw/se_zero,
                delete_min=removed.min(),delete_max=removed.max(),max_region=w.max(),
                effective=1./(w@w),leverage=max(abs(z))/err,assignment_se=np.sqrt((w*w)@(1./info))),z,h,w,local


def fits(tag,f,data,j):
    y=data['signal'][:,j,1:]
    V=f['V'][:,j,1:,1:]
    terms=f['basis'][:,j,1:]
    n=f['n']
    b=SAMPLES[tag][2]
    blocks=f['block']
    mixed=(f['north']>0.)&(f['north']<1.)
    key=dict(sample=tag,weight=WEIGHT[j])
    all_cells=np.ones(len(n),bool)
    for option,mask in [('main',all_cells),('ngc',f['north']==1.),('sgc',f['north']==0.),
                        ('count',all_cells),('equal',all_cells),('lower_bias',all_cells),
                        ('higher_bias',all_cells),('small',n<1000),('large',n>=1000)]:
        if mask.sum()<4:
            continue
        bias=b*dict(lower_bias=.8,higher_bias=1.2).get(option,1.)
        mode=option if option in ('count','equal') else 'information'
        result,z,h,w,local=projection(y[mask],terms[mask],V[mask],bias,n[mask],mode)
        yield 'controls',dict(**key,option=option,mixed=mixed.sum(),**result)
        if option!='main':
            continue
        for k in range(len(blocks)):
            yield 'scores',dict(**key,block=blocks[k],galaxies=n[k],north=f['north'][k],
                               estimate=local[k],share=w[k],score=z[k],
                               **dict(zip(SCALES[1:],h[k])))
        for config,Q in groups(z[:,None],blocks):
            se=np.sqrt(covariance(Q)[0,0])
            yield 'geography',dict(**key,**config,groups=len(Q),se=se,t0=result['amplitude']/se,
                                   t1=(result['amplitude']-1.)/se)
        for k in [0,1]:
            stat=result[f't{k}']
            p=student.sf(stat,len(w)-1) if k==0 else 2.*student.sf(abs(stat),len(w)-1)
            yield 'tests',dict(**key,reference=k,amplitude=result['amplitude'],se=result['se'],t=stat,p=p)
        # Same regional weights at each angular scale. The matched statistic refines this by
        # using the full angular null covariance in every cell.
        models,_,_=metric(terms,V,b)
        mean,S=vector(y,w)
        error=covariance(S).diagonal()**.5
        vals={k:w@p for k,p in models.items()}
        for k,theta in enumerate(SCALES[1:]):
            yield 'angles',dict(**key,scale=theta,value=mean[k],se=error[k],
                               **{name:x[k] for name,x in vals.items()})
        for name,x in vals.items():
            yield 'global',dict(**key,model=name,**omnibus(mean-x,S))


def main():
    out={}
    for tag in SAMPLES:
        f=load(tag)
        data=load(tag,'scores')
        for k in ['block','n']:
            np.testing.assert_equal(f[k],data[k])
        for j in range(2):
            for name,row in fits(tag,f,data,j):
                out.setdefault(name,[]).append(row)
    t={k:pd.DataFrame(v) for k,v in out.items()}
    a=t['tests']
    u=(a.weight=='unit')
    assert u.sum()==6
    a.loc[u,'holm']=holm(a.loc[u,'p'].values)
    d=t['controls'].query('option=="main"').merge(pd.read_csv(OUT/'repeat_forecast.csv'),
                             on=['sample','weight'],validate='one_to_one')
    np.testing.assert_allclose(d.assignment_se,d.null_se)
    np.testing.assert_allclose(d.zero_x,d.zero_y)
    for name,v in t.items():
        v.to_csv(OUT/f'repeat_{name}.csv',index=False,float_format='%.12g')
    print(a.to_string(index=False))
    print(t['controls'].query('option=="main"')[['sample','weight','zero','measured','t_signal',
          'delete_min','delete_max','max_region','leverage']].round(5).to_string(index=False))


if __name__=='__main__':
    main()

