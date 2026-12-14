"""Z87. Regionally held out classification with paired retraining."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_increment_sample as b,radio_act_phase as fit

MODELS=['older','signed','magnitude']
COMPARISONS={'kink':(2,1),'joint':(2,0),'direction':(1,0)}
CASES=['main','raw','tight','rotated','halves','quadratic']


def partition(ra,case):
    if case=='halves':
        return b.s.s.region(ra,180)
    return b.s.s.region(ra,18,9 if case=='rotated' else 0)%5


def predict(a,y,fold,keep,models=None):
    """All fits with no test labels and no rows of the deleted region."""
    f=fold[keep]
    if len(np.unique(f))<2:
        raise ValueError('no training geography')
    eta=np.full((3,len(f)),np.nan)
    for j in np.unique(f):
        tr=keep&(fold!=j)
        test=keep&(fold==j)
        if np.any(test&tr):
            raise ArithmeticError('fold contamination')
        for i,label in enumerate(MODELS):
            x=a[:,:a.shape[1]-2+i]
            coeff=fit.fit(x[tr],y[tr])
            eta[i,f==j]=x[test]@coeff
            if models is not None:
                models(j,label,coeff,tr,test)
    if not np.isfinite(eta).all():
        raise ArithmeticError('failed prediction')
    return eta


def scores(eta,y):
    all_=fit.score(eta,y)
    gain=np.stack([all_[a,:,:2]-all_[b,:,:2] for a,b in COMPARISONS.values()])
    np.testing.assert_allclose(gain[1],gain[0]+gain[2],atol=1.e-13,rtol=1.e-11)
    return gain,all_


def groups(w,fold):
    h=abs(w.D.values)
    out=dict(all=np.ones(len(w),bool),S=w.code.values==0,M=w.code.values==1,
             bright=w.F.values>=40.,faint=w.F.values<40.,small=h<.05,
             moderate=(h>=.05)&(h<.2),large=h>=.2,not_large=h<.2,
             rising=w.D.values>=0.,falling=w.D.values<0.)
    out.update({'fold'+str(k):fold==k for k in np.unique(fold)})
    return out


def stats(out,meta,w,y,fold,gain,data):
    for group,ok in groups(w,fold).items():
        if not ok.any():
            continue
        rec=dict(**meta,section=group,used=ok.sum(),events=y[ok].sum(),controls=w.offset.values[ok].sum())
        for i,name in enumerate(MODELS):
            p=data[i,ok,5]
            out['score'].append(dict(**rec,model=name,expected=p.sum(),loss=data[i,ok,6].mean(),
                        brier=data[i,ok,7].mean(),p90=np.quantile(p,.9)))
        for i,name in enumerate(COMPARISONS):
            a=gain[i,ok,0]
            out['section'].append(dict(**rec,contrast=name,value=a.mean(),total=a.sum(),
                           brier=gain[i,ok,1].mean(),worst=a.min(),best=a.max()))
    edges=[0.,.01,.025,.05,.1,.2,.4,.6,.8,1.]
    for i,name in enumerate(MODELS):
        v=data[i,:,5]
        for j,(l,h) in enumerate(zip(edges[:-1],edges[1:],strict=True)):
            ok=(v>=l)&(v<h if h<1. else v<=h)
            if ok.any():
                out['calibration'].append(dict(**meta,model=name,bin=j,low=l,high=h,
                              used=ok.sum(),events=y[ok].sum(),expected=v[ok].sum()))


def run_case(out,w,key,case):
    a,names=b.design(w,key,case)
    y=w.y.values
    ra=w.ra.values
    fold=partition(ra,case)
    all_=np.ones(len(y),bool)
    meta=dict(target=key,case=case,n=len(y))
    def model(j,label,c,tr,test):
        for name,val in zip(names[:len(c)],c,strict=True):
            out['model'].append(dict(**meta,fold=j,model=label,ntrain=tr.sum(),ntest=test.sum(),
                                  train_events=y[tr].sum(),term=name,coef=val))
    gain,data=scores(predict(a,y,fold,all_,model),y)
    stats(out,meta,w,y,fold,gain,data)
    groups_={k:v for k,v in groups(w,fold).items() if k in
             (['all','bright','faint','S','M','not_large'] if case=='main' else ['all'])}
    measures=[]
    for step in b.s.GRID if case=='main' else b.s.GRID[:1]:
        region=b.s.s.region(ra,*step)
        ids=np.unique(region)
        k=len(ids)
        crit=t.isf(.0125,k-1)
        z=[]
        for h in ids:
            keep=region!=h
            v=scores(predict(a,y,fold,keep),y[keep])[0]
            z.append(np.stack([v[:,ok[keep],:].mean(axis=1) for ok in groups_.values()]))
        z=np.array(z)
        if not np.isfinite(z).all():
            raise ArithmeticError('unsupported subset')
        err=z.std(axis=0)*np.sqrt(k-1)
        for j,(section,ok) in enumerate(groups_.items()):
            point=gain[:,ok].mean(axis=1)
            for l,test in enumerate(COMPARISONS):
                for m,metric in enumerate(['log','brier']):
                    if section!='all' and (test=='direction' or metric!='log'):
                        continue
                    val=point[l,m]
                    se=err[j,l,m]
                    sample=z[:,j,l,m]
                    rec=dict(**meta,contrast=test,metric=metric,section=section,
                         width=step[0],offset=step[1],regions=k,used=ok.sum(),events=y[ok].sum(),
                         value=val,se=se,low=val-crit*se,high=val+crit*se,
                         min_delete=sample.min(),max_delete=sample.max())
                    measures.append(rec)
                    if section=='all' and metric=='log' and case=='main':
                        out['delete'].extend(dict(**meta,contrast=test,width=step[0],offset=step[1],
                            region=rid,removed=(region==rid).sum(),value=g)
                            for rid,g in zip(ids,sample,strict=True))
    out['grid'].extend(measures)
    for keys,rows in pd.DataFrame(measures).groupby(['contrast','metric','section'],sort=False):
        k,l,m=keys
        primary=int(case=='main' and key in ['north','south'] and keys==('kink','log','all'))
        out['main'].append(dict(**meta,contrast=k,metric=l,section=m,
                 primary=primary,used=rows.used.iloc[0],events=rows.events.iloc[0],
                 grids=len(rows),minimum=rows.regions.min(),value=rows.value.iloc[0],
                 se=rows.se.iloc[0],max_se=rows.se.max(),low=rows.low.min(),high=rows.high.max(),
                 min_delete=rows.min_delete.min(),max_delete=rows.max_delete.max()))
    print(key,case,len(y),int(y.sum()),gain[:,:,0].mean(axis=1),flush=True)


def run():
    tab=b.collect()
    out={k:[] for k in ['flow','model','score','section','calibration','grid','delete','main']}
    for key in b.TARGETS:
        x=b.select(tab,key)
        b.selection(x,key,out['flow'])
        main=x[x.found]
        for case in CASES if key in ['north','south'] else ['main']:
            rows=main
            if case=='tight':
                w=b.select(tab,key,5)
                rows=w[w.found]
            run_case(out,rows,key,case)
        for k in out:
            print(k,len(out[k]),end=' ')
        print(flush=True)
    for k,rows in out.items():
        b.write(k,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
