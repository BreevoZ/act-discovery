"""Z88. Compare specific radio measurements in regional forecasts at identical positions."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_increment as m

b=m.b
BASE={'total_early':('full','early'),'total_late':('full','late'),
      'average_early':('average','early'),'average_late':('average','late'),
      'practical':('full','first_only'),'pair':('full','average'),'kink':('full','signed'),
      'direction':('signed','average')}
EXTRA={'no_old':('none_full','none_signed'),'with_s':('s_full','s_signed'),
        'with_n':('n_full','n_signed'),'older':('full','none_full'),
        'add_s':('full','n_full'),'add_n':('full','s_full')}
DIFF={'attenuate_s':('with_s','kink'),'attenuate_n':('with_n','kink')}


def radio_epoch(w,key,early):
    t=w.copy()
    f=(w.flux if early else w.p_flux)
    t['F']=f
    if key in ['both','south']:
        t['H']=np.log(w.s_flux/f)
    if key in ['both','north']:
        t['A']=np.log(w.n_flux/f)/b.NORTH
    x=b.older(b.shape(t),t,key)
    return x


def matrix(x):
    z=np.column_stack(list(x.values())).astype(float)
    if not np.isfinite(z).all():
        raise ArithmeticError('nonfinite ablation')
    return z


def design(w,key):
    # Mask integrated flux independently of both surveys' structural proxies.
    x,names=b.design(w,key)
    early=radio_epoch(w,key,True)
    late=radio_epoch(w,key,False)
    if not list(early)==list(late)==names[:-2]:
        raise ValueError('radio order')
    remove=['M','sep','major','minor']
    first={k:z for k,z in early.items() if k not in remove and not k.startswith('p_')}
    table=dict(average=x[:,:-2],signed=x[:,:-1],full=x,early=matrix(early),
               late=matrix(late),first_only=matrix(first))
    if key=='both':
        for tag,drop in [('none','AHB'),('s','AB'),('n','HB')]:
            cols=[j for j,k in enumerate(names) if k[0] not in drop]
            if names[cols[-1]]!='magnitude' or names[cols[-2]]!='signed':
                raise ValueError('missing contrast')
            table[tag+'_signed']=x[:,cols[:-1]]
            table[tag+'_full']=x[:,cols]
    return table


def predict(table,y,fold,keep):
    f=fold[keep]
    z=np.full((len(table),len(f)),np.nan)
    if len(np.unique(f))<2:
        raise ValueError('fold')
    for j in np.unique(f):
        tr=keep&(fold!=j)
        test=keep&(fold==j)
        for i,a in enumerate(table.values()):
            z[i,f==j]=a[test]@m.fit.fit(a[tr],y[tr])
    if not np.isfinite(z).all():
        raise ArithmeticError('missing')
    return z


def gain(table,eta,y,key):
    scores=m.fit.score(eta,y)
    pair=dict(zip(table,scores,strict=True))
    comparisons={**BASE,**(EXTRA if key=='both' else {})}
    delta={k:pair[a][:,:2]-pair[c][:,:2] for k,(a,c) in comparisons.items()}
    if key=='both':
        delta.update({k:delta[a]-delta[c] for k,(a,c) in DIFF.items()})
        np.testing.assert_allclose(delta['attenuate_s'],
                 pair['signed'][:,:2]-pair['s_signed'][:,:2]-delta['add_n'],atol=1.e-12)
    for name in ['early','late']:
        np.testing.assert_allclose(delta['total_'+name],delta['average_'+name]+delta['pair'],
                                   atol=1.e-12)
    return pair,delta


def groups(w,key):
    h=abs(w.D.values)
    sections=dict(all=np.ones(len(h),bool),ordinary=h<.20,large=h>=.20)
    if key=='both':
        sections.update(steep=w.B.values<-.5,flat=w.B.values>=-.5)
    return sections


def compare(out,w,key):
    x=design(w,key)
    y=w.y.values
    ra=w.ra.values
    fold=m.partition(ra,'main')
    keep=np.ones(len(ra),bool)
    z=predict(x,y,fold,keep)
    labels,delta=gain(x,z,y,key)
    # Reproduce all three Z87 models by the independent held-out implementation.
    reference=m.predict(x['full'],y,fold,keep)
    np.testing.assert_allclose(z[:3],reference,atol=1.e-9,rtol=1.e-9)
    sub=groups(w,key)
    def aggregate(diff,mask):
        a=np.stack(list(diff.values()))
        return np.stack([a[:,ok[mask]].mean(axis=1) for ok in sub.values()])
    point=aggregate(delta,keep)
    for k,ok in sub.items():
        for name,scores in labels.items():
            p=scores[ok,5]
            out['risk'].append(dict(target=key,section=k,n=ok.sum(),events=y[ok].sum(),
                     model=name,features=x[name].shape[1],expected=p.sum(),
                     loss=scores[ok,6].mean(),brier=scores[ok,7].mean(),
                     worst=scores[ok,6].max(),n_high=(p>.5).sum()))
        for name,d in delta.items():
            out['tail'].append(dict(target=key,section=k,n=ok.sum(),contrast=name,
                     value=d[ok,0].mean(),total=d[ok,0].sum(),worst=d[ok,0].min(),
                     best=d[ok,0].max(),positive=(d[ok,0]>0.).sum()))
    values=[]
    for step in b.s.GRID:
        region=b.s.s.region(ra,*step)
        ids=np.unique(region)
        k=len(ids)
        crit=t.isf(.0125,k-1)
        estimates=[]
        for i in ids:
            keep=region!=i
            eta=predict(x,y,fold,keep)
            _,v=gain(x,eta,y[keep],key)
            estimates.append(aggregate(v,keep))
        arr=np.stack(estimates)
        if not np.isfinite(arr).all():
            raise ArithmeticError('unsupported group')
        err=arr.std(axis=0)*np.sqrt(k-1)
        for j,(label,ok) in enumerate(sub.items()):
            for i,name in enumerate(delta):
                for h,metric in enumerate(['log','brier']):
                    if label!='all' and metric=='brier':
                        continue
                    e=err[j,i,h]
                    a=point[j,i,h]
                    values.append(dict(target=key,section=label,contrast=name,metric=metric,
                        n=ok.sum(),width=step[0],offset=step[1],regions=k,value=a,se=e,
                        low=a-crit*e,high=a+crit*e,min_delete=arr[:,j,i,h].min(),
                        max_delete=arr[:,j,i,h].max()))
                    if label=='all' and metric=='log':
                        out['delete'].extend(dict(target=key,contrast=name,width=step[0],
                                offset=step[1],region=g,value=r) for g,r in
                                zip(ids,arr[:,j,i,h],strict=True))
        print(key,step,k,flush=True)
    out['grid'].extend(values)
    for (section,name,metric),w0 in pd.DataFrame(values).groupby(
            ['section','contrast','metric'],sort=False):
        focus=int(section=='all' and name in DIFF and metric=='log')
        out['main'].append(dict(target=key,section=section,contrast=name,metric=metric,
                 focus=focus,n=w0.n.iloc[0],minimum=w0.regions.min(),value=w0.value.iloc[0],
                 se=w0.se.iloc[0],max_se=w0.se.max(),low=w0.low.min(),high=w0.high.max(),
                 min_delete=w0.min_delete.min(),max_delete=w0.max_delete.max()))


def run():
    w=b.collect(False)
    out={k:[] for k in ['main','risk','tail','grid','delete']}
    for key in ['both','south','north']:
        z=b.select(w,key)
        compare(out,z[z.found],key)
    for k,data in out.items():
        b.write('ablation_'+k,data)
    print(pd.DataFrame(out['main']).query('focus==1').to_string(index=False))


if __name__=='__main__':
    run()
