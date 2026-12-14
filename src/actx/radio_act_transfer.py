"""Z84. Can a radio-only strip offset predict individual ACT outcomes?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_act_transfer_data as a
from .compact import write_csv

m,b,s,d=a.m,a.b,a.s,a.d
CASES=['raw','sumss','reverse','half','twice','peak','compact','bright','paired',
       'difference','both','phase','joint','hold_raw','hold']
OUTPUT=m.DETAILS+['error','absolute_gain']


def design(v,fold,est):
    f,w,q=v.flux.values,v.alpha.values,v.odd.values
    sign=np.where(v.area=='north',1.,-1.)
    h={k:arr[fold]*sign for k,arr in est.items()}
    base=h['sumss']
    odd=b.G['south']*q
    changes=dict(raw=0.,sumss=base,reverse=-base,half=.5*base,twice=2.*base,peak=h['peak'],
           compact=h['compact'],bright=h['bright'],paired=h['paired'],difference=h['difference'],
           both=h['difference'],phase=odd,joint=base+odd)
    x={k:m.features(f*np.exp(-h['nvss']) if k=='both' else f,w+u/d.RATIO)
          for k,u in changes.items()}
    if list(x)!=CASES[:-2]:
        raise ValueError('model names')
    return x


def forecast(x,north,fold,y):
    pred=np.full((len(CASES),len(y)),np.nan)
    for target in [True,False]:
        train=north!=target
        test=~train
        raw=m.fit(x['raw'][train],y[train])
        phase=m.fit(x['phase'][train],y[train])
        for j,key in enumerate(x):
            coeff=phase if key in ['phase','joint'] else raw
            pred[j,test]=x[key][test]@coeff
        for k in np.unique(fold[test]):
            take=train&(fold!=k)
            check=test&(fold==k)
            coef=m.fit(x['raw'][take],y[take])
            pred[-2,check]=x['raw'][check]@coef
            pred[-1,check]=x['sumss'][check]@coef
    if not np.isfinite(pred).all():
        raise ArithmeticError('holdout coverage')
    return pred


def score(eta,y):
    # Hold and hold_raw use an identically restricted training reference.
    z=m.score(eta,y)
    z[-2:]=m.score(eta[-2:],y)
    return z


def sections(data,y,groups):
    out={}
    for key,ok in groups.items():
        if not ok.any():
            raise ValueError('empty scoring group')
        avg=data[:,ok].mean(axis=1)
        z=avg[:,5]-y[ok].mean()
        gain=abs(z[0])-abs(z)
        gain[-2:]=abs(z[-2])-abs(z[-2:])
        out[key]=np.c_[avg,z,gain]
    return out


def actual(v,fold,est,groups,out):
    x=design(v,fold,est)
    params={}
    for name in b.TASKS:
        y=v[name].values
        z=forecast(x,groups['north'],fold,y)
        legacy=m.evaluate({'raw':x['raw'],'phase':x['phase']},groups['north'],y,groups['all'])
        np.testing.assert_allclose(z[[0,CASES.index('phase')]],legacy,atol=1.e-10)
        data=score(z,y)
        params[name]=sections(data,y,groups)
        for j,key in enumerate(CASES):
            for side in ['south','north']:
                i=groups[side]
                records={'bins':[]}
                m.diagnostics(records,key,name,data[j,i,5],y[i])
                out['bins'].extend(dict(section=side,**u) for u in records['bins'])
            for section,h in params[name].items():
                mask=groups[section]
                out['mean'].append(dict(task=name,case=key,section=section,
                    n=mask.sum(),events=y[mask].sum(),**dict(zip(OUTPUT,h[j],strict=True))))
    return params


def deletion(v,c,step,fold,masks,groups,vals,out):
    ra=v.ra.values
    loc=s.region(ra,*step)
    ids=np.union1d(loc,s.region(c.ra,*step))
    meta=dict(width=step[0],offset=step[1],regions=len(ids))
    names=['all','south','north']+(['original','faint'] if step==b.GRID[0] else [])
    data={k:{j:[] for j in names} for k in b.TASKS}
    radios=[]
    for i in ids:
        cal=a.trim(c.ra,i,step)
        if (loc==i).any():
            a.verify_ids(c,cal,v[loc==i])
        radios.append(a.estimate(c,cal))
        coeff=a.cross(c,masks,cal)
        keep=loc!=i
        sub={k:groups[k][keep] for k in names}
        w=v[keep]
        x=design(w,fold[keep],coeff)
        for task in b.TASKS:
            y=w[task].values
            z=forecast(x,sub['north'],fold[keep],y)
            h=sections(score(z,y),y,sub)
            for key,tbl in h.items():
                data[task][key].append(tbl)
            out['delete'].append(dict(**meta,task=task,region=i,n=len(y),
                value=h['all'][CASES.index('sumss'),0],radio=radios[-1]['sumss']))
    for task in b.TASKS:
        for key,z in data[task].items():
            x=np.array(z)
            w=vals[task][key]
            err=x.std(axis=0)*np.sqrt(len(ids)-1.)
            half=t.isf(.0125,len(ids)-1)*err
            fields=[0,1] if key in ['all','faint','original'] else [0,1,8,9]
            for j,case in enumerate(CASES):
                if step!=b.GRID[0] and key!='all' and case not in ['raw','sumss','joint','hold']:
                    continue
                for l in fields:
                    value=w[j,l]
                    out['grid'].append(dict(**meta,task=task,case=case,section=key,
                              metric=OUTPUT[l],value=value,se=err[j,l],low=value-half[j,l],
                              high=value+half[j,l],min_delete=x[:,j,l].min(),max_delete=x[:,j,l].max()))
    return pd.DataFrame(radios)


def summarize(out):
    z=pd.DataFrame(out['grid'])
    for (task,key,case,field),h in z.groupby(['task','section','case','metric']):
        p=int(field=='log' and case=='sumss' and key=='all')
        if p and len(h)!=7:
            raise ValueError('missing primary deletion')
        x=h.iloc[0]
        out['main'].append(dict(task=task,primary=p,section=key,case=case,metric=field,
              value=x.value,se=x.se,grids=len(h),max_se=h.se.max(),regions=x.regions,
              minimum=h.regions.min(),low=h.low.min(),high=h.high.max(),
              min_delete=h.min_delete.min(),max_delete=h.max_delete.max()))


def run():
    out={k:[] for k in ['fits','radio','mean','bins','grid','delete','main']}
    v=b.mask()
    c=a.inputs()
    fold,masks=a.splits(v,c)
    groups=m.group(v)
    groups.update({'fold'+str(i):fold==i for i in range(a.FOLDS)})
    valid=np.ones(len(c.ra),bool)
    raw=a.estimate(c,valid,out['fits'])
    est=a.cross(c,masks,valid,out['fits'])
    params=actual(v,fold,est,groups,out)
    old=pd.read_csv(d.o.ROOT/'results'/'radio_act_phase_summary.csv')
    for task in b.TASKS:
        for case,name in [('raw','raw'),('phase','south')]:
            prev=old[(old.task==task)&(old.section=='all')&(old['case']==name)]
            np.testing.assert_allclose(params[task]['all'][CASES.index(case),:8],
                            prev[m.DETAILS].values[0],atol=1.e-10,rtol=0.)
    for step in b.GRID:
        dr=deletion(v,c,step,fold,masks,groups,params,out)
        for key,value in raw.items():
            err=dr[key].std(ddof=0)*np.sqrt(len(dr)-1)
            w=t.isf(.025,len(dr)-1)*err
            out['radio'].append(dict(term=key,width=step[0],offset=step[1],regions=len(dr),
                        value=value,se=err,low=value-w,high=value+w))
        print('completed',step,len(dr),flush=True)
    summarize(out)
    for key,x in out.items():
        write_csv(d.o.ROOT/'results'/('radio_act_transfer_'+key+'.csv'),pd.DataFrame(x))
    print(pd.DataFrame(out['fits']).query("term=='sumss'").to_string(index=False))
    print(pd.DataFrame(out['main']).query("primary==1").to_string(index=False))


if __name__=='__main__':
    run()
