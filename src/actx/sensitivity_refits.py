"""Z37. Retrain under regional resampling and optimize the entire admissible path."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from . import sensitivity_fit as h,member_mark_validation as v
from .compact import write_csv

s,p=h.s,h.poly
SEED=481949
DESIGNS=[(6.,0.,3999),(12.,6.,1499),(24.,0.,1499)]
TOL=2.e-8
THREADS=3
KEYS=['observed','initial','last','change','peak','gap0','gap1','gap','gap_floor','minimum','floor']


def extremum(obj,w,verify=False):
    obs,power,args=h.moments(obj,w)
    try:
        first,delta,eig=p.coefficients(*args)
    except np.linalg.LinAlgError:
        return [dict(field=field,status='matrix') for field in s.PRIMARY]
    floor=1.-.5*eig.max()
    if floor<=p.FLOOR:
        return [dict(field=field,status='unstable',floor=floor) for field in s.PRIMARY]
    out=[]
    for i,field in enumerate(s.PRIMARY):
        r=p.Track(first[0,i],delta[0,i],eig)
        ref=obs[0,i]
        last=r.value(.5)
        b=r.range(.5,tol=TOL)
        test,root=r.witness(ref,b)
        if verify:
            for x in set([0.,.5,b['argmax'],b['argmin']]):
                true,direct=h.direct(obj,w,x)
                np.testing.assert_allclose(true,obs,atol=1.e-11)
                np.testing.assert_allclose(direct[0,i],r.value(x),rtol=1.e-9,atol=1.e-11)
        out.append(dict(field=field,status='ok',observed=ref,initial=r.base,last=last,
             change=last-r.base,peak=b['maximum'],peak_t=b['argmax'],minimum=b['minimum'],
             gap0=ref-r.base,gap1=ref-last,gap=ref-b['maximum'],gap_floor=ref-b['upper'],
             floor=floor,error=b['error'],cells=b['cells'],outcome=test,
             root=root if root is not None else -1.))
    return out


def samples(obj,width,off,draws,seed):
    labels=s.geo.merge_blocks(obj.problem.block,width,off)
    _,ix=np.unique(labels,return_inverse=True)
    ix=ix.ravel()
    n=ix.max()+1
    q=v.direct_weights(n,draws,seed)
    def trial(i):
        w=q[i][ix]
        return extremum(obj,w,verify=i in [0,1,n+1,n+2])
    begin=monotonic()
    rows=[]
    with ThreadPoolExecutor(max_workers=THREADS) as pool:
        for lo in range(0,len(q),96):
            idx=range(lo,min(len(q),lo+96))
            for i,results in zip(idx,pool.map(trial,idx),strict=True):
                kind='original' if i==0 else ('delete' if i<=n else 'bootstrap')
                for row in results:
                    rows.append(dict(width=width,offset=off,groups=n,trial=i,kind=kind,seed=seed,**row))
            if lo%480==0 or lo+96>=len(q):
                print('regional refits',width,off,i+1,len(q),round(monotonic()-begin,2),flush=True)
    return pd.DataFrame(rows)


def summarize(data):
    for (width,off,field),row in data.groupby(['width','offset','field'],sort=False):
        actual=row[row.kind=='original'].iloc[0]
        if actual.status!='ok':
            raise ArithmeticError('no baseline')
        n=actual.groups
        for kind in ['delete','bootstrap']:
            raw=row[row.kind==kind]
            ok=raw[raw.status=='ok']
            meta=dict(width=width,offset=off,field=field,kind=kind,groups=n,
                      seed=actual.seed,total=len(raw),valid=len(ok),failures=len(raw)-len(ok))
            if len(ok)==0:
                yield dict(**meta,term='invalid')
                continue
            info=dict(crossing=(ok.outcome=='cross').sum(),unresolved=(ok.outcome=='unresolved').sum(),
                   always_above=(ok.outcome=='above').sum(),always_below=(ok.outcome=='below').sum(),
                   interior_peak=((ok.peak_t>0.)&(ok.peak_t<.5)).sum(),
                   zero_peak=(ok.peak_t==0.).sum(),end_peak=(ok.peak_t==.5).sum(),
                   max_error=ok.error.max(),max_cells=ok.cells.max())
            for key in KEYS:
                a=ok[key].values
                lo,hi=np.quantile(a,[.025,.975])
                std=a.std(ddof=1) if len(a)>1 else np.nan
                se=std
                if kind=='delete':
                    se=std*(n-1)/np.sqrt(n) if len(a)==n else np.nan
                yield dict(**meta,**info,term=key,value=actual[key],se=se,
                           mean=np.mean(a),lower=lo,upper=hi,minimum=a.min(),maximum=a.max())


def run():
    ref,z=h.t.m.collect()
    survey=h.observed(ref,z,main_only=True)
    rows=[]
    for j,(width,off,draws) in enumerate(DESIGNS):
        b=samples(survey,width,off,draws,SEED+j)
        rows.extend(summarize(b))
        # Preserve all failed outcomes. Successful draws can be recreated from the seed.
        if (b.status!='ok').any():
            write_csv(s.OUT/('sensitivity_failure_'+str(j)+'.csv'),b[b.status!='ok'])
    result=pd.DataFrame(rows)
    ref=pd.read_csv(s.OUT/'sensitivity_limits.csv')
    for field in s.PRIMARY:
        old=ref[(ref.field==field)&(ref.model=='base')&(ref['case']=='main')&(ref.domain=='main')].iloc[0]
        new=result[(result.field==field)&(result.term=='gap')]
        np.testing.assert_allclose(new.value,old.min_gap,atol=TOL)
        if not (new.max_error<=TOL*1.0001).all():
            raise ArithmeticError('numerical tolerance')
        print(new[['width','kind','field','valid','crossing','lower','upper','se','interior_peak']].to_string(index=False))
    write_csv(s.OUT/'sensitivity_refits.csv',result)


if __name__=='__main__':
    run()
