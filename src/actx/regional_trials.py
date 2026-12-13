"""Z24g. Predicted lower bounds for fixed-error sky maxima under model exposures."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import regional_floor as q,even_sign_transfer as v,even_gaussian as g
from .compact import write_csv

SEED=423981
TRIALS=16384
TARGETS=[0.,.01,.02,.03,.04,.05]
SIZES=[16,43,216]
OUT=g.OUT


def models():
    """Recover the same designs as the sign-orbit and Gaussian audits."""
    for tag in v.FAMILIES:
        block,y,d,_=v.family(tag)
        corr=None
        if tag=='Z24':
            z=y/np.linalg.norm(y,axis=0)
            corr=z.T@z
        for width in (6.,18.,36.):
            f=v.s.grid(block,y,d,width,0.)
            yield tag,width,'survey',f.d,corr
        if tag=='Z24':
            tab=pd.read_csv(OUT/'even_gaussian_grids.csv')
            np.testing.assert_array_equal(tab.block,block)
            a=g.group_sum(d,tab.balanced.to_numpy())
            yield tag,36.,'balanced',a/a.sum(axis=0),corr
            for width,size in zip([6.,18.,36.],SIZES[::-1]):
                yield tag,width,'equal',np.full((size,len(corr)),1./size),corr


def predictions(tag,width,case,d,corr):
    active=(d>0).sum(axis=0)
    info=dict(family=tag,width=width,case=case,tests=d.shape[1],groups=len(d),
              min_groups=active.min(),max_groups=active.max(),
              effective=np.median(1./(d*d).sum(axis=0)),peak=d.max())
    records=[]
    for risk in TARGETS:
        t=q.cutoff(active,risk)
        cap=q.union_reference(active,t)
        model=q.combine(d,t,corr)
        for draws in [0,511]:
            factor=q.guarantee(cap,draws)
            row=dict(**info,risk=risk,draws=draws,cut=t,cap=cap,factor=factor,**model)
            for k in ['equal','leverage','independent','single','rank2','rank4']:
                if k in model:
                    row['floor_'+k]=model[k]*factor
            records.append(row)
    return records


def sensitivity(d):
    """Two-sided 5% Bonferroni cutoffs under the stated group variance model."""
    profiles,ids=q.unique(d)
    p=len(ids)
    risk=.05/p
    n=(profiles>0).sum(axis=1)
    adj=np.array([q.quantile(row,risk) for row in profiles])
    naive=student.isf(.5*risk,n-1)
    old=np.array([q.tail(row,c) for row,c in zip(profiles,naive)])
    equal=np.array([q.tail(row,c) for row,c in zip(profiles,adj)])
    np.testing.assert_allclose(equal,risk,rtol=1.e-7,atol=1.e-10)
    if (naive>adj+1.e-7).any():
        raise ValueError('wrong direction')
    return naive[ids],adj[ids],old[ids]


def scenarios(designs):
    x,corr=designs['survey']
    equal,_=designs['equal']
    balanced,_=designs['balanced']
    val,basis=np.linalg.eigh(corr)
    root=(basis*np.sqrt(val.clip(0.)))@basis.T
    np.testing.assert_allclose(root@root,corr,atol=1.e-9)
    yield 'uniform',equal,None,1.,False
    yield 'independent',x,None,1.,False
    yield 'survey',x,root,1.,False
    yield 'balanced',balanced,root,1.,False
    yield 'low_power',x,root,.5,False
    yield 'high_power',x,root,1.5,False
    yield 'coherent',x,root,1.,True


def simulate(name,d,root,power,shared,frame):
    rng=np.random.default_rng(SEED)
    m,p=d.shape
    act=(d>0).sum(axis=0)
    den=np.sqrt(act/(act-1.))
    case={'uniform':'equal','balanced':'balanced'}.get(name,'survey')
    plan=frame[(frame['case']==case)&(frame.draws==0)&frame.width.eq(36)&frame.family.eq('Z24')]
    targets=plan.cut.to_numpy()
    if len(targets)!=len(TARGETS):
        raise ValueError('thresholds')
    naive,correct,old=sensitivity(d)
    sigma=d**power
    sigma=np.sqrt(sigma/sigma.sum(axis=0))
    best=[]
    for i in range(0,TRIALS,64):
        z=rng.normal(size=(min(64,TRIALS-i),m+1,p))
        if root is not None:
            z=z@root
        y=sigma*z[:,:m]
        if shared:
            y+=d*z[:,m:]
        num=y.sum(axis=1)
        s=np.linalg.norm(y-d*num[:,None,:],axis=1)*den
        t=abs(num)/s
        # The first two columns are Bonferroni decisions, the rest use shared thresholds.
        stat=np.column_stack([(t>naive).any(axis=1),(t>correct).any(axis=1),
                t.max(axis=1)[:,None]>targets,(t>naive).mean(axis=1),(t>correct).mean(axis=1)])
        best.append(stat)
    trial=np.concatenate(best)
    if not np.isfinite(trial).all():
        raise ArithmeticError('simulation rates')
    out=[]
    iid=(root is None)
    for k,label in enumerate(['student','model']+['maximum']*len(TARGETS)):
        hits=trial[:,k]
        actual=hits.mean()
        mc=np.sqrt(actual*(1.-actual)/len(hits))
        row=dict(case=name,method=label,groups=m,tests=p,draws=len(hits),correlated=not iid,
                 power=power,shared=shared,rate=actual,mc=mc)
        if label=='maximum':
            a=plan.iloc[k-2]
            row.update(cut=a.cut,target=a.risk,model_iid=a.independent,
                       lower=a.independent if iid else a.rank4,upper=a.independent if iid else a.union)
        else:
            cut=[naive,correct][k]
            mass=[old,np.full(p,.05/p)][k]
            row.update(cut=cut.mean(),min_cut=cut.min(),max_cut=cut.max(),model_iid=q.independent(mass),
                       lower=q.independent(mass) if iid else mass.max(),
                       upper=q.independent(mass) if iid else min(1.,mass.sum()),
                       mean_hit=trial[:,k-2].mean(),expected_hit=mass.mean())
        out.append(row)
    return out

def run():
    records=[]
    designs={}
    for tag,width,name,d,corr in models():
        records.extend(predictions(tag,width,name,d,corr))
        if tag=='Z24' and width==36:
            designs[name]=(d,corr)
    frame=pd.DataFrame(records)
    experiments=[]
    for v0 in scenarios(designs):
        rows=simulate(*v0,frame)
        print(v0[0],'rates',*[round(a['rate'],5) for a in rows[:3]],flush=True)
        experiments.extend(rows)
    trial=pd.DataFrame(experiments)
    write_csv(OUT/'regional_floor.csv',frame)
    write_csv(OUT/'regional_trials.csv',trial)
    x=frame[(frame.draws==0)&(frame.risk==.05)&frame.width.eq(36)]
    print(x[['family','case','tests','groups','cut','floor_equal','floor_leverage',
             'floor_independent','floor_rank2','floor_rank4']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
