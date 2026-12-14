"""Z82. Paired, completely out-of-strip Bernoulli predictions."""
import numpy as np
from scipy.special import expit
from scipy.stats import t
from . import radio_act_phase_sample as b

CASES=[*b.G,'flux']
DETAILS=['log','brier','change','abs_change','square_change','predicted','loss','squared']


def features(f,alpha=None):
    u=np.log(f/50.)
    x=[np.ones(len(f)),u,u*u]
    if alpha is not None:
        v=np.clip(alpha,-1.6,.6)+.7
        a=np.maximum(v-.2,0.)
        x.extend([v,v*v,u*v,a,u*a])
    return np.column_stack(x)


def fit(x,y):
    if y.min()!=0. or y.max()!=1. or not np.isfinite(x).all():
        raise ValueError('binary supports required')
    ridge=np.eye(x.shape[1])
    ridge[0,0]=0.
    coeff=np.zeros(x.shape[1])
    coeff[0]=np.log(y.mean()/(1.-y.mean()))
    eta=x@coeff
    def nll(z,v):
        return np.logaddexp(0.,z).sum()-y@z+.5*v[1:]@v[1:]
    for _ in range(35):
        p=expit(eta)
        score=x.T@(y-p)-ridge@coeff
        if abs(score).max()<1.e-7:
            return coeff
        info=x.T@(x*(p*(1.-p))[:,None])+ridge
        step=np.linalg.solve(info,score)
        loss=nll(eta,coeff)
        for _ in range(25):
            cand=coeff+step
            trial=x@cand
            if nll(trial,cand)<=loss+1.e-10:
                break
            step*=.5
        else:
            raise ArithmeticError('ridge descent')
        coeff,eta=cand,trial
    raise ArithmeticError('ridge convergence')


def design(v):
    f,alpha,odd=[v[k].values for k in ['flux','alpha','odd']]
    x={case:features(f,b.adjust(alpha,odd,case)) for case in b.G}
    x['flux']=features(f)
    return x


def evaluate(x,north,y,keep,models=None):
    """Rows of the deleted region are in neither training nor evaluation."""
    n=north[keep]
    pred=np.empty((len(x),len(n)))
    for j,(case,a) in enumerate(x.items()):
        for direction in [True,False]:
            train=keep&(north!=direction)
            test=keep&(north==direction)
            coef=fit(a[train],y[train])
            pred[j,n==direction]=a[test]@coef
            if models is not None:
                k=dict(test='north' if direction else 'south',case=case,n=train.sum(),
                       events=int(y[train].sum()))
                models.extend(dict(**k,term=i,value=val) for i,val in enumerate(coef))
    return pred


def score(eta,obs):
    p=expit(eta)
    lp=obs*eta-np.logaddexp(0.,eta)
    err=(obs-p)**2
    z=p-p[0]
    return np.stack([lp-lp[0],err[0]-err,z,abs(z),z*z,p,-lp,err],axis=-1)


def group(v):
    all_=np.ones(len(v),bool)
    north=(v.area=='north').values
    faint=(v.band=='faint').values
    return dict(all=all_,south=~north,north=north,faint=faint,original=~faint,
        south_faint=(~north)&faint,north_faint=north&faint,
        south_original=(~north)&(~faint),north_original=north&(~faint))


def diagnostics(out,case,task,pr,y):
    cuts=np.array([0.,.01,.025,.05,.10,.20,.40,.60,.80,1.])
    for i,(lo,hi) in enumerate(zip(cuts[:-1],cuts[1:],strict=True)):
        use=(pr>=lo)&(pr<hi if hi<1. else pr<=1.)
        if not use.any():
            continue
        out['bins'].append(dict(task=task,case=case,bin=i,low=lo,high=hi,n=use.sum(),
              expected=pr[use].sum(),found=y[use].sum(),avg=pr[use].mean(),rate=y[use].mean()))


def prediction(v,task,out):
    x=design(v)
    groups=group(v)
    y=v[task].values
    north=groups['north']
    models=[]
    z=evaluate(x,north,y,groups['all'],models)
    out['model'].extend(dict(task=task,**k) for k in models)
    full=score(z,y)
    for j,case in enumerate(x):
        diagnostics(out,case,task,full[j,:,5],y)
    estimates={}
    for section,sub in groups.items():
        estimates[section]=full[:,sub,:].mean(axis=1)
    measures={}
    for step in b.GRID:
        labels=b.s.region(v.ra.values,*step)
        ids=np.unique(labels)
        subsets=list(groups) if step==b.GRID[0] else ['all','south','north']
        vals={key:[] for key in subsets}
        for i in ids:
            keep=labels!=i
            eta=evaluate(x,north,y,keep)
            data=score(eta,y[keep])[:,:,:2]
            for key in subsets:
                vals[key].append(data[:,groups[key][keep]].mean(axis=1))
        for k in subsets:
            h=np.array(vals[k])
            crit=t.isf(.05/4.,len(ids)-1)
            se=h.std(axis=0)*np.sqrt(len(ids)-1)
            for j,case in enumerate(x):
                for l,metric in enumerate(DETAILS[:2]):
                    v0=estimates[k][j,l]
                    value=dict(task=task,case=case,section=k,metric=metric,width=step[0],
                        offset=step[1],regions=len(ids),value=v0,se=se[j,l],
                        low=v0-crit*se[j,l],high=v0+crit*se[j,l],
                        min_delete=h[:,j,l].min(),max_delete=h[:,j,l].max())
                    measures.setdefault((k,case,metric),[]).append(value)
                    if k=='all':
                        out['grid'].append(value)
                        if case=='south' and metric=='log':
                            out['delete'].extend(dict(task=task,width=step[0],offset=step[1],
                                      region=i,value=z) for i,z in zip(ids,h[:,j,l],strict=True))
    for k,sub in groups.items():
        for j,case in enumerate(x):
            meta=dict(task=task,case=case,section=k,n=sub.sum(),events=int(y[sub].sum()))
            out['summary'].append(dict(**meta,**dict(zip(DETAILS,estimates[k][j],strict=True))))
            for metric in DETAILS[:2]:
                stats=measures[k,case,metric]
                primary=int(k=='all' and case=='south' and metric=='log')
                out['main'].append(dict(**meta,primary=primary,metric=metric,value=stats[0]['value'],
                    se=stats[0]['se'],regions=stats[0]['regions'],minimum=min(z['regions'] for z in stats),
                    max_se=max(z['se'] for z in stats),low=min(z['low'] for z in stats),
                    high=max(z['high'] for z in stats),min_delete=min(z['min_delete'] for z in stats),
                    max_delete=max(z['max_delete'] for z in stats)))


def run():
    v=b.mask()
    out={k:[] for k in ['summary','grid','main','delete','bins','model']}
    for task in b.TASKS:
        prediction(v,task,out)
        print(task,'complete',flush=True)
    for k,x in out.items():
        b.write(k,x)
    for v in out['main']:
        if v['primary']:
            print(v,flush=True)


if __name__=='__main__':
    run()
