"""Z33. Nonlinear uncertainty, injected maps and direct regional refits."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from time import monotonic
import numpy as np
import pandas as pd
from . import member_stats as s
from .compact import write_csv

f=s.f
DRAWS=1999
SEED=567223
KEYS=['observed','predicted','residual']


def pack(x,y):
    return np.stack([x,y,x-y],axis=-1)


def refits(p,weights):
    def run(w):
        return pack(*f.evaluate(p,w))
    with ThreadPoolExecutor(max_workers=3) as pool:
        return np.stack(list(pool.map(run,weights)))


def inject(p,seed):
    # The coefficients are neither estimated from the data nor tied to fitted weights.
    rng=np.random.default_rng(seed)
    beta=rng.normal(size=p.xy.shape[1:])
    v=p.kernel@beta
    a=np.einsum('gcip,pf->gcif',p.mean,beta)
    xy=p.gram@beta
    power=(beta*xy).sum(axis=1)
    test=replace(p,xy=xy,power=power,observed=v,centered=a)
    sol,d=f.diagnose(test)
    np.testing.assert_allclose(sol.beta,np.broadcast_to(beta,sol.beta.shape),atol=2.e-7)
    np.testing.assert_allclose(d['prediction'],d['truth'],atol=2.e-9)
    np.testing.assert_allclose(d['gain'],1.,atol=2.e-9)
    np.testing.assert_allclose(d['prediction_score'],d['truth_score'],atol=2.e-9)
    return dict(coeff_error=abs(sol.beta-beta).max(),value_error=abs(d['prediction']-d['truth']).max(),
               influence_error=abs(d['prediction_score']-d['truth_score']).max(),
               gain_error=abs(d['gain']-1.).max())


def audit(p,seed=SEED):
    sol,d=f.diagnose(p)
    u=pack(d['truth_score'],d['prediction_score'])
    rng=np.random.default_rng(seed)
    direction=rng.normal(size=(7,len(u)))
    direction/=np.max(abs(direction),axis=1,keepdims=True)
    eps=.0001
    def symmetric(h):
        return (refits(p,1.+h*direction)-refits(p,1.-h*direction))/(2.*h)
    numerical=(4.*symmetric(eps)-symmetric(2.*eps))/3.
    expect=f.mix(direction,u)
    np.testing.assert_allclose(numerical,expect,atol=1.e-8,rtol=1.e-6)
    return dict(derivative=abs(numerical-expect).max(),**inject(p,seed))


def cases(p,d,draws=DRAWS,seed=SEED):
    start=monotonic()
    scores=pack(d['truth_score'],d['prediction_score'])
    estimate=pack(d['truth'],d['prediction'])
    g=len(p.block)
    remove=1.-np.eye(g)
    loo=refits(p,remove)
    print('deletions',len(loo),round(monotonic()-start,1),flush=True)
    rng=np.random.default_rng(seed)
    weights=rng.multinomial(g,np.ones(g)/g,size=draws)
    boot=refits(p,weights)
    jack=np.sqrt(((loo-loo.mean(axis=0))**2).sum(axis=0)*(g-1)/g)
    low,high=np.quantile(boot,[.025,.975],axis=0)
    se=s.se(scores)
    dev=np.abs(loo-estimate+scores*g/(g-1.))
    for i,case in enumerate(s.CASES):
        for j,field in enumerate(s.FIELDS):
            for l,key in enumerate(KEYS):
                ix=i,j,l
                x=boot[:,i,j,l]
                yield dict(case=case,field=field,term=key,seed=seed,groups=g,
                     draws=len(boot),value=estimate[ix],se=se[ix],jack=jack[ix],
                     linear_error=dev[:,i,j,l].max(),min_delete=loo[:,i,j,l].min(),
                     max_delete=loo[:,i,j,l].max(),boot_mean=x.mean(),boot_se=x.std(ddof=1),
                     lower=low[ix],upper=high[ix])


if __name__=='__main__':
    ref,z=s.m.collect()
    p=f.problem(ref,z,'base')
    _,d=f.diagnose(p)
    validation=pd.DataFrame([dict(model=key,**audit(f.problem(ref,z,key))) for key in
                             ['base','joint','outside','all']])
    print(validation.to_string(index=False))
    results=pd.DataFrame(cases(p,d))
    print(results.query("case=='main' & (field=='y4' or field=='cib4')").to_string(index=False))
    write_csv(s.OUT/'member_injection.csv',validation)
    write_csv(s.OUT/'member_refits.csv',results)
