"""Z34. Linear injections and nonlinear refits through source-model comparisons."""
from dataclasses import replace
from time import monotonic
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from . import member_mark_stats as m,member_injection as inj
from .compact import write_csv

a,s,f=m.a,m.s,m.f
SEED=180355
DRAWS=1499
CHECK=['base','U','shuffle','UN','UF','DIZL','UNFH','each_NFH']
KEYS=['U','shuffle','UN','UF']


def direct_weights(n,draws=DRAWS,seed=SEED):
    rng=np.random.default_rng(seed)
    return np.concatenate([np.ones((1,n)),1.-np.eye(n),
        rng.multinomial(n,np.full(n,1./n),size=draws)])


def trial(p):
    def run(w):
        y,x=f.evaluate(p,w)
        return np.stack([y,x],axis=-1)
    return run


def refit(lib,w):
    outputs={}
    scores={}
    begin=monotonic()
    for key in KEYS:
        p=lib.problem(key)
        _,d=f.diagnose(p)
        scores[key]=a.vector(d)
        with ThreadPoolExecutor(max_workers=3) as pool:
            v=np.stack(list(pool.map(trial(p),w)))
        if 'observed' not in outputs:
            outputs['observed']=v[...,0]
            scores['observed']=a.observed(d)
        else:
            np.testing.assert_allclose(outputs['observed'],v[...,0],atol=2.e-11)
        outputs[key]=v[...,1]
        np.testing.assert_allclose(v[0,...,1],scores[key][0],atol=2.e-11)
        print('validation refits',key,len(v),round(monotonic()-begin,1),flush=True)
    return outputs,scores


def describe(outputs,scores,g):
    for name,x,y in m.PAIR[:3]:
        v=outputs[x]-outputs[y]
        t=scores[x]-scores[y]
        np.testing.assert_allclose(t[0],v[0],atol=1.e-11)
        e=v[1:g+1]
        boots=v[g+1:]
        jack=np.sqrt(((e-e.mean(axis=0))**2).sum(axis=0)*(g-1)/g)
        lower,upper=np.quantile(boots,[.025,.975],axis=0)
        linear=s.se(t[1:])
        err=abs(e-v[0]+t[1:]*g/(g-1)).max(axis=0)
        for i,case in enumerate(m.CASES):
            for j,field in enumerate(m.FIELDS):
                ij=i,j
                values=boots[:,i,j]
                yield dict(case=case,field=field,contrast=name,groups=g,seed=SEED,
                    draws=len(boots),value=v[0,i,j],se=linear[ij],jack=jack[ij],
                    min_delete=e[:,i,j].min(),max_delete=e[:,i,j].max(),
                    linear_error=err[ij],boot_mean=values.mean(),boot_se=values.std(ddof=1),
                    lower=lower[ij],upper=upper[ij])


def raw_split(lib,base,big,w):
    """Explicitly refit a partial contribution under unequal area weights."""
    d=a.mp.UNIT
    coef=f.fit(big,w).beta[:,d:]
    _,x=base.maps(w)
    total=[]
    for key in a.FACTORS:
        i=a.mp.span(key)
        g,c=base.kernel.shape[:2]
        v=lib.z['proj'][:,:,i].reshape(g,c,3,-1)
        cross=lib.cov[:,:d,i]
        extra=replace(base,xy=cross,kernel=v[:,:,0],mean=v[:,:,1:])
        _,y=extra.maps(w)
        slope=f.fit(extra,w).beta
        total.append(((y-x@slope)@coef).sum(axis=0))
    return np.stack(total)


def gradients(lib):
    base=lib.problem('base')
    big=lib.problem(a.FULL)
    parts=a.split_weight(lib,base,big)
    v=np.stack([parts[k,'partial'] for k in a.FACTORS],axis=1)
    np.testing.assert_allclose(v[0],raw_split(lib,base,big,np.ones(len(base.block))),atol=2.e-10)
    out=[]
    rng=np.random.default_rng(SEED)
    for j in range(4):
        axis=rng.uniform(-1.,1.,len(base.block))
        def deriv(h):
            return (raw_split(lib,base,big,1.+h*axis)-raw_split(lib,base,big,1.-h*axis))/(2.*h)
        est=(4.*deriv(.0001)-deriv(.0002))/3.
        calc=np.tensordot(axis,v[1:],axes=1)
        np.testing.assert_allclose(calc,est,rtol=2.e-6,atol=2.e-9)
        out.append(abs(calc-est).max())
    return max(out)


def run():
    ref,z=m.p.collect()
    lib=a.Library.load(ref,z)
    checks=[]
    for i,key in enumerate(CHECK):
        check=inj.audit(lib.problem(key),SEED+i)
        checks.append(dict(model=key,**check))
        print('injection',key,check['value_error'],check['derivative'],flush=True)
    ck=pd.DataFrame(checks)
    ck.loc[ck.model==a.FULL,'partial_derivative']=gradients(lib)
    g=len(ref.blocks)
    values,scores=refit(lib,direct_weights(g))
    result=pd.DataFrame(describe(values,scores,g))
    print(result.query("case=='main' and (field=='y4' or field=='cib4')").to_string(index=False))
    write_csv(m.OUT/'member_mark_injection.csv',ck)
    write_csv(m.OUT/'member_mark_refits.csv',result)


if __name__=='__main__':
    run()
