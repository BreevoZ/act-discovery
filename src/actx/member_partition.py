"""Z33b. A paired difference in radial profiles can cancel in the pair score."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import member_stats as s
from .inference import holm
from .compact import write_csv

f=s.f
B,Y,T,C,S=np.eye(5)
VEC=dict(y4=Y,cib4=C,cib_change=C-Y,B=B,T=T,B_minus_T=B-T,triple=S)
BANDS=np.array([0.,.8,1.6,3.7,12.,60.])


def profiles(ref,z):
    """Derivatives of the pooled column estimates. No fit to a pair measurement."""
    for spec in ['base','outside','joint']:
        p=f.problem(ref,z,spec)
        gram=p.gram.sum(axis=0)
        b=np.linalg.solve(gram,p.xy.sum(axis=0))
        u=np.linalg.solve(gram,p.xy-p.gram@b)
        np.testing.assert_allclose(u.sum(axis=0),0.,atol=2.e-8)
        q=np.concatenate([b[None],u]).reshape(len(u)+1,len(f.ZS)-1,-1,len(f.RADIUS),5)
        if spec=='joint':
            yield 'joint_at_one',q.sum(axis=2)
            yield 'joint_slope',q[:,:,1]
        else:
            yield 'unit' if spec=='base' else spec,q[:,:,0]


def stats(x):
    value=x[0]
    v=x[1:]
    g=len(v)
    err=s.se(v)
    stat=value/err
    return dict(groups=g,value=value,se=err,stat=stat,two=2.*student.sf(abs(stat),g-1))


def differences(q):
    """One output row per redshift and case, including the unweighted redshift mean."""
    ref=q['unit']
    for key,v in list(q.items())+[('outside_change',q['outside']-ref)]:
        sets=np.concatenate([v,v.mean(axis=1,keepdims=True)],axis=1)
        for j,x in enumerate(sets.swapaxes(0,1)):
            z=f.ZS[j] if j<len(f.ZS)-1 else -1.
            for field,vec in VEC.items():
                y=x@vec
                yield dict(model=key,field=field,z0=z,central=y[0,0],next=y[0,1],
                    central_se=s.se(y[1:,0]),next_se=s.se(y[1:,1]),
                    **stats(y[:,0]-y[:,1]))


def pieces(p):
    sol=f.fit(p)
    bounds=np.stack([(f.RADIUS>lo)&(f.RADIUS<=hi) for lo,hi in zip(BANDS,BANDS[1:])])
    parts=np.tile(bounds,(1,len(f.ZS)-1))
    g,c,k=p.kernel.shape
    x=(p.kernel[:,:,None]*parts).reshape(g,c*len(parts),k)
    training,_=f.learning(p,sol,x)
    rows=[]
    for j,mask in enumerate(parts):
        direct=(p.kernel*mask)@sol.beta
        random=np.einsum('gcip,gpf->gcif',p.mean*mask,sol.beta)
        score=f.survey(p,direct,random)+training[:,c+j::len(parts)]
        rows.append(np.concatenate([direct.sum(axis=0,keepdims=True),score]))
    split=np.stack(rows,axis=-1)
    total=np.concatenate([(p.kernel@sol.beta).sum(axis=0,keepdims=True),
         f.survey(p,p.kernel@sol.beta,np.einsum('gcip,gpf->gcif',p.mean,sol.beta))+training[:,:c]])
    np.testing.assert_allclose(split.sum(axis=-1),total,atol=2.e-10)
    return split,total


def ranges(p):
    split,total=pieces(p)
    sky=np.concatenate([p.observed.sum(axis=0,keepdims=True),
                        f.survey(p,p.observed,p.centered)])
    for j,case in enumerate(s.CASES):
        for field,vec in VEC.items():
            v=np.einsum('gfr,f->gr',split[:,j],vec)
            pred=total[:,j]@vec
            obs=sky[:,j]@vec
            q={f'r{k}':v[:,k] for k in range(len(BANDS)-1)}
            q.update(inside=v[:,:3].sum(axis=1),companion=v[:,1:3].sum(axis=1),outer=v[:,1:].sum(axis=1),
                     prediction=pred,measured=obs,residual=obs-pred)
            for key,y in q.items():
                yield dict(case=case,field=field,term=key,**stats(y))


def run():
    ref,z=s.m.collect()
    q=dict(profiles(ref,z))
    t=pd.DataFrame(differences(q))
    mask=t.model.eq('unit')&t.z0.ge(0.)
    if mask.sum()!=28:
        raise ValueError('comparison family')
    t.loc[mask,'holm']=holm(t.loc[mask,'two'].values)
    u=pd.DataFrame(ranges(f.problem(ref,z,'base')))
    print(t[mask&t.field.isin(['y4','cib4','cib_change'])].to_string(index=False))
    print(u.query("case=='main' & field=='cib_change'").to_string(index=False))
    for d in [t,u]:
        if not np.isfinite(d.drop(columns='holm',errors='ignore').select_dtypes('number').values).all():
            raise ArithmeticError('nonfinite contrasts')
    write_csv(s.OUT/'member_central.csv',t)
    write_csv(s.OUT/'member_partition.csv',u)


if __name__=='__main__':
    run()
