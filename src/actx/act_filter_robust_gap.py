"""Z122. Bracket the true optimum for a continuum of cutoff inequalities."""
import numpy as np
from . import act_filter_robust as q

a,b,e,f,p=q.a,q.b,q.e,q.f,q.p


def explicit(sites,limit):
    """Only actual profiles are allowed on the relaxation side."""
    edges=limit*np.linspace(.8,1.1,37)
    rep=b.representation(tuple((x,0.) for x in edges))[:,::2]
    values=(sites.obs@rep).transpose(0,2,1).reshape(-1,5)
    err=sites.norms.max(axis=0)*e.bound(limit)['allowance']
    ref=values[:,0]
    if ref.min()<=err[0]:
        raise ValueError('reference')
    mat=np.ascontiguousarray(values[:,1:]/ref[:,None])
    return e.Envelope(mat,ref.min(),err)


def margin(train,cover):
    """Every optimum has objective <=1, hence ||R c-u||<=||u||."""
    s=train/train[:,:1,:1]
    inv=np.linalg.inv(np.linalg.cholesky(s[:,1:,1:]).swapaxes(1,2))
    u=-np.einsum('ij,ijk->ik',s[:,0,1:],inv)
    center=np.einsum('ijk,ik->ij',inv,u)
    maximum=abs(center)+np.linalg.norm(inv,axis=2)*np.linalg.norm(u,axis=1)[:,None]
    return (maximum@cover.error[1:]+e.TARGET*cover.error[0])/cover.minimum


def compare(train,inner,outer):
    fit=p.solve(train,inner.matrix,e.CAP)
    if inner.guard(fit['c'],fit['support']).max()>e.TARGET:
        raise ArithmeticError('upper infeasible')
    relax=margin(train,outer).max()
    check=p.solve(train,outer.matrix,e.TARGET+relax)
    lower=check['power']-np.maximum(check['gap'],0.)
    if np.any(fit['power']<lower-2.e-10):
        raise ArithmeticError('bounds crossed')
    return fit,lower,relax


def run():
    data=a.collect()
    out=[]
    detail=[]
    for area in f.AREAS:
        sites=e.geometry(data,area)
        for limit in e.SEGMENTS:
            inner=e.constraints(sites,limit)
            outer=explicit(sites,limit)
            for layer,name in enumerate(a.MAPS):
                if e.STAR[name]!=limit:
                    continue
                panel=f.panel(data,area,layer)
                train=q.trials(panel)[1]
                fit,lo,delta=compare(train,inner,outer)
                hi=fit['power']
                d=hi-lo
                key=dict(area=area,layer=name)
                out.append(dict(**key,limit=limit,relax=delta,programs=len(d),
                          inner=len(inner.matrix),outer=len(outer.matrix),
                          maximum=d.max(),mean=d.mean(),relative=np.max(d/lo),
                          first=d[:q.F].max(),lower=lo.min(),upper=hi.max()))
                for i in range(q.F):
                    detail.append(dict(**key,fold=i,free=fit['base'][i],lower=lo[i],
                                upper=hi[i],difference=d[i]))
                print(out[-1],flush=True)
    a.write('robust_gap',out)
    a.write('robust_gap_fold',detail)


if __name__=='__main__':
    run()
