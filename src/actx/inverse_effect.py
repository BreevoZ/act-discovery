"""Z36. Test two moment corrections in combination and on their own."""
from dataclasses import replace
import numpy as np
from . import inverse_mean as m,thin_mc as mc

a,t,b=mc.a,mc.t,mc.inj
d,f=m.d,t.f
MODES={'plain':(0,0),'gram':(1,0),'kernel':(0,1),'both':(1,1)}
NAMES=mc.NAMES


def population(j):
    """Prediction made from the exact design means, ignoring variability of the inverse."""
    p=j.problem
    first=f.fit(p).beta
    half=f.fit(j.adjust(.5)).beta
    full=p.kernel[:,0]
    endpoint=(j.raw-j.cov.sum(axis=1))[:,0].sum(axis=1)
    expected={}
    for name,(restore_g,restore_k) in MODES.items():
        proj=full if restore_k else full+endpoint
        expected[name]=mc.score(proj,first if restore_g else half)
    return expected


def moments(j,draw,summary,center,index,q):
    """The thinned moments and the two terms to subtract, before taking any fitted inverse."""
    p=j.problem
    if q not in (-1,1):
        raise ValueError('complement choice')
    u,v,_,y=mc.direction(draw,center,index)
    def mapped(x):
        return x[:,0]+q*(x[:,1]+x[:,2])+x[:,3]
    selected=mapped(u)+q*mapped(v)
    diag,cross,rhs=mc.draw_gram(draw,index)
    real=p.gram+diag+q*(cross+cross.swapaxes(-2,-1))
    xy=p.xy+q*mc.join(rhs,cross@b.templates())
    truth=mc.join(mapped(y),mapped(u)@b.templates()).sum(axis=0)
    gram,proj=m.correction(summary,j.shot,index,q)
    return dict(matrix=real,xy=xy,kernel=selected,measurement=truth,
              d=gram,e=proj)


def solve(p,mat,xy):
    """Reject nonpositive corrected systems before predicting. No implicit ridge."""
    groups=np.unique(p.train,axis=0)
    gram=f.mix(groups,mat)
    scale=np.diagonal(gram,axis1=1,axis2=2)
    lo=scale.min()
    if lo<=0.:
        return None,dict(status='diagonal',min_diag=lo)
    scale=np.sqrt(scale)
    ev=np.linalg.eigvalsh(gram/scale[:,:,None]/scale[:,None,:])
    info=dict(min_diag=lo,min_eig=ev.min(),bad_sets=int((ev[:,0]<=1.e-9).sum()),sets=len(groups))
    if ev.min()<=1.e-9:
        return None,dict(**info,status='rank')
    fit=f.fit(replace(p,gram=mat,xy=xy))
    return fit.beta,dict(**info,status='ok',max_cond=(ev[:,-1]/ev[:,0]).max())


def apply(joint,x,idx):
    """A supported model subset can be selected after forming each empirical moment."""
    kernel=x['kernel'][:,idx]
    e=x['e'][:,idx]
    terms={}
    fits={}
    diagnostics=[]
    for name,(g,w) in MODES.items():
        if g not in fits:
            full=x['matrix']-g*x['d']
            fit,info=solve(joint.problem,full[:,idx][:,:,idx],x['xy'][:,idx])
            diagnostics.append(dict(correct=g,**info))
            fits[g]=fit
        coef=fits[g]
        if coef is not None:
            terms[name]=mc.score(kernel-w*e,coef)
    return terms,diagnostics


def trials(full,draw,corr,center,key):
    idx=mc.pick(key)
    sub=mc.slim(full,idx)
    target=population(sub)
    active={name:[] for name in MODES}
    log=[]
    measured=[]
    for i in range(d.D):
        for q in (-1,1):
            v=moments(full,draw,corr,center,i,q)
            result,status=apply(sub,v,idx)
            measured.append(v['measurement'])
            for row in status:
                log.append(dict(model=key,draw=i,half=q,**row))
            for name in MODES:
                active[name].append(result.get(name,np.full(len(NAMES),np.nan)))
    values={name:np.array(x).reshape(d.D,2,-1) for name,x in active.items()}
    return target,values,np.array(measured).reshape(d.D,2,-1),log
