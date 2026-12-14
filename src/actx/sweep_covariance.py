"""Z41c. Stress test the conditional reference with independently estimated covariance."""
import numpy as np
from . import sweep_selection as s

COMMON=.4
SEED=793212
DRAWS=12000
AREAS=[7,73,171]
METHODS=['known','scale','slope','both']


def sky(rng,n,p,tau):
    u=rng.normal(size=(n,p))*np.sqrt(1.-COMMON)+rng.normal(size=(n,1))*np.sqrt(COMMON)
    g=np.arange(n)
    pick=np.argmax(abs(u),axis=-1)
    x=u[g,pick]
    f=tau*x+np.sqrt(1.-tau*tau)*rng.normal(size=n)
    kernel=np.full((n,p),COMMON)
    kernel[g,pick]=1.
    # Fresh, and old less fresh.
    return u,pick,kernel,[(f,1.,tau),(x-f,np.sqrt(2.-2.*tau),.5)]


def noise(rng,kernel,sd,coef,pick):
    # A draw of the residual of an independent old field on the target.
    # Corr(U_w,target)=coef*sd and Cov(U,target) follows column w of K.
    n,p=kernel.shape
    old=rng.normal(size=(n,p))*np.sqrt(1.-COMMON)+rng.normal(size=(n,1))*np.sqrt(COMMON)
    r=coef*sd
    target=sd*(r*old[np.arange(n),pick]+np.sqrt(1.-r*r)*rng.normal(size=n))
    return old-(coef*target[:,None])*kernel


def batch(rng,n,p,tau):
    old,pick,kernel,targets=sky(rng,n,p,tau)
    for label,(t,sd,c) in zip(['fresh','old_less_fresh'],targets):
        beta=c*kernel
        lo,hi=s.bounds(old,beta,t)
        known=s.conditional(t,sd,lo,hi)
        error=noise(rng,kernel,sd,c,pick)
        for groups in AREAS:
            chi=np.sqrt(rng.chisquare(groups-1,size=n))
            est=sd*chi/np.sqrt(groups-1.)
            slope=beta+error/(sd*chi[:,None])
            left,right=s.bounds(old,slope,t)
            q=np.stack([known,s.conditional(t,est,lo,hi),
                           s.conditional(t,sd,left,right),s.conditional(t,est,left,right)],axis=1)
            yield (label,groups),q


def run():
    out=[]
    for k,p in enumerate([64,1816]):
        for i,tau in enumerate([0.,.65]):
            rng=np.random.default_rng([SEED,k,i])
            parts={}
            for j in range(0,DRAWS,120):
                for key,a in batch(rng,min(DRAWS-j,120),p,tau):
                    parts.setdefault(key,[]).append(a)
            for (target,n),sets in parts.items():
                q=np.concatenate(sets)
                for j,method in enumerate(METHODS):
                    pval=q[:,j]
                    rate=(pval<.05).mean()
                    gap=(pval<.05)*1.-(q[:,0]<.05)
                    out.append(dict(target=target,tests=p,common=COMMON,repeat=tau,
                      groups=n,assumed=method,seed=SEED,draws=len(q),k=k,i=i,
                      rejection=rate,mcse=np.sqrt(rate*(1.-rate)/len(q)),
                      p01=(pval<.01).mean(),median=np.median(pval),
                      change=gap.mean(),change_mcse=gap.std(ddof=1)/np.sqrt(len(q))))
                    if method=='both':
                        print(target,p,tau,n,round(rate,5),flush=True)
    s.a.finish(dict(covariance=out))


if __name__=='__main__':
    run()
