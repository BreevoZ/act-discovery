"""Z33. Linear member emission, population mismatch and a true pair contribution."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import member_fit as f
from .compact import write_csv

SEED=371190
REPS=768
G=60
N=192
RHO=.65
# Coefficients for observed count, unobserved count, count × environment, factorial pairs.
CASES=dict(linear=(.8,0.,0.,0.),missing=(.8,.7,0.,0.),
           environment=(.8,0.,.4,0.),pairs=(.8,0.,0.,.10),noise=(0.,0.,0.,0.))
NAMES=list(CASES)


def truth(rho=RHO):
    """Population covariances for a two-level Poisson process."""
    s=np.array([1.,-1.])
    u=1.+rho*s
    m1,m2,m3,m4=[(u**j).mean() for j in range(1,5)]
    e1,e2,e3=[(s*u**j).mean() for j in range(1,4)]
    # X = N - E(N). P = N(N - 1) - E(N(N - 1)).
    x=np.array([m2+m1-m1*m1,m2-m1*m1,e2+e1-m1*e1,m3+2*m2-m1*m2])
    p=np.array([x[-1],m3-m1*m2,e3+2*e2-e1*m2,m4+4*m3+2*m2-m2**2])
    a=np.array(list(CASES.values())).T
    raw=p@a
    pred=x[-1]*(x@a)/x[0]
    return np.stack([raw,pred,raw-pred])


def one(rng):
    s=2*rng.integers(0,2,size=(G,N))-1.
    u=1.+RHO*s
    n,m=rng.poisson(u),rng.poisson(u)
    x=n-1.
    w=n*(n-1.)-(1.+RHO**2)
    e=s*n-RHO
    obs=np.stack([x,m-1.,e,w],axis=2)@np.array(list(CASES.values())).T
    y=obs+rng.normal(size=obs.shape)
    # Fit on x with a separate intercept per area. Pairs stay out of training.
    xc=x-x.mean(axis=1,keepdims=True)
    yc=y-y.mean(axis=1,keepdims=True)
    gram=np.sum(xc**2,axis=1)[:,None,None]
    xy=np.einsum('gn,gnf->gf',xc,yc)[:,None,:]
    power=(yc**2).sum(axis=1)
    kernel=(x*w).mean(axis=1)[:,None,None]/G
    target=np.einsum('gn,gnf->gf',w,y)[:,None,:]/(N*G)
    b=np.arange(G)+15000
    args=dict(block=b,train=f.training(b,24.),gram=gram,xy=xy,power=power,kernel=kernel,
         mean=np.zeros((G,1,2,1)),size=np.ones((G,1))/G,change=np.zeros((G,1,2)),
         observed=target,centered=np.zeros((G,1,2,len(CASES))))
    p=f.Problem(**args)
    _,d=f.diagnose(p)
    v,q=d['truth'][0],d['prediction'][0]
    r,t,l=(d[key][:,0] for key in ['truth_score','prediction_score','optical'])
    def se(x):
        return np.linalg.norm(x,axis=0)*np.sqrt(G/(G-1.))
    return np.stack([v,q,v-q]),np.stack([se(r),se(t),se(r-t)]),se(r-l)


def trial(reps=REPS):
    rng=np.random.default_rng(SEED)
    t=list(zip(*[one(rng) for _ in range(reps)]))
    value,err,naive=map(np.stack,t)
    target=truth()
    crit=student.ppf(.975,G-1)
    for i,test in enumerate(['observed','predicted','residual','residual_fixed_fit']):
        k=min(i,2)
        for j,label in enumerate(NAMES):
            x=value[:,k,j]
            se=err[:,k,j] if i<3 else naive[:,j]
            true=target[k,j]
            yield dict(case=label,term=test,seed=SEED,regions=G,cells=N,reps=reps,
                  truth=true,mean=x.mean(),mc=x.std(ddof=1)/np.sqrt(reps),
                  sd=x.std(ddof=1),rms=np.sqrt((se*se).mean()),
                  coverage=(abs(x-true)<=crit*se).mean(),reject=(abs(x)>crit*se).mean())


if __name__=='__main__':
    v=pd.DataFrame(trial())
    print(v[v.term.str.startswith('residual')].to_string(index=False))
    write_csv(f.a.p.c.OUT/'member_simulation.csv',v)
