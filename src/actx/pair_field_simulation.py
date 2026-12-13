"""Z31. Controlled count processes with a two-point term, a third moment and two pitfalls."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import pair_field_estimator as m,radius_alignment as al
from .compact import write_csv
from .velocity_data import OUT

SEED=713235
SIMS=384
AREAS=96
CELLS=96
LAMBDA=6.
DELTA=.45
BETA=.35
SURVEY=.30
A0=1.3
MOD=.7
CASES={'ordinary':(0.,0.,0.,0.),'third':(.50,0.,0.,0.),
       'selection':(0.,.24,0.,0.),'member':(0.,0.,.40,.35)}
LABELS=['data','synthetic','difference']


def truth(case):
    gamma,bad,rho,emit=CASES[case]
    synthetic=LAMBDA*BETA*(A0+MOD*bad*(1.-SURVEY**2))+emit*(LAMBDA+(LAMBDA*BETA)**2)
    data=LAMBDA*BETA*(A0+DELTA*gamma)+emit*(LAMBDA*(1.+DELTA*rho)+(LAMBDA*BETA)**2)
    return np.array([data,synthetic,data-synthetic])


def process(rng,case,rows):
    """Directed independent patches. Anchor, neighboring counts and sky per patch."""
    gamma,bad,rho,emit=CASES[case]
    def coin(n):
        return 2.*rng.integers(0,2,size=n)-1.
    s,x,v=coin(rows),coin(rows),coin((rows,3))
    a=3.*(1.+SURVEY*s)
    r=a*(1.+bad*(s-SURVEY))
    danchor=rng.poisson(a*(1.+DELTA*x))
    half=rng.poisson(2.5*r[:,None],size=(rows,2))/2.5
    mu=1.+rho*x[:,None]
    positive=rng.poisson(.5*LAMBDA*(mu+BETA*v))
    negative=rng.poisson(.5*LAMBDA*(mu-BETA*v))
    optical=positive-negative
    rand=rng.poisson(.5*2.5*LAMBDA,size=(rows,2,2,3))
    rand=(rand[:,:,0]-rand[:,:,1])/2.5
    y=(A0+MOD*(s-SURVEY)+gamma*x)[:,None]*v+emit*optical
    y+=(.75*x+s)[:,None]+rng.normal(size=(rows,3))
    y+=np.array([3.5,-.5,1.])
    data=danchor[:,None]*(optical-rand.mean(axis=1))
    synthetic=(half[:,:,None]*(optical[:,None]-rand[:,::-1])).mean(axis=1)
    return half.mean(axis=1),y,np.stack([data,synthetic],axis=1)


def one(rng,case):
    w,y,o=process(rng,case,AREAS*CELLS)
    def collapse(v):
        return v.reshape((AREAS,CELLS)+v.shape[1:]).sum(axis=1)
    den=collapse(w)
    sky=collapse(w[:,None]*y)[:,None,None,:]
    t=collapse(o)[:,:,None,:]
    x=collapse(o[:,:,:,None]*y[:,None,None,:])[:,:,None,:,None,None,:]
    val,u,_=m.estimate(den,sky,t,x)
    def both(a):
        v=(a*al.TRACE).sum(axis=(-2,-1)).reshape(-1,2)
        return np.column_stack([v,v[:,0]-v[:,1]])
    score=both(u)
    se=np.linalg.norm(score,axis=0)*np.sqrt(AREAS/(AREAS-1.))
    return both(val)[0],se


def summaries(case,reps=SIMS):
    rng=np.random.default_rng([SEED,list(CASES).index(case)])
    val,se=np.stack([one(rng,case) for _ in range(reps)]).transpose(1,0,2)
    expected=truth(case)
    crit=student.ppf(.975,AREAS-1)
    for j,label in enumerate(LABELS):
        z=val[:,j]
        e=se[:,j]
        sd=z.std(ddof=1)
        avg=z.mean()
        yield dict(case=case,term=label,areas=AREAS,cells=CELLS,seed=SEED,repetitions=reps,
           expected=expected[j],mean=avg,bias=avg-expected[j],mc=sd/np.sqrt(reps),sd=sd,
           rms_se=np.sqrt(np.mean(e**2)),coverage=(abs(z-expected[j])<=crit*e).mean(),
           reject_zero=(abs(z)>crit*e).mean())


def run():
    t=pd.DataFrame([row for case in CASES for row in summaries(case)])
    print(t[['case','term','expected','mean','mc','coverage','reject_zero']].to_string(index=False))
    write_csv(OUT/'pair_field_simulation.csv',t)


if __name__=='__main__':
    run()
