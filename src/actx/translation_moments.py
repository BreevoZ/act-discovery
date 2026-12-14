"""Z39c. Independent validation of finite-population screen variance."""
import numpy as np
import pandas as pd
from . import translation_control as c

SEED=8512039
DRAWS=4096
Q=6
A=.55
B=1.6


def patterns(n,k,r,h):
    # Joint classes both, survives only, tagged only, neither.
    return np.repeat(np.arange(4,dtype=np.int8),[h,r-h,k-h,n-k-r+h])


def moments(n,k,r,h,q,mu,rho,a,b):
    """Unconditional mean and variance in one independent region."""
    if q<2 or n<2 or not 0.<=rho<=1.:
        raise ValueError('design')
    z=patterns(n,k,r,h)
    x=(z<2)/r-1./n
    y=(z%2==0)-float(k)/n
    d=h/r-k/n
    # E(sum of sample covariances) = d. For their covariance matrix
    # we need only its sum and its trace because the field is exchangeable.
    cross=(1./r-1./n)*k*(1.-k/n)+d*d
    total=cross/((n-1)*q*(q-1))
    trace=((x*x)@(y*y)-d*d/n)/q+cross/(n*q*(q-1))
    var=(a*d)**2+(b*d)**2/n+(mu**2+a*a)*total+b*b*trace
    return (1.-rho)*mu*d,(1.-rho)*(var+rho*(mu*d)**2)


def fresh(i,mu,h,rho):
    # Independently permute the joint class labels across systems for
    # the six moved screens. Compute per-system covariance before summing.
    n,k,r=c.N,c.K,c.R
    rng=np.random.Generator(np.random.Philox([SEED,i]))
    out=[]
    for start in range(0,DRAWS,32):
        m=min(32,DRAWS-start)
        shape=(m,c.AREAS,Q,n)
        z=rng.permuted(np.broadcast_to(patterns(n,k,r,h),shape),axis=3)
        y=(z%2==0)
        x=(z<2)
        # The -1/n and -k/n constants cancel on centering.
        value=(x*y).sum(axis=2)-x.sum(axis=2)*y.mean(axis=2)
        field=mu+rng.normal(scale=A,size=(m,c.AREAS,1))+rng.normal(scale=B,size=value.shape)
        v=(field*value).sum(axis=2)/(r*(Q-1))
        if rho:
            v[rng.random(v.shape)<rho]=0.
        out.append(v.mean(axis=1))
    return np.concatenate(out)


def run():
    assert Q==c.m.SHIFTS-1
    old=pd.read_csv(c.s.OUT/'translation_screen.csv')
    out=[]
    for i,(case,mu,h,rho) in enumerate(c.CASES):
        r=old[(old['case']==case)&(old.field=='coupling')].iloc[0]
        t,var=moments(c.N,c.K,c.R,h,Q,mu,rho,A,B)
        y=fresh(i,mu,h,rho)
        sd=np.sqrt(var/c.AREAS)
        for label,seed,n,mean,s in [('original',c.SEED,c.DRAWS,r.estimate,r.sd),
                                 ('check',SEED,len(y),y.mean(),y.std(ddof=1))]:
            out.append(dict(case=case,batch=label,draws=n,seed=seed,expected=t,actual=mean,
                         sigma=sd,spread=s,ratio=s/sd,standard=(mean-t)*np.sqrt(n)/sd))
    print(pd.DataFrame(out).to_string(index=False))
    c.a.finish({'moments':out})


if __name__=='__main__':
    run()
