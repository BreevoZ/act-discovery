"""Confidence sets for projected ratios with noisy denominators."""
import numpy as np
from scipy.stats import t
from .inference import group_sum,block_draws,random_sign_p,holm


def solve_quadratic(a,b,c):
    """Set where a r^2 + b r + c <= 0. 'outside' denotes two exterior rays."""
    if a==0:
        if b==0:
            return ('all',-np.inf,np.inf) if c<=0 else ('empty',np.nan,np.nan)
        return ('lower',-np.inf,-c/b) if b>0 else ('upper',-c/b,np.inf)
    discr=b*b-4*a*c
    if discr<0:
        return ('all',-np.inf,np.inf) if a<0 else ('empty',np.nan,np.nan)
    x,y=sorted([(-b-np.sqrt(discr))/(2*a),(-b+np.sqrt(discr))/(2*a)])
    return 'bounded' if a>0 else 'outside',x,y


def fieller(x,y,cov,ng,level=.95):
    """Invert a two-sided t interval on x - alpha*y."""
    critical=t.ppf(.5*(1+level),ng-1)**2
    a=y*y-critical*cov[1,1]
    b=2*(critical*cov[0,1]-x*y)
    c=x*x-critical*cov[0,0]
    return solve_quadratic(a,b,c)


def estimate(x,y,w,blocks, *, draws=0, test=False):
    """CR1 errors, Fieller set, block bootstrap and sign-flip on unnormalized equations."""
    x,y,w=map(np.asarray,(x,y,w))
    assert np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(w).all()
    totals=group_sum(np.column_stack([w*x,w*y,w]),blocks)
    ng=len(totals)
    mean=totals.sum(axis=0)
    z=mean[:2]/mean[2]
    resid=(totals[:,:2]-totals[:,2:]*z)/mean[2]
    cov=resid.T@resid*(ng/(ng-1))
    kind,lo,hi=fieller(*z,cov,ng)
    alpha=z[0]/z[1]
    grad=np.array([1.,-alpha])/z[1]
    se=np.sqrt(grad@cov@grad)
    leave=mean-totals
    loo=leave[:,0]/leave[:,1]
    result=dict(n=len(x),blocks=ng,num=z[0],num_se=np.sqrt(cov[0,0]),den=z[1],den_se=np.sqrt(cov[1,1]),
                alpha=alpha,se=se,set95=kind,left=lo,right=hi,loo_min=loo.min(),loo_max=loo.max())
    if draws:
        b=block_draws(totals[:,:2],draws=draws,seed=60823,sign=False)
        q1,q2=np.quantile(b[:,0]/b[:,1],[.025,.975])
        result.update(boot_lo=q1,boot_hi=q2,den_nonpositive=np.mean(b[:,1]<=0))
    if test:
        scores=totals[:,[0,0]].copy()
        scores[:,1]-=totals[:,1]
        p=random_sign_p(scores,199999,seed=99317)
        result.update(p0=p[0],p1=p[1],holm0=holm(p)[0],holm1=holm(p)[1])
    return result
