"""Finite minimum-power filters with a primal and dual check in four dimensions."""
import numpy as np
from scipy.optimize import minimize


def extremes(rows,trial):
    """Exact max |row @ c|, screening rows by a box containing all trial c.

    The row winning at the center supplies a common lower bound. Each omitted
    row has a smaller upper bound than that for every requested direction.
    """
    if trial.ndim!=2 or rows.ndim!=2 or rows.shape[1]!=trial.shape[1] or not len(rows):
        raise ValueError('shape')
    h=trial.mean(axis=0)
    delta=abs(trial-h).max(axis=0)
    mean=abs(rows@h)
    lower=abs(trial@rows[mean.argmax()]).min()
    # Allow a scalar buffer even when the reference dot product nearly cancels.
    norm=abs(rows)
    error=2.e-13*(1.+norm.max()*abs(trial).sum(axis=1).max())
    keep=np.flatnonzero(mean+norm@delta>=lower-error)
    value=np.full(len(trial),-1.)
    index=np.full(len(trial),-1,dtype=int)
    for start in range(0,len(keep),8192):
        i=keep[start:start+8192]
        z=trial@rows[i].T
        np.abs(z,out=z)
        j=z.argmax(axis=1)
        best=z[np.arange(len(trial)),j]
        update=best>value
        value[update]=best[update]
        index[update]=i[j[update]]
    if not np.isfinite(value).all() or np.any(index<0):
        raise ArithmeticError('invalid support')
    return index,value


def project(u,b,r):
    """Project u onto |b y|<=r, with nonnegative dual variables on signed rows."""
    m=np.vstack([b,-b])
    rhs=np.r_[r,r]
    y=np.zeros_like(u)
    active=[]
    for _ in range(80):
        j=np.asarray(active,int)
        if len(j):
            q,t=np.linalg.qr(m[j].T,mode='reduced')
            if len(j)>len(y) or np.min(abs(np.diag(t)))<5.e-10:
                break
            dist=np.linalg.solve(t.T,m[j]@u-rhs[j])
            target=u-q@dist
            lam=np.linalg.solve(t,dist)
        else:
            target=u
            lam=np.empty(0)
        if np.max(m@target-rhs)<=2.e-13:
            if not len(j) or lam.min()>=-1.e-12:
                mult=np.zeros(len(rhs))
                mult[j]=np.maximum(lam,0.)
                return target,mult
            y=target
            active.pop(lam.argmin())
            continue
        denom=m@(target-y)
        cuts=denom>1.e-14
        cuts[j]=False
        if not cuts.any():
            break
        hit=np.full(len(m),np.inf)
        hit[cuts]=np.maximum(0.,rhs[cuts]-m[cuts]@y)/denom[cuts]
        idx=hit.argmin()
        if hit[idx]>=1.:
            break
        y=y+(target-y)*hit[idx]
        active.append(int(idx))
    # Near coincident facets can make the active basis numerically singular.
    result=minimize(lambda x:.5*np.sum((x-u)**2),np.zeros_like(u),jac=lambda x:x-u,
        constraints={'type':'ineq','fun':lambda x:rhs-m@x,'jac':lambda x:-m},
        method='SLSQP',options={'ftol':2.e-14,'maxiter':200})
    if not result.success:
        raise ArithmeticError(result.message)
    return result.x,np.maximum(result.multipliers,0.)


def restricted(u,b,threshold):
    norm=np.linalg.norm(b,axis=1)
    use=norm>1.e-14
    if not use.any() or abs(b@u).max()<=threshold:
        return u,0.,0
    m=b[use]/norm[use,None]
    r=threshold/norm[use]
    z,lam=project(u,m,r)
    signed=lam[:len(r)]-lam[len(r):]
    both=lam[:len(r)]+lam[len(r):]
    vec=signed@m
    # Lower bound for min ||y-u||^2. Valid for any nonnegative multipliers.
    lower=2.*(vec@u-both@r)-vec@vec
    return z,max(0.,lower),int((lam>1.e-10).sum())


def solve(stats,rows,threshold):
    """Batched separation over all finite rows, with independent fits and optima."""
    if (stats.ndim!=3 or stats.shape[1:]!=(5,5) or rows.ndim!=2 or rows.shape[1]!=4
        or threshold<=0. or not np.isfinite(rows).all() or not np.isfinite(stats).all()
        or np.any(stats[:,0,0]<=0.)):
        raise ValueError('arguments')
    s=stats/stats[:,:1,:1]
    np.testing.assert_allclose(s,s.swapaxes(1,2),atol=2.e-12,rtol=1.e-12)
    # Objective = 1 - u'u + ||R c - u||^2. The training power of A is one.
    r=np.linalg.cholesky(s[:,1:,1:]).swapaxes(1,2)
    inv=np.linalg.inv(r)
    u=-np.einsum('ni,nij->nj',s[:,0,1:],inv)
    free=np.einsum('nij,nj->ni',inv,u)
    base=1.-np.sum(u*u,axis=1)
    if np.any(base<=0.):
        raise ValueError('degenerate power')
    n=len(s)
    c=free.copy()
    lower=np.zeros(n)
    active=np.zeros(n,int)
    steps=np.zeros(n,int)
    remaining=np.arange(n)
    used=np.empty(0,int)
    support=np.zeros(n)
    loc=np.full(n,-1,int)
    for it in range(45):
        loc[remaining],support[remaining]=extremes(rows,c[remaining])
        if it==0:
            unconstrained=support.copy()
        more=remaining[support[remaining]>threshold+2.e-10]
        if not len(more):
            break
        added=np.union1d(used,loc[more])
        if len(added)==len(used):
            raise ArithmeticError(('separation stalled',support[more].max(),len(more)))
        used=added
        for i in more:
            y,lower[i],active[i]=restricted(u[i],rows[used]@inv[i],threshold)
            c[i]=inv[i]@y
        steps[more]+=1
        remaining=more
    else:
        raise ArithmeticError('too many separation rounds')
    shrink=np.minimum(1.,threshold/np.maximum(support,threshold))
    c*=shrink[:,None]
    support*=shrink
    y=np.einsum('nij,nj->ni',r,c)
    power=base+np.sum((y-u)**2,axis=1)
    gap=power-base-lower
    if np.any((gap < -2.e-9)|(gap>2.e-8)) or np.min(shrink)<.999999:
        raise ArithmeticError(('power gap',gap.min(),gap.max(),shrink.min()))
    if np.max(power)>1.+2.e-8:
        raise ArithmeticError('aperture feasible')
    return dict(c=c,free=free,support=support,loc=loc,unconstrained=unconstrained,
             base=base,power=power,gap=gap,active=active,steps=steps,shrink=shrink,
             condition=np.linalg.cond(s[:,1:,1:]))
