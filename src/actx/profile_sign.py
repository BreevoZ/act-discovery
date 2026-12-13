"""Bound the supremum of a sign-randomization p-value over an unknown scalar gain.

The interval identity and assumptions are in research/velocity_shape_checks.md.
Work in compressed sign sums. Never form a signs × regions × apertures cube.
"""
import numpy as np
from scipy.linalg import solve_triangular

PI=np.pi


def sign_sums(raw,draws,seed,exhaustive=False):
    """Row zero is the observation. The first region's sign is fixed by global symmetry."""
    n=len(raw)
    if n<2 or draws<1 or (exhaustive and n>18):
        raise ValueError('draw count')
    mat=raw.reshape(n,-1)
    count=2**(n-1) if exhaustive else draws+1
    out=np.empty((count,mat.shape[1]))
    rng=np.random.default_rng(seed)
    out[0]=mat.sum(axis=0)
    same=np.zeros(count,bool)
    same[0]=True
    for begin in range(1,count,2048):
        end=min(count,begin+2048)
        if exhaustive:
            bits=(np.arange(begin,end)[:,None]>>np.arange(n-1))&1
        else:
            bits=rng.integers(0,2,(end-begin,n-1),dtype=np.int8)
        same[begin:end]=~bits.any(axis=1)
        out[begin:end]=mat[0]+(1.-2.*bits)@mat[1:]
    return out,same


def sq(x):
    return np.einsum('ij,ij->i',x,x)


def transform(raw,draws,seed,exhaustive):
    n,r,p=raw.shape
    if n<=r*p or r not in (1,2) or not np.isfinite(raw).all() or p<1:
        raise ValueError('support')
    a=raw.reshape(n,-1)
    c=a.T@a
    np.linalg.cholesky(c)
    signed,same=sign_sums(a,draws,seed,exhaustive)
    return c,signed,same


def point(raw,draws,seed,exhaustive=False):
    c,h,same=transform(raw[:,None],draws,seed,exhaustive)
    w=solve_triangular(np.linalg.cholesky(c),np.eye(len(c)),lower=True)
    q=sq(h@w.T)
    count=np.sum((q>=q[0]-1.e-10*(1.+q[0]))|same)
    return dict(draws=len(same),p_low=count/len(same),p_high=count/len(same),evaluations=1,
                best_angle=np.nan,max_level=0,unresolved=0,q_at_best=q[0])


def frame(c,angle):
    """Column transforms at a center and its derivative. Whiten only at that center."""
    p=len(c)//2
    x,y=np.cos(angle),np.sin(angle)
    r=np.kron(np.array([[x],[-y]]),np.eye(p))
    d=np.kron(np.array([[-y],[-x]]),np.eye(p))
    w=solve_triangular(np.linalg.cholesky(r.T@c@r),np.eye(p),lower=True).T
    u=r@w
    v=d@w
    h=u.T@c@v
    j=v.T@c@v
    return u,v,h+h.T,j,np.sqrt(np.linalg.eigvalsh(j)[-1])


def enclosure(h,fr,d):
    """Return center, lower and upper for Q(sign) - Q(observation) on [-d,d]."""
    u,v,H,J,r=fr
    if d*r>=1. or d<0.:
        raise ValueError('interval too wide')
    b=h@u
    e=h@v
    bh=b@H
    bj=b@J
    x=sq(b)
    slope=np.einsum('ij,ij->i',b,2.*e-bh)
    second=-np.einsum('ij,ij->i',b,bj)
    rem=((np.sqrt(sq(e-bh))+d*np.sqrt(sq(bj)))/(1.-d*r))**2
    delta=x-x[0]
    step=d*abs(slope-slope[0])
    curve=second-second[0]
    lo=delta-step+d*d*np.minimum(0.,curve-rem[0])
    hi=delta+step+d*d*np.maximum(0.,curve+rem)
    return delta,lo,hi,x[0]


def supremum(raw,draws,seed,exhaustive=False,tolerance=6,max_level=24,max_nodes=25000):
    """Clip the count by interval, retaining individual possible draws only where needed.

    The endpoints bracket the sampled p supremum up to roundoff. Unresolved signs
    always count toward the upper envelope, including on an early budget exit.
    """
    c,h,same=transform(raw,draws,seed,exhaustive)
    total=len(h)
    keep=np.flatnonzero(~same)
    certain=int(same.sum())
    best=certain
    best_angle=best_q=np.nan
    upper=0
    size=0
    deepest=0
    # Start in charts of half width π/8 or less to avoid near-infinite tangent.
    work=[((j+.5)*PI/8.,PI/16.,keep,certain,0) for j in range(8)]
    pad=2.e-9*(1.+len(raw))
    while work:
        mid,radius,ids,base,level=work.pop()
        deepest=max(deepest,level)
        error=0 if best<=10 else min(tolerance,int(.003*best)+1)
        ceiling=base+len(ids)
        if ceiling<=best+error or size>=max_nodes:
            upper=max(upper,ceiling)
            continue
        fr=frame(c,mid)
        d=np.tan(radius)
        if d*fr[-1]<.85:
            delta,lo,hi,q0=enclosure(h[np.r_[0,ids]],fr,d)
            size+=1
            here=base+int(np.sum(delta[1:]>pad))
            if here>best or not np.isfinite(best_angle):
                best=here
                best_angle=mid
                best_q=q0
            sure=lo[1:]>pad
            maybe=hi[1:]>=-pad
            if np.any(sure&~maybe):
                raise ArithmeticError('invalid count bounds')
            base+=int(sure.sum())
            ids=ids[maybe&~sure]
            ceiling=base+len(ids)
        if ceiling<=best+error or level>=max_level:
            upper=max(upper,ceiling)
        else:
            for sign in (1.,-1.):
                work.append((mid+sign*radius/2.,radius/2.,ids,base,level+1))
    upper=max(best,upper)
    return dict(draws=total,p_low=best/total,p_high=upper/total,evaluations=size,
                best_angle=np.rad2deg((best_angle+PI/2.)%PI-PI/2.),max_level=deepest,
                unresolved=upper-best,q_at_best=best_q)
