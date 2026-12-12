"""Bounded foreground templates in the common optical direction test (U2).

Matrix and scores are concatenated horizontally, with two optical columns
per map choice. The first pair gives the reference and all others are changes.
"""
from itertools import product
import numpy as np
from scipy.stats import chi2
from .response_rank import variance,evaluate


def prepare(A,score):
    """A: (1+K,2,2). score: (B,1+K,2,2). Left scaling preserves joint Q."""
    N,d,m=A.shape
    if d!=2 or m!=2 or score.shape[1:]!=A.shape or not np.isfinite(A).all():
        raise ValueError('Expected two gradients and two optical columns')
    s=score.transpose(0,2,1,3).reshape(len(score),2,N*2)
    L=np.sqrt((s[:,:,:2]**2).sum(axis=(0,2)))
    if (L<=0.).any():
        raise ValueError('Need full row variance')
    M=A.transpose(1,0,2).reshape(2,N*2)/L[:,None]
    W=variance(s/L[None,:,None])
    return M,W


def lift(x):
    """v on a square face, then one lambda times v for each nuisance template."""
    v=x[...,:2]
    rest=x[...,2:,None]*v[...,None,:]
    return np.concatenate([v,rest.reshape(x.shape[:-1]+(2*(x.shape[-1]-2),))],axis=-1)


def frames(radii):
    q=len(radii)
    vertices=np.array(list(product((-1.,1.),repeat=1+q)))
    t=np.zeros((2,len(vertices),2+q))
    t[0,:,1:]=vertices
    t[1,:,0]=vertices[:,0]
    t[1,:,2:]=vertices[:,1:]
    t[:,:,2:]*=radii
    return t


def vertex_bound(M,W,center,offset):
    z=lift(center)
    q,w=evaluate(M,W,z)
    d=lift(center[:,None,:]+offset)-z[:,None,:]
    cov=np.einsum('ia,ajbk,ib->ijk',w,W,w)
    grad=w@M-np.einsum('ijk,ik->ij',cov,z)
    first=2.*np.einsum('ikj,ij->ik',d,grad)
    second=np.einsum('ikj,ijl,ikl->ik',d,cov,d)
    lower=np.maximum(0.,q+(first-second).min(axis=1))
    return q,lower


def bound(M,W,radii=(),tol=1.e-5,budget=120000,max_depth=35,critical=None):
    """Global lower and upper bounds, including endpoints and antipodal directions.

    The dual 2w' Mz - w' W(z) w is concave in each input coordinate separately.
    Its minimum on a face box is bounded by the worst vertex value. The upper
    bound is an evaluated point in the covered family. Stop early for decisions.
    """
    radii=np.asarray(radii,dtype=float)
    if not np.isfinite(radii).all() or (radii<0).any() or M.shape[1]!=2*(1+len(radii)):
        raise ValueError('One nonnegative finite radius per template')
    active=radii>0.
    if not active.all():
        ids=np.repeat(np.r_[True,active],2)
        out=bound(M[:,ids],W[:,ids,:,:][:,:,:,ids],radii[active],tol,budget,max_depth,critical)
        v=np.zeros(len(radii))
        for j,i in enumerate(np.flatnonzero(active)):
            v[i]=out.pop('lambda'+str(j+1))
        out.update({'lambda'+str(j+1):x for j,x in enumerate(v)})
        return out
    templates=frames(radii)
    face=np.arange(2)
    center=np.eye(2,len(radii)+2)
    best=np.inf
    n=0
    for depth in range(max_depth+1):
        half=2.**(-depth)
        n+=len(face)
        q,lo=vertex_bound(M,W,center,templates[face]*half)
        i=np.argmin(q)
        if q[i]<best:
            best=q[i]
            v=center[i].copy()
        lower=min(lo.min(),best)
        keep=lo<best
        if (best-lower<=tol or depth==max_depth or n+keep.sum()*templates.shape[1]>budget
            or (critical is not None and (lower>critical+1.e-7 or best<critical))):
            break
        center=(center[keep,None,:]+.5*half*templates[face[keep]]).reshape(-1,center.shape[1])
        face=np.repeat(face[keep],templates.shape[1])
    lower=max(0.,lower-1.e-9*(1.+lower))
    angle=np.rad2deg(np.arctan2(-v[0],v[1]))
    return dict(lower=lower,upper=best,gap=best-lower,p=chi2.sf(lower,2),
                angle=(angle+90.)%180.-90.,depth=depth,boxes=n,
                **{'lambda'+str(i+1):x for i,x in enumerate(v[2:])})


def frontier(M,W,level=.05,cap=8.,iterations=12):
    """First radius for which rejection can fail. Nested sets make bisection valid."""
    crit=chi2.isf(level,2)
    count=M.shape[1]//2-1
    def decision(r):
        out=bound(M,W,np.full(count,r),critical=crit,tol=1.e-6)
        if out['lower']>crit:
            return 1
        if out['upper']<=crit:
            return -1
        return 0
    a,b=0.,cap
    left=decision(a)
    if left==-1:
        return 0.,0.,'initial'
    if left==0:
        return np.nan,np.nan,'ambiguous'
    right=decision(b)
    if right==1:
        return cap,np.inf,'above'
    if right==0:
        return a,np.inf,'ambiguous'
    for _ in range(iterations):
        c=.5*(a+b)
        opt=decision(c)
        if opt==0:
            return a,b,'ambiguous'
        if opt==1:
            a=c
        else:
            b=c
    return a,b,'bracket'

