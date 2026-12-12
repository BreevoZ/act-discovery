"""T. Invert vector moment tests over all linear dependencies on up to three columns.

The dual quadratic gives a concave helper and a checked lower bound on every box.
Input geographic scores have not yet received the number-of-groups correction.
"""
from itertools import product
import numpy as np
from scipy.stats import chi2


def variance(scores):
    n,d,p=scores.shape
    a=scores.reshape(n,d*p)
    return (a.T@a*(n/(n-1))).reshape(d,p,d,p)


def precondition(M,s):
    """Balance row and column covariance scales. The search is projectively invariant."""
    n,d,p=s.shape
    if M.shape!=(d,p) or p not in (1,2,3) or d<p or n<=d*p:
        raise ValueError('Insufficient rows or independent scores')
    row=np.einsum('git,gjt->ij',s,s)
    L=np.linalg.inv(np.linalg.cholesky(row))
    z=L@s
    col=np.einsum('git,gis->ts',z,z)
    R=np.linalg.inv(np.linalg.cholesky(col)).T
    W=variance(z@R)
    if np.linalg.eigvalsh(W.reshape(d*p,d*p))[0]<=1.e-12:
        raise ValueError('Singular moment covariance after scaling')
    return L@M@R,W,R


def evaluate(M,W,v):
    """Vectorized Q and the maximizing dual vector for each row v."""
    a=v@M.T
    omega=np.einsum('ij,ajbk,ik->iab',v,W,v)
    w=np.linalg.solve(omega,a[:,:,None])[:,:,0]
    q=np.einsum('ij,ij->i',a,w)
    return q,w


def templates(p):
    basis=np.eye(p)
    sign=np.array(list(product([-1.,1.],repeat=p-1)))
    return np.array([sign@np.delete(basis,i,axis=0) for i in range(p)])


def boxes(M,W,v,r,corner):
    """Q(z)>=2w'Mz-w'V(z)w everywhere. For fixed w the RHS is concave in z.

    Evaluating its minimum at the box vertices gives a lower bound for all
    directions within. At v it touches the exact Q(v) with the same gradient.
    """
    q,w=evaluate(M,W,v)
    y=w@M
    cov=np.einsum('ia,ajbk,ib->ijk',w,W,w)
    # Translate the quadratic to the center, then evaluate offsets at the corners.
    g=y-np.einsum('ijk,ik->ij',cov,v)
    a=2.*r*np.einsum('ikj,ij->ik',corner,g)
    b=r*r*np.einsum('ikj,ijl,ikl->ik',corner,cov,corner)
    low=np.maximum(0.,q+(a-b).min(axis=1))
    return q,low


def bracket(M,W,tol=1.e-6,budget=150000,max_depth=40,threshold=None):
    """Bound min Q using the positive faces of a cube, with antipodes identified.

    Any unit v can be rescaled until its largest absolute coordinate is +1.
    If threshold is supplied, return as soon as the bracket lies on one side.
    The result retains a safe lower bound even if limited by depth or budget.
    """
    p=M.shape[1]
    if p==1:
        q=evaluate(M,W,np.ones((1,1)))[0][0]
        return q,q,np.ones(1),1,0
    direction=np.eye(p)
    faces=np.arange(p)
    offsets=templates(p)
    r=1.
    ub=np.inf
    winner=None
    visited=0
    # All boxes that might contain a minimum are kept. Others have lb >= ub.
    for depth in range(max_depth+1):
        visited+=len(faces)
        t=offsets[faces]
        q,lb=boxes(M,W,direction,r,t)
        best=np.argmin(q)
        if q[best]<ub:
            ub=q[best]
            winner=direction[best].copy()
        lo=min(lb.min(),ub)
        keep=lb<ub
        if (ub-lo<=tol or depth>=max_depth or visited+keep.sum()*t.shape[1]>budget
            or (threshold is not None and (lo>threshold or ub<threshold))):
            return lo,ub,winner,visited,depth
        r*=.5
        direction=(direction[keep,None,:]+r*t[keep]).reshape(-1,p)
        faces=np.repeat(faces[keep],t.shape[1])
    raise AssertionError('unreachable')


def test_rank(M,scores,**kw):
    """Conservative rank deficiency test. Survival probabilities use the lower bound."""
    B,W,R=precondition(M,scores)
    lower,upper,z,n,depth=bracket(B,W,**kw)
    # Round the lower bound down a little to absorb ordinary floating point error.
    lower=max(0.,lower-1.e-9*(1.+abs(lower)))
    v=R@z
    v/=np.linalg.norm(v)
    if v[0]<0:
        v=-v
    d,p=M.shape
    return dict(q_low=lower,q_high=upper,gap=upper-lower,boxes=n,depth=depth,
                p=chi2.sf(lower,d),p_strong=chi2.sf(lower,d-p+1),
                **{'v'+str(j):x for j,x in enumerate(v)})

