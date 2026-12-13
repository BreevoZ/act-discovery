"""Z31. Difference on both catalog legs with a random-anchor sky mean and derivative."""
import numpy as np

D,A,B=np.eye(3)
R=.5*(A+B)
LEFT=np.outer(D-A,D-B)
RIGHT=np.outer(D-B,D-A)
CROSS=.5*(LEFT+RIGHT)
D_ALL=np.outer(D,D-R)
R_ALL=.5*(np.outer(A,D-B)+np.outer(B,D-A))
FULL=np.outer(D-R,D-R)
TERMS=dict(DD=np.outer(D,D),DR=np.outer(D,R),RD=np.outer(R,D),
           RR=.5*(np.outer(A,B)+np.outer(B,A)))


def product(q,y,t,x,coef=CROSS,center=True):
    """Return denominator, sky numerator, optical numerator and raw cross term.

    q is [area, anchor list], y adds filter, field and measured radius.
    t is [area, anchor list, neighbor list, window, kernel, optical radius].
    x appends the sky axes to t. Both random halves have full data normalization.
    """
    if (q.ndim!=2 or q.shape[1]!=3 or len(q)<2 or
          y.ndim!=5 or y.shape[:2]!=q.shape or y.shape[-1]!=3 or
          t.ndim!=6 or t.shape[:3]!=q.shape+(3,) or t.shape[-1]!=3 or
          x.shape!=t.shape+y.shape[2:] or coef.shape!=(3,3)):
        raise ValueError('survey dimensions')
    size=q@R
    sky=np.einsum('p,gpfhj->gfhj',R,y) if center else np.zeros_like(y[:,0])
    optical=np.einsum('pq,gpqabi->gabi',coef,t)
    raw=np.einsum('pq,gpqabifhj->gabifhj',coef,x)
    return size,sky,optical,raw


def outer(t,y):
    return t[...,None,None,None]*y[:,None,None,None,...]


def expand(n,m):
    return n.reshape((-1,)+(1,)*(m.ndim-1))


def estimate(size,sky,optical,raw):
    """Ratio of regional sums, exact first-order contributions and native deletions."""
    if (not all(np.isfinite(x).all() for x in [size,sky,optical,raw]) or (size<=0.).any()
        or len(size)<2):
        raise ValueError('empty or nonfinite survey')
    total=size.sum()
    mu=sky.sum(axis=0,keepdims=True)/total
    T=optical.sum(axis=0,keepdims=True)
    X=raw.sum(axis=0,keepdims=True)
    avg=(X-outer(T,mu))/total
    residual=raw-outer(optical,mu)-expand(size,raw)*avg
    delta=sky-expand(size,sky)*mu
    influence=(residual-outer(T/total,delta))/total
    norm=total-size
    other=(sky.sum(axis=0,keepdims=True)-sky)/expand(norm,sky)
    leave=(X-raw-outer(T-optical,other))/expand(norm,raw)
    if not np.isfinite(leave).all():
        raise ArithmeticError('deletions')
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=5.e-10)
    return tuple(np.moveaxis(m,-4,-2) for m in [avg[0],influence,leave])


def contrast(x,y):
    return tuple(a-b for a,b in zip(x,y))


def fit(data,coef=CROSS,center=True):
    return estimate(*product(*data,coef,center))
