"""Z28c. Directional sign tests by a sweep of closed arcs on a circle."""
import numpy as np
from . import radius_alignment as al

TURN=2.*np.pi
SEED=2026121328
COUNT=65536
PAD=2.e-12


def coefficients(matrices):
    """a + b cos(2t) + c sin(2t) for v(t)' Q' S Q v(t)."""
    u,v,w=np.moveaxis(al.projected(matrices),-1,0)
    return .5*np.stack([u+w,u-w,v],axis=-1)


def evaluate(coef,t):
    x=2.*np.asarray(t)
    return coef@np.stack([np.ones_like(x),np.cos(x),np.sin(x)])


def sweep(delta,tol=0.,pad=PAD):
    """Maximum number of closed signed-exceedance arcs and one witnessing angle.

    delta times (1,cos(2t),sin(2t)) gives the signed minus observed
    change, up to a positive factor. Numerical margins enlarge each arc.
    """
    delta=np.asarray(delta,float)
    if (delta.ndim!=2 or delta.shape[1]!=3 or not len(delta) or
        not np.isfinite(delta).all() or not 0.<=pad<np.pi or not np.isfinite(tol) or tol<0):
        raise ValueError('invalid arc coefficients')
    a,b,c=delta.T
    a=a+tol
    radius=np.hypot(b,c)
    count=int(np.count_nonzero(a>=radius))
    partial=(a<radius)&(a>=-radius)
    if not partial.any():
        return count,0.
    phase=np.arctan2(c[partial],b[partial])
    half=np.arccos(np.clip(-a[partial]/radius[partial],-1.,1.))+pad
    complete=half>=np.pi
    count+=int(complete.sum())
    if complete.all():
        return count,0.
    p,h=phase[~complete],half[~complete]
    begin=(p-h)%TURN
    end=(p+h)%TURN
    count+=int(np.count_nonzero(begin>end))
    begin.sort()
    end.sort()
    # Evaluate every entrance before any exit at that point, including ties.
    path=count+np.arange(1,len(begin)+1)-np.searchsorted(end,begin,side='left')
    j=int(path.argmax())
    if path[j]>count:
        return int(path[j]),.5*begin[j]
    return count,0.


def subsets(g,seed,draws=COUNT,exact_limit=16):
    """Indicators of negated groups. Identity is row zero."""
    if g<1 or draws<2 or not 0<=exact_limit<=18:
        raise ValueError('sign configuration')
    if g<=exact_limit:
        return ((np.arange(1<<g)[:,None]>>np.arange(g))&1).astype(float)
    rng=np.random.default_rng(seed)
    bits=rng.integers(0,2,size=(draws,g),dtype=np.int8)
    bits[0]=0
    return bits.astype(float)


def tolerance(coef):
    return np.finfo(float).eps*32.*(1+len(coef))*np.abs(coef).sum()


def test(coef,neg,check=False):
    """Worst univariate sign tail on the circle. No assumption of isotropic noise."""
    if (coef.shape!=(neg.shape[1],3) or neg.ndim!=2 or
        not len(neg) or np.any(neg[0]!=0.) or not np.isfinite(coef).all()):
        raise ValueError('sign inputs')
    delta=-(neg@coef)
    tol=tolerance(coef)
    n,t=sweep(delta,tol)
    num=len(delta)
    trace=int(np.sum(delta[:,0]>=-tol))
    if not 1<=n<=num or not 1<=trace<=num:
        raise ArithmeticError('invalid identity or arc count')
    ans=dict(draws=num,trace=trace/num,all=n/num,theta=t,tolerance=tol)
    if check:
        other,_=sweep(delta,0.,0.)
        if other>n:
            raise ArithmeticError('numerical margin')
        # Cross-check by sums at interior angles, without the sweep.
        x=evaluate(coef,np.arange(257)*np.pi/257.)
        grid=0
        for b in range(0,num,2048):
            q=neg[b:b+2048]@x
            grid=grid+(q<=0.).sum(axis=0)
        if (grid>n).any():
            raise ArithmeticError('sign-grid violation')
        # A padded angular endpoint can be slightly outside the closed set.
        here=np.count_nonzero(evaluate(delta,t)>=-tol-(PAD+1.e-14)*np.hypot(delta[:,1],delta[:,2]))
        if here<n:
            raise ArithmeticError('missing witness')
        ans.update(zero_margin=other/num,grid=grid.max()/num,witness=here/num)
    return ans
