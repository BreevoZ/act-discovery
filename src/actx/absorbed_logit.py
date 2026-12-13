"""Stratified logistic overlap by Newton steps on the column space."""
import numpy as np
from scipy.special import expit


def sums(code,values,n):
    return np.column_stack([np.bincount(code,weights=v,minlength=n) for v in values.T])


def centered(code,x,n):
    """Remove fixed effects once. Scale for numerical conditioning."""
    x=x-x.mean(axis=0)
    a=sums(code,x,len(n))
    residual=x-a[code]/n[code,None]
    rms=np.sqrt(np.mean(residual**2,axis=0))
    valid=rms>1.e-11*np.maximum(1.,np.sqrt(np.mean(x**2,axis=0)))
    return np.ascontiguousarray(residual[:,valid]/rms[valid])


def solve(code,real,x,initial,iterations):
    """Inclusion probabilities stay implicit to avoid 1-p cancellation near 1."""
    n=len(initial)
    eta=initial[code]
    sign=2.*real-1.
    for it in range(iterations):
        w=expit(-sign*eta)
        score=sign*w
        e=np.bincount(code,weights=score,minlength=n)
        err=max(abs(e).max(),abs(x.T@score).max(initial=0.)/max(1.,w.sum()))
        if err<2.e-10:
            return w,it,err,float(abs(eta).max())
        curvature=w*expit(sign*eta)
        denom=np.bincount(code,weights=curvature,minlength=n)
        if (denom<=0.).any():
            raise ArithmeticError('vanishing curvature')
        residual=x-sums(code,x*curvature[:,None],n)[code]/denom[code,None]
        cross=residual.T@(curvature[:,None]*residual)
        coef=np.linalg.lstsq(cross,residual.T@score,rcond=2.e-13)[0]
        step=(e/denom)[code]+residual@coef
        improvement=step@score
        if improvement<=0. or not np.isfinite(improvement):
            raise ArithmeticError('Newton direction')
        loss=np.logaddexp(0.,-sign*eta).sum()
        alpha=1.
        for _ in range(32):
            trial=eta+alpha*step
            val=np.logaddexp(0.,-sign*trial).sum()
            if val<=loss-.0001*alpha*improvement+1.e-13*max(1.,loss):
                eta=trial
                break
            alpha*=.5
        else:
            raise ArithmeticError('overlap line search')
    raise ArithmeticError(('overlap equations',it,err))


def overlap(code,real,x,iterations=75):
    """Return overlap weights and diagnostics for a finite score solution.

    Non-overlap cells have zero mass. A solution at the support boundary
    approximates the limiting weights, without identifying finite coefficients.
    """
    code=np.asarray(code)
    real=np.asarray(real,bool)
    x=np.asarray(x,float)
    if (code.ndim!=1 or real.shape!=code.shape or x.ndim!=2 or len(x)!=len(real)
        or not len(real) or not np.isfinite(x).all()):
        raise ValueError('data dimensions')
    _,labels,count=np.unique(code,return_inverse=True,return_counts=True)
    labels=labels.ravel()
    d=np.bincount(labels[real],minlength=len(count))
    ok=(d>0)&(d<count)
    idx=np.flatnonzero(ok[labels])
    out=np.zeros(len(real))
    if not len(idx):
        return out,dict(steps=0,resid=0.,peak=0.,tiny=0,cells=0,imbalance=0.,delta=0.)
    cells=np.cumsum(ok)[labels[idx]]-1
    a,b=count[ok],d[ok]
    z=centered(cells,x[idx],a)
    flag=real[idx]
    start=np.log(b/(a-b))
    w,it,err,peak=solve(cells,flag,z,start,iterations)
    tiny=np.count_nonzero(w<1.e-12)
    w[w<1.e-12]=0.
    left=np.bincount(cells,weights=w*flag,minlength=len(a))
    right=np.bincount(cells,weights=w*~flag,minlength=len(a))
    gap=abs(left-right).max()
    if gap>1.e-7:
        raise ArithmeticError(('cell residual',gap,w.sum()))
    # Remove negligible numerical differences in the two calibrated stratum totals.
    mass=.5*(left+right)
    mass[(left==0.)|(right==0.)]=0.
    den=np.where(flag,left[cells],right[cells])
    out[idx]=w*np.divide(mass[cells],den,where=den>0.,out=np.zeros_like(den))
    total=mass.sum()
    if total<1.e-7:
        return np.zeros_like(out),dict(steps=it,resid=err,peak=peak,tiny=tiny,cells=0,
                                      imbalance=gap,delta=0.)
    delta=abs((out*(2.*real-1.))@x/total).max(initial=0.)
    if delta>1.e-6 or out.min()<0. or out.max()>1.+1.e-6:
        raise ArithmeticError(('optical gap',delta))
    return out,dict(steps=it,resid=err,peak=peak,tiny=tiny,cells=(mass>0.).sum(),
                    imbalance=gap,delta=delta)
