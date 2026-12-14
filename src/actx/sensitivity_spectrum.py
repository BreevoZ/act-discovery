"""Z37. A rational response in the common loss probability, with continuous bounds."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq

DEFAULT=2.e-10
FLOOR=1.e-9


def generalized(gram,shot,verify=False):
    """Simultaneous diagonalization with unit training metric."""
    if gram.shape!=shot.shape or gram.shape[-1]!=gram.shape[-2]:
        raise ValueError('Gram shape')
    if not np.isfinite(gram).all() or not np.isfinite(shot).all():
        raise ArithmeticError('finite moments')
    chol=np.linalg.cholesky(gram)
    u=np.linalg.solve(chol,shot)
    pencil=np.linalg.solve(chol,u.swapaxes(-2,-1))
    lam,vec=np.linalg.eigh(.5*(pencil+pencil.swapaxes(-2,-1)))
    if not np.isfinite(lam).all() or lam.min()<-1.e-9:
        raise ArithmeticError('invalid self term')
    lam=np.maximum(0.,lam)
    basis=np.linalg.solve(chol.swapaxes(-2,-1),vec)
    if verify:
        eye=np.eye(gram.shape[-1])
        vv=basis.swapaxes(-2,-1)
        np.testing.assert_allclose(vv@gram@basis,np.broadcast_to(eye,gram.shape),atol=3.e-9)
        np.testing.assert_allclose(vv@shot@basis,lam[...,None,:]*eye,atol=3.e-9)
    return lam,basis


def coefficients(gram,shot,rhs,kernel,repeated,verify=False):
    """Each row is a distinct group of remote fits. Last two dimensions are explicit."""
    lam,u=generalized(gram,shot,verify)
    g,d=lam.shape
    c,f=kernel.shape[1],rhs.shape[2]
    if kernel.shape!=(g,c,d) or repeated.shape!=kernel.shape or rhs.shape!=(g,d,f):
        raise ValueError('remote grouping')
    first=kernel@u
    extra=repeated@u
    right=u.transpose(0,2,1)@rhs
    level=(first@right).sum(axis=0)
    effect=(first*lam[:,None,:]-extra)[:,:,:,None]*right[:,None,:,:]
    slope=effect.transpose(1,3,0,2).reshape(c,f,-1)
    return level,slope,lam.ravel()


@dataclass
class Track:
    base: float
    slope: np.ndarray
    eig: np.ndarray

    def __post_init__(self):
        if (self.eig.ndim!=1 or len(self.eig)==0 or self.eig.shape!=self.slope.shape or
            np.any(self.eig<0.) or not np.isfinite(self.base) or
            not np.isfinite(self.slope).all() or not np.isfinite(self.eig).all()):
            raise ValueError('bad spectral representation')
        self.above=np.maximum(self.slope,0.)
        self.below=np.minimum(self.slope,0.)
        self.max_eig=self.eig.max()
        self.critical=np.inf if self.max_eig==0. else 1./self.max_eig

    def value(self,t):
        if not np.isfinite(t) or 1.-t*self.max_eig<=FLOOR:
            raise ValueError('outside the positive domain')
        return self.base+t*(self.slope@(1./(1.-t*self.eig)))

    def derivatives(self,t):
        self.value(t)
        inv=1./(1.-t*self.eig)
        return self.slope@(inv**2),2.*self.slope@(self.eig*inv**3)

    def bounds(self,l,h,a,b):
        """Return bounds on values throughout one interval, with endpoint values a,b."""
        u,v=1./(1.-l*self.eig),1./(1.-h*self.eig)
        lower,upper=min(a,b),max(a,b)
        ds=self.above@(u*u)+self.below@(v*v)
        dh=self.above@(v*v)+self.below@(u*u)
        if ds>=0. or dh<=0.:
            return lower,upper
        # The deviation from the secant has a known factor (t-l)(t-h).
        k=self.eig*u*v
        low=self.above@(k*u)+self.below@(k*v)
        high=self.above@(k*v)+self.below@(k*u)
        coeff=.25*(h-l)**2
        return lower-coeff*max(high,0.),upper-coeff*min(low,0.)

    def range(self,stop,tol=DEFAULT,start=0.,limit=16000):
        """Continuous extrema. Return both attained values and bounds on unresolved gaps."""
        if not np.isfinite(tol) or tol<=0. or start>stop or limit<1:
            raise ValueError('tolerance or interval')
        x,y=self.value(start),self.value(stop)
        queue=[(start,stop,x,y)]
        lo,p=min((x,start),(y,stop))
        hi,q=max((x,start),(y,stop))
        left,right=lo,hi
        n=0
        while queue:
            low,high,a,b=queue.pop()
            n+=1
            lower,upper=self.bounds(low,high,a,b)
            if lower>=lo-tol and upper<=hi+tol:
                left=min(left,lower)
                right=max(right,upper)
                continue
            mid=.5*(low+high)
            if n>=limit or mid==low or mid==high:
                raise ArithmeticError('unresolved spectral interval')
            val=self.value(mid)
            lo,p=min((val,mid),(lo,p))
            hi,q=max((val,mid),(hi,q))
            queue.extend([(low,mid,a,val),(mid,high,val,b)])
        if not left<=lo<=hi<=right or max(lo-left,right-hi)>tol*(1.+1.e-5):
            raise ArithmeticError('extremum envelope')
        return dict(lower=left,minimum=lo,argmin=p,maximum=hi,argmax=q,upper=right,
                    cells=n,error=max(lo-left,right-hi))

    def witness(self,target,bounds):
        """Find a crossing between the two attained values, or report a finite gap."""
        best,worst=bounds['minimum'],bounds['maximum']
        if best<=target<=worst:
            t0,t1=sorted([bounds['argmin'],bounds['argmax']])
            root=brentq(lambda t:self.value(t)-target,t0,t1,xtol=2.e-14)
            return 'cross',root
        if bounds['upper']<target:
            return 'below',None
        if bounds['lower']>target:
            return 'above',None
        return 'unresolved',None
