"""Independent parent regions with unknown shared variance and unequal cell exposures."""
from dataclasses import dataclass
import numpy as np
from scipy.stats import f,t


def grouping(parent):
    _,k=np.unique(parent,return_inverse=True)
    return np.eye(k.max()+1)[k].T


def weights(load,q,method='optimal'):
    """Maximize signal loading at fixed nonnegative weight sum and length."""
    x=np.asarray(load,dtype=float)
    if (x.ndim!=1 or not np.isfinite(x).all() or np.any(x<=0.) or
        not isinstance(q,(int,np.integer)) or not 1<=q<=len(x) or method not in ['optimal','top']):
        raise ValueError('weights')
    order=np.argsort(-x,kind='stable')
    w=np.zeros_like(x)
    # On the active set, project the loading onto the fixed-sum plane.
    # The most negative component is excluded if that solution leaves the orthant.
    for k in range(len(x),q,-1):
        if method=='top' or np.count_nonzero(x==x.max())>=q:
            break
        y=x[order[:k]]
        d=y-y.mean()
        u=np.sqrt(q)/k + np.sqrt(1.-q/k)*d/np.linalg.norm(d)
        if u[-1]>=0.:
            w[order[:k]]=u
            break
    else:
        w[order[:q]]=1./np.sqrt(q)
    if not w.any():
        w[order[:q]]=1./np.sqrt(q)
    if abs(w.sum()-np.sqrt(q))>1.e-9 or abs(w@w-1.)>1.e-9:
        raise ArithmeticError('weight constraints')
    return w


@dataclass
class Design:
    group: np.ndarray
    weight: np.ndarray
    load: np.ndarray
    scale: np.ndarray
    mass: np.ndarray

    @property
    def shares(self):
        """Contribution of each original cell mean to the fitted mean."""
        return (self.load@self.weight)*(self.mass/self.scale)/(self.load@self.load)

    def record(self):
        h=self.shares
        active=h>0.
        np.testing.assert_allclose(h.sum(),1.,atol=1.e-10)
        return dict(cells=len(h),used=active.sum(),parents=len(self.load),sources=self.mass.sum(),
                 kept=self.mass[active].sum(),conditional_mass=self.load@self.load,
                 effective=1./np.sum(h*h/self.mass),largest=h.max(),
                 largest_parent=(self.load**2).max()/(self.load@self.load),
                 variation=.5*np.sum(abs(h-self.mass/self.mass.sum())))

    def response(self,total):
        return (self.weight/self.scale)@total


def design(parent,mass,q,method='optimal',power=.5):
    if (mass.shape!=parent.shape or mass.ndim!=1 or (mass<=0.).any()
            or not np.isfinite(mass).all() or not 0.<=power<=1.):
        raise ValueError('design')
    scale=mass**power
    d=mass/scale
    group=grouping(parent)
    ok=group.sum(axis=1)>=q
    group=group[ok]
    if len(group)<3:
        raise ValueError('few parents')
    w=np.zeros_like(group)
    for j,sel in enumerate(group.astype(bool)):
        w[j,sel]=weights(d[sel],q,method)
    return Design(group,w,w@d,scale,mass)


def fit(x,y,level=.05):
    """Gaussian through-origin regression at independent equal variance units."""
    if len(x)<2 or (x<=0.).any() or x.ndim!=1 or y.ndim!=2 or len(x)!=len(y):
        raise ValueError('fit')
    df=len(x)-1
    mean=(x@y)/(x@x)
    v=y-x[:,None]*mean
    error=np.linalg.norm(v,axis=0)/np.sqrt(df*(x@x))
    half=t.isf(level*.5,df)*error
    return mean,error,mean-half,mean+half


class Coherence:
    """Exact F pivot from separate regressions on group means and deviations."""
    def __init__(self,parent,mass,total,power=.5):
        if (parent.ndim!=1 or len(parent)!=len(mass) or len(parent)!=len(total)
            or np.any(mass<=0.) or not np.isfinite(total).all() or total.ndim!=2):
            raise ValueError('coherence')
        h=grouping(parent)
        self.k=h.sum(axis=1)
        b=h/np.sqrt(self.k[:,None])
        scale=mass**power
        d=mass/scale
        x=total/scale[:,None]
        self.d=b@d
        self.y=b@x
        cd=d-b.T@self.d
        cx=x-b.T@self.y
        self.g=len(h)-1
        self.n=len(mass)-len(h)
        if np.linalg.norm(cd)>1.e-10*np.linalg.norm(d):
            self.n-=1
            cx-=np.outer(cd,cd@cx/(cd@cd))
        if self.n<1 or self.g<1:
            raise ValueError('insufficient residuals')
        self.var=(cx**2).sum(axis=0)/self.n
        if (self.var<=0.).any():
            raise ValueError('degenerate deviations')

    def statistic(self,rho):
        r=np.broadcast_to(np.asarray(rho,dtype=float),(self.y.shape[1],))
        if ((r<0.)|(r>=1.)).any():
            raise ValueError('fraction')
        p=1./(1.+(self.k[:,None]-1.)*r)
        v=self.d[:,None]
        slope=np.sum(p*v*self.y,axis=0)/np.sum(p*v*v,axis=0)
        between=np.sum(p*(self.y-v*slope)**2,axis=0)/self.g
        return between*(1.-r)/self.var

    def probability(self,rho):
        return f.cdf(self.statistic(rho),self.g,self.n)

    def inverse(self,p):
        """Find the shared fraction at a fixed CDF level. Clip estimates below zero."""
        if not 0.<p<1.:
            raise ValueError('probability')
        threshold=f.ppf(p,self.g,self.n)
        lo=np.zeros_like(self.var)
        hi=lo+1.
        for _ in range(44):
            mid=.5*(lo+hi)
            small=self.statistic(mid)<=threshold
            hi=np.where(small,mid,hi)
            lo=np.where(small,lo,mid)
        return np.where(self.statistic(0.)<threshold,0.,.5*(hi+lo))
