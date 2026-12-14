"""Condition a flux distribution on the number selected in each sky region.

Only relative selection is identifiable. Nothing assumes a Poisson variance.
"""
from dataclasses import dataclass
import numpy as np


def quadrature(x,order):
    """Gaussian integration for the empirical distribution on a single cell.

    Lanczos tridiagonalization of the diagonal log-flux matrix. The first
    basis vector is the square root of the probability at each support node.
    Use full reorthogonalization to handle repeated values and uneven spacing.
    """
    if order<1 or len(x)==0 or not np.isfinite(x).all():
        raise ValueError('support')
    t,n=np.unique(x,return_counts=True)
    if len(t)<=order:
        return t,n/n.sum()
    Q=np.zeros((order,len(t)))
    Q[0]=np.sqrt(n/n.sum())
    tridiag=np.zeros((order,order))
    for j in range(order):
        v=t*Q[j]
        tridiag[j,j]=v@Q[j]
        if j+1==order:
            break
        u=Q[:j+1]
        v-=(u@v)@u
        v-=(u@v)@u
        b=np.linalg.norm(v)
        if b<=np.finfo(float).eps:
            raise ArithmeticError('quadrature rank')
        tridiag[j,j+1]=tridiag[j+1,j]=b
        Q[j+1]=v/b
    nodes,eig=np.linalg.eigh(tridiag)
    return nodes,eig[0]**2


def groups(ids,x,order):
    """Quadrature weights for the opportunity distribution, including failed rows."""
    n=np.bincount(ids)
    if n.min()<=0:
        raise ValueError('non-consecutive cells')
    borders=np.r_[0,np.cumsum(n)]
    value=np.zeros((len(n),order))
    weight=np.zeros_like(value)
    u=x[np.argsort(ids,kind='stable')]
    for j,(a,b) in enumerate(zip(borders[:-1],borders[1:],strict=True)):
        q,p=quadrature(u[a:b],order)
        value[j,:len(q)]=q
        weight[j,:len(q)]=p
    np.testing.assert_allclose(weight.sum(axis=1),1.,atol=1.e-12)
    return value,weight


def powers(x,degree):
    return np.stack([x**i for i in range(1,degree+1)],axis=-1)


@dataclass
class Evaluation:
    scores: np.ndarray
    gradient: np.ndarray
    info: np.ndarray


class Profile:
    """Design per cell, log-flux power and parameter. No cell constant."""
    def __init__(self,cell,u,y,design,order=24):
        if u.shape!=y.shape or u.shape!=cell.shape or u.ndim!=1 or not len(u):
            raise ValueError('dimensions')
        if not np.isfinite(u+y).all() or (y<0).any() or (y>1.).any():
            raise ValueError('response')
        self.keys,self.ids=np.unique(cell,return_inverse=True)
        if design.ndim!=3 or design.shape[0]!=len(self.keys) or not np.isfinite(design).all():
            raise ValueError('design')
        _,self.d,self.p=design.shape
        self.design=design
        self.u=u
        self.y=y
        self.n=np.bincount(self.ids)
        self.k=np.bincount(self.ids,y)
        v=powers(u,self.d)
        self.obs=np.stack([np.bincount(self.ids,y*t) for t in v.T],axis=1)
        nodes,self.probs=groups(self.ids,u,order)
        self.values=powers(nodes,self.d)
        self.logp=np.full_like(self.probs,-np.inf)
        h=self.probs>0.
        self.logp[h]=np.log(self.probs[h])
        self.x=design.reshape(-1,self.p)

    def evaluate(self,theta,keep):
        """Score relative to uniform selection, with analytic gradient and information."""
        f=self.design@theta
        z=(self.values@f[:,:,None]).squeeze(2)+self.logp
        high=z.max(axis=1)
        w=np.exp(z-high[:,None])
        norm=w.sum(axis=1)
        w/=norm[:,None]
        val=(f*self.obs).sum(axis=1)-self.k*(high+np.log(norm))
        basis=self.values.swapaxes(1,2)
        mu=(basis@w[:,:,None]).squeeze(2)
        v=(basis*w[:,None,:])@self.values-mu[:,:,None]*mu[:,None,:]
        g=self.x.T@((self.obs-self.k[:,None]*mu)*keep[:,None]).ravel()
        jac=(v@self.design)*(keep*self.k)[:,None,None]
        info=self.x.T@jac.reshape(-1,self.p)
        return Evaluation(val,g,.5*(info.T+info))

    def direct(self,theta):
        """Full ungrouped scores, gradient and expected individual pass count."""
        design=self.design[self.ids]
        x=(powers(self.u,self.d)[:,None,:]@design).squeeze(1)
        z=x@theta
        h=np.full(len(self.keys),-np.inf)
        np.maximum.at(h,self.ids,z)
        w=np.exp(z-h[self.ids])
        base=np.bincount(self.ids,w)
        pred=w*(self.k/base)[self.ids]
        val=np.bincount(self.ids,self.y*z)-self.k*(h+np.log(base/self.n))
        return val,(self.y-pred)@x,pred

    def fit(self,keep=None,start=None,free=None):
        """Damped Newton ascent in the coordinates with training support."""
        keep=np.ones(len(self.keys)) if keep is None else np.asarray(keep,float)
        if keep.shape!=self.k.shape or (keep<0.).any() or keep@self.k<=0.:
            raise ValueError('training mask')
        active=(self.design[keep*self.k>0]!=0.).any(axis=(0,1))
        if free is not None:
            active&=free
        x=np.zeros(self.p) if start is None else start.copy()
        x[~active]=0.
        v=self.evaluate(x,keep)
        for step in range(50):
            a=v.info[active,:][:,active]
            delta=np.zeros(self.p)
            delta[active]=np.linalg.solve(a,v.gradient[active])
            gain=delta@v.gradient
            if gain<-1.e-14:
                raise ArithmeticError('nonconcave')
            if np.max(np.abs(delta))<5.e-11:
                return x,v,step
            scale=1.
            while scale>=2.**-25:
                candidate=x+scale*delta
                trial=self.evaluate(candidate,keep)
                if ((trial.scores-v.scores)@keep>=.01*scale*gain-2.e-13*(self.k@keep)):
                    x,v=candidate,trial
                    break
                scale*=.5
            else:
                raise ArithmeticError('backtracking')
        raise ArithmeticError('fit convergence')


def fieller(b,k,cov,t):
    """Invert (b - z k)^2 <= t² Var(b - z k). Return closed pieces, not a clipped interval."""
    p=k*k-t*t*cov[1,1]
    h=b*k-t*t*cov[0,1]
    q=b*b-t*t*cov[0,0]
    if p==0.:
        if h==0.:
            return [(-np.inf,np.inf)] if q<=0. else []
        root=q/(2*h)
        return [(root,np.inf)] if h>0. else [(-np.inf,root)]
    disc=h*h-p*q
    if disc<0.:
        return [(-np.inf,np.inf)] if p<0. else []
    z0=h+np.copysign(np.sqrt(disc),h)
    lo,hi=sorted([z0/p,q/z0]) if z0!=0. else [0.,0.]
    if p>0.:
        return [(lo,hi)]
    return [(-np.inf,lo),(hi,np.inf)] if lo<hi else [(-np.inf,np.inf)]


def combine(pieces):
    intervals=[]
    for lo,hi in sorted(pieces):
        if lo>hi:
            raise ValueError('interval')
        if intervals and lo<=intervals[-1][1]:
            intervals[-1]=(intervals[-1][0],max(hi,intervals[-1][1]))
        else:
            intervals.append((lo,hi))
    return intervals
