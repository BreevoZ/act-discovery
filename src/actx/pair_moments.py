"""Integrate two measured pair laws, carry regional and marginal responses."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix
from .pair_geometry import grid_matrix


@dataclass
class Pairs:
    # One row per angular edge, in arbitrary orientation.
    region:np.ndarray
    angle:np.ndarray
    first:np.ndarray
    second:np.ndarray
    y:np.ndarray
    z:np.ndarray
    nreg:int
    nang:int
    nvel:int

    def select(self,f,which):
        ok=f[self.region]==which
        return Pairs(*(a[ok] for a in [self.region,self.angle,self.first,self.second,self.y,self.z]),
                     self.nreg,self.nang,self.nvel)

    def check(self):
        if not (0<self.nreg and 0<self.nang<=64 and 0<self.nvel<=5000):
            raise ValueError('dimensions')
        for j,n in zip([self.region,self.angle,self.first,self.second],
                       [self.nreg,self.nang,self.nvel,self.nvel]):
            if j.shape!=self.region.shape or j.dtype.kind not in 'iu' or j.min()<0 or j.max()>=n:
                raise ValueError('index')
        if self.region.ndim!=1 or self.y.shape!=self.region.shape or self.z.shape!=self.region.shape:
            raise ValueError('edges')
        if not (np.isfinite(self.y).all() and np.isfinite(self.z).all()):
            raise ValueError('mark')


def endpoints(p,joint,weights):
    """First moments and mark-weighted first moments, over both orientations."""
    k,n=p.nang,p.nvel
    a=p.angle.astype(np.int64)*n
    f,g=a+p.first,a+p.second
    w=weights[p.region]
    def h(x,u):
        return np.bincount(x,weights=u,minlength=k*n).reshape(k,n)
    mu=.5*(h(f,w)+h(g,w))
    nu=.5*(h(f,w*p.y)+h(g,w*p.z))
    cnt=mu.sum(axis=1,keepdims=True)
    return mu-cnt*joint[0],nu-cnt*joint[1],cnt


def moment(p,joint,weights):
    """Sums A and B over the galaxies in one fold, without angle normalization."""
    k,n=p.nang,p.nvel
    q,qy=joint
    idx=(p.angle.astype(np.int64)*n+p.first)*n+p.second
    w=weights[p.region]
    def h(u):
        x=np.bincount(idx,weights=u,minlength=k*n*n).reshape(k,n,n)
        return .5*(x+x.swapaxes(-1,-2))
    A=h(w)
    B=h(.5*w*(p.y+p.z))
    a,b,cnt=endpoints(p,joint,weights)
    mu,nu=a+.5*cnt*q,b+.5*cnt*qy
    for i in range(k):
        t=np.outer(mu[i],q)
        A[i]-=t+t.T
        t=.5*(np.outer(mu[i],qy)+np.outer(nu[i],q))
        B[i]-=t+t.T
    return A,B


def transform(a,win):
    """Apply G at both endpoints, retaining only one stack of transformed matrices."""
    G=csr_matrix(grid_matrix(win,a.shape[-1]))
    out=np.empty_like(a)
    for j,m in enumerate(a):
        u=G@(G@m).T
        out[j]=.5*(u+u.T)
    return out


def regional(p,joint,F,J):
    """F=G A' G^T, J=G B' G^T. Sum A:F and (B:F+A:J)/2 without dense A per cell."""
    i,j=p.first,p.second
    e=p.region.astype(np.int64)*p.nang+p.angle
    T=np.zeros((p.nreg,2,p.nang,p.nang))
    q,qy=joint
    n=p.nreg*p.nang
    def hist(u):
        return np.bincount(e,weights=u,minlength=n).reshape(p.nreg,p.nang)
    avg=.5*(p.y+p.z)
    for l,(M,N) in enumerate(zip(F,J)):
        m=M@q
        r=M@qy
        s=N@q
        x=M[i,j]
        x0=x-m[i]-m[j]+q@m
        x1=avg*x-.5*(p.y*m[i]+p.z*m[j]+r[i]+r[j])+q@r
        x2=N[i,j]-s[i]-s[j]+q@s
        T[:,0,:,l]=hist(x0)
        T[:,1,:,l]=hist(.5*(x1+x2))
    return T


def marginal(p,joint,w,F,J):
    """Partial derivatives for the receiving fold with the other fold held fixed."""
    a,b,_=endpoints(p,joint,w)
    def hit(x,M):
        return np.stack([x@m for m in M],axis=1)
    u=hit(a,F)
    v=hit(b,F)
    t=hit(a,J)
    return np.array([-2.*u,-.5*v-t,-.5*u])


def joint_law(hist,w):
    """Uncentered y for both moments. Subtract its global mean after contraction."""
    N=hist[:,0].sum(axis=1)
    count=N@w
    if count<=0.:
        raise ValueError('total weight')
    q=np.einsum('b,bri->ri',w,hist)/count
    dq=(hist-N[:,None,None]*q[None,:,:])/count
    return q,dq


def contract(p,hist,fold,win,w=None,fixed=None):
    """Raw contraction and two derivatives per region.

    The raw leave-one-cell loss is exactly regional at fixed marginal, because
    the two factors come from disjoint folds. With changed q add marginal terms
    to the derivative. Normalization and geometry are applied separately.
    """
    p.check()
    if w is None:
        w=np.ones(p.nreg)
    if (w.shape!=(p.nreg,) or not np.isfinite(w).all() or (w<0.).any() or
        fold.shape!=(p.nreg,) or not np.isin(fold,[0,1]).all() or
        hist.shape!=(p.nreg,2,p.nvel) or not np.isfinite(hist).all()):
        raise ValueError('pair training')
    q,dq=joint_law(hist,w)
    if fixed is not None:
        q=fixed
        dq.fill(0.)
    a,b=[p.select(fold,j) for j in range(2)]
    if not len(a.region) or not len(b.region):
        raise ValueError('empty fold')
    block=np.zeros((p.nreg,2,p.nang,p.nang))
    deriv=np.zeros((3,p.nang,p.nang,p.nvel))
    sums=[]
    for index,(x,y) in enumerate([(a,b),(b,a)]):
        A,B=moment(y,q,w)
        F=transform(A,win)
        J=transform(B,win)
        del A,B
        t=regional(x,q,F,J)
        m=marginal(x,q,w,F,J)
        del F,J
        if index:
            t=t.swapaxes(2,3)
            m=m.swapaxes(1,2)
        block+=t
        deriv+=m
        sums.append(np.einsum('b,brij->rij',w,t))
    np.testing.assert_allclose(sums[0],sums[1],atol=1.e-7,rtol=1.e-9)
    def dot(d,v):
        return (d@v.reshape(-1,p.nvel).T).reshape(p.nreg,p.nang,p.nang)
    change=np.stack([dot(dq[:,0],deriv[0]),
           dot(dq[:,0],deriv[1])+dot(dq[:,1],deriv[2])],axis=1)
    return .5*(sums[0]+sums[1]),block,change
