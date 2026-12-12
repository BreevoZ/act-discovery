"""W3f. Exact finite pair contrasts from one-dimensional spectral range sums."""
import numpy as np
from .proximity import radial_indices

NEAR=np.array([0.,.002,.01,.025,.05,np.inf])
REMOTE=np.array([.015,.035,.05,.08,np.inf])
TARGET=np.array([[.2,.8,0.,-1.,0.],[1.,0.,0.,-1.,0.]]).T
DISTANT=np.array([1.,0.,-1.,0.])[:,None]
BINS=np.unique(np.r_[NEAR,REMOTE])
KEYS=['near','narrow','distant']


class Ranges:
    def __init__(self,x,y,edges,within):
        self.within=within
        self.cut=edges[0]>0.
        self.n=len(x)
        self.m=len(y)
        self.order,self.lo,self.hi=radial_indices(x,y,edges[int(not self.cut):-1])

    def totals(self,w):
        """By separation bin, sum partner weights for each vertex."""
        z=np.r_[0.,np.cumsum(w[self.order])]
        v=z[self.hi]-z[self.lo]
        if self.within:
            v-=w[:,None]
        if not self.cut:
            v=np.c_[np.zeros(self.n),v]
        return np.diff(np.column_stack([v,z[-1]-w if self.within else np.full(self.n,z[-1])]),axis=1)

    def allowed(self,x):
        """Sum columns over all partners satisfying the radial cut, omitting self."""
        if not self.cut:
            s=x.sum(axis=0)
            return s-x if self.within else np.broadcast_to(s,(self.n,len(s)))
        z=np.vstack([np.zeros(x.shape[1]),np.cumsum(x[self.order],axis=0)])
        return z[-1]-(z[self.hi[:,0]]-z[self.lo[:,0]])


class Weighted:
    """Product weighting on a radial pair graph, restricted by a minimum separation."""
    def __init__(self,ranges,u,v):
        self.within=v is None
        self.ranges=ranges
        self.split=len(u)
        self.w=u if v is None else np.r_[u,v]
        D=self.counts(self.w)
        self.D=D*self.w[:,None]
        self.degree=self.D.sum(axis=1)
        self.mass=.5*self.D.sum(axis=0)

    def counts(self,w):
        if self.within:
            return self.ranges[0].totals(w)
        return np.vstack([self.ranges[0].totals(w[self.split:]),self.ranges[1].totals(w[:self.split])])

    def apply(self,p):
        x=p*self.w[:,None]
        a=self.ranges[0].allowed
        v=a(x) if self.within else np.vstack([a(x[self.split:]),self.ranges[1].allowed(x[:self.split])])
        return p*self.degree[:,None]+v*self.w[:,None]

    def solve(self,limit=120):
        """Diagonal preconditioning and simultaneous CG on the compatible subspace."""
        d=self.degree
        inv=np.divide(1.,np.sqrt(d.clip(min=0.)),out=np.zeros_like(d),where=d>0.)[:,None]
        x=np.zeros_like(self.D)
        r=inv*self.D
        s=r.copy()
        g=(r*r).sum(axis=0)
        tol=np.maximum(1.,g)*1.e-24
        for it in range(limit):
            active=g>tol
            if not active.any():
                break
            Hs=inv*self.apply(s*inv)
            norm=(s*Hs).sum(axis=0)
            if not (norm[active]>0.).all():
                raise ValueError('Singular radial normal equations')
            step=np.divide(g,norm,out=np.zeros_like(g),where=active)
            x+=s*step
            r-=Hs*step
            nxt=(r*r).sum(axis=0)
            s=r+s*np.divide(nxt,g,out=np.zeros_like(g),where=active)
            g=nxt
        U=x*inv
        error=abs(self.apply(U)-self.D).max()/max(1.,abs(self.D).max())
        if error>1.e-9:
            raise ValueError(f'Radial vertex constraints failed ({error})')
        return U,it,error


class Radial:
    """Signed edge coefficients with fixed radial totals and no residual endpoint terms."""
    def __init__(self,l,r,u,v,edges,target):
        self.within=r is None
        self.l=l
        self.r=l if self.within else r
        self.edges=edges
        if (r is None)!=(v is None) or not (len(l)==len(u) and (self.within or len(r)==len(v))
            and np.isfinite(l).all() and np.isfinite(self.r).all() and edges[-1]==np.inf
            and edges[0]>=0. and (np.diff(edges)>0.).all() and target.shape[0]==len(edges)-1
            and target.ndim==2 and np.isfinite(u).all() and (u>=0.).all()
            and (v is None or np.isfinite(v).all() and (v>=0.).all())):
            raise ValueError('Invalid spectrum graph')
        near=[Ranges(l,self.r,edges,self.within)]
        if not self.within:
            near.append(Ranges(self.r,l,edges,False))
        self.graph=W=Weighted(near,u,v)
        self.w=W.w
        U,self.iterations,self.error=W.solve()
        G=np.diag(W.mass)-W.D.T@U
        G=(G+G.T)*.5
        self.G=G
        e,V=np.linalg.eigh(G)
        if e.min()<-1.e-9*e.max():
            raise ValueError('Nonpositive radial Gram')
        valid=e>1.e-10*e.max()
        self.rank=valid.sum()
        L=V[:,valid]
        self.c=c=(L/e[valid])@(L.T@target)
        self.a=a=U@c
        self.band_error=abs(G@c-target).max()
        if self.band_error>2.e-9:
            raise ValueError('Unsupported radial contrast')
        M=Weighted(near,u*u,None if self.within else v*v)
        H=M.D.T@a
        self.norm=c.T@(M.mass[:,None]*c)-c.T@H-H.T@c+a.T@M.apply(a)
        self.dim=len(l)*(len(l)-3)//2 if self.within else (len(l)-1)*(len(r)-1)
        if self.dim<=0 or (self.norm.diagonal()<=0.).any():
            raise ValueError('Degenerate radial contrast')

    def weights(self,i,j):
        """Indices in the two separate samples, or unordered endpoints within one sample."""
        idx=np.searchsorted(self.edges,abs(self.l[i]-self.r[j]),side='right')-1
        allowed=idx>=0
        if self.within:
            allowed&=i!=j
        else:
            j=j+len(self.l)
        val=(self.w[i]*self.w[j])[:,None]*(self.c[idx]-self.a[i]-self.a[j])
        val[~allowed]=0.
        return val

    def vertex(self,bad):
        i,j=bad.indices.reshape(-1,2).T
        if not self.within:
            j=j-len(self.l)
        return -(bad.T@self.weights(i,j))

    def angular(self,U,hist,edges=BINS):
        """Sum radial coefficients by angular bin without constructing the pair matrix."""
        k=np.searchsorted(edges,self.edges[:-1])
        np.testing.assert_equal(edges[k],self.edges[:-1])
        grouped=np.add.reduceat(hist,k,axis=1)
        return grouped@self.c-U.T@(self.w[:,None]*self.a)
