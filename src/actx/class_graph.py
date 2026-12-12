"""W4c. Preserve angular response while forcing a vanishing class-conditional mean."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from .edge_accumulate import compile_local,F64,I64,rejected
from .edge_project import solve,Projection,EDGES,ARCMIN
from .dual_fields import FILTERS,Radial,REMOTE,DISTANT


def code(i,j):
    b=np.maximum(i,j)
    return np.minimum(i,j)+b*(b+1)//2


class Protected:
    """Schur complement that removes arbitrary means of class pairs from a graph."""

    def __init__(self,P,labels,table,targets=FILTERS):
        if P.left is not None or len(labels)!=P.n:
            raise ValueError('Requires one exchangeable sample')
        self.P=P
        n=self.n=np.bincount(labels)
        z=len(n)
        ncode=z*(z+1)//2
        if n.min()<=0 or table.shape[0]<ncode:
            raise ValueError('Use consecutive nonempty classes')
        t=table[:ncode]
        np.testing.assert_equal(t.sum(axis=0),P.count)
        i,j=P.bad.indices.reshape(-1,2).T
        bad=self.bad=code(labels[i],labels[j])
        self.total=t.sum(axis=1)+np.bincount(bad,minlength=ncode)
        r,s=np.triu_indices(z,1)
        cross=self.cross=code(r,s)
        diagonal=self.diagonal=code(np.arange(z),np.arange(z))
        np.testing.assert_equal(self.total[cross],n[r]*n[s])
        np.testing.assert_equal(self.total[diagonal],n*(n-1)//2)
        c,_=P.weights(targets)
        # Incidence of each vertex on all admissible edges to each other class.
        D=np.zeros((z,ncode))
        D[r,cross]=n[s]
        D[s,cross]=n[r]
        D=D[labels]
        np.add.at(D,(i,bad),-1.)
        np.add.at(D,(j,bad),-1.)
        D=D[:,cross]
        np.testing.assert_equal(D.sum(axis=0)*.5,t[cross].sum(axis=1))
        U,self.iterations,self.error=solve(D,P.bad,None)
        self.U=U
        A=t[cross].T-P.U.T@D
        K=P.inv@A
        G=np.diag(.5*D.sum(axis=0))-D.T@U
        R=G-A.T@K
        R=.5*(R+R.T)
        root=np.maximum(1.,np.sqrt(t[cross].sum(axis=1)))
        e,v=np.linalg.eigh(R/np.outer(root,root))
        if e.min(initial=0.)< -2.e-9:
            raise ValueError('Nonpositive residual Gram')
        ok=e>1.e-10
        L=v[:,ok]/root[:,None]
        self.rank=ok.sum()
        self.minratio=e[ok].min() if ok.any() else np.nan
        # The rows include all class pairs for the conditional-mean calculation.
        self.mass=np.zeros((ncode,c.shape[1]))
        self.mass[cross]=A.T@c
        np.add.at(self.mass,diagonal[r],-.5*self.mass[cross])
        np.add.at(self.mass,diagonal[s],-.5*self.mass[cross])
        b=self.b=-(L/e[ok])@(L.T@self.mass[cross])
        a=self.a=c-K@b
        self.original=c
        self.drift=max(np.max(abs(P.G@a+A@b-targets)),
                       np.max(abs(A.T@a+G@b),initial=0.))
        if self.drift>2.e-8:
            raise ValueError('Cannot estimate protected response')
        self.null=targets.T@c
        self.norm=targets.T@a
        if np.linalg.eigvalsh(self.norm-self.null).min()<-1.e-10*abs(self.null).max():
            raise ValueError('Constraint reduced squared norm')

    def estimate(self,H,classes,omit):
        """One column per assignment. Include angularly rejected edges in the class mean."""
        total=classes[:len(self.total)]
        conditional=self.mass.T@np.divide(total,self.total[:,None],out=np.zeros_like(total),
                                         where=self.total[:,None]>0)
        rhs=total.copy()
        np.add.at(rhs,self.bad,-omit)
        vertex=-(self.P.bad.T@omit)
        raw=self.P.project(H,vertex)
        labels=rhs[self.cross]-self.U.T@vertex
        first=self.original.T@raw
        protected=self.a.T@raw+self.b.T@labels
        return first,conditional,protected


def send(s,t,epsilon,rng):
    """Index of the radial label sent to each angular vertex under a controlled distortion."""
    if not (len(s)==len(t) and set(np.unique(s))<={-1,1} and abs(t).max()<=1. and abs(epsilon)<=.5):
        raise ValueError('Invalid injection')
    plus,minus=[np.flatnonzero(s==x) for x in (1,-1)]
    m=min(len(plus),len(minus))
    pairs=rng.permutation(len(s))
    i,j=pairs[:m],pairs[m:2*m]
    favor=rng.random(m)<.5*(1.+epsilon*(t[i]-t[j]))
    target=np.empty(len(s),int)
    for where,items in [(plus,np.where(favor,i,j)),(minus,np.where(favor,j,i))]:
        if len(where)>m:
            items=np.r_[items,pairs[2*m:]]
        target[where]=rng.permutation(items)
    return target


def response(n,angular,radial):
    """Exact coefficient multiplying epsilon squared for binary paired sorting."""
    if len(n)>2:
        raise ValueError('Only binary labels')
    if len(n)<2 or min(n)<2:
        return 0.*angular
    N=sum(n)
    M=max(n)
    return (N-1)*(N-2)/(4.*M*(M-1))*angular*radial


@lru_cache(maxsize=1)
def native():
    f=compile_local('class_graph').class_grid
    f.argtypes=[ct.c_int]*5+[F64,F64,I64,F64,F64,F64,F64,I64,I64,F64,F64,F64]
    f.restype=ct.c_int
    return f


def calculate(pos,u,classes,t,assign,targets=FILTERS,edges=EDGES):
    """Unit radial weights. Assignments must start with the identity for the injection check."""
    n=len(pos)
    if not (pos.shape==(n,3) and classes.ndim==2 and classes.shape[0]==n and t.shape==(n,) and
            u.shape==(n,) and assign.shape[0]==n and assign.ndim==2 and edges[0]>=0. and
            (np.diff(edges)>0.).all() and edges[-1]==np.inf and np.isfinite(pos).all() and
            np.isfinite(t).all() and np.issubdtype(assign.dtype,np.integer)):
        raise ValueError('Invalid class sweep')
    np.testing.assert_equal(assign[:,0],np.arange(n))
    np.testing.assert_equal(np.sort(assign,axis=0),np.broadcast_to(assign[:,:1],assign.shape))
    r=assign.shape[1]
    z=classes.shape[1]
    label=np.ascontiguousarray(np.column_stack([np.unique(v,return_inverse=True)[1]
                                                  for v in classes.T]),np.int64)
    k=int(label.max()+1)
    if k>25 or r>10 or z>10:
        raise ValueError('Too many classes or assignments')
    K=k*(k+1)//2
    chord=(2.*np.sin(.5*ARCMIN*edges[:-1]))**2
    m=len(chord)
    q=Radial(u,None,np.ones(n),None,REMOTE,DISTANT)
    spec=np.stack([u[assign],q.a[:,0][assign]],axis=-1)
    D=np.zeros((n,m),np.int64)
    counts=np.zeros((z,K,m),np.int64)
    hist=np.zeros((r,m))
    pattern=np.zeros((r,z,K))
    injection=np.zeros(1)
    status=native()(n,m,z,K,r,np.ascontiguousarray(pos,float),chord,label,
                    np.ascontiguousarray(spec,float),REMOTE,q.c,np.ascontiguousarray(t,float),D,
                    counts,hist,pattern,injection)
    if status:
        raise ValueError(f'Class sweep failed ({status})')
    bad=rejected(pos,None,edges[0])
    P=Projection(D,bad)
    i,j=bad.indices.reshape(-1,2).T
    omit=q.weights(assign[i].ravel(),assign[j].ravel()).reshape(len(i),r)
    out=[]
    for a in range(z):
        obj=Protected(P,label[:,a],counts[a],targets)
        raw,conditional,clean=obj.estimate(hist.T,pattern[:,a].T,omit)
        check=np.max(abs(hist.sum(axis=1)+omit.sum(axis=0)))
        if check>1.e-8:
            raise ValueError('Incomplete angular totals')
        ns=len(obj.n)
        angular=-2.*obj.mass[1] if ns==2 else np.zeros(raw.shape[0])
        expected=response(obj.n,angular,injection[0]) if ns<=2 else np.full_like(angular,np.nan)
        out.append(dict(raw=q.dim*raw,conditional=q.dim*conditional,clean=q.dim*clean,
                        predicted=expected,drift=obj.drift,closure=check,
                        classes=ns,rank=obj.rank,low=obj.minratio,
                        variance=q.dim*q.norm[0,0]*obj.null,
                        protected_variance=q.dim*q.norm[0,0]*obj.norm))
    return out

