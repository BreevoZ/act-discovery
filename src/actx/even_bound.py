"""Z24. Simultaneous angular and continuous within-stratum magnitude balance."""
from collections import namedtuple
import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import eye
from scipy.sparse.linalg import LinearOperator,cg,splu
from . import angular_pair as graph

GRID=(0.,1.,16.,256.,4096.)
Solution=namedtuple('Solution','r f exposure edge endpoint walk steps residual')


def strata(tab):
    return 100*np.floor(tab.z.to_numpy()*10.).astype(int)+tab.kind.to_numpy()


class Order:
    """Cumulative sums in arbitrary strata and the exact transpose.

    The last sorted row of each group is omitted. Its cumulative weight
    must be zero before the transport score has a finite interpretation.
    """
    def __init__(self,magnitude,group):
        m=np.asarray(magnitude,float)
        g=np.asarray(group)
        if (m.ndim!=1 or g.shape!=m.shape or not m.size or not np.isfinite(m).all()
            or np.any(m<0.) or not np.isfinite(g).all()):
            raise ValueError('magnitude and groups')
        k=np.lexsort((m,g))
        pair=np.flatnonzero(g[k][:-1]==g[k][1:])
        self.n=len(k)
        self.order=k
        self.delta=np.diff(m[k])[pair]
        self.pair=pair
        new=np.r_[True,g[k][1:]!=g[k][:-1]]
        self.start=np.flatnonzero(new)
        self.labels=np.cumsum(new)-1
        self.first=self.start[self.labels[pair]]
        self.cuts=np.r_[0,np.cumsum((~new).astype(int))[self.start[1:]],len(pair)]
        self.slot=self.cuts[self.labels[pair]+1]

    def cumulative(self,r):
        if r.shape[0]!=self.n:
            raise ValueError('vertex weights')
        c=np.cumsum(r[self.order],axis=0)
        origin=np.zeros((self.n+1,)+r.shape[1:])
        origin[1:]=c
        return c[self.pair]-origin[self.first]

    def adjoint(self,x):
        if x.shape[0]!=len(self.pair):
            raise ValueError('increments')
        prefix=np.cumsum(x,axis=0)
        v=np.zeros((self.n,)+x.shape[1:])
        v[self.order[self.pair]]=prefix[self.slot-1]-prefix+x
        return v

    def measure(self,r):
        if r.shape!=(self.n,):
            raise ValueError('weight dimension')
        totals=np.add.reduceat(r[self.order],self.start)
        if abs(totals).max()>2.e-8*max(1.,np.linalg.norm(r)):
            raise ValueError('unbalanced stratum')
        c=self.cumulative(r)
        return self.delta@abs(c),self.delta@(c*c)

    def adversary(self,r):
        """A continuous piecewise-linear curve attaining the unit-Lipschitz bound."""
        inc=self.delta*np.sign(self.cumulative(r))
        b=self.adjoint(inc)
        bound,_=self.measure(r)
        if abs(b@r-bound)>1.e-8*max(1.,bound):
            raise ArithmeticError('sharp Lipschitz gain')
        return b

    def preconditioner(self,scale,alpha=.36):
        """Approximate the angular metric on centered groups by alpha times identity.

        For within-group centering H, the inverse of C H C.T is the
        Dirichlet tridiagonal difference matrix. Use Woodbury without
        dividing by potentially zero magnitude gaps.
        """
        ab=np.zeros((3,len(scale)))
        ab[1]=2.+alpha*scale**2
        ab[0,1:]=ab[2,:-1]=-(np.diff(self.pair)==1).astype(float)
        def apply(x):
            y=solve_banded((1,1),ab,scale*x,check_finite=False)
            return x-alpha*scale*y
        return apply


class Metric:
    """W=L(I+L)^(-1) with Z projected out. Reuse the sparse factor for every RHS."""
    def __init__(self,e,z):
        n=len(e.degree)
        if z.ndim!=2 or len(z)!=n or n==0 or not np.isfinite(z).all():
            raise ValueError('Z')
        self.e=e
        self.z=z
        self.lap=graph.laplacian(e)
        self.factor=splu(eye(n,format='csc')+self.lap,permc_spec='MMD_AT_PLUS_A',
                         diag_pivot_thresh=0.)
        v=(z-z.mean(axis=0))/np.maximum(1.e-4,z.std(axis=0))
        u=self.factor.solve(v)
        w=self.lap@u
        mat=v.T@w
        eig,rot=np.linalg.eigh(.5*(mat+mat.T))
        ok=eig>max(1.e-11,1.e-11*eig.max(initial=0.))
        if eig.min(initial=0.)< -1.e-8*max(1.,eig.max(initial=0.)):
            raise ArithmeticError('invalid sky metric')
        rot=rot[:,ok]/np.sqrt(eig[ok])
        self.hat=u@rot
        self.basis=w@rot

    def apply(self,x):
        return self.lap@self.factor.solve(x)-self.basis@(self.basis.T@x)

    def solution(self,x):
        potential=self.factor.solve(x)-self.hat@(self.basis.T@x)
        e=self.e
        f=e.h*(potential[e.i]-potential[e.j])
        r=np.bincount(e.i,weights=f,minlength=len(x))-np.bincount(e.j,weights=f,minlength=len(x))
        if (abs(self.z.T@r).max(initial=0.)>2.e-8*max(1.,np.linalg.norm(r))
            or abs(self.apply(x)-r).max()>1.e-7):
            raise ArithmeticError('angular constraints')
        return r,f


def optimize(metric,q,ordering,penalty,tol=1.e-10,limit=1000):
    """Solve in the cumulative weights t = sqrt(lambda * gap) C r."""
    if (q.shape!=(ordering.n,) or not np.isfinite(q).all() or
        not np.isfinite(penalty) or penalty<0. or not 0.<tol<1.):
        raise ValueError('score, penalty or tolerance')
    scale=np.sqrt(penalty*ordering.delta)
    count=0
    target=q
    error=0.
    if np.any(scale):
        left=lambda x:scale*ordering.cumulative(x)
        right=lambda t:ordering.adjoint(t*scale)
        b=left(metric.apply(q))
        def mv(x):
            return x+left(metric.apply(right(x)))
        def counted(x):
            nonlocal count
            count+=1
        shape=(len(b),)*2
        a=LinearOperator(shape,matvec=mv,dtype=float)
        m=LinearOperator(shape,matvec=ordering.preconditioner(scale),dtype=float)
        t,status=cg(a,b,rtol=tol,atol=1.e-12,M=m,callback=counted,maxiter=limit)
        error=np.linalg.norm(mv(t)-b)
        if status or error>2.e-8*max(1.,np.linalg.norm(b)):
            raise ArithmeticError(('iteration',status,error))
        target=q-right(t)
    r,f=metric.solution(target)
    edge=f@(f/metric.e.h)
    endpoint=r@r
    walk=ordering.measure(r)[1]
    exposure=r@q
    if (abs(exposure-edge-endpoint-penalty*walk)>1.e-6*max(1.,exposure)
        or not np.isfinite([exposure,walk,edge,endpoint]).all() or exposure< -1.e-8):
        raise ArithmeticError(('cost versus information',exposure,edge,endpoint,penalty*walk))
    if np.any(scale):
        error=np.linalg.norm(left(r)-t)/max(1.,np.linalg.norm(b))
        if error>2.e-8:
            raise ArithmeticError('normal equations')
    return Solution(r,f,exposure,edge,endpoint,walk,count,error)


def choose(info,bound):
    """Index from optical summaries only, with GRID ordered from weak to strong."""
    a=np.asarray(info)
    b=np.asarray(bound)
    if (a.shape!=(len(GRID),) or a.shape!=b.shape or not np.isfinite([a,b]).all()
        or (a<=0.).any() or (b<0.).any()):
        raise ValueError('performance grid')
    return int(np.argmin(np.where(a>=.6*a[0],b,np.inf)))
