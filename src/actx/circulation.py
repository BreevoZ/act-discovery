"""V2b. Exact histogram balance as a circulation on discrete optical levels.

Each edge joins levels in one ordered observed pair. Nonnegative balanced
edge measures decompose into cycles. Delete precisely the edges that cannot
be on cycles, then minimize the KL distance to the original pair weights.
"""
import numpy as np
from scipy.sparse import csr_matrix, hstack
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from .matched_rank import Estimate,add


def incidence(level,i,j):
    """Find supported pairs and a full-rank set of incidence coordinates."""
    val,x=np.unique(level,return_inverse=True)
    m=len(val)
    s,t=x[i],x[j]
    graph=csr_matrix((np.ones(len(i)),(s,t)),shape=(m,m))
    count,c=connected_components(graph,directed=True,connection='strong')
    keep=c[s]==c[t]
    if not keep.any():
        raise ValueError('No cycles in the comparison graph')
    s,t=s[keep],t[keep]
    # Fix one gauge per SCC, preferring a level with many incident edges.
    degree=np.bincount(s,minlength=m)+np.bincount(t,minlength=m)
    h=np.lexsort((-degree,c))
    fixed=h[np.r_[True,np.diff(c[h])!=0]]
    use=np.ones(m,dtype=bool)
    use[fixed]=False
    a=np.arange(len(s))
    v=np.ones(len(s))
    D=csr_matrix((np.r_[v,-v],(np.r_[a,a],np.r_[s,t])),shape=(len(s),m))
    D.eliminate_zeros()
    meta=dict(levels=m,components=count,active_levels=(degree>0).sum(),
              forced_pairs=len(i)-len(s),kept_pairs=len(s),diagonal=(s==t).sum())
    return D[:,use],keep,meta


def factor(D,u):
    """Hessian of the unnormalized entropy dual, in sparse coordinates."""
    if not D.shape[1]:
        return None
    F=D.copy()
    F.data*=np.repeat(u,np.diff(D.indptr))
    return splu((D.T@F).tocsc())


def augment(D,dz,w):
    """Keep a redshift equation unless it already follows from the indicators."""
    r=dz.copy()
    if D.shape[1]:
        r=r-D@factor(D,w).solve(D.T@(w*dz))
    scale=np.sqrt(np.average(r*r,weights=w))
    if scale<1.e-11:
        return D
    # Use the residual column to make the initial Hessian block diagonal.
    return hstack([D,csr_matrix((r/scale)[:,None])],format='csr')


def entropy(D,w,eps=2.e-13,limit=80):
    """Newton descent without normalizing. D' exp(log w + D b) = 0."""
    w=np.asarray(w,dtype=float)
    if not np.isfinite(w).all() or not (w>0.).all():
        raise ValueError('Positive finite weights required')
    base=w/w.sum()
    eta=np.zeros(len(w))
    for it in range(limit):
        u=base*np.exp(eta)
        g=D.T@u
        if np.max(abs(g),initial=0.)<eps*u.sum():
            if not (u>0.).all() or not np.isfinite(u).all():
                raise ValueError('Loss of positive weights')
            return u/u.sum(),it
        step=factor(D,u).solve(g)
        h=D@step
        decrement=g@step
        target=u.sum()
        alpha=1.
        while alpha>1.e-10:
            change=-alpha*h
            if (np.max(change)<400. and
                    u@np.expm1(change)<-1.e-4*alpha*decrement+2.e-15*target):
                break
            alpha*=.5
        if alpha<=1.e-10:
            raise ValueError('Cannot descend')
        eta+=change
    raise ValueError('Failed exact balance')


class Circulation:
    """Conditional on the observed comparison graph, including its support."""
    def __init__(self,block,level,i,j,w,z=None):
        block=np.asarray(block)
        np.testing.assert_equal(block[i],block[j])
        if not np.isfinite(w).all() or (w<=0).any():
            raise ValueError('Invalid starting weights')
        D,k,meta=incidence(level,i,j)
        self.i,self.j=i[k],j[k]
        self.kept=k
        self.w=w[k]
        meta['forced_fraction']=w[~k].sum()/w.sum()
        if z is not None:
            dz=z[self.i]-z[self.j]
            D=augment(D,dz,self.w)
        self.D=D
        self.blocks,self.g=np.unique(block[self.i],return_inverse=True)
        if len(self.blocks)<2:
            raise ValueError('Need two or more sky cells')
        self.u,steps=entropy(D,self.w)
        u=self.u
        self.total=np.bincount(self.g,weights=u)
        self.solver=factor(D,u)
        self.n=n=len(block)
        left=np.bincount(self.i,weights=u,minlength=n)
        right=np.bincount(self.j,weights=u,minlength=n)
        self.net=left-right
        _,lab=np.unique(level,return_inverse=True)
        balance=np.bincount(lab,weights=self.net)
        delta=u@(z[self.i]-z[self.j]) if z is not None else 0.
        if abs(balance).sum()>2.e-8 or abs(delta)>1.e-9:
            raise ValueError('Balance not achieved')
        ratio=u*self.w.sum()/self.w
        degree=left+right
        self.meta=dict(**meta,n=n,support=(degree>0.).sum(),blocks=len(self.blocks),
            dimension=D.shape[1],steps=steps,tv=abs(balance).sum()/2,largest_imbalance=abs(balance).max(),
            dz=delta,max_cell=self.total.max(),max_ratio=ratio.max(),entropy=u@np.log(ratio),
            max_pair=u.max(),pair_ess=1./(u@u),endpoint_ess=4./(degree@degree),max_endpoint=degree.max()/2)

    def evaluate(self,y):
        v=y.to_numpy(dtype=float)
        if v.shape[0]!=self.n or not np.isfinite(v).all():
            raise ValueError('Missing outcomes')
        theta=self.net@v
        B=len(self.blocks)
        s=np.empty((B,len(theta)))
        for start in range(0,len(theta),6):
            J=slice(start,start+6)
            t=v[self.i,J]-v[self.j,J]-theta[None,J]
            t*=self.u[:,None]
            if self.solver is not None:
                coef=self.solver.solve(self.D.T@t)
                t-=self.u[:,None]*(self.D@coef)
            s[:,J]=add(self.g,t,B)
        cov=s.T@s*(B/(B-1))
        return Estimate(theta,s,cov,np.sqrt(cov.diagonal()),self.blocks,list(y.columns),
                        self.total,abs((v-v.mean(axis=0))*self.net[:,None]).max(axis=0))

    def refit(self,values,cell,change):
        """Check the differential by explicitly varying the mass of one geographic region."""
        pos=self.g==cell
        if not pos.any():
            raise ValueError('Unsupported cell')
        u,_=entropy(self.D,self.w*(1.+change*pos))
        return u@(values[self.i]-values[self.j])

