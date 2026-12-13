"""Z23. Selection-controlled differences on a graph of nearby directions."""
from collections import namedtuple
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import splu
from .geometry import ARCMIN
from .patch_velocity import design

Edges=namedtuple('Edges','i j theta gap degree h')
Solution=namedtuple('Solution','f r exposure rank cost_edge cost_endpoint potential')
BANDS={'primary':(4.5,8.,250.,1.),'tight':(2.5,4.5,250.,1.),
       'clear':(6.1,10.,250.,1.),'wide':(8.,12.,250.,1.),'gap':(4.5,8.,450.,1.),
       'edge':(4.5,8.,250.,0.),'strong':(4.5,8.,250.,4.)}


def candidates(x,limit=12.):
    """Return unique unordered edges. Calculate final separations on the sphere."""
    if (x.ndim!=2 or x.shape[1]!=4 or not 0.<limit<300. or not np.isfinite(x).all()
            or np.any(x[:,3]<=0) or abs((x[:,:3]**2).sum(axis=1)-1.).max(initial=0.)>1.e-9):
        raise ValueError('spherical positions')
    i,j=cKDTree(x[:,:3]).query_pairs(2.*np.sin(limit*ARCMIN/2.),output_type='ndarray').T
    theta=2.*np.arcsin(np.linalg.norm(x[i,:3]-x[j,:3],axis=1)/2.)/ARCMIN
    gap=abs(x[i,3]-x[j,3])
    return i,j,theta,gap


def subset(edges,n,lo,hi,distance):
    if not (0.<lo<hi and distance>0. and n>0):
        raise ValueError('invalid band')
    i,j,t,gap=edges
    ok=(t>=lo)&(t<hi)&(gap>=distance)
    i,j,t,gap=i[ok],j[ok],t[ok],gap[ok]
    degree=np.bincount(np.r_[i,j],minlength=n)
    if len(degree)!=n or (i==j).any():
        raise ValueError('graph')
    h=2.*(5./t)**2/(degree[i]+degree[j])
    return Edges(i,j,t,gap,degree,h)


def nuisance(tab,q):
    z=design(tab)
    group=2*(100*np.floor(tab.z.to_numpy()*10.).astype(int)+tab.kind.to_numpy())+(q>0.)
    labels=np.unique(group,return_inverse=True)[1].ravel()
    addition=np.eye(labels.max()+1)[labels,1:]
    return np.column_stack([z,addition]),z.shape[1]


def laplacian(e):
    n=len(e.degree)
    i,j,h=e.i,e.j,e.h
    if not (len(i)==len(j)==len(h) and np.isfinite(h).all() and (h>0.).all()):
        raise ValueError('conductance')
    a=coo_matrix((np.r_[h,h,-h,-h],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(n,n)).tocsc()
    if abs(np.asarray(a.sum(axis=0))).max(initial=0.)>1.e-9:
        raise ArithmeticError('Laplacian')
    return a


def constrained(g):
    """Coefficient of q is one. Project out the remaining columns in the graph metric."""
    if g.shape[0]!=g.shape[1] or not np.isfinite(g).all():
        raise ValueError('Gram')
    s=np.ones(len(g))
    if len(s)<2:
        return s,0
    v,u=np.linalg.eigh(g[1:,1:])
    if v.min()<-1.e-8*max(1.,v.max()):
        raise ArithmeticError('indefinite')
    ok=v>max(1.e-11,1.e-11*v.max())
    s[1:]=-(u[:,ok]@((u[:,ok].T@g[1:,0])/v[ok]))
    return s,int(ok.sum())


def optimize(e,q,z,eta=1.,stops=None):
    """Minimize edge cost and reuse variance subject to linear restrictions.

    Return unnormalized edge and vertex weights. A global normalization makes
    the target response one after summing the exposure over disconnected regions.
    """
    n=len(q)
    if (not len(q) or q.ndim!=1 or z.ndim!=2 or len(z)!=n or n!=len(e.degree) or
        not np.isfinite(q).all() or not np.isfinite(z).all() or not 0.<=eta<=100):
        raise ValueError('design')
    if stops is None:
        stops=[z.shape[1]]
    if not stops or min(stops)<0 or max(stops)>z.shape[1]:
        raise ValueError('columns')
    lap=laplacian(e)
    # Neither an isolated vertex nor a constant affects any edge product.
    design=z-z.mean(axis=0)
    design/=np.maximum(1.e-4,design.std(axis=0))
    v=np.column_stack([q,design])
    if eta:
        system=(eye(n,format='csc')+eta*lap).tocsc()
        factor=splu(system,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.)
        potential=factor.solve(v)
    else:
        potential=v.copy()
    work=lap@potential
    g=v.T@work
    if abs(g-g.T).max()>1.e-8*n:
        raise ArithmeticError('noncommuting Laplacian')
    g=(g+g.T)*.5
    results=[]
    for stop in stops:
        coeff,rank=constrained(g[:1+stop,:1+stop])
        u=potential[:,:1+stop]@coeff
        f=e.h*(u[e.i]-u[e.j])
        r=np.bincount(e.i,weights=f,minlength=n)-np.bincount(e.j,weights=f,minlength=n)
        exposure=r@q
        edge=f@(f/e.h)
        endpoint=r@r
        if (abs(exposure-edge-eta*endpoint)>1.e-7*max(1.,exposure) or
            abs(z[:,:stop].T@r).max(initial=0.)>1.e-7*max(1.,exposure) or abs(r.sum())>1.e-8*n
            or abs(r-work[:,:1+stop]@coeff).max(initial=0.)>1.e-7 or exposure< -1.e-7):
            raise ArithmeticError('edge optimum or selection residual')
        results.append(Solution(f,r,exposure,rank,edge,endpoint,u))
    return results
