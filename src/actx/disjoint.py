"""Z15. Products of two disjoint, antisymmetric redshift differences."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from . import quartet as q
from .geometry import ARCMIN

WINDOWS={'near':(750.,2500.),'far':(4500.,6250.)}
BIAS=1.e-10*ARCMIN**2


def graph(x,v,window,inner=q.INNER,outer=q.OUTER):
    """Edges are oriented from lower to higher redshift, ordered by unordered IDs."""
    lo,hi=window
    n=len(x)
    if not 0.<lo<hi:
        raise ValueError('velocity band')
    encoded=q.edges(x,v,inner,outer,(hi+1.e-6)/np.sqrt(2.))
    a,b=encoded//n,encoded%n
    u=v[b]-v[a]
    keep=(np.abs(u)>=lo)&(np.abs(u)<hi)
    low,high=a[keep],b[keep]
    inv=u[keep]<0.
    low[inv],high[inv]=high[inv],low[inv]
    return np.c_[low,high].astype(np.int32)


def groups(mid,outer,batch=3000,workers=4):
    """If all four cross-edges fit, the unnormalized midpoints are within a chord.

    For midpoints of edges (a,b) and (c,d) their difference is the average
    of the two displacements (a-c) and (b-d). This bound works at RA wraps.
    """
    if not 1<=workers<=5 or batch<1:
        raise ValueError('resources')
    tree=cKDTree(mid)
    radius=2.*np.sin(.5*outer*ARCMIN)+1.e-13
    for start in range(0,len(mid),batch):
        p=mid[start:start+batch]
        lists=tree.query_ball_point(p,radius,workers=workers,return_sorted=True)
        count=np.fromiter(map(len,lists),int,count=len(lists))
        left=np.repeat(np.arange(start,start+len(p)),count)
        right=np.concatenate(lists).astype(np.int64)
        use=right>left
        if use.any():
            yield left[use],right[use]


@dataclass
class Term:
    row:np.ndarray
    center:np.ndarray
    minimum:np.ndarray
    maximum:np.ndarray
    split:np.ndarray
    w:np.ndarray

    @property
    def sign(self):
        return self.w[:,0]-self.w[:,1]

    @property
    def norm(self):
        return self.w[:,0]+self.w[:,1]


def select(x,edge,i,j,inner,outer):
    """Two active edges provide one term unless they are the angular matching."""
    row=np.column_stack([edge[i],edge[j]])
    a,b,c,d=row.T
    unique=(a!=c)&(b!=d)&(a!=d)&(b!=c)
    row=row[unique]
    if not len(row):
        return None
    pos=x[row]
    def norm(u):
        return np.einsum('ij,ij->i',u,u)
    # 01|23 are the active differences. 02|13 means same sign, 03|12 opposite.
    g=np.column_stack([norm(pos[:,k]-pos[:,l]) for k,l in q.EDGES])
    ok=(g.min(axis=1)>=(2.*np.sin(.5*inner*ARCMIN))**2)&(
        g.max(axis=1)<(2.*np.sin(.5*outer*ARCMIN))**2)
    cost=g[:,:3]+g[:,3:]
    winners=cost<=cost.min(axis=1)[:,None]+BIAS
    ok&=winners[:,1:].any(axis=1)
    if not ok.any():
        return None
    win=winners[ok]
    w=win[:,1:]/win.sum(axis=1,keepdims=True)
    center=pos[ok].mean(axis=1)
    center/=np.linalg.norm(center,axis=1)[:,None]
    dist=g[ok]
    arc=lambda t:2.*np.arcsin(np.sqrt(t)*.5)/ARCMIN
    return Term(row[ok],center,arc(dist.min(axis=1)),arc(dist.max(axis=1)),
                win.sum(axis=1),w)


def stream(x,edge,inner=q.INNER,outer=q.OUTER,batch=3000,workers=4):
    """Keep no complete list of four-point terms."""
    if not len(edge):
        return
    mid=(x[edge[:,0]]+x[edge[:,1]])*.5
    for i,j in groups(mid,outer,batch,workers):
        for start in range(0,len(i),100000):
            sl=slice(start,start+100000)
            t=select(x,edge,i[sl],j[sl],inner,outer)
            if t is not None:
                yield t
