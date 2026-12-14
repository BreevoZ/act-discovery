"""Z50d. Smallest number of binary label changes that removes an interaction sign."""
from dataclasses import dataclass
import numpy as np
from . import microwave_interaction as g


@dataclass
class Cell:
    costs: np.ndarray
    scores: np.ndarray
    first: np.ndarray
    orders: tuple
    kill: int

    def witness(self,i):
        k=int(self.costs[i])
        j=int(self.first[i])
        return np.r_[self.orders[0][:j],self.orders[1][:k-j]]


def tail(idx,blank,z,sign):
    """Move marked hits to blank. Class zero takes low z first, class one high z."""
    y=z[idx]
    keep=blank[idx]
    hits=idx[~keep]
    order=hits[np.argsort(sign*z[hits],kind='stable')]
    n=len(idx)
    miss=keep.sum()+np.arange(len(hits)+1,dtype=float)
    hit=n-miss
    total=y[keep].sum()+np.r_[0.,np.cumsum(z[order])]
    p=miss*hit/(n*(n-1.))
    delta=(n*total-miss*y.sum())/(n*(n-1.))
    delta[p==0.]=0.
    return order,p,delta


def curve(ids,blank,z,ratio=0.):
    """Per-cell lower envelope by integer budget. Discard dominated alternatives."""
    n,k=map(len,ids)
    if min(n,k)<2:
        raise ValueError('two per class')
    a,p,x=tail(ids[0],blank,z,1.)
    b,q,y=tail(ids[1],blank,z,-1.)
    scores=(n*k/(n+k))*(x[:,None]*q-p[:,None]*y-ratio*p[:,None]*q)
    # For the same total number of flips, only the lowest signed numerator matters.
    change=np.add.outer(np.arange(len(p)),np.arange(len(q)))
    best=np.full(len(a)+len(b)+1,np.inf)
    np.minimum.at(best,change,scores)
    i,j=np.nonzero(scores==best[change])
    first=np.zeros(len(best),int)
    first[i+j]=i
    useful=np.flatnonzero(np.r_[True,best[1:]<np.minimum.accumulate(best)[:-1]])
    kill=min(len(a),len(b)) if p[0]*q[0]>0. else 0
    return Cell(useful,best[useful],first[useful],(a,b),kill)


def optimize(cells,limit=None):
    """Min-plus convolution for at most k flips, retaining one full backtrace."""
    exhaustion=sum(z.kill for z in cells)
    if limit is None:
        limit=exhaustion
    current=np.zeros(limit+1)
    trace=np.zeros((len(cells),limit+1),dtype=np.int32)
    for j,cell in enumerate(cells):
        updated=current+cell.scores[0]
        for i in range(1,len(cell.costs)):
            k=cell.costs[i]
            if k>limit:
                break
            cand=current[:-k]+cell.scores[i]
            best=updated[k:]
            win=cand<best
            best[win]=cand[win]
            trace[j,k:][win]=i
        current=updated
    return current,trace,exhaustion


def recover(cells,trace,k):
    idx=[]
    for j in range(len(cells)-1,-1,-1):
        i=trace[j,k]
        idx.append(cells[j].witness(i))
        k-=cells[j].costs[i]
    return np.concatenate(idx).astype(int)


def build(sky,labels,blank,z,ratio=0.):
    good=np.flatnonzero(labels>=0)
    order=good[np.argsort(sky[good],kind='stable')]
    codes,start=np.unique(sky[order],return_index=True)
    cells=[]
    for indices in np.split(order,start[1:]):
        ab=labels[indices]
        pair=[indices[ab==v] for v in (0,1)]
        if min(map(len,pair))>=2:
            cells.append(curve(pair,blank,z,ratio))
    return cells


def direct(sky,labels,blank,z):
    """Recompute with the independent distinct-field implementation."""
    _,w,p,q=g.totals(sky,[(labels,z[:,None])],blank.astype(float),'pair')
    return (p-q).sum(),w.sum()


def solve(sky,labels,blank,z,reverse=False):
    if blank.dtype!=bool or z.ndim!=1 or not np.isfinite(z).all():
        raise ValueError('binary and scalar marks')
    # Swapping H and M and changing the sign of z leaves the interaction unchanged.
    obs=~blank if reverse else blank.copy()
    cells=build(sky,labels,obs,-z if reverse else z)
    margin,trace,kill=optimize(cells)
    num,den=direct(sky,labels,blank,z)
    if den<=0. or kill<=0:
        raise ValueError('unsupported input')
    tol=max(1.,abs(num))*1.e-11
    np.testing.assert_allclose(margin[0],num,atol=tol,rtol=0.)
    if np.any(np.diff(margin)>tol) or margin[-1]>tol:
        raise ArithmeticError('envelope')
    k=int(np.flatnonzero(margin<=tol)[0])
    ids=recover(cells,trace,k)
    if len(np.unique(ids))!=k or obs[ids].any():
        raise ArithmeticError('invalid witness')
    altered=blank.copy()
    altered[ids]=~altered[ids]
    post,post_den=direct(sky,labels,altered,z)
    np.testing.assert_allclose(post,margin[k],atol=tol,rtol=0.)
    if k<kill and post_den<=0.:
        raise ArithmeticError('early support failure')
    result=dict(cells=len(cells),hits=(~blank).sum(),usable_hits=((~blank)&(labels>=0)).sum(),
       usable_blank=(blank&(labels>=0)).sum(),start=num/den,numerator=num,denominator=den,
       flips=k,kill=kill,margin_before=margin[k-1] if k else np.nan,
       margin_after=post,post_den=post_den,post_value=post/post_den if post_den>0. else np.nan,
       tol=tol,first_changes=(labels[ids]==0).sum())
    return result,ids,margin
