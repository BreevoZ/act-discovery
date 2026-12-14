"""Within-cell partial slopes with exact deletion of all rows in each sky block."""
from dataclasses import dataclass
import numpy as np
from scipy.stats import t


class Unsupported(ValueError):
    """The requested coefficient is not estimable on this support."""


def centered(code,xy):
    """Subtract each occupied cell mean without constructing dummy columns."""
    ids,ix,n=np.unique(code,return_inverse=True,return_counts=True)
    total=np.zeros((len(ids),xy.shape[1]))
    np.add.at(total,ix,xy)
    return xy-(total/n[:,None])[ix],ix,n


def removed(z,ix,n,reg):
    """Cross products lost from the full centered scatter in all block deletions.

    For a cell of size n, let s be the sum of deleted, already centered rows.
    Remaining centered rows sum to -s. Re-centering them costs ss'/(n - deleted).
    A completely lost cell needs only the deleted scatter term.
    """
    ids,block,count=np.unique(reg,return_inverse=True,return_counts=True)
    both=block*len(n)+ix
    ordered=np.argsort(both,kind='stable')
    v=both[ordered]
    starts=np.r_[0,1+np.flatnonzero(v[1:]!=v[:-1])]
    group,cell=np.divmod(v[starts],len(n))
    size=np.diff(np.r_[starts,len(z)])
    live=n[cell]-size
    if live.min()<0:
        raise ArithmeticError('negative cell')
    use=live>0
    shift=np.add.reduceat(z[ordered],starts,axis=0)[use]/np.sqrt(live[use,None])
    # Sorting group and cell together leaves both arrays ordered by block.
    original=z[ordered]
    start1=np.r_[0,np.cumsum(count)]
    start2=np.r_[0,np.cumsum(np.bincount(group[use],minlength=len(count)))]
    lost=np.empty((len(ids),z.shape[1],z.shape[1]))
    for j in range(len(ids)):
        a=original[start1[j]:start1[j+1]]
        b=shift[start2[j]:start2[j+1]]
        lost[j]=a.T@a+b.T@b
    return ids,count,lost


def slopes(g,p):
    """Take the first coefficient, conditional on p-1 other columns."""
    if g.ndim!=3 or g.shape[1]!=g.shape[2] or not 0<p<g.shape[2]:
        raise ValueError('scatter shape')
    xx=g[:,:p,:p]
    eig=np.linalg.eigvalsh(xx)
    if np.any(eig[:,0]<=1.e-11*eig[:,-1]) or np.any(eig[:,-1]<=0.):
        raise Unsupported('rank after deletion')
    return np.linalg.solve(xx,g[:,:p,p:])[:,0],np.sqrt(eig[:,-1]/eig[:,0])


@dataclass
class Fit:
    z: np.ndarray
    ix: np.ndarray
    n: np.ndarray
    p: int
    cov: np.ndarray
    value: np.ndarray
    weight: np.ndarray
    diag: dict

    def blocks(self,region,tail=.0125):
        if len(region)!=len(self.z):
            raise ValueError('region')
        ids,count,loss=removed(self.z,self.ix,self.n,region)
        if len(ids)<3:
            raise Unsupported('regions')
        deleted,cond=slopes(self.cov[None,:,:]-loss,self.p)
        df=len(ids)-1
        err=deleted.std(axis=0)*np.sqrt(df)
        half=t.isf(tail,df)*err
        return ids,count,deleted,err,self.value-half,self.value+half,cond


def fit(code,x,y):
    x,y=np.asarray(x,dtype=float),np.asarray(y,dtype=float)
    if x.ndim!=2 or y.ndim!=2 or x.shape[1]<1 or len(x)==0 or len(x)!=len(code):
        raise ValueError('design')
    xy=np.column_stack([x,y])
    if not np.isfinite(xy).all():
        raise ValueError('nonfinite design')
    p=x.shape[1]
    z,ix,n=centered(code,xy)
    use=n[ix]>1
    free=len(z)-len(n)-p
    if free<1:
        raise Unsupported('degrees of freedom')
    scale=z[use,:p].std(axis=0)
    if scale.min()<1.e-12:
        raise Unsupported('constant within cell')
    z[:,1:p]/=scale[None,1:]
    cov=z.T@z
    val,cond=slopes(cov[None],p)
    v=val[0]
    direct=np.linalg.lstsq(z[:,:p],z[:,p:],rcond=None)[0][0]
    h=z[:,1:p]
    resid=z[:,0]-h@np.linalg.lstsq(h,z[:,0],rcond=None)[0]
    info=resid@resid
    w=resid/info
    np.testing.assert_allclose(v,direct,rtol=1.e-7,atol=1.e-8)
    np.testing.assert_allclose(v,w@y,rtol=1.e-7,atol=1.e-8)
    np.testing.assert_allclose(w@x,np.eye(1,p)[0],atol=1.e-8)
    np.testing.assert_allclose(np.bincount(ix,w),0.,atol=1.e-9)
    mass=resid**2/info
    diag=dict(n=len(z),used=use.sum(),cells=len(n),shared=(n>1).sum(),columns=p,
          degrees=free,condition=cond[0],variation=scale[0],residual=np.sqrt(info/use.sum()),
          variance_fraction=info/(z[:,0]@z[:,0]),maximum=mass.max(),effective=1./(mass@mass),
          largest=np.max(abs(w)),positive=w.clip(min=0.).sum())
    return Fit(z,ix,n,p,cov,v,w,diag)
