"""Stratified common-effect regressions, with full regional refits."""
from dataclasses import dataclass
import numpy as np
from .scatter_regression import grouped


@dataclass
class Effect:
    value: np.ndarray
    delete: np.ndarray
    se: np.ndarray
    parent: np.ndarray
    share: np.ndarray


def array(z):
    x=np.asarray(z,dtype=float)
    if x.ndim==1:
        x=x[:,None]
    if x.ndim!=2 or len(x)==0 or not np.isfinite(x).all():
        raise ValueError('invalid matrix')
    return x


def regression(x,y,stratum,parent):
    """First slope, optionally adjusted for further shared within-stratum slopes.

    Cross products pooled within each parent are cheap to update. Subtract
    stratum-specific means separately in each deletion, even when regions
    cross the strata or a whole stratum disappears.
    """
    x,y=map(array,(x,y))
    n,p=x.shape
    if len(y)!=n or any(np.shape(k)!=(n,) for k in (stratum,parent)):
        raise ValueError('regression length')
    labels,a=np.unique(parent,return_inverse=True)
    k,b=np.unique(stratum,return_inverse=True)
    g,h=len(labels),len(k)
    if g<3:
        raise ValueError('need at least three regions')
    x=x-x.mean(axis=0)
    z=np.column_stack([x,y-y.mean(axis=0)])
    v=grouped(np.column_stack([np.ones(n),z]),a*h+b,g*h).reshape(g,h,-1)
    main=v.sum(axis=0,keepdims=True)
    sums=np.concatenate([main,main-v])
    length=sums[:,:,:1]
    means=np.divide(sums[:,:,1:],length,out=np.zeros_like(sums[:,:,1:]),where=length>0.)
    outer=grouped(x[:,:,None]*z[:,None,:],a,g)
    whole=outer.sum(axis=0,keepdims=True)
    gram=np.concatenate([whole,whole-outer])-np.swapaxes(sums[:,:,1:p+1],1,2)@means
    info=gram[:,:,:p]
    val=gram[:,:,p:]
    eig=np.linalg.eigvalsh(info)
    if np.any(eig[:,0]<np.maximum(n,eig[:,-1])*1.e-12):
        raise ValueError('no residual rank for slope')
    coef=np.linalg.solve(info,val)[:,0,:]
    # Fraction of first-regressor identifying variation, after the others.
    residual=x-means[0,b,:p]
    w=np.linalg.solve(info[0],np.eye(p)[0])
    influence=residual@(w/w[0])
    share=grouped(influence**2,a,g)*w[0]
    np.testing.assert_allclose(share.sum(),1.,atol=1.e-9)
    return Effect(coef[0],coef[1:],coef[1:].std(axis=0)*np.sqrt(g-1.),labels,share)


def overlap(flag,y,stratum):
    """Exactly balanced means on common support for an unadjusted binary effect."""
    y=array(y)
    levels,i=np.unique(stratum,return_inverse=True)
    if len(y)!=len(i) or np.shape(flag)!=i.shape or not np.isin(flag,[0,1]).all():
        raise ValueError('binary comparison')
    values=grouped(np.column_stack([np.ones(len(y)),y]),2*i+np.asarray(flag,int),
                   2*len(levels)).reshape(len(levels),2,-1)
    counts=values[:,:,0].astype(int)
    mass=counts.prod(axis=1)/counts.sum(axis=1)
    keep=mass>0.
    if not keep.any():
        raise ValueError('no common support')
    all_=values[keep,:,1:]/counts[keep,:,None]
    means=np.average(all_,axis=0,weights=mass[keep])
    weight=mass[i]/counts[i,np.asarray(flag,int)]
    np.testing.assert_allclose(weight.sum(),2.*mass.sum())
    return means,counts,mass,weight/mass.sum()
