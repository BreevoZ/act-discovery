"""Conditional score for an odd template on a reflection-symmetric footprint."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import t
from . import radio_mirror_sample as b


def root(q):
    """MLE from exact conditional odds exp(2 beta Q), plus model information."""
    if q.ndim!=1 or len(q)<5 or not q.min()<0.<q.max() or not np.isfinite(q).all():
        raise ValueError('support for both mirror sides required')
    y=q.sum()
    v=q*q
    beta=0.
    for _ in range(24):
        a=np.tanh(q*beta)
        score=y-q@a
        info=v@(1.-a*a)
        if not info>1.e-12:
            raise ValueError('score rank')
        delta=score/info
        if abs(delta)<1.e-11:
            return beta,info
        beta+=delta
    raise ArithmeticError('mirror convergence')


def audit(q,beta):
    def nll(k):
        return np.sum(np.logaddexp(-2.*k*q,0.))
    alt=minimize_scalar(nll,method='bounded',bounds=(-5.,5.),options={'xatol':1.e-10})
    if not alt.success or abs(alt.x-beta)>2.e-6:
        raise ValueError('direct likelihood')
    np.testing.assert_allclose(root(-q)[0],-beta,atol=1.e-11)
    return dict(reference=alt.x,score=q@(1.-np.tanh(q*beta)),info0=q@q,
                model_se=1./np.sqrt(q@q),net=q.sum(),plus=np.sum(q>0.),minus=np.sum(q<0.),
                nzero=np.sum(q==0.),rms=np.sqrt(np.mean(q*q)))


def statistics(q,low,high):
    if not (low>=len(q)>=high>0 and low>high):
        raise ValueError('flux support')
    beta,info=root(q)
    gamma=np.log(low/high)/(2.*np.log(b.STEP))
    return np.array([beta,gamma,beta/gamma])


@dataclass
class Model:
    value: np.ndarray
    parent: np.ndarray
    delete: np.ndarray
    share: np.ndarray


def fit(z,step):
    width,offset=step
    region=b.s.region(z.axis,width*b.P,offset*b.P)
    # Include regions with support at the lower threshold only.
    parent,j=np.unique(region,return_inverse=True)
    if len(parent)<4:
        raise ValueError('few spatial regions')
    main=z.f>=z.threshold
    upper=z.f>=z.threshold*b.STEP
    if np.any(z.f<z.threshold/b.STEP):
        raise ValueError('selection')
    q=z.q[main]
    y=statistics(q,len(j),upper.sum())
    k=j[main]
    info=q*q*(1.-np.tanh(y[0]*q)**2)
    share=np.bincount(k,weights=info,minlength=len(parent))/info.sum()
    n=len(j)-np.bincount(j)
    m=upper.sum()-np.bincount(j[upper],minlength=len(parent))
    leave=np.array([statistics(q[k!=i],a,c) for i,(a,c) in enumerate(zip(n,m,strict=True))])
    return Model(y,parent,leave,share)


def paired(first,second):
    """Two point patterns in the same sky. Never assume independent counts."""
    u,w=first,second
    parent=np.union1d(u.parent,w.parent)
    y=u.value-w.value
    leave=np.tile(y,(len(parent),1))
    share=np.zeros(len(parent))
    for est,factor in [(u,1.),(w,-1.)]:
        j=np.searchsorted(parent,est.parent)
        leave[j]+=factor*(est.delete-est.value)
        share[j]=np.maximum(share[j],est.share)
    return Model(y,parent,leave,share)


def summary(m):
    n=len(m.parent)
    se=m.delete.std(axis=0)*np.sqrt(n-1.)
    err=se*t.isf(.05/8,n-1)
    for j,key in enumerate(['beta','gamma','gain']):
        yield dict(term=key,regions=n,max_share=m.share.max(),value=m.value[j],se=se[j],
            low=m.value[j]-err[j],high=m.value[j]+err[j],
            min_delete=m.delete[:,j].min(),max_delete=m.delete[:,j].max())
