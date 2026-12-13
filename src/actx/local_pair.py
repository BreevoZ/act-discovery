"""Z16b. Two spatially separated pair laws per region, normalized within region."""
import numpy as np
from . import pair_fit as f
from . import pair_moments as m
from . import pair_geometry as g


def half_pairs(p,j):
    """One sample per cell half. Only pairs with two qualifying endpoints."""
    return m.Pairs(np.zeros(np.sum(j),np.int32),*(v[j] for v in
            (p.angle,p.first,p.second,p.y,p.z)),1,p.nang,p.nvel)


def cross(x,y,q,windows):
    """Products and marginal derivatives without constructing a list of pair pairs."""
    w=np.ones(1)
    nv=q.shape[1]
    k=x.nang
    nh=len(windows)
    t=np.zeros((nh,2,k,k))
    d=np.zeros((nh,3,k,k,nv))
    for j,(a,b) in enumerate([(x,y),(y,x)]):
        A,B=m.moment(b,q,w)
        for h,win in enumerate(windows):
            F=m.transform(A,win)
            J=m.transform(B,win)
            if j==0:
                t[h]=m.regional(a,q,F,J)[0]
            u=m.marginal(a,q,w,F,J)
            d[h]+=u.swapaxes(1,2) if j else u
            del F,J,u
        del A,B
    return t,d


def weighted(x,y,q,windows,normalization):
    t,d=cross(x,y,q,windows)
    return (np.einsum('hcir,mir->mhc',t,normalization),
            np.einsum('hcirv,mir->mhcv',d,normalization))


def normalization(t,r):
    """r is [reference, half, bin] and t is [reference, bin, bin]."""
    n,k,_=t.shape
    if (t.shape!=(n,k,k) or r.shape!=(n,2,k) or
        not np.isfinite(t).all() or not np.isfinite(r).all() or np.any(r<=0.)):
        raise ValueError('invalid local pair reference')
    return t/(r[:,0,:,None]*r[:,1,None,:])


def pooled(r):
    a=r.sum(axis=0)
    return r.sum(axis=1,keepdims=True)*(a/a.sum())


def scores(observed,pred,mean):
    u=observed[:,1]/observed[:,0]
    p=pred[:,0]/observed[:,0]
    v=observed[:,2]/observed[:,0]-u*mean
    r=pred[:,1]/observed[:,0]-p*mean
    return np.stack([u,p,u-p,v,r,v-r],axis=1)


def estimate(a,band,pred,gradient):
    """Include common-marginal changes. Report exact deletions at fixed marginal."""
    w=a.weights
    n=len(w)
    q,dq=m.joint_law(a.hist,w)
    if a.fixed is not None:
        q=a.fixed
        dq.fill(0.)
    mu=q[1].sum()
    dmu=dq[:,1].sum(axis=1)
    s=a.total[:,band,:3]
    ob=f.total(w,s)
    pl=f.total(w,pred)
    if np.any(ob[0]<=s[:,0]*w):
        raise ValueError('local exposure')
    ds=s.copy()
    ds[:,1:]+=f.derivative(a,band,dq)
    if gradient.shape==(3,a.hist.shape[-1]) and np.all(w==1.):
        dg=gradient
    elif gradient.shape==(n,3,a.hist.shape[-1]):
        dg=f.total(w,gradient)
    else:
        raise ValueError('gradient dimensions or weights')
    dp=pred+np.column_stack([dq[:,0]@dg[0],dq[:,0]@dg[1]+dq[:,1]@dg[2]])
    v=scores(ob[None],pl[None],np.array([mu]))[0]
    eps=1.e-20
    a1=scores(ob+1j*eps*ds,pl+1j*eps*dp,mu+1j*eps*dmu).imag/eps
    del1=scores(ob-w[:,None]*s,pl-w[:,None]*pred,mu)
    np.testing.assert_allclose(w@a1,0.,atol=1.e-9)
    if not np.isfinite(v+a1+del1).all():
        raise ValueError('nonfinite')
    active=np.ones(n,bool)
    return f.cm.Estimate(a.sky.block,active,active,f.CORE,v,a1,del1)


def median_distance(x,y,w,axis):
    """Signed angular distance in arcminutes from weighted median meridian or latitude."""
    if (len(y)!=len(w) or (w<=0.).any() or not np.isfinite(w).all() or not len(y)):
        raise ValueError('empty median')
    def middle(u):
        a=np.argsort(u,kind='stable')
        j=np.searchsorted(np.cumsum(w[a]),.5*w.sum())
        return u[a[j]]
    if axis=='ra':
        pivot=np.arctan2(y[:,1].sum(),y[:,0].sum())
        pos=np.angle(np.exp(1j*(np.arctan2(y[:,1],y[:,0])-pivot)))
        angle=middle(pos)+pivot
        normal=np.array([-np.sin(angle),np.cos(angle),0.])
        def distance(u):
            return np.arcsin(np.clip(u@normal,-1.,1.))/g.ARCMIN
    elif axis=='dec':
        mid=np.arcsin(middle(y[:,2]))
        def distance(u):
            return (np.arcsin(u[:,2])-mid)/g.ARCMIN
    else:
        raise ValueError('coordinate')
    return distance(x),distance(y)


def bins(left,right,index,weight,dist,gap,n):
    """Split the angular edges on both sides for a given angle index."""
    def count(side):
        take=side[left]&side[right]
        return np.bincount(index[take],weights=weight[left[take]]*weight[right[take]],minlength=n)
    return np.array([count(dist<-gap),count(dist>gap)])
