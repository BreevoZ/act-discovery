"""Z52b. Pair distinct fields for the signed, geographically balanced displacement."""
import numpy as np
from . import microwave_balance as e,microwave_shift_stats as st

s=e.a.s
ALPHA=dict(main=(.4,.4),center=(0.,2.),sides=(.5,0.),plain=(0.,0.))


def expand(w,z):
    return w.reshape(w.shape+(1,)*(z.ndim-w.ndim))


def summed(z,p):
    return np.einsum('ci...,i->c...',z,p)


def local(count,z,minus,p=ALPHA['main'],mode='all',diagonal=False):
    """The extra trailing axes may be any collection of image marks."""
    p=np.asarray(p,float)
    n=count[:,2:]
    blank=summed(n,p)
    left,right=count[:,0]-blank,count[:,1]-blank
    u=z[:,0]-summed(z[:,2:],p)
    v=z[:,1]-summed(minus,p)
    d=left*right
    num=expand(right,u)*u-expand(left,v)*v
    if not diagonal:
        d-=summed(n,p*p)
        num-=summed(z[:,2:]-minus,p*p)
    if mode=='all':
        denom=count.sum(axis=1)
    elif mode=='B':
        denom=count[:,:2].sum(axis=1)
    elif mode=='flat':
        denom=np.ones_like(d)
    else:
        raise ValueError(mode)
    ok=denom>0.
    scale=np.divide(1.,denom,out=np.zeros_like(d),where=ok)
    return scale*d,expand(scale,num)*num


def coarse(code,width):
    if width==6:
        return code
    a,b=np.divmod(code,1000)
    y=(a+.5)*6.-90.
    nx=np.maximum(1,np.rint(60*np.cos(np.deg2rad(y))).astype(int))
    if np.any(b>=nx):
        raise ValueError('cell decoding')
    ra=(b+.5)*360./nx
    np.testing.assert_equal(s.rs.sky_blocks(ra,y),code)
    return s.rs.sky_blocks(ra,y,width)


def reduce(data,status,width):
    code,n,f,minus=data
    k=np.array(dict(miss=[0],hit=[1],all=[0,1])[status])
    keys=coarse(code,width)
    use=n[:,k].sum(axis=(1,2,3))>0
    blocks,j=np.unique(keys[use],return_inverse=True)
    def pool(z):
        v=z[use][:,k].sum(axis=1)
        if width==6:
            return v
        out=np.zeros((len(blocks),*v.shape[1:]))
        np.add.at(out,j,v)
        return out
    return blocks,pool(n),pool(f),pool(minus)


def diagnosed(w):
    d=w.sum(axis=0)
    good=len(w)>2 and np.all(d>1.e-8) and np.all(d-w>1.e-8)
    key=dict(regions=len(w),valid=int(good))
    for j,k in enumerate(['west','north']):
        v=w[:,j]
        key.update({k+'_negative':(v< -1.e-10).sum(),k+'_weight':d[j],
               k+'_effective':d[j]**2/(v@v) if v@v else 0.,
               k+'_min':d[j]-v.max()})
    return key


def standardize(w,y):
    v,se,loo=st.estimates(w,y)
    return v,se,loo


def infer(w,y,boot):
    """Two-sided signs on both axes jointly and percentiles of accepted resamples."""
    point=(y/w.sum(axis=0)[None,:,None]).mean(axis=1)
    prob=s.rs.sign(point/np.linalg.norm(point,axis=0),n=s.SIGNS)
    return prob,np.percentile(boot,[2.5,97.5],axis=0)


def draws(w,y,seed=76141):
    count=len(w)
    rng=np.random.default_rng(seed)
    records=[]
    for k in range(0,st.NBOOT,400):
        b=rng.multinomial(count,np.full(count,1./count),min(st.NBOOT-k,400))
        den=b@w
        keep=(den>0.).all(axis=1)
        f=(b[keep]@y.reshape(count,-1)).reshape(keep.sum(),*y.shape[1:])
        records.append((f/expand(den[keep],f)).mean(axis=1))
    return np.concatenate(records)
