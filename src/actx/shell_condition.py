"""Z21b. Exchange LRG distances conditional on angular observing classes."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from . import shell_pair_data as p

d=p.d
b=p.b
SEED=790211
BROAD=64
NARROW=32
FIELDS=['oo','ee','raw','same','single','pair','local_single','local_pair','distinct',
        'scale','odd','even','residual']
SPLITS=['all','tile12','tile34','phot_s','phot_n']


@lru_cache(maxsize=1)
def native():
    k=d.k
    f=k.compile_local('shell_condition').shell_condition
    f.argtypes=[ct.c_int]*6+[k.F64]*2+[k.I64]*2+[k.F64]*5
    f.restype=ct.c_int
    return f


def assignments(chi,kind,seed,broad=BROAD,narrow=NARROW):
    if not (len(chi)==len(kind)>0 and broad>0 and narrow>0):
        raise ValueError('target dimensions')
    rng=np.random.default_rng(seed)
    out=np.zeros((len(chi),1+broad+narrow),np.int64)
    out[:,0]=np.arange(len(chi))
    for tags,steps in [(kind,range(1,broad+1)),
             (kind+100*np.floor(chi/50.).astype(int),range(broad+1,1+broad+narrow))]:
        for tag in np.unique(tags):
            ids=np.flatnonzero(tags==tag)
            for step in steps:
                out[ids,step]=rng.permutation(ids)
    if not np.array_equal(kind[out],np.broadcast_to(kind[:,None],out.shape)):
        raise ValueError('class overlap')
    return out


def calculate(t,s,labels,perms,mu,broad=BROAD,workers=5):
    n=len(t)
    keys,sizes=np.unique(labels,return_counts=True)
    h=len(keys)
    if (not n or not len(s) or t.shape!=(n,4) or s.shape!=(len(s),4)
            or labels.shape!=(len(s),) or not np.isfinite(labels).all()
            or mu.shape!=(n,h,4) or not np.isfinite(mu).all() or (abs(mu)>1.).any()
            or perms.ndim!=2 or perms.shape[0]!=n or not np.issubdtype(perms.dtype,np.integer)
            or not (0<broad<perms.shape[1]-1) or workers not in range(1,7) or h>32
            or (np.sort(perms,axis=0)!=np.arange(n)[:,None]).any()):
        raise ValueError('reassignment inputs')
    for x in (t,s):
        if (not np.isfinite(x).all() or (x[:,3]<=0.).any() or
                abs(np.sum(x[:,:3]**2,axis=1)-1.).max()>1.e-9):
            raise ValueError('coordinates')
    r=perms.shape[1]
    if n*len(s)>130_000_000 or n*r>1_500_000 or n*h>150_000:
        raise ValueError('memory bound')
    order=np.argsort(labels,kind='stable')
    offset=np.r_[0,sizes.cumsum()].astype(np.int64)
    data=np.empty((n,r,len(FIELDS)),float)
    gradient=np.zeros((workers,3,n,2,h,4))
    rc=native()(n,len(s),h,r,broad,workers,np.ascontiguousarray(t,float),
                np.ascontiguousarray(s[order],float),offset,np.ascontiguousarray(perms,np.int64),
                d.k.EDGE,d.k.WEIGHT,np.ascontiguousarray(mu,float),data,gradient)
    if rc or not (np.isfinite(data).all() and np.isfinite(gradient).all()):
        raise ArithmeticError(('conditioning moments',rc))
    grad=gradient.sum(axis=0)
    grad[1]/=broad
    grad[2]/=r-broad-1
    return data,grad


def reference(t,s,labels,perm,mu):
    """General implementation, for checks on native results and training gradients."""
    x=t.copy()
    x[:,3]=t[perm,3]
    keys,fine=b.moments(x,s,labels)
    counts=b.coarse(fine)
    local=counts[...,0]
    v=b.divide(local[...,0]-local[...,1],local.sum(axis=-1))
    vals,deriv=p.pm.prediction(counts,mu[perm])
    alt,_=p.pm.prediction(counts,v)
    a=dict(zip(p.pm.TERMS,vals.T))
    y=dict(zip(p.pm.TERMS,alt.T))
    u=dict(zip(b.FIELDS,b.summary(counts,mu[perm]).T))
    a.update(local_single=y['single'],local_pair=y['pair'],distinct=u['distinct'],
             scale=u['positive']+u['negative'],odd=u['odd'],even=u['even'],
             residual=a['raw']-a['single']-a['pair'])
    return np.column_stack([a[key] for key in FIELDS]),deriv[np.argsort(perm)][:,[0,2]]


def check(t,s,labels,perm,mu,values,gradient,realizations):
    for i in realizations:
        ref,g=reference(t,s,labels,perm[:,i],mu)
        np.testing.assert_allclose(values[:,i],ref,rtol=1.e-9,atol=1.e-10)
        if i==0:
            np.testing.assert_allclose(gradient[0],g,rtol=1.e-8,atol=1.e-10)


def splits(kind):
    return np.array([np.ones(len(kind),bool),kind%10<3,kind%10>=3,kind%20<10,kind%20>=10])
