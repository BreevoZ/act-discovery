"""Z38. Coverage contrasts with coupled counts, field means and survey normalization."""
from itertools import permutations
import numpy as np
from . import coverage_extract as e
from .inference import group_sum

p,g,al=e.p,e.g,e.al
FAR={'act_clear':('matched','act_near'),'act_other_clear':('other','act_other_near'),
     'x_clear':('xmatch','x_near'),'x_other_clear':('xother','x_other_near')}
COUNT=['excess8','excess12','excess16']
FIELDS=e.FIELDS+list(FAR)+COUNT
DESIGNS=g.DESIGNS
WINDOWS=['near','far','near_minus_far']
PARTS=['net','real','random','original','uncentered']
ARR=np.array([[1.,0.],[0.,1.],[1.,-1.]])
MATRIX=np.column_stack([np.eye(len(e.FIELDS)),np.stack([
   np.eye(len(e.FIELDS))[e.FIELDS.index(a)]-np.eye(len(e.FIELDS))[e.FIELDS.index(b)]
   for a,b in FAR.values()],axis=1)])


def allocation(order):
    a=np.zeros((3,8))
    start=0
    for j in order:
        end=start|(1<<j)
        a[j,end]+=1.
        a[j,start]-=1.
        start=end
    return a


def weights():
    eye=np.eye(len(DESIGNS))
    out=dict(zip(DESIGNS,eye))
    path=np.stack([allocation(order) for order in permutations(range(3))])
    main,strict=eye[0],eye[7]
    diff={'change':strict-main}
    for i,label in enumerate(g.BITS):
        diff['share_'+label]=path.mean(axis=0)[i]@eye[:8]
        diff['first_'+label]=eye[1<<i]-main
        diff['last_'+label]=strict-eye[7-(1<<i)]
    for label in g.STANDARD:
        w=out[label]
        diff['mix_'+label]=w-main
        diff['local_'+label]=strict-w
    return {**out,**diff}


DESIGN_WEIGHT=weights()
NAMES=list(DESIGN_WEIGHT)
TRANSFORM=np.stack(list(DESIGN_WEIGHT.values()))


def select(z,area):
    j=e.AREAS.index(area)
    ok=(z['n'][:,j,7]>=p.c.MIN).all(axis=1)
    return z['block'][ok],{k:z[k][ok,j] for k in
             ['n','norm','norm2','z','deep','sky','optical','counts','product']}


def parts(z,mode='net'):
    if mode not in PARTS:
        raise ValueError('subtraction')
    n=.5*z['norm'][:,:,1:].sum(axis=2)
    l=.5*z['sky'][:,:,1:].sum(axis=2)
    # Values signed for both randoms already include their factor -1/2.
    def combine(key):
        v=z[key]
        if mode=='real':
            return v[:,:,0]
        if mode=='random':
            return -v[:,:,1:].sum(axis=2)
        return v.sum(axis=2)
    t=combine('optical')@al.TRACE
    x=combine('product')
    counts=combine('counts')
    a,b=n,l
    if mode=='uncentered':
        b=np.zeros_like(l)
    if mode=='original':
        a=n[:,:1]
        b=l[:,:1]
    return n,a,b,t,x,counts


def normalized(v,w):
    return v/w[(...,)+(None,)*(v.ndim-w.ndim)]


def trace(t,l):
    return np.einsum('...dwi,...dfi->...dwf',t,l)


def outputs(v,counts):
    y=np.concatenate([v@MATRIX,counts],axis=-1)
    return np.einsum('kw,...dwf->...dkf',ARR,y)


def contrast(values,matrix=TRANSFORM):
    return np.einsum('pd,...dkf->...pkf',matrix,values,optimize=True)


def estimate(data):
    """Basic point vector and derivatives of every component for a unit change of cell weight."""
    w,a,b,t,x,c=data
    z,total,L,T,X,C=(v.sum(axis=0) for v in data)
    if (z<=0.).any() or (total<=0.).any() or len(w)<2:
        raise ValueError('empty population')
    mu=normalized(L,total)
    val=normalized(X-trace(T,mu),z)
    avg=normalized(C,z)
    dmu=normalized(b-a[...,None,None]*mu,total[None,:])
    raw=x-trace(t,mu)-trace(T,dmu)-w[...,None,None]*val
    dx=normalized(raw,z[None,:])
    dc=normalized(c-w[...,None,None]*avg,z[None,:])
    score=outputs(dx,dc)
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=5.e-10)
    return outputs(val,avg),score


def mix(w,v):
    return (w@v.reshape(len(v),-1)).reshape((len(w),)+v.shape[1:])


def fits(data,w):
    if w.ndim!=2 or not np.isfinite(w).all() or (w<0.).any():
        raise ValueError('bad weights')
    z,a,b,t,x,c=[mix(w,v) for v in data]
    if (z<=0.).any() or (a<=0.).any():
        raise ValueError('empty draw')
    return outputs(normalized(x-trace(t,normalized(b,a)),z),normalized(c,z))


def merge(data,blocks):
    return tuple(group_sum(u,blocks) for u in data)
