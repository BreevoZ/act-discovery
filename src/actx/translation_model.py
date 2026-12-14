"""Z39. Paired responses to moving the gate, the detector tag, or both."""
import numpy as np
from . import translation_extract as ex
from .inference import group_sum

e,t,v=ex.e,ex.t,ex.v
OFFSETS=ex.mt.OFFSETS
SHIFTS=t.SHIFTS
N_TAG=len(t.TAGS)
WIN=v.WINDOWS
FIELDS=t.FIELDS+v.COUNT
NAMES=ex.DESIGNS+['change','mix','local']
DESIGN=np.vstack([np.eye(3),[-1.,0.,1.],[-1.,1.,0.],[0.,-1.,1.]])
COUNT_START=len(t.FIELDS)*N_TAG


def select(z,area,old=False):
    j=t.CAPS.index(area)
    idx=slice(None,1) if old else slice(1,None)
    n=z['n'][:,j,idx,2,:]
    use=(n>=ex.c.MIN).all(axis=(1,2))
    if use.sum()<3:
        raise ValueError('too few common areas')
    return z['block'][use],{k:z[k][use,j,idx] for k in ['n','q','q2','z','deep','t','counts','l','x']}


def parts(raw):
    return (.5*raw['q'][...,1:].sum(axis=-1),raw['t']@e.al.TRACE,raw['l'],raw['x'],raw['counts'])


def trace(t,l):
    return np.einsum('...wi,...fvi->...wfv',t,l)


def combine(cluster,counts):
    # Last axes gate, 3 selections, 2 windows, measurement with tag.
    y=np.concatenate([cluster.reshape(counts.shape[:-1]+(-1,)),counts],axis=-1)
    return np.einsum('db,rw,...ubwf->...udrf',DESIGN,v.ARR,y,optimize=True)


def estimate(data):
    n,h,l,x,c=data
    Z,H,L,X,C=(a.sum(axis=0) for a in data)
    if (Z<=0.).any() or len(n)<2:
        raise ValueError('zero normalization')
    mu=v.normalized(L,Z)
    field=v.normalized(X-trace(H,mu),Z)
    val=v.normalized(C,Z)
    a=n[...,None,None,None]
    dm=v.normalized(l-a*mu,Z[None,:])
    shift=v.normalized(x-trace(h,mu)-trace(H,dm)-a*field,Z[None,:])
    count=v.normalized(c-n[...,None,None]*val,Z[None,:])
    scores=combine(shift,count)
    np.testing.assert_allclose(scores.sum(axis=0),0.,atol=2.e-10)
    return combine(field,val),scores


def fits(data,w):
    if w.ndim!=2 or not np.isfinite(w).all() or w.min()<0.:
        raise ValueError('resampling')
    Z,H,L,X,C=[v.mix(w,a) for a in data]
    if Z.min()<=0.:
        raise ValueError('zero denominator')
    return combine(v.normalized(X-trace(H,v.normalized(L,Z)),Z),v.normalized(C,Z))


def aligned(k):
    """D_i on a k by k table, all doubly unmatched controls exclude the diagonal."""
    if k<3:
        raise ValueError('at least three offsets required')
    eye=np.eye(k)
    out=[]
    for i in range(k):
        prim=eye[i]
        alt=1.-prim
        scale=k-1.
        mat=(np.outer(prim,prim)-(np.outer(prim,alt)+np.outer(alt,prim))/scale+
                    np.outer(alt,alt)*(1.-eye)/(scale*(k-2.)))
        out.append(mat)
    return np.stack(out)


def offset_effect(k):
    if k<3 or k%2!=1:
        raise ValueError('positive and negative pairs')
    identity=np.eye(k)
    zero=identity[0]
    moved=identity[1:].mean(axis=0)
    near=identity[1:3].mean(axis=0)
    far=identity[-2:].mean(axis=0)
    return dict(zero=zero,moved=moved,extra=zero-moved,near=near,far=far,
                nearest_change=zero-near,farthest_change=zero-far,drift=far-near)


EFFECT=offset_effect(SHIFTS)
D=aligned(SHIFTS)


def column(field):
    if field in t.FIELDS:
        return t.FIELDS.index(field)*N_TAG
    return COUNT_START+v.COUNT.index(field)


def projections(y,design,field,window='near_minus_far'):
    values=y[..., :,NAMES.index(design),WIN.index(window),:]
    j=column(field)
    out={'total':values[...,j]}
    if field in t.FIELDS:
        mat=values[...,j+1:j+1+SHIFTS]
        diag=np.diagonal(mat,axis1=-2,axis2=-1)
        other=(mat.sum(axis=-1)-diag)/(SHIFTS-1.)
        out.update(same=diag,others=other,fixed=mat[...,0],
            tagged=mat[...,0,:],unmarked=values[...,j]-diag,
            coupling=np.einsum('uij,...ij->...u',D,mat))
    return out


def measure(y,design,field,projection,effect,window='near_minus_far'):
    return projections(y,design,field,window)[projection]@EFFECT[effect]


TESTS=[(key,'coupling',eff) for key in ['matched','clean'] for eff in ['moved','extra']]+[
    (key,'total','extra') for key in ['matched','clean','other','excess12']]


def primary(y):
    return np.stack([measure(y,'local',*k) for k in TESTS],axis=-1)
