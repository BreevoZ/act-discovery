"""Z40. Matched-position, translated and crossed responses and radial partitions."""
import numpy as np
from . import bearing_extract as x, translation_stats as a
from .inference import group_sum

m,s,e,t,v=x.m,a.s,x.e,x.t,a.v
PARTS=x.LABELS+['residual']
PROJ=['same_zero','same_moved','same_extra','tag_others','gate_others',
      'crossed','coupling_zero','coupling_moved','coupling_extra']
DESIGNS=['main','strict','compose','local','mix','change']
TESTS=[(f,d,h) for f in ['matched','clean'] for d,h in [
      ('local','coupling_moved'),('local','coupling_extra'),('local','same_zero'),
      ('main','same_extra')]]


def compress(y):
    # Last axes gate, design, window, eight tags per field followed by counts.
    z=y[...,:m.COUNT_START].reshape(y.shape[:-1]+(x.F,m.N_TAG))[...,1:]
    diag=np.moveaxis(np.diagonal(z,axis1=-5,axis2=-1),-1,-4)
    return np.stack([z[...,0],z[...,1:].mean(axis=-1),diag],axis=-1)


def effects(z):
    # Last axes gate, design, window, field, original/mean shifted/aligned tag.
    zero=z[...,0,:,:,:,:]
    other=z[...,1:,:,:,:,:].mean(axis=-5)
    d=zero[...,2]
    g=other[...,2]
    p=zero[...,1]
    u=other[...,0]
    q=x.S-1
    cross=(q*other[...,1]-g)/(q-1)
    primary=d-p-u+cross
    moved=g-cross
    return np.stack([d,g,d-g,p,u,cross,primary,moved,primary-moved],axis=-1)


def paired(observed,predicted):
    return np.stack([observed,predicted,observed-predicted],axis=-1)


def terms(z,prior,area):
    blocks,raw=m.select(prior,area)
    sub=x.restrict(z,blocks)
    j=t.CAPS.index(area)
    value=sub['model'][:,j]
    n,h,l,u,c=m.parts(raw)
    pred_l=np.concatenate([l[...,:1,:],np.swapaxes(value[...,:3,:],-1,-2)],axis=-2)
    pred_u=np.concatenate([u[...,:1],np.moveaxis(value[...,3:,:],-2,-3)],axis=-1)
    return blocks,((n,h,l,u,c),(n,h,pred_l,pred_u,c)),sub['angular'][:,j]


def baseline(data):
    (y,u),(a0,b0)=[m.estimate(d) for d in data]
    value=paired(effects(compress(y)),effects(compress(a0)))
    score=paired(effects(compress(u)),effects(compress(b0)))
    return value,score,paired(y,a0),paired(u,b0)


def angular(data,sep):
    # Construct independent area derivatives using only compressed tag
    # directions. Each radius stores the first three reference moments and
    # the two optically weighted products. Use common full-field centering.
    n,h=data[0][:2]
    Z=n.sum(axis=0)
    H=h.sum(axis=0)
    val=[]
    u=[]
    def prod(a,l):
        return np.einsum('...udwi,...udfiom->...udwfom',a,l,optimize=True)
    for k in range(x.RINGS):
        l=sep[:,:,:,:,k,:3]
        obs=np.moveaxis(sep[:,:,:,:,k,3:],-3,-4)
        mu=v.normalized(l.sum(axis=0),Z)
        y=v.normalized(obs.sum(axis=0)-prod(H,mu),Z)
        dm=v.normalized(l-n[...,None,None,None,None]*mu,Z[None])
        dy=v.normalized(obs-prod(h,mu)-prod(H,dm)-n[...,None,None,None,None]*y,Z[None])
        for out,b in [(val,y),(u,dy)]:
            result=np.einsum('db,rw,...ubwfom->...udrfom',m.DESIGN,v.ARR,b,optimize=True)
            out.append(paired(effects(result[...,0,:]),effects(result[...,1,:])))
    return np.stack(val,axis=0),np.stack(u,axis=1)


def test_index(field,design,proj):
    return m.NAMES.index(design),m.WIN.index('near_minus_far'),t.FIELDS.index(field),PROJ.index(proj)


def primary(y):
    return np.stack([y[(...,)+test_index(*k)+(2,)] for k in TESTS],axis=-1)


def validate(data,sep,result,separated):
    y,u,full,du=result
    part,dp=separated
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=2.e-12)
    check=[]
    for left,right in [(part.sum(axis=0),y),(dp.sum(axis=1),u)]:
        np.testing.assert_allclose(left,right,atol=3.e-12)
        check.append(abs(left-right).max())
    err=0.
    for i in range(3):
        for val,v0 in [(full[...,i],y[...,i]),(du[...,i],u[...,i])]:
            for k in TESTS:
                f,d,name=k
                p,eff=name.split('_')
                diff=v0[(...,)+test_index(*k)]-m.measure(val,d,f,p,eff)
                err=max(err,np.max(abs(diff)))
    if err>2.e-12:
        raise ArithmeticError('projection')
    return dict(point=check[0],influence=check[1],test=err)
