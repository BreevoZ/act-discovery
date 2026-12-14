"""Z41. Project a fixed selection onto new and previously examined mask tags."""
import numpy as np
from . import sweep_extract as x, bearing_sign as s

m,v=x.m,x.m.v
PART=['observed','predicted','residual','clear','edge']
FIELDS=['matched','clean']
DESIGNS=['main','change','local']
PRIMARY=[(d,h) for d in ['change','local'] for h in ['fresh','old_less_fresh']]


def proposals():
    identity=np.eye(x.K)
    old=identity[1:7].mean(axis=0)
    new=identity[7:7+len(x.SWEEP)]
    fresh=new[x.FRESH].mean(axis=0)
    near=new[~x.FRESH].mean(axis=0)
    choices=dict(zero=identity[0],old=old,fresh=fresh,adjacent=near,
            old_less_fresh=old-fresh,adjacent_less_fresh=near-fresh,
            all_new=new.mean(axis=0),old_less_new=old-new.mean(axis=0))
    for j,u in enumerate(x.ORIGINAL[1:]):
        gate=x.DISTANCE[:,j]<60
        label=str(int(u//60))
        for key,use in [('all_new',gate),('fresh',gate&x.FRESH),('adjacent',gate&~x.FRESH)]:
            choices[key+'_'+label]=new[use].mean(axis=0)
        choices['old_'+label]=identity[j+1]
    d=x.DISTANCE.min(axis=1)
    for step in x.STEPS:
        take=new[d==step]
        choices['step_'+str(step)]=take.mean(axis=0)
        choices['old_less_step_'+str(step)]=old-take.mean(axis=0)
    for sign,label in [(1,'east'),(-1,'west')]:
        choices['fresh_'+label]=new[x.FRESH&(sign*x.SWEEP>0)].mean(axis=0)
    for step in [33,39,45,51,57]:
        choices['fresh_from_'+str(step)]=new[d>=step].mean(axis=0)
    return choices


CHOICES=proposals()
NAMES=list(CHOICES)
PROJECT=np.stack(list(CHOICES.values()))
USE=m.DESIGN[[m.NAMES.index(d) for d in DESIGNS]]


def select(z,original,area):
    block=m.select(original,area)[0]
    j=x.t.CAPS.index(area)
    data=x.x.restrict(z,block)
    n=data['q'][:,j]
    opt=data['h'][:,j]
    h=(opt[:,:,0]-opt[:,:,1])@x.t.al.TRACE
    k=data['table'][:,j]
    l=k[:,:,:,:3]
    p=k[:,:,:,3]-k[:,:,:,4]
    return block,(n,h,l,p)


def trace(h,l):
    return np.einsum('...bi,...bfiup->...bfup',h,l,optimize=True)


def contrast(z):
    y=np.einsum('db,...bfup->...dfup',USE,z,optimize=True)
    obs,pred,clear=np.moveaxis(y,-1,0)
    return np.stack([obs,pred,obs-pred,clear,obs-pred-clear],axis=-1)


def measure(data):
    n,h,l,x0=data
    Z,H,L,X=[v0.sum(axis=0) for v0 in data]
    if Z.min()<=0.:
        raise ArithmeticError('denominator')
    mu=v.normalized(L,Z)
    y=v.normalized(X-trace(H,mu),Z)
    dm=v.normalized(l-n[...,None,None,None,None]*mu,Z[None])
    u=v.normalized(x0-trace(h,mu)-trace(H,dm)-n[...,None,None,None]*y,Z[None])
    terms=v.normalized(x0-trace(v.normalized(H,Z),l),Z[None])
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=5.e-12)
    np.testing.assert_allclose(terms.sum(axis=0),y,atol=5.e-12)
    return contrast(y),contrast(u),contrast(terms)


def fit(data,w):
    z,h,l,u=[v.mix(w,q) for q in data]
    if z.min()<=0.:
        raise ValueError('empty resample')
    return contrast(v.normalized(u-trace(h,v.normalized(l,z)),z))


def apply(y,coeff=PROJECT):
    return np.einsum('ku,...up->...kp',coeff,y,optimize=True)


def reduce(data,coeff=PROJECT):
    return tuple(data[:2])+tuple(apply(d,coeff) for d in data[2:])


def primary(y,part='residual'):
    return np.stack([y[...,DESIGNS.index(d),FIELDS.index('clean'),NAMES.index(key),PART.index(part)]
         for d,key in PRIMARY],axis=-1)


def audit(data,raw):
    short=reduce(data)
    a=[apply(y) for y in raw]
    b=measure(short)
    check=[]
    for u,v0 in zip(a,b):
        np.testing.assert_allclose(u,v0,atol=2.e-12)
        check.append(np.max(abs(u-v0)))
    rng=np.random.default_rng(29723)
    z=rng.uniform(-1.,1.,(9,len(data[0])))
    full=apply(fit(data,1.+z))
    fast=fit(short,1.+z)
    np.testing.assert_allclose(full,fast,atol=2.e-12)
    h=1.e-4
    f=[fit(short,1.+s0*h*z) for s0 in [1.,-1.,.5,-.5]]
    direct=(8.*(f[2]-f[3])-f[0]+f[1])/(6.*h)
    model=np.einsum('bg,gdfkp->bdfkp',z,b[1])
    np.testing.assert_allclose(direct,model,atol=3.e-10)
    return dict(point=check[0],score=check[1],raw=check[2],nonlinear=abs(fast-full).max(),
                derivative=abs(direct-model).max())
