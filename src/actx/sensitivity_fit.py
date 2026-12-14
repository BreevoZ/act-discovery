"""Z37. Conditional sensitivity to a homogeneous, assumed selection fraction."""
from dataclasses import replace
import numpy as np
from . import thin_support as b, sensitivity_spectrum as poly

t,a,f=b.t,b.a,b.f
s=a.s
MODELS=['base','short','weight','joint','remote','outside']
GRID=np.arange(11)*.05
CASES=t.m.CASES


def observed(ref,z,model='base',main_only=False):
    obj=t.prepare(ref,z,model)
    if main_only:
        obj=b.select(obj,[0])
    p=obj.problem
    cols=b.PRODUCTS
    q=replace(p,xy=p.xy[:,:,cols],power=p.power[:,cols],
           observed=p.observed[:,:,cols],centered=p.centered[:,:,:,cols])
    return replace(obj,problem=q)


def moments(obj,w):
    p=obj.problem
    sky,k=p.maps(w)
    repeats=obj.centered(w)[0].sum(axis=2)
    train,j=np.unique(p.train,axis=0,return_inverse=True)
    ix=j.ravel()
    weight=train*w
    g=f.mix(weight,p.gram)
    d=f.mix(weight,obj.shot)
    m=f.mix(weight,p.xy)
    power=weight@p.power
    h=np.zeros((len(g),*k.shape[1:]))
    e=np.zeros_like(h)
    np.add.at(h,ix,k)
    np.add.at(e,ix,repeats)
    return sky.sum(axis=0),power,(g,d,m,h,e)


def with_sky(mat,power):
    """Schur complement of the sky variance in each remote design."""
    gram,shot,rhs,_,_=mat
    if power.min()<=0.:
        raise ArithmeticError('zero residual sky power')
    limits=[]
    for i in range(power.shape[1]):
        u=rhs[:,:,i]/np.sqrt(power[:,i,None])
        schur=gram-u[:,:,None]*u[:,None,:]
        lam,_=poly.generalized(schur,shot)
        limits.append(1./lam.max())
    return np.asarray(limits)


def direct(obj,w,x):
    p=obj.problem
    sky,k=p.maps(w)
    repeated=obj.centered(w)[0].sum(axis=2)
    mod=replace(p,gram=p.gram-x*obj.shot)
    sol=f.fit(mod,w)
    return sky.sum(axis=0),((k-x*repeated)@sol.beta).sum(axis=0)


def changes(obj,x):
    p=obj.problem
    corrected=replace(obj,problem=replace(p,gram=p.gram-x*obj.shot))
    v,info=t.diagnose(corrected,1.)
    fit=v['independent']
    contact=v['both']*(-x)
    pred=fit+contact
    gap=v['observed']-pred
    return dict(observed=v['observed'],fit=fit,contact=contact,pred=pred,gap=gap,gain=v['gain']),info


def check(obj,x,r,grid,seed=428063,eps=1.e-5):
    w=np.ones(len(obj.problem.block))
    delta=np.random.default_rng(seed).uniform(-1.,1.,len(w))
    same=direct(obj,w,x)
    plus=direct(obj,w+eps*delta,x)
    minus=direct(obj,w-eps*delta,x)
    error=[]
    for i,label in enumerate(['observed','pred']):
        np.testing.assert_allclose(same[i],r[label].value,atol=1.e-11)
        da=(plus[i]-minus[i])/(2.*eps)
        db=np.einsum('g,gcf->cf',delta,r[label].score)
        np.testing.assert_allclose(da,db,rtol=1.e-6,atol=1.e-9)
        error.append(abs(da-db).max())
    np.testing.assert_allclose(grid,same[1],rtol=1.e-10,atol=2.e-11)
    return dict(spectrum_error=abs(grid-same[1]).max(),
       observed_gradient=error[0],prediction_gradient=error[1],seed=seed,eps=eps)
