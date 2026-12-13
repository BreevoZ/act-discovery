"""Z17b. Null coverage and ability to identify a shape change at the observed noise level."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from . import velocity_shape as a
from .compact import signature,write_csv
from .pair_reference import cached

pr=a.pr
REPS=2048
SEED=794303
SHAPE=np.array([.033,.031,.024,.017,.010])
TAPER=np.array([1.,.75,.5,.25,0.])
RHO=.30
LAWS=['iid','sign','neighbor']


def scenarios(name,empirical):
    p=empirical.shape[1]
    if name=='primary_difference':
        yield 'zero',True,0.,np.zeros_like(empirical)
        return
    shape=np.tile(SHAPE,p//5)
    if name=='primary_mean_BT':
        mean=empirical[1]
        # Chosen after fitting, before checking the simulation.
        yield 'gain',True,-.011436,np.stack([-.011436*mean,mean])
        yield 'signed_template',False,-.011436,np.stack([shape,mean])
        return
    yield 'zero',True,1.,np.zeros_like(empirical)
    for frac in [0.,.1,.2,.75]:
        label='common' if not frac else 'taper'+str(round(100*frac))
        short=shape*(1.-frac*np.tile(TAPER,p//5))
        yield label,frac==0.,1.,np.stack([short,shape])


def generate(law,rng,m,weights,scores,group):
    n,k=scores.shape
    if law=='sign':
        noise=scores[None]*np.sqrt(n/(n-1))*(2.*rng.integers(0,2,(m,n,1),dtype=np.int8)-1.)
    elif law in ('iid','neighbor'):
        L=np.linalg.cholesky(pr.covariance(scores))
        z=rng.standard_normal((m,n,k))
        if law=='iid':
            weights=np.full(n,1./n)
        else:
            common=rng.standard_normal((m,group.max()+1,k))
            z=np.sqrt(1.-RHO)*z+np.sqrt(RHO)*common[:,group]
        noise=(z@L.T)*np.sqrt(weights)[None,:,None]
    else:
        raise ValueError('unknown model')
    y=noise.sum(axis=1)
    x=noise-weights[None,:,None]*y[:,None,:]
    return y,x.transpose(0,2,1)@x*(n/(n-1))


def reject(y,v,gain,cut,regular):
    """Screen at fixed gains. Only the possible rejections need full inversion."""
    r,p=y.shape[1:]
    if r==1:
        q=pr.form(y[:,0],v)
        return np.column_stack([q>cut,q>cut,q>regular])
    num=y[:,0]-gain*y[:,1]
    var=v[:,:p,:p]-gain*(v[:,:p,p:]+v[:,p:,:p])+gain**2*v[:,p:,p:]
    point=pr.form(num,var)
    answer=np.column_stack([point>cut,point>cut,point>regular])
    for j in np.flatnonzero(point>min(cut,regular)):
        profile=pr.Profile(y[j],v[j])
        if point[j]>cut:
            answer[j,1]=not profile.sets(cut)
        if point[j]>regular:
            answer[j,2]=not profile.sets(regular)
    return answer


def replicate(name,law,seed,b,n,raw,reps=REPS):
    rng=np.random.default_rng(seed)
    truth,score,_=a.moments(n,raw)
    templates=list(scenarios(name,truth))
    totals=np.zeros((len(templates),3),np.int64)
    _,g=np.unique(a.merge_blocks(b,12.,0.),return_inverse=True)
    p=raw.shape[2]
    cut=pr.critical(p,len(n))
    regular=chi2.ppf(.95,p-int(raw.shape[1]==2))
    for i in range(0,reps,64):
        count=min(64,reps-i)
        y,v=generate(law,rng,count,n/n.sum(),score.reshape(len(n),-1),g)
        for j,(_,_,gain,mean) in enumerate(templates):
            obs=mean[None]+y.reshape(count,*mean.shape)
            totals[j]+=reject(obs,v,gain,cut,regular).sum(axis=0)
    if (totals[:,1]>totals[:,0]).any() or (totals[:,2]<totals[:,1]).any():
        raise AssertionError('rejection order')
    return totals


def simulate(z):
    block,n,x=a.group(z,'all')
    for name,k,j,h in a.cases(False):
        if name not in a.MAIN:
            continue
        raw=a.select(x,k,j,h)
        target=raw.sum(axis=0)/n.sum()
        for i,law in enumerate(LAWS):
            seed=SEED+100*a.MAIN.index(name)+i
            key=signature(Path(__file__),Path(pr.__file__),Path(a.__file__),name,law,seed,
                          block,n,raw,REPS,SHAPE,TAPER,RHO)
            def build():
                return dict(totals=replicate(name,law,seed,block,n,raw))
            path=a.d.BASE/f'sim_{name}_{law}.npz'
            result=cached(path,key,build)['totals']
            print(name,law,'rates',np.round(result[:,1]/REPS,4),flush=True)
            for r,(scenario,null,gain,_) in zip(result,scenarios(name,target),strict=True):
                point,profile,regular=r/REPS
                yield dict(test=name,law=law,scenario=scenario,null=null,reps=REPS,seed=seed,
                           gain=gain,point=point,profile=profile,regular=regular,
                           mcse=np.sqrt(profile*(1.-profile)/REPS))


def run():
    rows=list(simulate(a.d.load('lrg')))
    write_csv(a.OUT/'velocity_shape_simulation.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
