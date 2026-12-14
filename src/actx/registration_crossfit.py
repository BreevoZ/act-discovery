"""Cross-region transfer of a declination-dependent ACT registration.

Compute d(score)/d(block weight) including effects through every training fit.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from . import registration_mode as f,registration_transfer as h

p=h.p
SEED=60944
MODELS=['both','column','row']
SPLIT=['all','single','axes','bright','faint']


@dataclass
class Input:
    block:np.ndarray
    fold:np.ndarray
    band:np.ndarray
    single:np.ndarray
    index:np.ndarray
    weight:np.ndarray
    args:tuple
    bright:np.ndarray


def sample(t,z,width=6.,pitch=10.,nfold=5,seed=SEED,rotate=0.):
    use=(t['mask'].values=='S')&t.group.isin(p.c.AXES).values
    ra,dec=t.ra.values[use],t.dec.values[use]
    _,block=np.unique(h.s.sky_blocks(ra,dec,width,rotate),return_inverse=True)
    rng=np.random.default_rng(seed)
    fold=(rng.permutation(block.max()+1)%nfold)[block]
    band=np.floor((dec+60.)/pitch).astype(int)
    i,w,args=f.prep(t,z,use)
    return Input(block,fold,band,t.group.values[use]=='single',i,w,args,
                 z['cts'][use[z['center']]]>=20.)


def subset(data,mask):
    idx=np.flatnonzero(mask)
    return data.weight[idx],tuple(q[idx] for q in data.args),data.block[data.index[idx]]


def solve(data,mask,mult):
    """Smooth maximum in training folds, plus d(position)/d(region weight)."""
    w,args,block=subset(data,mask)
    shift=np.array([15.,15.])
    for _ in range(20):
        vec=f.kernel(*args,shift)*w[:,None]
        total=mult[block]@vec
        curv=-f.hess(total)
        if np.linalg.eigvalsh(curv).min()<=0.:
            raise ArithmeticError('nonmaximum')
        step=np.linalg.solve(curv,total[1:3])
        if np.linalg.norm(step)<1.e-9:
            break
        shift+=step
        if np.linalg.norm(shift)>40.:
            raise ArithmeticError('wide displacement')
    else:
        raise ArithmeticError('convergence')
    score=np.zeros((len(mult),2))
    np.add.at(score,block,vec[:,1:3])
    return shift,score@np.linalg.inv(curv)


def differential(data,mult):
    """Scores and derivatives for an arbitrary vector of regional multipliers."""
    i=data.index
    condition=np.stack([np.ones(len(i),bool),data.single[i],~data.single[i],
                       data.bright,~data.bright],axis=1)
    n=len(mult)
    scores=np.zeros((n,len(SPLIT),len(MODELS)))
    train=np.zeros_like(scores)
    fits=[]
    for fold in np.unique(data.fold):
        test=data.fold[i]==fold
        a,pa=solve(data,~test,mult)
        for key in np.unique(data.band[i][test]):
            inside=data.band[i]==key
            if not np.any(inside&~test):
                raise ValueError('no regional overlap')
            b,pb=solve(data,inside&~test,mult)
            fits.append(dict(fold=fold,band=key,w=a[0],n=a[1],band_w=b[0],band_n=b[1]))
            apply=inside&test
            w,args,group=subset(data,apply)
            cond=condition[apply].astype(float)
            basic=f.kernel(*args,a)[:,:3]*w[:,None]
            base=pa@((basic[:,1:3]*mult[group,None]).T@cond)
            for j,mask in enumerate([[True,True],[True,False],[False,True]]):
                alt=f.kernel(*args,np.where(mask,b,a))[:,:3]*w[:,None]
                influence=np.where(mask,pb,pa)@((alt[:,1:3]*mult[group,None]).T@cond)
                np.add.at(scores[:,:,j],group,(alt[:,0]-basic[:,0])[:,None]*cond)
                train[:,:,j]+=influence-base
    single=np.bincount(data.block,weights=data.single.astype(float),minlength=n)
    total=np.bincount(data.block,minlength=n)
    mass=np.stack([total,single,total-single,total,total],axis=1)
    denominator=(mult@mass)[:,None]
    mean=np.sum(scores*mult[:,None,None],axis=0)/denominator
    direct=(scores-mass[:,:,None]*mean)/denominator
    adjust=train/denominator
    full=direct+adjust
    np.testing.assert_allclose(np.sum(full*mult[:,None,None],axis=0),0.,rtol=0.,atol=2.e-9)
    return mean,direct,adjust,mass,scores,fits


def evaluate(data,case,out):
    count=data.block.max()+1
    mult=np.ones(count)
    mean,direct,extra,mass,scores,fits=differential(data,mult)
    se=lambda v:np.sqrt(np.sum(v**2,axis=0)*count/(count-1.))
    complete=se(direct+extra)
    conditional=se(direct)
    term=se(extra)
    for k,name in enumerate(SPLIT):
        for j,key in enumerate(MODELS):
            out['cv'].append(dict(case=case,sample=name,model=key,fields=mass[:,k].sum(),
                   blocks=count,change=mean[k,j],se=complete[k,j],conditional=conditional[k,j],
                   train_se=term[k,j],peak=abs(direct[:,k,j]+extra[:,k,j]).max()))
    print(case,count,mean[0,0],complete[0,0],flush=True)
    for row in fits:
        out['cv_fit'].append(dict(case=case,**row))
    if case=='main':
        order=np.argsort(-abs(direct[:,0,0]+extra[:,0,0]))
        for k in range(count):
            out['cv_blocks'].append(dict(id=k,fields=mass[k,0],change=scores[k,0,0],
                direct=direct[k,0,0],training=extra[k,0,0]))
        for k in order[:3]:
            # Delete and refit exactly for the largest estimated influences.
            w=mult.copy()
            w[k]=0.
            omitted=differential(data,w)[0][0,0]
            out['cv_compare'].append(dict(id=k,actual=mean[0,0]-omitted,
                     estimated=direct[k,0,0]+extra[k,0,0]))


def run():
    t,_=p.sample()
    z=p.data(t)
    out={k:[] for k in ['cv','cv_fit','cv_blocks','cv_compare']}
    for name,opts in [('main',{}),('repeat',dict(seed=5836)),('half',dict(nfold=2)),
              ('wide',dict(width=12.)),('rotate',dict(rotate=3.)),
              ('fine',dict(pitch=5.)),('coarse',dict(pitch=20.))]:
        evaluate(sample(t,z,**opts),name,out)
    for key,data in out.items():
        p.write(key,pd.DataFrame(data))


if __name__=='__main__':
    run()
