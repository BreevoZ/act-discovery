"""Z49. Monte Carlo checks of the same-field exclusion and unequal sky support."""
import numpy as np
import pandas as pd
from . import radio_flux as f

REPS=1000
SEED=293234


def fields(rng,steps,blocks=160,per_half=20,change=0.,inner=False,stale=False):
    """One signal per occupied field plus on-position and eight control backgrounds."""
    shape=(steps,blocks,2,per_half)
    region=rng.uniform(-1.,1.,(steps,blocks,1,1))
    patch=region if not inner else .45*region+.55*np.array([-1.,1.])[None,None,:,None]
    faint=rng.random(shape)<.35+.25*patch
    hit=rng.random(shape)<.64
    radio_prob=.48+.22*patch
    true=rng.random(shape)<radio_prob
    # Within a patch, move a fixed fraction of all faint counterparts to B.
    move=faint&~true&(rng.random(shape)<change/(1.-radio_prob))
    assigned=np.where(hit,true|move,rng.random(shape)<.63)
    # Limited position precision, especially faint. Refresh from the same margins.
    measured=np.where(rng.random(shape)<np.where(faint,.25,.03),
                      rng.random(shape)<radio_prob,true)
    mark=9.*assigned-4.
    # Uniform phase for unassociated external rows.
    rate=.047+.011*patch
    layers=[]
    for k in [True,False]:
        sig=hit&(faint==k)
        bg=rate*(.75 if k else .25)
        # An optional wrong background to test failure of the estimator.
        contam=1.+(.9*assigned if stale and k else 0.)
        n=sig.astype(float)
        y=n*(9.*measured-4.)
        for scale,fac in [(contam,1.),(8.,-.125)]:
            count=rng.poisson(bg*scale,size=shape)
            chance=rng.binomial(count,4./9.)
            n+=count*fac
            y+=(chance*9.-4.*count)*fac
        layers.append(np.stack([n,n*mark,y,n*mark-y],axis=-1))
    return np.stack(layers,axis=-2)


def cross(x):
    left,right=x[...,0,:],x[...,1,:]
    return np.concatenate([left[...,:1]*right[...,:1],
          left[...,1:]*right[...,:1]-right[...,1:]*left[...,:1]],axis=-1)


def contributions(v,method):
    """Aggregate to the same outer blocks, changing only inner strata."""
    if method=='pooled':
        a=v.sum(axis=(2,3))
        g=a.sum(axis=1)
        h=g[:,None]-a
        same=cross(v).sum(axis=(2,3))
        return np.concatenate([(cross(g)-same.sum(axis=1))[:,None],
                              cross(h)-(same.sum(axis=1)[:,None]-same)],axis=1)
    if method=='patch':
        b=cross(v.sum(axis=3)).sum(axis=2)
    elif method=='regional':
        b=cross(v.sum(axis=(2,3)))
    else:
        raise ValueError(method)
    b-=cross(v).sum(axis=(2,3))
    z=b.sum(axis=1,keepdims=True)
    return np.concatenate([z,z-b],axis=1)


def simulate(reps=REPS):
    rng=np.random.default_rng(SEED)
    groups=[]
    for label,params in [('null',{}),('injected',dict(change=.05)),('substructure',dict(inner=True)),
                       ('background',dict(stale=True))]:
        accum={k:[] for k in ['pooled','regional','patch']}
        for j in range(0,reps,12):
            t=fields(rng,min(reps-j,12),**params)
            for method in accum:
                sums=contributions(t,method)
                if (sums[:,:,0]<=0.).any():
                    raise ValueError('denominator')
                est=sums[:,:,1:]/sums[:,:,:1]
                se=est[:,1:].std(axis=1)*np.sqrt(est.shape[1]-2.)
                accum[method].append(np.stack([est[:,0],se],axis=1))
        for method,pieces in accum.items():
            val,err=np.concatenate(pieces).transpose(1,0,2)
            for j,key in enumerate(f.NAMES):
                target=9.*params.get('change',0.) if key!='radio' else 0.
                z=(val[:,j]-target)/err[:,j]
                groups.append(dict(case=label,test=method,mark=key,draws=reps,conditional_target=target,
                        mean=val[:,j].mean(),sd=val[:,j].std(ddof=1),mean_se=err[:,j].mean(),
                        coverage=(abs(z)<=1.96).mean(),positive=(val[:,j]>0.).mean()))
    return pd.DataFrame(groups)


def run():
    t=simulate()
    f.rp.write('flux_synthetic',t)
    print(t[t.mark=='act'].to_string(index=False))


if __name__=='__main__':
    run()
