"""Z34b. A missing-source bias with either sign for disjoint pair counts."""
import numpy as np
import pandas as pd
from scipy.stats import nbinom,poisson
from .compact import write_csv
from .conditional_data import OUT

SEED=176645
VAR=.64
NOISE=.8
DEPTH=[.45,.85,1.]
LAWS=['symmetric','rare','gamma']
COLS=['n','N','F','proxy','known','all']
MODELS={'unit':[0],'near':[0,1],'far':[0,2],'proxy':[0,3],
        'joint':[0,1,3],'known':[0,4],'all':[0,5]}
AREAS=48
CELLS=384
REPS=384
TERMS=['observed','predicted','residual','explained']


def regimes(law):
    if law not in LAWS[:2]:
        raise KeyError(law)
    high=.5 if law=='symmetric' else .1
    u=np.sqrt(VAR/(high*(1.-high)))
    return np.array([1.-high,high]),np.array([1.-high*u,1.+(1.-high)*u])


def third(law):
    if law=='gamma':
        return 2.*VAR**2
    prob,lam=regimes(law)
    return prob@((lam-1.)**3)


def expected(law,p):
    return (1.-p)*(third(law)-VAR**2)/(1.+p*VAR)


def posterior(law,p,limit):
    """Joint probabilities and conditional intensity moments. No simulated inputs."""
    k=np.arange(limit,dtype=float)
    if law=='gamma':
        r=1./VAR
        mass=nbinom.pmf(k,r,r/(r+p))
        mean=(r+k)/(r+p)
        var=mean/(r+p)
    else:
        prob,lam=regimes(law)
        mass=(prob[:,None]*poisson.pmf(k[None,:],lam[:,None]*p)).ravel()
        mean=np.repeat(lam,len(k))
        var=np.zeros_like(mean)
        k=np.tile(k,len(prob))
    np.testing.assert_allclose([mass.sum(),mass@mean,mass@(var+(mean-1.)**2)],
                              [1.,1.,VAR],rtol=1.e-12,atol=1.e-12)
    return mass,k,mean,var


def analytic(law,p,limit=110):
    """Conditional covariance of predictors, sky and the signed pair score."""
    w,n,mu,var=posterior(law,p,limit)
    q=1.-p
    m=q*mu
    use=(n>0.).astype(float)
    h=n/p-1.
    far=np.r_[poisson.pmf(np.arange(3),1.),poisson.sf(2,1.)]
    ef=far@np.arange(4)
    vf=far@((np.arange(4)-ef)**2)
    # Order after six regressors is P, true sky, observed-only sky.
    y=np.column_stack([n,n*np.minimum(np.maximum(n-1.,0.),3.),n*ef,
        use*(m+NOISE),use*m,m,h*(mu-1.),n+m,n])
    y-=w@y
    g=y.T@(w[:,None]*y)
    g[2,2]+=w@(n*n)*vf
    g[3,3]+=w@use*NOISE
    g[6,6]+=w@(h*h*(mu+1.))
    # Shared randomness of missing counts and the annular count, including
    # their common dependence on lambda when it remains random conditional on n.
    b=np.zeros_like(y)
    b[:,[3,4]]=use[:,None]
    b[:,[5,7]]=1.
    g+=b.T@((q*mu*w)[:,None]*b)
    b*=q
    b[:,6]=h
    g+=b.T@((var*w)[:,None]*b)
    g[7,7]+=1.
    g[8,8]+=1.
    return g


def draw(law,p,rng,shape):
    if law=='gamma':
        lam=rng.gamma(1./VAR,VAR,size=shape)
    else:
        prob,v=regimes(law)
        lam=rng.choice(v,p=prob,size=shape)
    n=rng.poisson(p*lam)
    u=rng.poisson((1.-p)*lam)
    ann=rng.poisson(lam)-rng.poisson(1.,size=shape)
    h=rng.poisson(1.,size=shape)
    other=rng.poisson(NOISE,size=shape)
    x=np.stack([n,n*np.clip(n-1,0,3),n*np.minimum(h,3),(n>0)*(u+other),
             (n>0)*u,u,(n/p-1.)*ann,n+u+rng.normal(size=shape),
             n+rng.normal(size=shape)],axis=-1)
    return x

def assess(train,test,idx):
    """Return sky covariance, transferred covariance, difference and saved mean-square loss."""
    a=train[...,idx,:][...,idx]
    b=train[...,idx,7:9]
    coef=np.linalg.solve(a,b)
    observed=test[...,6,7:9]
    pred=np.einsum('...k,...kf->...f',test[...,6,idx],coef)
    saved=np.sum(coef*(2.*test[...,idx,7:9]-test[...,idx,:][...,idx]@coef),axis=-2)
    return np.stack([observed,pred,observed-pred,saved],axis=-1)


def moments(law,p):
    t=analytic(law,p)
    np.testing.assert_allclose(analytic(law,p,limit=160),t,rtol=1.e-12,atol=1.e-12)
    idx={k:v for k,v in MODELS.items() if p<1. or max(v)<4}
    true={k:assess(t,t,v) for k,v in idx.items()}
    np.testing.assert_allclose(true['unit'][0,2],expected(law,p),atol=2.e-11)
    np.testing.assert_allclose(true['far'],true['unit'],atol=2.e-11)
    if p<1.:
        np.testing.assert_allclose(true['all'][:,2],0.,atol=2.e-11)
    if law=='gamma':
        np.testing.assert_allclose(true['near'],true['unit'],atol=2.e-11)
    for v in true.values():
        np.testing.assert_allclose(v[1,2],0.,atol=2.e-11)
    return idx,true


def sample(law,p,rng,idx,reps=REPS):
    """Fit on three area quarters, evaluate on the remaining one, and rotate."""
    records={k:[] for k in idx}
    for start in range(0,reps,8):
        n=min(8,reps-start)
        x=draw(law,p,rng,(n,AREAS,CELLS))
        x-=x.mean(axis=2,keepdims=True)
        g=x.swapaxes(-2,-1)@x/(CELLS-1)
        held=g.reshape(n,4,AREAS//4,9,9).mean(axis=2)
        train=(held.sum(axis=1,keepdims=True)-held)/3.
        for k,v in idx.items():
            records[k].append(assess(train,held,v).mean(axis=1))
    return {k:np.concatenate(v) for k,v in records.items()}


def experiment():
    for i,law in enumerate(LAWS):
        for j,p in enumerate(DEPTH):
            rng=np.random.default_rng([SEED,i,j])
            idx,true=moments(law,p)
            values=sample(law,p,rng,idx)
            print(law,p,true['unit'][0,2],values['unit'][:,0,2].mean(),flush=True)
            for k,v in values.items():
                for l,name in enumerate(['entire','observed_only']):
                    for h,term in enumerate(TERMS):
                        t=v[:,l,h]
                        mu=true[k][l,h]
                        se=t.std(ddof=1)/np.sqrt(len(t))
                        change=t-values['unit'][:,l,h]
                        yield dict(law=law,retained=p,third=third(law),emission=name,model=k,term=term,
                           prediction=mu,mean=t.mean(),mc=se,sd=t.std(ddof=1),
                           change=mu-true['unit'][l,h],mc_change=change.mean(),
                           change_se=change.std(ddof=1)/np.sqrt(len(t)),
                           seed=SEED,areas=AREAS,cells=CELLS,trials=REPS)


if __name__=='__main__':
    t=pd.DataFrame(experiment())
    if not np.isfinite(t.select_dtypes('number').values).all():
        raise ValueError('nonfinite simulation')
    write_csv(OUT/'member_selection.csv',t)
