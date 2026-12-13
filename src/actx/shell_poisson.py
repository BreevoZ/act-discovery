"""Z20–21. Poisson counts and correlated direction marks with known moments."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_balance as b,shell_pair_model as pm
from .shell_data import OUT
from .compact import write_csv

SEED=671318
TRIALS=1024
REGIONS=40
OBJECTS=12
SIZE=np.array([4.,10.,16.])
TRUE=np.array([-.52,-.24,.08])
STRENGTH=np.array([.47,.33,.22])
SHARED=.04
CASES=['exchangeable','clustered','template_error','shape_change']
KEYS=['raw','diag_residual','pair_residual','forecast_residual','linear_residual','one_field_residual',
      'local_pair_model','balanced_product','balanced_square','conditional','conditional_error']


def setup(case):
    u=np.tile(STRENGTH[:,None],(1,2))
    mu=TRUE.copy()
    if case=='exchangeable':
        u[:]=0.
    elif case=='template_error':
        mu-=.12
    elif case=='shape_change':
        u[:,0]+=np.array([.10,.12,.06])
    elif case!='clustered':
        raise ValueError(case)
    rate=SIZE[:,None]*(1.+TRUE[:,None]*np.array([1.,-1.]))/2.
    return rate,u,mu


def expected(case):
    """Ordered distinct products for inhomogeneous Poisson counts."""
    rate,u,mu=setup(case)
    cov=u[:,None,:]*u[None,:,:]+SHARED
    pair=cov*rate[:,None,:]*rate[None,:,:]
    single=(rate[:,0]-rate[:,1]).sum()
    diag=single-mu@rate.sum(axis=1)
    signed=(pair[:,:,0]-pair[:,:,1]).sum()
    coeff=mu[:,None]+mu[None,:]
    total=pair.sum(axis=2)
    exact=(total*coeff/(1.+np.outer(mu,mu))).sum()
    linear=(total*coeff*.5).sum()
    opposite=SHARED*np.outer(rate[:,0],rate[:,1])
    one=(mu[:,None]*(total+opposite+opposite.T)).sum()
    return dict(raw=single+signed,diag_residual=diag,pair_residual=signed-exact,
        forecast_residual=diag+signed-exact,linear_residual=diag+signed-linear,
        one_field_residual=diag+signed-one,conditional_error=0.,
        conditional=0. if case!='shape_change' else np.nan)


def draw(case,n,rng):
    """Given a count, simulate the Gaussian sample mean and independent scatter."""
    rate,u,mu=setup(case)
    m=rng.poisson(rate,size=(n,len(rate),2))
    shared=np.sqrt(SHARED)*rng.normal(size=(n,1,1))
    side=rng.normal(size=(n,1,2))
    amp=np.sqrt(1.-SHARED-u*u)
    L=m*(shared+u*side)+np.sqrt(m)*amp*rng.normal(size=m.shape)
    Q=b.divide(L**2,m)+(m>1)*amp**2*rng.chisquare(np.maximum(m-1,1))
    counts=np.stack([m,L,Q],axis=-1)[:,None]
    ext=np.broadcast_to(mu,(n,1,len(mu)))
    a=dict(zip(pm.TERMS,pm.prediction(counts,ext)[0].T))
    bal=dict(zip(b.FIELDS,b.summary(counts,ext).T))
    mass=m.sum(axis=-1)
    local=b.divide(m[:,:,0]-m[:,:,1],mass)
    alt=dict(zip(pm.TERMS,pm.prediction(counts,local[:,None])[0].T))
    H=(m.min(axis=-1)>=2)*b.divide(2.*m[:,:,0]*m[:,:,1],mass)
    # Expectation of the balanced distinct contrast conditional on the two counts.
    proj=(H@u)**2
    cond=proj[:,0]-proj[:,1]
    r=a['raw']
    diag=a['same']-a['single']
    other=a['distinct']-a['pair']
    output=np.column_stack([r,diag,other,diag+other,r-a['single']-a['linear_pair'],r-a['one_field'],
        r-alt['single']-alt['pair'],bal['balanced']*bal['even'],bal['positive']-bal['negative'],
        bal['distinct'],bal['distinct']-cond])
    np.testing.assert_allclose(r,bal['odd']*bal['even'],atol=1.e-10)
    return output


def simulate(case,reps=TRIALS,regions=REGIONS,targets=OBJECTS):
    rng=np.random.default_rng((SEED,CASES.index(case)))
    chunks=[]
    for j in range(0,reps,32):
        x=draw(case,min(32,reps-j)*regions*targets,rng)
        chunks.append(x.reshape(-1,regions,targets,len(KEYS)).mean(axis=2))
    obs=np.concatenate(chunks)
    truth=expected(case)
    mu=obs.mean(axis=1)
    se=obs.std(axis=1,ddof=1)/np.sqrt(regions)
    test=student.ppf(.975,regions-1)
    data=[]
    for i,key in enumerate(KEYS):
        a=mu[:,i]
        s=se[:,i]
        y=truth.get(key,np.nan)
        spread=a.std(ddof=1)
        data.append(dict(scenario=case,term=key,repetitions=reps,regions=regions,targets=targets,
             estimate=a.mean(),sd=spread,average_se=s.mean(),mc=spread/np.sqrt(reps),expected=y,
             rejection=np.mean(abs(a)>s*test),coverage=np.mean(abs(a-y)<=s*test) if np.isfinite(y) else np.nan))
    return pd.DataFrame(data)


def run():
    t=pd.concat([simulate(case) for case in CASES],ignore_index=True)
    verify=t.dropna(subset=['expected'])
    if ((verify.estimate-verify.expected).abs()>5.*verify.mc).any():
        raise ArithmeticError('simulated ensemble mean differs from model')
    write_csv(OUT/'shell_poisson.csv',t)
    print(t[t.term.isin(['forecast_residual','one_field_residual','linear_residual','conditional','local_pair_model'])][
        ['scenario','term','estimate','mc','expected','rejection','coverage']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
