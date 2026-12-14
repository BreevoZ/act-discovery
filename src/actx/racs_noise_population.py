"""Z115. Matched artificial radio pairs, fixed ACT-inspired probabilities."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.special import expit
from . import racs_prediction_noise as n,racs_peak_bands as b

a=b.a
CASES=['low25','high100','cut25','local','quiet','loud','selected','shifted',
       'maximum','ring','total_extra','broaden','coupled']
NREPS=64
SEED=1420641


@dataclass
class Sample:
    x: np.ndarray
    noise: np.ndarray
    second: np.ndarray
    prob: np.ndarray
    fold: np.ndarray


def parent():
    w=a.collect()
    v=w[w.north]
    fits=pd.read_csv(b.ROOT/'results/racs_peak_coefficients.csv')
    t=fits[(fits.area=='north')&(fits.model=='peak')].pivot(index='fold',columns='column',values='value')
    if t.shape!=(5,9) or len(v)!=9549:
        raise ValueError('inconsistent starting design')
    p=expit(a.designs(v)[2]@t.mean(axis=0).values)
    fold=b.d.s.s.region(v.ra.values,18)%5
    return Sample(np.log(v[['peak1','peak2']].values),v.noise.values,v.p_flux.values,p,fold)


def draw(sample,rep):
    rng=np.random.default_rng([SEED,rep])
    y=(rng.random(len(sample.prob))<sample.prob).astype(float)
    return y,rng.standard_normal((len(y),6))


def errors(z,cov):
    """Order peak, total. Keep common standard normals, including singular covariances."""
    a0=np.sqrt(cov[0,0])
    x=cov[0,1]/a0
    d=cov[1,1]-x*x
    if d< -1.e-10:
        raise ValueError('nonpositive covariance')
    return z[:,0]*a0,z[:,0]*x+z[:,1]*np.sqrt(max(0.,d))


def data(sample,z,case):
    if case not in CASES:
        raise ValueError(case)
    x,y=sample.x.T
    if case in ['low25','high100','cut25']:
        a1=a2=np.full(len(x),.01 if case=='high100' else .04)
    else:
        a1=sample.noise*np.exp(-x)
        a2={'quiet':.15,'loud':.5}.get(case,.25)*np.exp(-y)
    beam=n.a.analytic([1.,1.])
    cov=beam
    if case=='maximum':
        cov=n.a.analytic([n.a.BEST]*2)
    elif case=='ring':
        cov=n.a.ring(.63)
    dp,dt=errors(z,cov)
    ep,et=errors(z[:,2:],beam)
    p1,t1=x+a1*dp,x+a1*dt
    p2,t2=y+a2*ep,y+a2*et
    u,v=.022*z[:,4],.022*z[:,5]
    if case=='shifted':
        t1+=.034
        t2+=.022
    elif case=='total_extra':
        t1+=u
        t2+=v
    elif case=='broaden':
        p1-=abs(u)
        p2-=abs(v)
    elif case=='coupled':
        p1+=.8*u
        t1+=1.8*u
    r1=t1-p1
    g=np.ones(len(x),bool)
    if case in ['cut25','selected','shifted']:
        g&=r1<np.log(1.12)
    if case in ['selected','shifted']:
        geom=.5*(np.log(sample.second)+t1)
        g&=(t1>=np.log(15.))&(t2>=np.log(8.))&(geom>=np.log(20.))&(geom<np.log(300.))
    return np.stack([p1,p2,t1,t2],axis=1),g,a1,a2


def affine(x,y):
    return np.column_stack([np.ones(len(x)),x-np.log(50.),(y-x)/a.L+.7])


def fixed(sample):
    """Use the expected labels to form an affine score independent of all draws."""
    x=affine(*sample.x.T)
    beta=np.zeros(3)
    for _ in range(40):
        p=expit(x@beta)
        info=x.T@((p*(1.-p))[:,None]*x)
        step=np.linalg.solve(info,x.T@(sample.prob-p))
        beta+=step
        if abs(step).max()<1.e-11:
            break
    else:
        raise ValueError('population fit')
    return beta


def probe(beta,sample,draws,rep,case):
    obs,z=draws
    values,g,lo,mid=data(sample,z,case)
    p1,p2,t1,t2=values.T
    r=t1-p1
    k=r-(t2-p2)
    coeff=beta[1]-beta[2]/a.L
    eta=affine(p1,p2)@beta
    alt=eta-.5*coeff*r
    gain=(np.logaddexp(0.,eta)-np.logaddexp(0.,alt))
    factor=(coeff*lo[g])**2
    row=dict(rep=rep,case=case,n=g.sum(),events=int(obs[g].sum()),expected=sample.prob[g].sum(),
          mean1=r[g].mean(),sd1=r[g].std(),sd2=(t2-p2)[g].std(),sd_k=k[g].std(),
          rms1=np.sqrt(np.mean(lo[g]**2)),rms2=np.sqrt(np.mean(mid[g]**2)),coeff=coeff,
          max_slope=1000.*factor.mean()*n.effect_limit(1.)[1]/4.,
          max_gain=1000.*factor.mean()*n.bound(1.,1.5),
          normal_gain=1000.*factor.mean()*n.bound(1.,1.5,True))
    for key,y in [('prob',sample.prob),('draw',obs)]:
        row['slope_'+key]=1000.*np.mean((coeff*r*(expit(eta)-y))[g])
        row['gain_'+key]=1000.*np.mean((gain-y*(eta-alt))[g])
    return row


def save(key,rows):
    b.write_csv(b.ROOT/'results'/('racs_noise_'+key+'.csv'),pd.DataFrame(rows))


def run():
    sample=parent()
    beta=fixed(sample)
    print('mean probability',sample.prob.mean(),'affine',beta)
    rows=[]
    for rep in range(NREPS):
        pair=draw(sample,rep)
        rows.extend(probe(beta,sample,pair,rep,case) for case in CASES)
    save('population',rows)
    x=pd.DataFrame(rows).groupby('case',sort=False).mean()
    print(x[['n','sd1','sd_k','slope_prob','max_slope','gain_prob','normal_gain']].round(5).to_string())


if __name__=='__main__':
    run()
