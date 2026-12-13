"""Z24. Conditional Gaussian and extremal even-curve injections on the actual sky graphs."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_bound_sky as d
from .angular_pair_noise import root
from .shell_injection import decisions
from .compact import write_csv

DRAWS=16384
SEED=397212
# Name, linear signal, nuisance also applied to all four map/radius combinations,
# site variance fraction in 7.5' patches, walk amplitude per sqrt(|q|).
SETTINGS=[('independent',0.,'none',0.,0.),('patch',0.,'none',.25,0.),
          ('sign',0.,'sign',.25,0.),('even',0.,'even',.25,0.),
          ('attack_zero',0.,'first',.25,0.),('attack_selected',0.,'second',.25,0.),
          ('walk',0.,'none',.25,2.),('slope',.04,'none',.25,0.),
          ('slope_walk',.04,'none',.25,2.),('slope_down',.04,'reverse',.25,0.)]


def covariance(z,rho,sigma):
    """Two graph designs times four observables. One common random walk per stratum."""
    a=(1.-rho)*z['site']+rho*z['shared']
    b=np.einsum('bij,bkl->bikjl',a,z['noise'])
    b+=sigma**2*z['walk'][:,:,None,:,None]
    return b.reshape(len(a),8,8)


def nuisance(z,key):
    if key=='none':
        return z['linear']*0.,0.
    if key=='sign':
        return .05*z['sign'],0.
    if key=='even':
        return -.5*z['even'],3.
    if key in ['first','second','reverse']:
        i=int(key!='first')
        return (-.1 if key=='reverse' else .1)*z['attack'][:,:,i],.1
    raise ValueError(key)


def simulate(z,setting,draws=DRAWS):
    name,slope,key,rho,sigma=setting
    seed=np.random.default_rng(SEED)
    den=z['linear']
    n=len(den)
    D=den.sum(axis=0)
    h=z['attack'].diagonal(axis1=1,axis2=2)
    injected,L=nuisance(z,key)
    if (abs(injected)>L*h+1.e-7).any():
        raise ArithmeticError('regional envelope')
    shift=injected.sum(axis=0)/D
    cap=L*h.sum(axis=0)/D
    mu=den*slope+injected
    cov=covariance(z,rho,sigma)
    factor=root(cov)
    exact=np.sqrt(np.diag(cov.sum(axis=0)).reshape(2,4))/D[:,None]
    chunks=[]
    for first in range(0,draws,128):
        a=seed.normal(size=(min(128,draws-first),n,8))
        y=np.einsum('bij,rbj->rbi',factor,a).reshape(len(a),n,2,4)+mu[:,:,None]
        theta=y.sum(axis=1)/D[:,None]
        v=(y-den[None,:,:,None]*theta[:,None])/D[:,None]
        err=np.linalg.norm(v,axis=1)*np.sqrt(n/(n-1.))
        chunks.append((theta,err))
    y,se=(np.concatenate(x) for x in zip(*chunks))
    raw=decisions(student.sf(y/se,n-1))
    protected=decisions(student.sf((y-cap[:,None])/se,n-1))
    fail=(y-student.isf(.05/4,n-1)*se-cap[:,None]>slope)
    for j,design in enumerate(['zero','selected']):
        wr=fail[:,j].any(axis=1).mean()
        for i in range(4):
            x=y[:,j,i]
            yield dict(scenario=name,design=design,field='BT'[i//2],radius=d.ap.RADII[i%2],draws=draws,
                 patch=rho,walk_sd=sigma,L=L,beta=slope,shift=shift[j],bound=cap[j],truth=slope+shift[j],
                 mean=x.mean(),theory=exact[j,i],sd=x.std(ddof=1),se=se[:,j,i].mean(),
                 raw=raw[:,j,i].mean(),protected=protected[:,j,i].mean(),
                 raw_any=raw[:,j].any(axis=1).mean(),protected_any=protected[:,j].any(axis=1).mean(),
                 lower_miss=fail[:,j,i].mean(),any_miss=wr,mc=np.sqrt(wr*(1.-wr)/draws))


def run():
    _,_,_,z,_=d.collect(False)
    t=pd.DataFrame([r for setting in SETTINGS for r in simulate(z,setting)])
    if (abs(t['mean']-t.truth)>5.*t.theory/np.sqrt(DRAWS)).any() or (abs(t.sd/t.theory-1.)>.04).any():
        raise ArithmeticError('noise calibration')
    write_csv(d.OUT/'even_bound_noise.csv',t)
    print(t[(t.field=='B')&(t.radius==1.5)][['scenario','design','shift','bound','theory','sd','se','raw',
                  'protected','raw_any','any_miss']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
