"""Z24c. False alerts over independent sign flips of actual sky-group vectors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_sign as s
from .compact import write_csv

TRIALS=2048
BOOT=511
SEED=637829


def fixed(family,signs,t,rng,boot):
    """Recompute residuals and multiplier cutoffs independently on every trial."""
    crit=np.empty(len(t))
    p=np.empty(len(t))
    for j,s0 in enumerate(signs):
        residual=family.centered(s0)
        w=2.*rng.integers(0,2,(boot,family.m),dtype=np.int8)-1.
        peak=abs(w@residual).max(axis=1)
        if peak.max()>np.sqrt(family.n.max()-1.)+1.e-8:
            raise ArithmeticError('centered multiplier bound')
        crit[j]=np.quantile(peak,.95)
        p[j]=(1.+np.sum(peak>=t[j]-1.e-12))/(1.+boot)
    return p,crit


def trial(family,seed,trials=TRIALS,boot=BOOT):
    # Separate streams. Simulated datasets share the same independent
    # reference sample of signs on larger grids where enumeration is costly.
    null=s.orbit(family,seed=seed+1)
    rng=np.random.default_rng(seed)
    signs=2.*rng.integers(0,2,(trials,family.m),dtype=np.int8)-1.
    t,u=family.stats(signs)
    tmax=abs(t).max(axis=1)
    rawmax=abs(u).max(axis=1)
    fixed_p,ref=fixed(family,signs,tmax,rng,boot)
    bonf=np.minimum(1.,family.p*2.*student.sf(abs(t),family.n-1).min(axis=1))
    refs={'fixed':(fixed_p,ref,tmax),
          'refit':(s.tail(null['t'],tmax,null['exact']),np.quantile(null['t'],.95),tmax),
          'raw':(s.tail(null['raw'],rawmax,null['exact']),np.quantile(null['raw'],.95),rawmax),
          'bonferroni':(bonf,np.nan,tmax)}
    for name,(p,crit,actual) in refs.items():
        rate=(p<=.05).mean()
        yield dict(method=name,groups=family.m,active_min=family.n.min(),controls=family.p,
                   trials=trials,boot=boot,reference=len(null['t']),exact_reference=null['exact'],
                   observed_q95=np.quantile(actual,.95),median_crit=np.median(crit),
                   q05_crit=np.quantile(crit,.05),q95_crit=np.quantile(crit,.95),
                   rate=rate,mc=np.sqrt(rate*(1.-rate)/trials),below_01=(p<=.01).mean(),
                   below_001=(p<=.001).mean(),below_10=(p<=.10).mean(),
                   larger_than_ceiling=(tmax>np.sqrt(family.n.max()-1.)).mean())


def run():
    data=s.off.d.collect()
    y,d,_=s.controls(data)
    records=[]
    for width in (6.,18.,36.):
        f=s.grid(data['block'],y,d,width,0.)
        records.extend(dict(width=width,**row) for row in trial(f,SEED+int(100*width)))
        print('complete grid',width,flush=True)
    a=pd.DataFrame(records)
    write_csv(s.OUT/'even_sign_simulation.csv',a)
    print(a[['width','method','observed_q95','median_crit','rate','mc','below_01','larger_than_ceiling']
           ].round(5).to_string(index=False))


if __name__=='__main__':
    run()
