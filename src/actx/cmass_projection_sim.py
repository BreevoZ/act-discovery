"""Finite-sample bias from fitting template directions, with and without cross-fitting."""
import numpy as np
import pandas as pd
from . import cmass_projection_stats as z
from .compact import write_csv


def project(coeff,c):
    return np.sum(coeff*c[...,::-1],axis=-2)


def trial(rng,mode,r=16,regions=20,per=60):
    raw=rng.normal(size=(r,regions,per,6))
    x=raw[...,:4]
    m,y=raw[...,4].copy(),raw[...,5].copy()
    if mode=='unrelated':
        truth=0.
    elif mode=='injected':
        truth=.3
        m+=.5*x[...,0]
        y+=.6*x[...,0]
    else:
        raise ValueError('unknown test mode')
    # Correlation between the mark and kappa, even with no optical information.
    y+=.7*raw[...,4]
    raw[...,4]=m
    raw[...,5]=y
    s=raw.swapaxes(-1,-2)@raw
    full=s.sum(axis=1)
    total=regions*per
    v=z.projection(np.full(r,total),full)['parallel']
    rest=full[:,None]-s
    g,c=z.pieces(rest)
    fit=np.linalg.solve(g,c)
    loo=project(fit,z.pieces(s)[1]).sum(axis=1)/total
    # E[parallel] = injected population moment + p/N times noise covariance.
    return np.column_stack([np.full(r,truth),v,loo])


def main(draws=4096):
    rng=np.random.default_rng(401228)
    rows=[]
    for mode in ('unrelated','injected'):
        d=np.vstack([trial(rng,mode) for _ in range(draws//16)])
        for j,name in enumerate(['full','mark','lensing'],1):
            estimate=d[:,j]
            target=d[0,0]
            bias=.7*4/1200 if j==1 else 0.
            se=estimate.std(ddof=1)/np.sqrt(len(d))
            if abs(estimate.mean()-target-bias)>5.*se:
                raise ValueError('simulation calibration')
            rows.append(dict(mode=mode,method=name,replicates=len(d),truth=target,
                             mean=estimate.mean(),sd=estimate.std(ddof=1),se=se,
                             mean_bias=estimate.mean()-target,expected_bias=bias))
    tab=pd.DataFrame(rows)
    write_csv(z.OUT/'cmass_projection_simulation.csv',tab)
    print(tab.to_string(index=False))


if __name__=='__main__':
    main()
