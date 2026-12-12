"""Z3a. Feasible map responses conditional on attainable variance in the released span."""
import numpy as np
import pandas as pd
from .ilc_cov import read,BANDS,NAMES,SETUPS
from .ilc_test import pool,fit,OUT

RATIOS=np.array([1.1,1.5,2.,5.,10.])


def conditional(V,i,c,j):
    """Complete the square in c_j. The remaining entries of c are given, c_i = 1."""
    V=np.asarray(V,float)
    c=np.asarray(c,float)
    d=V.shape[-1]
    if (V.shape[-2:]!=(d,d) or i==j or not (0<=i<d and 0<=j<d)
            or c.shape!=(d,) or c[i]!=1. or not np.isfinite(c).all() or
            not np.allclose(V,V.swapaxes(-2,-1)) or not np.isfinite(V).all()):
        raise ValueError('Invalid covariance or response')
    k=np.flatnonzero(np.arange(d)!=j)
    block=V[...,k,:][...,k]
    t=np.linalg.solve(block,V[...,k,j,None])[...,0]
    r=V[...,j,j]-(t*V[...,j,k]).sum(axis=-1)
    if np.any(r<=0.) or np.any(np.linalg.eigvalsh(block)<=0.):
        raise ValueError('Nonpositive covariance')
    ctr=t@c[k]
    floor=(c[k]@np.linalg.inv(block)@c[k])*V[...,i,i]
    curv=V[...,i,i]/r
    return ctr,floor,curv


def ratio(z,a):
    mu,R,b=a
    return R+(z-mu)**2*b


def limits(a,r):
    mu,R,b=a
    h=np.sqrt(np.where(r>=R,(r-R)/b,np.nan))
    return mu-h,mu+h


def scenarios(d,setup):
    yield setup,'all',pool(d)
    if setup=='primary':
        m=d['power'].sum(axis=1)
        v=m[:,(BANDS>=8000)&(BANDS<12000),0,0].sum(axis=1)
        for tag,w in [('loud',v>np.quantile(v,.75)),('quiet',v<np.quantile(v,.25)),
                      ('south',d['dec']<0.),('north',d['dec']>=0.)]:
            yield setup,tag,pool(d,w)
        yield setup,'vertical',pool(d,sector=1)
        yield setup,'horizontal',pool(d,sector=0)


def records(setup,tag,m):
    f=fit(m)
    labels=['q','p','q_C','q_S']
    for field in labels:
        j={'q':1,'p':1,'q_C':3,'q_S':4}[field]
        ix=[0,j,2]
        for experiment,shift in [('known',0.),('drop',0.),('low',-1.),('high',1.)]:
            if experiment!='known' and (tag!='all' or setup!='primary'):
                continue
            size=2 if experiment=='drop' else 3
            t=m[:,ix[:size],:][:,:,ix[:size]]
            if field=='p':
                # T responding to one millionth of thermal y in μK.
                prop=conditional(t,1,[0.,1.,shift*.05][:size],0)
            else:
                # T relative blackbody gain for unit B, a ±2% stress.
                prop=conditional(t,0,[1.,0.,1.+shift*.02][:size],1)
            mu,floor,curv=prop
            est=ratio(f[field],prop)
            baseline=ratio(0.,prop)
            for z,l in enumerate(BANDS):
                lim={}
                for r in RATIOS:
                    low,high=limits((mu[z],floor[z],curv[z]),r)
                    key=str(int(round(10*r)))
                    lim['low_'+key]=low
                    lim['high_'+key]=high
                yield dict(setup=setup,group=tag,ell=l,field=field,constraint=experiment,
                    center=mu[z],floor=floor[z],curvature=curv[z],at_zero=baseline[z],
                    fit=f[field][z],at_fit=est[z],**lim)


def main():
    fields=pd.DataFrame([r for label,*_ in SETUPS for mode in scenarios(read(label),label)
                          for r in records(*mode)])
    fields.to_csv(OUT/'ilc_bounds.csv',index=False,float_format='%.12g')
    t=fields.query("setup=='primary' & group=='all' & constraint=='known' & field=='q'")
    print(t[['ell','center','floor','at_zero','at_fit','low_20','high_20']].round(4).to_string(index=False))


if __name__=='__main__':
    main()

