"""Test sky projections with a positive-semidefinite joint map and CMB covariance."""
from itertools import product
import numpy as np
import pandas as pd
from .ilc_cov import FOLDER,read,BANDS
from .ilc_test import pool,OUT


def faces(box):
    """Return all 3^d faces, including the unrestricted interior, of an axis-aligned box."""
    levels=[[None,l,h] if l!=h else [l] for l,h in box.values()]
    for values in product(*levels):
        yield {k:v for k,v in zip(box,values) if v is not None}


def section(V,fixed):
    """Restrict c^T V^-1 c to given fixed coordinates."""
    if not fixed:
        return np.zeros(len(V)),0.,V
    k=list(fixed)
    y=np.array(list(fixed.values()))
    x=V[:,k]
    w=np.linalg.solve(V[np.ix_(k,k)],x.T)
    return y@w,y@np.linalg.solve(V[np.ix_(k,k)],y),V-x@w


def restrictions(V,box,j):
    """Maximum latent power compatible with the anchor box, also with projection j zero."""
    p=[]
    p0=[]
    levels=[]
    if j in box:
        raise ValueError('Unknown coordinate fixed')
    def feasible(y):
        return all(l-1.e-10<=y[k]<=h+1.e-10 for k,(l,h) in box.items())
    for fixed in faces(box):
        mu,level,h=section(V,fixed)
        if feasible(mu):
            p.append(level)
        z,level0,_=section(V,{**fixed,j:0.})
        if feasible(z):
            p0.append(level0)
        levels.append((mu,level,h[:,j]/np.sqrt(h[j,j])))
    def endpoint(P):
        candidates=[]
        for mu,level,vec in levels:
            if level*P>1.+1.e-11:
                continue
            d=np.sqrt(max(1./P-level,0.))*vec
            for y in [mu-d,mu+d]:
                if feasible(y):
                    candidates.append(y[j])
        if candidates:
            return min(candidates),max(candidates)
        assert min(p)*P>1.-1.e-9
        return np.nan,np.nan
    return 1./min(p),1./min(p0),endpoint


def rows(d,setup):
    m=pool(d)
    with np.load(FOLDER/'ilc_cmb.npz') as f:
        z=f[setup]
        assert len(z)==len(d['weight'])
    sim=np.average(z,axis=0,weights=d['weight'])
    for j,l in enumerate(BANDS):
        if not 1000<l<8500:
            continue
        P=sim[:,j].mean()
        for label,i in [('Y',1),('C',3),('S',4)]:
            if label=='S' and l>4000:
                continue
            V=m[j][np.ix_([0,2,i],[0,2,i])]
            for tol in [0.,.05,.2]:
                box={k:(1.-tol,1.+tol) for k in (0,1)}
                cap,cap0,interval=restrictions(V,box,2)
                r=dict(setup=setup,field=label,ell=l,tolerance=tol,P=P,cap=cap,cap_zero=cap0,
                       zero_fraction=cap0/P,ratio=V[0,0]/P)
                for x in [1.,.8,.5,.2]:
                    lo,hi=interval(x*P)
                    suffix=str(int(100*x))
                    r['low_'+suffix]=lo
                    r['high_'+suffix]=hi
                yield r


def main():
    g=pd.DataFrame([r for name in ['primary','mask'] for r in rows(read(name),name)])
    g.to_csv(OUT/'ilc_gram.csv',index=False,float_format='%.12g')
    f=g.query("field=='Y' & setup=='primary' & tolerance==.2")
    print(f[['ell','P','cap_zero','zero_fraction','low_100','high_100','high_50']].round(5).to_string(index=False))


if __name__=='__main__':
    main()

