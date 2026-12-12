"""W3b2. Validate exact assignment errors and different types of noise on actual sky coverage."""
from time import monotonic
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from .ucenter_measure import eligible,design,tile_moments,tiles,setup,optical,OUT,SETS
from .ucenter_kernel import Aperture,centered

LABELS=['rr','re','ee','red','elg']
NREP=96


def simulate(tile,loc,net,reps=NREP):
    data=tile.matrices(10)
    if data is None:
        return None
    p,f,x,anchor,target=data
    ref=tile_moments(data,loc,net)
    w=ref['histogram']/len(target)
    alpha=net[ref['ix']]
    g=[Aperture.of(k) for k in p]
    rng=np.random.default_rng([72950,tile.block])
    diag=[]
    for h in g:
        # Nonuniform noise rises where an angle carries more leverage than the average angle.
        diag.append(.5+.5*np.sqrt(h.diagonal.clip(min=0.)/h.diagonal.mean()))
    draws=np.empty((reps,5))
    nulls=np.empty((reps,5))
    for j in range(reps):
        y=[v[rng.permutation(len(v))] for v in x]
        a,b=[centered(k@z) for k,z in zip(p,y)]
        sky=np.column_stack([g[0].auto((a*a).mean(axis=0),y[0]),(a*b).mean(axis=0),
                             g[1].auto((b*b).mean(axis=0),y[1])])
        L=[alpha@(k@z)[np.arange(len(alpha)),anchor] for k,z in zip(f,y)]
        draws[j,:3]=w@sky
        draws[j,3:]=L
        # The kernel also removes an arbitrary constant mean and position-dependent
        # independent variance in this distinct nuisance experiment.
        z=[centered((10.+r*rng.standard_normal(len(r)))[:,None]) for r in diag]
        u,v=[centered(k@a) for k,a in zip(p,z)]
        rr,ee=(u*u).mean(axis=0),(v*v).mean(axis=0)
        nulls[j]=[g[0].auto(rr,z[0])[0],(u*v).mean(),g[1].auto(ee,z[1])[0],rr[0],ee[0]]
    return dict(n=len(target),D=draws,V=np.r_[ref['assignment'],ref['linear']],noisy=nulls)


def run(a,tag):
    start=monotonic()
    q,c,z0=setup(a,tag)
    local=tiles(q,c,z0)
    v,loc=eligible(q,local,10)
    d=design(v)
    def one(tile):
        return simulate(tile,loc,d.net)
    with ThreadPoolExecutor(max_workers=5) as pool:
        r=[]
        for i,x in enumerate(pool.map(one,local)):
            if x is not None:
                r.append(x)
            if (i+1)%40==0:
                print(tag,i+1,round(monotonic()-start,1),flush=True)
    weight=np.array([[t['n']/len(v)]*3+[1.,1.] for t in r])
    V=(np.stack([t['V'] for t in r])*weight**2).sum(axis=0)
    sim=(np.stack([t['D'] for t in r])*weight[:,None,:]).sum(axis=0)
    noise=np.einsum('i,ijk->jk',weight[:,0],np.stack([t['noisy'] for t in r]))
    rows=[]
    samples=[]
    cov=[]
    for name,y,labels in [('assignment',sim,LABELS),
                         ('heteroskedastic',noise,LABELS[:3]+['naive_rr','naive_ee'])]:
        C=np.cov(y.T)
        for i,k in enumerate(labels):
            sd=np.sqrt(C[i,i])
            row=dict(survey=tag,test=name,term=k,draws=len(y),mean=y[:,i].mean(),se=sd,
                     t=y[:,i].mean()*np.sqrt(len(y))/sd)
            if name=='assignment':
                row.update(exact=np.sqrt(V[i]),ratio=sd/np.sqrt(V[i]))
            for j,m in enumerate(labels):
                cov.append(dict(survey=tag,test=name,term=k,other=m,cov=C[i,j],
                           corr=C[i,j]/np.sqrt(C[i,i]*C[j,j])))
            rows.append(row)
            samples.extend(dict(survey=tag,test=name,term=k,draw=j,value=x) for j,x in enumerate(y[:,i]))
    return rows,samples,cov


if __name__=='__main__':
    a=optical()
    all_rows=[run(a,tag) for tag in SETS]
    for j,key in enumerate(('validation','draws','draw_covariance')):
        v=pd.DataFrame([r for item in all_rows for r in item[j]])
        v.to_csv(OUT/f'ucenter_{key}.csv',index=False,float_format='%.12g')
