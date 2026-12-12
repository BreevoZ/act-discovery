"""W3b2. Longer independent check of a fluctuation in heterogeneous synthetic noise."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .ucenter_data import tiles,setup
from .ucenter_kernel import Aperture,centered
from .ucenter_measure import SETS,optical,OUT

REPS=2048


def simulate(tile,reps=REPS):
    data=tile.matrices(10)
    if data is None:
        return 0,np.zeros((reps,5)),np.zeros(2)
    p,_,_,_,t=data
    g=[Aperture.of(k) for k in p]
    d=[.5+.5*np.sqrt(h.diagonal.clip(min=0.)/h.diagonal.mean()) for h in g]
    naive=np.array([h.diagonal@(s*s) for s,h in zip(d,g)])
    rng=np.random.default_rng([47630,tile.block])
    parts=[]
    for i in range(0,reps,64):
        n=min(64,reps-i)
        z=[centered(18.4+r[:,None]*rng.standard_normal((len(r),n))) for r in d]
        u,v=[centered(k@a) for k,a in zip(p,z)]
        rr,ee=(u*u).mean(axis=0),(v*v).mean(axis=0)
        parts.append(np.column_stack([g[0].auto(rr,z[0]),(u*v).mean(axis=0),g[1].auto(ee,z[1]),rr,ee]))
    return len(t),np.vstack(parts),naive


def run(a,tag):
    start=monotonic()
    local=tiles(*setup(a,tag))
    with ThreadPoolExecutor(max_workers=5) as pool:
        values=list(pool.map(simulate,local))
    n=sum(t[0] for t in values)
    v=sum(k*Y for k,Y,_ in values)/n
    truth=np.r_[np.zeros(3),sum(k*B for k,_,B in values)/n]
    rows=[]
    for j,name in enumerate(['rr','re','ee','naive_rr','naive_ee']):
        y=v[:,j]
        se=y.std(ddof=1)/np.sqrt(len(y))
        rows.append(dict(survey=tag,term=name,n=n,draws=len(y),mean=y.mean(),mc_se=se,
                         expected=truth[j],stat=(y.mean()-truth[j])/se))
    print(tag,round(monotonic()-start,1),flush=True)
    return rows


if __name__=='__main__':
    a=optical()
    rows=[r for tag in SETS for r in run(a,tag)]
    pd.DataFrame(rows).to_csv(OUT/'ucenter_noise.csv',index=False,float_format='%.12g')
