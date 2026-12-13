"""Z24e. Joint checks of sign balance and spatial independence on displaced positions."""
import numpy as np
import pandas as pd
from . import even_gaussian as g
from .inference import holm
from .compact import write_csv

SEED=175921
DRAWS=16383
OUT=g.OUT
BANDS=[(0.,10.),(10.,20.),(20.,40.)]


def standardized(y,d):
    if (y.shape!=d.shape or y.ndim!=2 or np.any(d<0.) or (y[d==0.]!=0.).any()
            or not np.isfinite([y,d]).all()):
        raise ValueError('offset scores')
    u=np.divide(y,np.sqrt(d),out=np.zeros_like(y,dtype=float),where=d>0.)
    z=u/np.sqrt((u*u).sum(axis=0)/np.count_nonzero(d,axis=0))
    if not np.isfinite(z).all():
        raise ValueError('zero power')
    return z


def edges(pos):
    lng,lat=np.deg2rad(pos).T
    unit=np.column_stack([np.cos(lng)*np.cos(lat),np.sin(lng)*np.cos(lat),np.sin(lat)])
    i,j=np.triu_indices(len(pos),k=1)
    r=np.rad2deg(2.*np.arcsin(np.minimum(1.,.5*np.linalg.norm(unit[i]-unit[j],axis=1))))
    for lo,hi in BANDS:
        use=(r>lo)&(r<=hi)
        yield lo,hi,i[use],j[use]


def summaries(block,y,d):
    z=standardized(y,d)
    sign=np.sign(z)
    cuts=np.nanquantile(np.where(d>0.,abs(z),np.nan),.75,axis=0)
    yield 'sign',0.,0.,None,None,sign
    yield 'tails',0.,0.,None,None,sign*(abs(z)>=cuts)
    yield 'cubic',0.,0.,None,None,z**3-3.*z
    for lo,hi,i,j in edges(g.position(block)):
        for name,v in [('sign_product',sign),('score_product',z)]:
            yield name,lo,hi,i,j,v[i]*v[j]


def statistics(signs,i,j,x):
    v=signs if i is None else signs[:,i]*signs[:,j]
    return v@x


def measure(x,i,j,n,keys,draws=DRAWS):
    norm=np.linalg.norm(x,axis=0)
    if (norm<=0.).any():
        raise ValueError('insufficient variation')
    q=x/norm
    rng=np.random.default_rng(SEED)
    obs=q.sum(axis=0)
    index=np.argmax(abs(obs))
    def reduce(u):
        return np.column_stack([abs(u).max(axis=1),np.sum(u*u,axis=1)])
    a=reduce(obs[None])[0]
    sims=[]
    for start in range(0,draws,256):
        w=2.*rng.integers(0,2,(min(draws-start,256),n),dtype=np.int8)-1.
        sims.append(reduce(statistics(w,i,j,q)))
    v=np.concatenate(sims)
    prob=(1.+(v>=a-1.e-10).sum(axis=0))/(1.+draws)
    for k,kind in enumerate(['max','squares']):
        details=keys.iloc[index].to_dict() if k==0 else {}
        yield dict(statistic=kind,rows=len(x),tests=len(obs),draws=draws,
                   value=a[k],peak_sign=obs[index] if k==0 else np.nan,p=prob[k],
                   q50=np.median(v[:,k]),q95=np.quantile(v[:,k],.95),**details)


def run():
    data=g.s.off.d.collect()
    y,d,keys=g.s.controls(data)
    block=data['block']
    rows=[]
    for tag,lo,hi,i,j,x in summaries(block,y,d):
        rows.extend(dict(score=tag,lo=lo,hi=hi,**v) for v in measure(x,i,j,len(y),keys))
    a=pd.DataFrame(rows)
    if len(a)!=18:
        raise ValueError('joint family')
    a['adjusted']=holm(a.p.values)
    write_csv(OUT/'even_sky_checks.csv',a)
    print(a[['score','lo','hi','statistic','rows','value','field','name','p','adjusted']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
