"""Z1. Build temperature-blind per-galaxy sky and redshift weights."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .velocity_data import sample,radial,PIVOT,FOLDER,OUT,atomic
from .proximity import xyz
from .cycle import evaluate,native,NAMES,COMBINE,SCALE

COLUMNS=['primary']+NAMES


def projection(d,values,bins=50.,position=True,classes=True):
    """Residualize on observed redshift, sky gradients and survey classes."""
    cols=[np.ones((len(d),1))]
    if bins>0:
        _,c=np.unique(np.floor(d.chi.values/bins),return_inverse=True)
        if c.max()>0:
            cols.append(np.eye(c.max()+1)[c,1:])
    if position:
        ra,dec=d.ra.values,d.dec.values
        r=np.deg2rad(ra)
        cen=np.angle(np.exp(1j*r).mean())
        a=np.rad2deg(np.angle(np.exp(1j*(r-cen))))*np.cos(np.deg2rad(dec.mean()))
        cols.append(np.c_[a,dec-dec.mean()])
    if classes:
        _,c=np.unique(d.kind.values,return_inverse=True)
        if c.max()>0:
            cols.append(np.eye(c.max()+1)[c,1:])
    Z=np.column_stack(cols)
    coef,_,rank,_=np.linalg.lstsq(Z,values,rcond=1.e-10)
    fit=values-Z@coef
    rms=np.sqrt((fit*fit).mean(axis=0))
    if not (rms>0.).all():
        raise ValueError('Zero projected column')
    score=fit/rms
    if abs(Z.T@score).max()/len(d)>1.e-8:
        raise ValueError('Orthogonality failure')
    return score,dict(rank=rank,rms=rms,raw=np.sqrt((values*values).mean(axis=0)))


def path(tag,case='primary'):
    return FOLDER/f'proxy_{tag}_{case}.npz'


def build(d,pivot,workers=4):
    start=monotonic()
    native()
    x=xyz(d.ra.values,d.dec.values)
    t=d.chi.values
    positions=d.groupby('block').indices
    blocks=np.array(sorted(positions))
    def work(b):
        k=positions[b]
        temp,stats=evaluate(x[k],t[k],pivot)
        vals=np.column_stack([temp[:,:len(SCALE)]@COMBINE,temp])
        q,info=projection(d.iloc[k],vals)
        return k,vals,q,stats,info
    a=np.empty((len(d),len(COLUMNS)))
    p=np.empty_like(a)
    extra=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for j,(k,v,q,s,info) in enumerate(pool.map(work,blocks)):
            a[k]=v
            p[k]=q
            extra.append(dict(n=len(k),stats=s,**info))
            if j==0 or (j+1)%40==0:
                print(j+1,len(blocks),round(monotonic()-start,1),flush=True)
    print('Complete',len(d),round(monotonic()-start,1),flush=True)
    return dict(ids=d.id.values,block=blocks,values=a,score=p,names=COLUMNS,
                **{key:np.stack([r[key] for r in extra]) for key in extra[0]})


def load(tag,d,case='primary'):
    with np.load(path(tag,case)) as f:
        for k,v in [('ids',d.id.values),('block',np.unique(d.block)),('names',COLUMNS)]:
            np.testing.assert_equal(f[k],v)
        return {k:f[k] for k in f.files}


def summarize(tag,data):
    ratios=data['rms']/data['raw']
    print(tag,len(data['n']),np.max(data['stats'],axis=0),flush=True)
    n=data['n']
    err=np.max(data['stats'],axis=0)
    for j,col in enumerate(COLUMNS):
        v=data['score'][:,j]
        yield dict(sample=tag,proxy=col,n=n.sum(),regions=len(n),mean=v.mean(),rms=np.sqrt(v@v/len(v)),
                   min=v.min(),max=v.max(),max_rank=data['rank'].max(),
                   correlation=data['score'][:,0]@v/len(v),retained=n@(ratios[:,j]**2)/n.sum(),
                   min_retained=ratios[:,j].min()**2,radial_steps=err[0],radial_residual=err[1],
                   angular_steps=err[2],angular_residual=err[3],max_excluded=err[4],sum_residual=err[5])


if __name__=='__main__':
    rows=[]
    for tag,z in PIVOT.items():
        d=sample(tag)
        data=build(d,radial()(z))
        atomic(path(tag),**data)
        rows.extend(summarize(tag,data))
        del d,data
    pd.DataFrame(rows).to_csv(OUT/'velocity_proxy.csv',index=False,float_format='%.12g')

