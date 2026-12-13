"""Z16b calibration. Two independent sky patches per region with a common pair abundance."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import pair_simulation as s,local_pair as u,pair_projection as p
from .compact import signature,write_csv

r,f,g=p.r,p.f,p.g
SEED=792373
REGIONS=24
REPS=256
CHUNK=16
MODELS=s.MODELS
BASE=r.BASE/'local_simulation'
NAMES=['global','local','change']


def data(rng,model):
    b=np.arange(REGIONS)
    depth=model=='detection'
    frac=dict(independent=0.,doublets=.8,triplets=.65,mixture=.5,four=.14,detection=1.)[model]
    fraction=np.where(b%4<2,.95,.05) if model=='mixture' else np.full(REGIONS,frac)
    fraction=np.repeat(fraction,2)
    per=s.NPER/(.685 if depth else 1.)
    m=4 if model=='four' else 3 if model=='triplets' else 2
    a=np.vstack([s.children(rng,per*(1.-fraction),1,depth),s.children(rng,per*fraction,m,depth)])
    patch=a[:,0].astype(int)
    xy=r.d.q.points(2.*patch+a[:,1]/60.,(a[:,2]-s.SPAN/2.)/60.)
    vals=f.prepare(xy,a[:,3],a[:,4],15000+patch//2,0.,step=250.,nb=g.DEFAULT)
    return vals,patch


def randoms(rng,o,model):
    parts=[]
    counts=o.hist[:,0].sum(axis=1)
    for i in range(REGIONS):
        pos=rng.uniform(0.,s.SPAN,(rng.poisson(2.*s.NRAND),2))
        side=rng.integers(2,size=len(pos))
        x=r.d.q.points(4.*i+2.*side+pos[:,0]/60.,(pos[:,1]-s.SPAN/2.)/60.)
        v=np.where(pos[:,0]>=s.SPAN*.5,.37,1.) if model=='detection' else np.ones(len(x))
        w=v/v.sum()*counts[i]
        edge=g.Edges.make(x,g.DEFAULT)
        h=edge.accumulate(w[:,None])
        # The random positions have the correct angular mask in both patches.
        e=u.bins(edge.left,edge.right,edge.group,w,2*side-1,.5,g.DEFAULT)
        np.testing.assert_allclose(e.sum(axis=0),h['pairs'][0])
        parts.append((e,h['angular'][0],h['count'][2]))
    e,t,c=[np.stack(s) for s in zip(*parts)]
    return f.Angular(o.sky.block,e.sum(axis=1),t,c),e


def fit(o,patch,ref,half):
    if not np.array_equal(patch[o.left],patch[o.right]):
        raise ValueError('unexpected cross-patch configuration')
    # Fit the same angular projection with broad folds or independent patches per cell.
    fold=np.arange(REGIONS)%2
    pooled=f.fit(o,fold,0,{'survey':ref})['survey'].subset(f.CORE)
    q=f.m.joint_law(o.hist,o.weights)[0]
    c=o.cloud(g.DEFAULT)
    win=o.marks.windows[:1]
    z=[]
    for i in range(REGIONS):
        x,y=[u.half_pairs(c,patch[o.left]==i*2+j) for j in range(2)]
        D=u.normalization(ref.angular[i:i+1],half[i:i+1])
        val,grad=u.weighted(x,y,q,win,D)
        z.append((val[0,0],grad[0,0]))
    local=u.estimate(o,0,*[np.stack(t) for t in zip(*z)])
    delta=p.difference(local,pooled,['pred_sign','pred_pressure'])
    def check(e):
        cov,n,df=f.cm.covariance(e)
        if n!=REGIONS or df!=n-1:
            raise ValueError('mock regions')
        np.testing.assert_allclose(cov,e.score.T@e.score*n/(n-1),atol=1.e-15)
        return np.stack([e.value,np.sqrt(np.diag(cov))])
    return np.concatenate([check(pooled),check(local),check(delta)],axis=1)


def draw(model,index):
    rng=np.random.default_rng([SEED,MODELS.index(model),index])
    a,k=data(rng,model)
    return fit(a,k,*randoms(rng,a,model))


def simulate(arg):
    model,start,version=arg
    path=BASE/f'{model}_{start:03d}.npz'
    key=signature(version,model,start,CHUNK)
    def build():
        return dict(values=np.stack([draw(model,i) for i in range(start,start+CHUNK)]))
    z=r.cached(path,key,build)['values']
    if (z.shape!=(CHUNK,2,14) or np.any(z[:,1]<=0.) or not np.isfinite(z).all()):
        raise ValueError('mock result')
    return z


def summary(model,a):
    if len(a)<2:
        raise ValueError('sample size')
    rows=[]
    j=0
    c=student.ppf(.975,REGIONS-1)
    for name in NAMES:
        for field in f.CORE if name!='change' else ['pred_sign','pred_pressure']:
            x,q=a[:,0,j],a[:,1,j]
            t=x/q
            rows.append(dict(model=model,reference=name,quantity=field,draws=len(a),
                seed=SEED,regions=REGIONS,mean=x.mean(),mcse=x.std(ddof=1)/np.sqrt(len(x)),
                sd=x.std(ddof=1),rms_se=np.sqrt(np.mean(q*q)),mean_se=q.mean(),
                t_mean=t.mean(),t_sd=t.std(ddof=1),t025=np.quantile(t,.025),t975=np.quantile(t,.975),
                reject=np.mean(abs(t)>c),low_reject=np.mean(t<-c),high_reject=np.mean(t>c)))
            j+=1
    return rows


def run():
    key=signature(Path(__file__),*[Path(m.__file__) for m in [s,u,f,f.m,p]],r.version())
    start=monotonic()
    rows=[]
    if REPS%CHUNK:
        raise ValueError('chunk size')
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context('spawn')) as pool:
        for model in MODELS:
            parts=[(model,i,key) for i in range(0,REPS,CHUNK)]
            full=np.concatenate(list(pool.map(simulate,parts)))
            z=summary(model,full)
            d=pd.DataFrame(z)
            rows.extend(z)
            print(model,round(monotonic()-start,1),flush=True)
            print(d.loc[d.quantity=='res_sign',
                     ['reference','mean','mcse','sd','rms_se','reject']].to_string(index=False),flush=True)
    write_csv(p.d.OUT/'local_pair_simulation.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
