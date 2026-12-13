"""Z16a. Marked Poisson clusters with measurement, selection and mixture controls."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import pair_fit as f,pair_reference as r
from .compact import signature,write_csv

g=f.g
MODELS=['independent','doublets','triplets','mixture','four','detection']
REFS=['regional','unit','angles']
REPS=384
SEED=614626
REGIONS=32
SPAN=60.
BDR=6.
NPER=165.
NRAND=215.
CHUNK=16
BASE=r.BASE/'poisson32'


def children(rng,counts,size,depth):
    """Homogeneous generative process on a square enlarged by the offspring radius."""
    buff=BDR
    width=SPAN+2.*buff
    n=rng.poisson(counts*width**2/(SPAN**2*size))
    k=n.sum()
    region=np.repeat(np.arange(len(counts)),n)
    xy=rng.uniform(-buff,SPAN+buff,(k,1,2))
    theta=rng.uniform(0.,2.*np.pi,(k,size))
    width=1.85
    # Truncated isotropic Gaussian angular offsets.
    radius=width*np.sqrt(-2.*np.log1p(-rng.random((k,size))*(1-np.exp(-.5*(buff/width)**2))))
    pos=xy+np.stack([np.cos(theta),np.sin(theta)],axis=2)*radius[:,:,None]
    center=rng.uniform(1150.,13150.,(k,1))
    latent=rng.integers(2,size=(k,1))
    noise=rng.normal(size=(k,size))
    v=center+np.clip((470.-280.*latent)*noise,-950.,950.)
    y=.4*(latent-.5)+.16*(center-7150.)/6000.+rng.normal(0.,.3,(k,1))
    y=y+rng.normal(0.,.52,(k,size))
    if size==4:
        # Two pairs parallel in the local sky plane and separated in v.
        angle=rng.uniform(0.,np.pi,(k,1))
        unit=np.c_[np.cos(angle),np.sin(angle)]
        across=np.column_stack([-unit[:,1],unit[:,0]])
        pos=xy+unit[:,None,:]*np.array([-2.,-2.,2.,2.])[None,:,None]
        pos+=across[:,None,:]*np.array([-.99,.99,-.99,.99])[None,:,None]
        v=center+np.array([-775.,-775.,775.,775.])+np.clip(noise*90.,-200.,200.)
        y+=.85
    ok=((pos>=0.)&(pos<SPAN)).all(axis=2)
    if depth:
        ok&=rng.random(v.shape)<np.where(pos[:,:,0]<SPAN*.5,1.,.37)
    return np.column_stack([np.broadcast_to(region[:,None],ok.shape)[ok],pos[ok],v[ok],y[ok]])


def sample(rng,model,n=REGIONS):
    if model not in MODELS or n%4:
        raise ValueError('simulation model')
    frac=dict(independent=0.,doublets=.8,triplets=.65,mixture=.5,four=.14,detection=1.)[model]
    if model=='mixture':
        frac=np.where(np.arange(n)%4<2,.95,.05)
    size=4 if model=='four' else 3 if model=='triplets' else 2
    depth=model=='detection'
    per=NPER*np.ones(n)/(0.685 if depth else 1.)
    a=np.vstack([children(rng,per*(1.-frac),1,depth),children(rng,per*frac,size,depth)])
    b=a[:,0].astype(int)
    p=r.d.q.points(2.*b+a[:,1]/60.,(a[:,2]-SPAN/2.)/60.)
    # Synthetic patches are independent. Use valid distinct equatorial labels.
    return f.prepare(p,a[:,3],a[:,4],15000+b,0.,nb=g.DEFAULT)


def random_reference(rng,a,depth):
    z=[]
    counts=a.hist[:,0].sum(axis=1)
    for i,n in enumerate(counts):
        pos=rng.uniform(0.,SPAN,(rng.poisson(NRAND),2))
        x=r.d.q.points(2.*i+pos[:,0]/60.,(pos[:,1]-SPAN/2.)/60.)
        v=np.where(pos[:,0]>=SPAN*.5,.37,1.) if depth else np.ones(len(x))
        w=np.c_[v*n/v.sum(),np.ones(len(x))]
        z.append(g.Edges.make(x,g.DEFAULT).accumulate(w))
    refs={}
    for j,name in enumerate(REFS[:2]):
        refs[name]=f.Angular(a.sky.block,np.stack([t['pairs'][j] for t in z]),
                np.stack([t['angular'][j] for t in z]),np.array([t['count'][j+2] for t in z]))
    refs['angles']=a.sky
    return refs


def draw(model,index):
    rng=np.random.default_rng([SEED,MODELS.index(model),index])
    a=sample(rng,model)
    ref=random_reference(rng,a,model=='detection')
    # Region modulo four assigns equal representation of each mixture component.
    fold=np.arange(REGIONS)%2
    estimates=f.fit(a,fold,0,ref,k=g.DEFAULT)
    def value(e):
        t=e.subset(f.CORE)
        cov,n,df=f.cm.covariance(t)
        if n!=REGIONS or df!=REGIONS-1:
            raise ValueError('region collision')
        np.testing.assert_allclose(cov,t.score.T@t.score*n/(n-1),atol=1.e-16)
        return np.stack([t.value,np.sqrt(np.diag(cov))])
    return np.stack([value(estimates[k]) for k in REFS])


def simulate(chunk):
    model,start,version=chunk
    path=BASE/f'{model}_{start:03d}.npz'
    key=signature(version,model,start,CHUNK)
    def build():
        return dict(values=np.stack([draw(model,j) for j in range(start,start+CHUNK)]))
    out=r.cached(path,key,build)['values']
    if (out.shape!=(CHUNK,len(REFS),2,len(f.CORE)) or not np.isfinite(out).all()
        or np.any(out[:,:,1,:]<=0.)):
        raise ValueError('bad simulation')
    return out


def summary(model,z):
    rows=[]
    critical=student.ppf(.975,REGIONS-1)
    for j,ref in enumerate(REFS):
        for i,name in enumerate(f.CORE):
            x,s=z[:,j,0,i],z[:,j,1,i]
            t=x/s
            rows.append(dict(model=model,reference=ref,quantity=name,draws=len(x),seed=SEED,
                regions=REGIONS,mean=x.mean(),mcse=x.std(ddof=1)/np.sqrt(len(x)),sd=x.std(ddof=1),
                rms_se=np.sqrt(np.mean(s*s)),mean_se=s.mean(),t_mean=t.mean(),t_sd=t.std(ddof=1),
                t025=np.quantile(t,.025),t975=np.quantile(t,.975),reject=np.mean(abs(t)>critical),
                low_reject=np.mean(t<-critical),high_reject=np.mean(t>critical)))
    return rows


def run():
    start=monotonic()
    key=signature(Path(__file__),Path(f.__file__),Path(f.m.__file__),r.version())
    rows=[]
    if REPS%CHUNK:
        raise ValueError('chunk size')
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context('spawn')) as pool:
        for model in MODELS:
            parts=[(model,j,key) for j in range(0,REPS,CHUNK)]
            t=np.concatenate(list(pool.map(simulate,parts)))
            a=summary(model,t)
            rows.extend(a)
            d=pd.DataFrame(a)
            print(model,round(monotonic()-start,1))
            print(d.loc[(d.reference=='regional')&d.quantity.isin(['sign','res_sign','res_pressure']),
                        ['quantity','mean','mcse','sd','rms_se','reject']].to_string(index=False),flush=True)
    write_csv(r.d.OUT/'pair_simulation.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
