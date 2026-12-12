"""W2c. Exact covariance for random assignment of redshift/weight marks at fixed angles."""
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import argparse
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .conditional_data import TRACERS,FOLDER,OUT,population,spectra
from .conditional_counts import optical,xyz,ARCMIN,atomic
from .conditional_analysis import design
from .lrg_catalog import I64,F64,compile_local
from .scale_mock import root,tail

I32=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
DRAWS=384
SEED=381519
THREADS=5


@lru_cache(maxsize=1)
def implementation():
    i=ct.c_int
    f=compile_local('mark_sweep').sweep
    f.argtypes=[i,i,i,i,F64,F64,F64,F64,I64,F64,I32,ct.c_double,ct.c_double,F64,F64,F64]
    f.restype=ct.c_int
    return f


def events(z,redshift,w):
    """Sorted redshift indices and jumps of the centered signal minus reference mark."""
    if not (np.all(np.diff(redshift)>=0.) and np.all(w>0.)):
        raise ValueError('Require nondecreasing spectra and positive weights')
    dx=(1.+z[:,None])*np.array([.01,.05,.065])
    low=np.searchsorted(redshift,z[:,None]-dx[:,::-1],side='right')
    high=np.searchsorted(redshift,z[:,None]+dx)
    edge=np.column_stack([np.zeros(len(z),dtype=int),low,high])
    c=np.r_[0.,np.cumsum(w)]
    a=c[low[:,2]]-c[low[:,1]]+c[high[:,1]]-c[high[:,0]]
    r=c[low[:,0]]+(c[-1]-c[high[:,2]])
    v=np.divide(a,a+r,out=np.zeros_like(a),where=(a+r)>0.)
    # Stop an interval by undoing its initial jump at the first mark beyond it.
    steps=np.column_stack([-v,v,1.-v,v-1.,1.-v,v-1.,-v])
    mean=(steps*(c[-1]-c[edge])).sum(axis=1)/c[-1]
    if np.max(abs(mean))>1.e-13:
        raise ValueError('Nonzero row integral')
    return edge,steps


def exact(target,tracer,coeff,perm,lo=8.,hi=30.):
    """The rows of tracer are sorted by redshift. perm[k,b] is angle assigned to mark k."""
    n=len(tracer)
    q=len(target)
    p=coeff.shape[1]
    assert coeff.shape==(q,p) and perm.shape[0]==n and p>=1 and 2<=n<=2**31-1
    assert target.shape==(q,4) and tracer.shape==(n,5) and np.isfinite(coeff).all()
    w=tracer[:,4]
    edge,steps=events(target[:,3],tracer[:,3],w)
    draws=perm.shape[1]
    res=np.zeros((draws+1,p))
    cov=np.zeros((p,p))
    stats=np.zeros(2)
    def f(dx):
        return np.ascontiguousarray(dx,float)
    inner,outer=2.*np.sin(.5*ARCMIN*np.array([lo,hi]))
    k=implementation()(q,n,p,draws,f(target[:,:3]),f(tracer[:,:3]),f(coeff),f(w),
                       np.ascontiguousarray(edge,np.int64),f(steps),np.ascontiguousarray(perm,np.int32),
                       inner,outer,res,cov,stats)
    if k or not np.isfinite(res).all() or not np.isfinite(cov).all():
        raise RuntimeError('Sweep failed')
    return res,cov,stats


def chunks(regions,labels):
    j=np.argsort(regions,kind='stable')
    lo=np.searchsorted(regions[j],labels)
    hi=np.searchsorted(regions[j],labels,side='right')
    return [j[a:b] for a,b in zip(lo,hi)]


def assemble(q,c,d,seed,draws=DRAWS,workers=THREADS):
    X=np.column_stack([xyz(q.ra.values,q.dec.values),q.z.values])
    Y=np.column_stack([xyz(c.ra.values,c.dec.values),c.z.values,c.w.values])
    coeff=np.column_stack([d.net,d.moments])
    items=chunks(q.region.values,d.blocks)
    marks=chunks(c.region.values,d.blocks)
    implementation()
    def task(g):
        i,j=items[g],marks[g]
        i=i[d.degree[i]>0.]
        j=j[np.argsort(Y[j,3],kind='stable')]
        rng=np.random.default_rng([seed,int(d.blocks[g])])
        base=np.broadcast_to(np.arange(len(j),dtype=np.int32),(draws,len(j)))
        perm=rng.permuted(base,axis=1).T
        return exact(X[i],Y[j],coeff[i],perm)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        raw=list(pool.map(task,range(len(items))))
    S,V,info=[np.stack(x) for x in zip(*raw)]
    C=np.column_stack([d.adjust@d.first.sum(axis=0)-d.total,-d.adjust])
    return S,V,info,C


def propagate(S,V,C):
    """A centered numerator and calibrated region scores from independent cell sweeps."""
    G=len(V)
    aggregate=S.sum(axis=0)
    scores=S[:,:,0].T+aggregate@C.T
    np.testing.assert_allclose(scores.sum(axis=1),0.,atol=1.e-10)
    var=V.sum(axis=0)
    M=V[:,0,:]@C.T
    full=np.empty((G+1,G+1))
    full[0,0]=var[0,0]
    full[1:,0]=full[0,1:]=V[:,0,0]+C@var[:,0]
    full[1:,1:]=np.diag(V[:,0,0])+M+M.T+C@var@C.T
    return aggregate[:,0],scores,full


def run(resume=False):
    a=optical()
    start=monotonic()
    results=[]
    summary=pd.read_csv(OUT/'conditional_primary.csv').set_index('survey')
    check=pd.read_csv(OUT/'conditional_scores.csv')
    for v,t in enumerate(TRACERS):
        f=FOLDER/f'sweep_{t}.npz'
        if resume and f.exists():
            with np.load(f) as z:
                S,V,C,info,blocks=[z[k] for k in ['S','V','C','info','blocks']]
                assert z['seed']==SEED+v and S.shape[1]==1+DRAWS
        else:
            q,c=population(a,t,spectra(t))
            d=design(q)
            print(t,'design',round(monotonic()-start,1),flush=True)
            S,V,info,C=assemble(q,c,d,SEED+v)
            blocks=d.blocks
            del q,c,d
        m,s,H=propagate(S,V,C)
        G=len(V)
        lng=check[check.survey==t].set_index('block').loc[blocks,'score'].values
        error=max(abs(lng-s[0]))
        np.testing.assert_allclose(lng,s[0],atol=1.e-10)
        np.testing.assert_allclose(summary.loc[t,'value'],m[0],atol=1.e-10)
        sig=np.sqrt(H[0,0])
        emp=np.sqrt(np.sum(s**2,axis=1)*G/(G-1))
        simulated=m[1:]/emp[1:]
        cut=student.ppf(.975,G-1)
        row=dict(survey=t,blocks=G,draws=DRAWS,seed=SEED+v,neighbors=info[:,0].sum(),
                 events=info[:,1].sum(),permutation_se=sig,observed_se=emp[0],
                 ratio=emp[0]/sig,rms_score_se=np.sqrt(H[1:,1:].trace()*G/(G-1)),
                 gaussian_size=tail(root(H),cut),sim_size=(abs(simulated)>cut).mean(),
                 sim_se=m[1:].std(ddof=1),sim_bias=np.mean(m[1:]),max_error=error)
        results.append(row)
        print(t,'sweep',round(monotonic()-start,1),row['ratio'],row['sim_size'],flush=True)
        atomic(f,S=S,V=V,C=C,H=H,info=info,blocks=blocks,seed=SEED+v)
        del S,V
    pd.DataFrame(results).to_csv(OUT/'conditional_sweep.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--resume',action='store_true')
    run(p.parse_args().resume)
