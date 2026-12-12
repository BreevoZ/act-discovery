"""V4b. Exact Gaussian covariance of a stack and its fitted geographic scores.

Build angular harmonics of region weights and the low-rank tilt correction.
Propagate a scalar field through these windows and form a real Gram matrix.
"""
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from time import monotonic
import argparse
import numpy as np
import pandas as pd
import ducc0
from .mark_window import modes
from .measure import sky_blocks
from .matched_rank import Contrast,add
from .balance import build
from .lensing import taper,loc,path
from .scale_fields import bands,beam,coefficients,MAXIMUM,FOLDER
from .matched_maps import table,load,COHORTS
from .matched_analysis import basic
from .bridge_measure import atomic

L=600
CHUNK=8192
ORDERS=['M','M_at_B','B_at_M']
SCENARIOS=['forecast','plus_red','coherent','low_band','modulated','independent']


def design(a,label):
    if label=='M':
        return Contrast(a,key='logM')
    if label not in ORDERS:
        raise ValueError('Unknown order')
    return build(a,'bcg' if label=='B_at_M' else 'logM')


def basis(a,d):
    """Returns net weights, index of region, nuisance weights, and final linear operator.

    For each raw cell store its sum of signed weighted map values. The other
    raw variables are the signed endpoint moments of the tilt constraints.
    """
    if isinstance(d,Contrast):
        w=d.w/d.norm
        blocks=d.block
        total=d.totals
        H=np.empty((len(blocks),0))
        r=np.zeros(len(blocks))
        P=np.empty((len(w),0))
    else:
        w=d.net
        blocks=d.blocks
        total=d.total
        H=d.adjust
        r=H@d.first.sum(axis=0)
        P=d.moments
    b=sky_blocks(a.ra.values,a.dec.values)
    g=np.searchsorted(blocks,b)
    g[~np.isin(b,blocks)]=0
    B=len(blocks)
    T=np.zeros((B+1,B+P.shape[1]))
    T[0,:B]=1.
    T[1:,:B]=np.eye(B)-(total-r)[:,None]
    T[1:,B:]=-H
    np.testing.assert_allclose(T[1:,:B].sum(axis=0),0.,atol=2.e-9)
    return w,g,P,T


def evaluate(w,g,P,T,data):
    u=add(g,w[:,None]*data,T.shape[0]-1)
    return T@np.vstack([u,P.T@data])


def independent(w,g,P,T,sd):
    """Exact propagation for heteroskedastic but independent marks."""
    B=T.shape[0]-1
    m=P*sd[:,None]
    v=w*sd
    J=np.zeros((T.shape[1],T.shape[1]))
    J[:B,:B]=np.diag(np.bincount(g,v*v,minlength=B))
    J[B:,B:]=m.T@m
    J[:B,B:]=add(g,v[:,None]*m,B)
    J[B:,:B]=J[:B,B:].T
    return T@J@T.T


def harmonic(w,g,P,T,where,scale,cap=L,workers=5):
    n=(cap+1)*(cap+2)//2
    B=T.shape[0]-1
    out=np.empty((T.shape[1],n),dtype=complex)
    locs=np.argsort(g,kind='stable')
    offsets=np.r_[0,np.bincount(g,minlength=B).cumsum()]
    def row(k):
        if k<B:
            ids=locs[offsets[k]:offsets[k+1]]
            ids=ids[w[ids]!=0.]
            q=w[ids]
        else:
            ids=np.flatnonzero(P[:,k-B])
            q=P[ids,k-B]
        if len(ids):
            out[k]=ducc0.sht.adjoint_synthesis_general(
                map=np.ascontiguousarray((q*scale[ids])[None,:]),spin=0,lmax=cap,
                loc=where[ids],epsilon=5.e-10,nthreads=1)[0]
        else:
            out[k]=0.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(row,range(len(out))))
    return out


def gram_covariance(G,T,diagonal,gram=None,chunk=CHUNK):
    """diag is a harmonic power times multiplicity (1 for m=0, 2 for m>0)."""
    if G.shape[1]!=len(diagonal) or np.min(diagonal)<0. or not np.isfinite(diagonal).all():
        raise ValueError('Need a finite nonnegative spectrum')
    A=np.zeros((len(G),len(G)))
    for i in range(0,len(diagonal),chunk):
        region=slice(i,i+chunk)
        s=diagonal[region]
        if not s.any():
            continue
        X=np.ascontiguousarray(G[:,region]*np.sqrt(s)).view(np.float64)
        H=X@X.T if gram is None else gram(X)
        if gram is not None and i==0:
            # Compare a block including tilt moments against CPU products on every run.
            idx=np.r_[0:min(len(G),16),max(16,len(G)-14):len(G)]
            check=X[idx]@X[idx].T
            np.testing.assert_allclose(check,H[idx[:,None],idx],rtol=1.e-10,
                                       atol=2.e-13*np.max(abs(check)))
        A+=H
    R=T@A@T.T
    return (R+R.T)*.5


def spectra():
    ell=np.arange(L+1)
    nl=np.loadtxt(path('baseline','noise'))[:L+1]
    np.testing.assert_array_equal(nl[:,0],ell)
    sky=nl[:,1]
    f=(beam(ell)*taper('long'))**2
    h=(beam(ell)*bands()[0,:L+1])**2
    smooth=1.5e-7/(1.+(ell/200.)**2)
    return dict(forecast=f*sky,plus_red=f*(sky+smooth),
                coherent=f*sky*(100./np.maximum(ell,1.))**4,
                low_band=h*(sky+smooth),
                modulated=f*(sky+smooth))


def calculate(a,data,where,coeff,label,gram):
    d=design(a,label)
    measured=d.evaluate(pd.DataFrame(dict(k=data)))
    w,g,P,T=basis(a,d)
    check=np.r_[measured.mean,measured.scores[:,0]]
    direct=evaluate(w,g,P,T,data[:,None])[:,0]
    np.testing.assert_allclose(direct,check,atol=1.e-13)
    ell,mult=modes(L)
    B=len(measured.block)
    G=harmonic(w,g,P,T,where,np.ones(len(a)))
    transform=T@(G.conj()@(coeff*mult)).real
    err=np.max(abs(transform-check))
    np.testing.assert_allclose(transform,check,atol=5.e-11)
    net=G[:B].sum(axis=0)
    sky_window=np.bincount(ell,weights=mult*(np.abs(net)**2))
    power=spectra()
    result=dict(blocks=measured.block,empirical=check,window=sky_window,W2=w@w,
                transform_error=err)
    for key,s in power.items():
        if key=='modulated':
            del G
            dec=np.sin(np.deg2rad(a.dec.values))
            modulation=np.exp(1.2*(dec-np.median(dec)))
            G=harmonic(w,g,P,T,where,modulation)
        Q=gram_covariance(G,T,s[ell]*mult,gram)
        result[key]=Q
        if key!='modulated':
            np.testing.assert_allclose(Q[0,0],s@sky_window,rtol=2.e-12)
    del G
    pixvar=power['plus_red']@((2.*np.arange(L+1)+1.)/(4*np.pi))
    result['independent']=independent(w,g,P,T,np.full(len(w),np.sqrt(pixvar)))
    return result


def run(use_gpu,names):
    FOLDER.mkdir(exist_ok=True)
    ell,alm=coefficients('baseline',L)
    modes_l,mult=modes(L)
    np.testing.assert_equal(ell,modes_l)
    coeff=alm*taper('long')[ell]
    start=monotonic()
    if use_gpu:
        from .gpu_gram import gpu_gram
        context=gpu_gram(520,2*CHUNK)
    else:
        context=nullcontext()
    with context as gram:
        for name in names:
            a,data=load(name,keys=['baseline'])
            k=basic(a)
            q=a[k].reset_index(drop=True)
            y=data['baseline_long_beam'][k]
            where=loc(q.ra.values,q.dec.values)
            for label in ORDERS:
                val=calculate(q,y,where,coeff,label,gram)
                s=np.sqrt(val['plus_red'][0,0])
                print(name,label,len(val['blocks']),'err %.2g'%val['transform_error'],
                      'SE %.4g'%s,round(monotonic()-start,1),flush=True)
                atomic(FOLDER/f'cov_{name}_{label}.npz',**val)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--gpu',action='store_true')
    parser.add_argument('cohorts',nargs='*')
    opt=parser.parse_args()
    names=opt.cohorts or COHORTS
    assert set(names)<=set(COHORTS)
    run(opt.gpu,names)
