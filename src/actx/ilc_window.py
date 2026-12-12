"""Z3a. Prewhiten before source masking. A matched-mask test of conditional CMB bounds."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from scipy import fft,ndimage
from .ilc_cov import BASE,NB,BANDS,read,operators,taper,strips,validity,transform,band_grid,FOLDER,atomic
from .ilc_cmb import amplitude,OUT
from .ilc_gram import restrictions

DRAWS=3
MODES=['raw','whitened']


@lru_cache(maxsize=20)
def inverse(n,dec):
    a=np.cos(np.deg2rad(dec))
    ky=4.*np.sin(np.pi*fft.fftfreq(n))**2
    kx=4.*np.sin(np.pi*fft.rfftfreq(n))**2/a**2
    d=ky[:,None]+kx[None,:]
    # Only tabulate ell above 2000. Set a fixed floor to avoid DC or low-ell instability.
    return 1./np.maximum(d.ravel(),.01)


def laplace(v,dec):
    a=np.cos(np.deg2rad(dec))
    def curve(axis):
        return 2.*v-np.roll(v,1,axis=axis)-np.roll(v,-1,axis=axis)
    return curve(-2)+curve(-1)/a**2


def prewhiten(v,w,dec):
    if w[0].any() or w[-1].any() or w[:,0].any() or w[:,-1].any():
        raise ValueError('Stencil must not wrap')
    return transform(laplace(v,dec),w)*inverse(len(w),dec)


def pair_cov(v,w,dec):
    """In column order B,T,Y. No power estimation needed outside the signal bands."""
    n=len(w)
    index,weight=operators(n,dec)
    region=index%(NB+1)
    t=np.empty((2,NB,len(v),len(v)))
    for j,u in enumerate([transform(v,w),prewhiten(v,w,dec)]):
        for a in range(len(v)):
            for b in range(a+1):
                dot=(u[a].real*u[b].real+u[a].imag*u[b].imag)*weight
                t[j,:,a,b]=t[j,:,b,a]=np.bincount(region,weights=dot,minlength=NB+1)[:NB]
    return t


def work(seed,n,dec,w):
    rng=np.random.default_rng(seed)
    side=2*n
    low=band_grid(side,dec)[0]<2000.
    op=amplitude(side,dec)
    t=slice(n//2,n+n//2)
    simulated=[]
    for _ in range(DRAWS):
        z=fft.rfft2(rng.standard_normal((side,side)),workers=1)*op
        u=fft.irfft2(np.stack([z,z*low]),workers=1)[:,t,t]
        v=pair_cov(u,w,dec)
        simulated.append(np.diagonal(v,axis1=-2,axis2=-1))
    return np.stack(simulated)


def simulate(workers=4):
    d=read('mask')
    out=np.zeros((len(d['x']),2,NB,3,3))
    syn=np.zeros((len(out),DRAWS,2,NB,2))
    weight=np.zeros(len(out))
    start=monotonic()
    with strips() as (_,sky,u,masks):
        def chart(k):
            i,j,dec=d['x'][k],d['y'][k],d['dec'][k]
            x=slice(i,i+BASE)
            y=slice(j,j+BASE)
            valid=validity(masks,y,x,True)
            clear=ndimage.binary_erosion(valid)
            w=taper(clear)
            weight[k]=(w*w).sum()
            v=np.stack([np.asarray(sky[l][y,x],float)*u[l] for l in [0,2,1]])
            out[k]=pair_cov(v,w,dec)
            syn[k]=work(526120+k,BASE,dec,w)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for k,_ in enumerate(pool.map(chart,range(len(out)))):
                if k%50==0:
                    print(k,len(out),round(monotonic()-start,2),flush=True)
    assert np.isfinite(syn).all() and np.isfinite(out).all() and (weight>0.).all()
    atomic(FOLDER/'ilc_window.npz',bands=BANDS,weight=weight,cov=out,sim=syn)
    return weight,out,syn


def values(weight,cov,sim):
    t=np.average(cov,weights=weight,axis=0)
    ref=np.average(sim,weights=weight,axis=0)
    for i,name in enumerate(MODES):
        for k,l in enumerate(BANDS):
            if not 2000.<l<8500.:
                continue
            V=t[i,k]
            o=ref[:,i,k]
            P,low=o.mean(axis=0)
            cap,z,interval=restrictions(V,{0:(.8,1.2),1:(.8,1.2)},2)
            lo,hi=interval(P)
            _,hi20=interval(.2*P)
            p,g=np.linalg.solve(V[1:,1:],V[1:,0])[::-1]
            yield dict(method=name,ell=l,B=V[0,0],Y=V[2,2],T=V[1,1],p=p,q=(1.-g)/p,gamma=g,
                       sky=P,mc_se=o[:,0].std(ddof=1)/np.sqrt(len(o)),
                       large_scale=low,large_fraction=low/P,
                       zero_fraction=z/P,minimum=lo,maximum=hi,max_low_power=hi20)


if __name__=='__main__':
    a=pd.DataFrame(values(*simulate()))
    print(a[a.ell.isin([2750.,3750.,4750.])].round(5).to_string(index=False))
    a.to_csv(OUT/'ilc_window.csv',index=False,float_format='%.12g')

