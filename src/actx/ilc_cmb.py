"""Z3a. Project fiducial lensed blackbody power into the same tapered chart spectra."""
import tarfile
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from scipy import fft
from .fetch import raw
from .geometry import ARCMIN
from .ilc_cov import (read,strips,validity,taper,transform,operators,band_grid,FOLDER,BASE,
                      BANDS,DELTA,NB,WIDTH,atomic)
from .velocity_data import OUT

SIGMA=1.6*ARCMIN/np.sqrt(8.*np.log(2.))
DRAWS=6


@lru_cache(maxsize=1)
def cmb():
    """Load numeric columns in memory. Never expand the archive to the file system."""
    with tarfile.open(raw('pact'),'r:gz') as f:
        e=f.getmember('pact_lcdm_best_fits/cmb.dat')
        assert e.isfile() and 0<e.size<6_000_000
        t=np.loadtxt(f.extractfile(e))
    assert t.shape==(8998,10) and np.isfinite(t).all() and (t[:,1]>0.).all()
    np.testing.assert_equal(t[:,0],np.arange(2,9000))
    return t[:,:2].copy()


def sky_power(ell):
    t=cmb()
    return 2*np.pi*np.interp(ell,t[:,0],t[:,1],left=0.,right=0.)*np.exp(
        -SIGMA**2*ell*(ell+1.))/np.maximum(ell*(ell+1.),1.)


@lru_cache(maxsize=12)
def amplitude(n,dec):
    l,_=band_grid(n,dec)
    return np.sqrt(sky_power(l)/(DELTA**2*np.cos(np.deg2rad(dec))))


def synthesize(rng,n,dec,large):
    if (large-n)%2 or large<n:
        raise ValueError('Invalid padding')
    s=(large-n)//2
    t=fft.rfft2(rng.normal(size=(large,large)),workers=1)
    t*=amplitude(large,dec)
    return fft.irfft2(t,s=(large,large),workers=1)[s:s+n,s:s+n]


def energy(v,w,dec):
    n=len(w)
    index,weight=operators(n,dec)
    c=transform(v[None],w)[0]
    p=np.bincount(index,weights=(c.real**2+c.imag**2)*weight,minlength=2*(NB+1))
    return p.reshape(2,-1)[:,:NB].sum(axis=0)


def isotropic():
    k=np.arange(2,9000)
    mode=(2.*k+1.)/(4.*np.pi)*sky_power(k)
    return np.bincount(k//WIDTH,weights=mode,minlength=NB)


def simulation(workers=5):
    start=monotonic()
    cmb()
    a,b=read(),read('mask')
    idx={(j,i):k for k,(j,i) in enumerate(zip(b['y'],b['x']))}
    primary=np.zeros((len(a['y']),DRAWS,NB))
    mask=np.zeros((len(b['y']),DRAWS,NB))
    with strips() as (_,__,___,masks):
        def work(k):
            j,i=a['y'][k],a['x'][k]
            dec=a['dec'][k]
            ix=slice(i,i+BASE)
            iy=slice(j,j+BASE)
            w=taper(validity(masks,iy,ix,False))
            np.testing.assert_allclose((w*w).sum(),a['weight'][k])
            t=idx.get((j,i))
            if t is not None:
                h=taper(validity(masks,iy,ix,True))
                np.testing.assert_allclose((h*h).sum(),b['weight'][t])
            rng=np.random.default_rng(280713+k)
            for r in range(DRAWS):
                v=synthesize(rng,BASE,dec,2*BASE)
                primary[k,r]=energy(v,w,dec)
                if t is not None:
                    mask[t,r]=energy(v,h,dec)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for j,_ in enumerate(pool.map(work,range(len(primary)))):
                if j%50==0:
                    print(j,len(primary),round(monotonic()-start,2),flush=True)
    atomic(FOLDER/'ilc_cmb.npz',primary=primary,mask=mask,bands=BANDS)
    return primary,mask


def projected(x,weights):
    return np.tensordot(weights/weights.sum(),x,axes=1)


def main():
    a,b=simulation()
    out=[]
    ref=isotropic()
    for name,values in [('primary',a),('mask',b)]:
        d=read(name)
        p=projected(values,d['weight'])
        v=np.average(d['power'][...,0,0].sum(axis=1),axis=0,weights=d['weight'])
        assert (values>0.).all()
        for j,l in enumerate(BANDS):
            y=p[:,j]
            out.append(dict(setup=name,ell=l,sky=ref[j],power=y.mean(),mc_se=y.std(ddof=1)/np.sqrt(len(y)),
                            B=v[j],fraction=y.mean()/v[j],tiles=len(values),draws=len(y)))
    frame=pd.DataFrame(out)
    frame.to_csv(OUT/'ilc_cmb.csv',index=False,float_format='%.12g')
    print(frame.iloc[:17].round(6).to_string(index=False))


if __name__=='__main__':
    main()

