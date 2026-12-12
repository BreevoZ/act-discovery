"""Odd spin-1 component of a collinear bispectrum on finite cluster apertures.

This is a sky-map statistic and uses no interferometric visibilities. Signs are
for the positive-k transform. An isolated translated centrosymmetric profile
has a real bispectrum on the infinite plane at every frequency.
"""
from functools import lru_cache
import numpy as np
from scipy.special import jv
from .measure import R,ring_data,read_sample
from .fetch import DERIVED

K=np.array([1.5,2.,2.5,3.,3.5,4.,4.5,5.])
NPHI=48
MMAX=22


def taper(r,start=1.15,stop=1.85):
    return np.cos(.5*np.pi*np.clip((r-start)/(stop-start),0,1))**2


@lru_cache(maxsize=32)
def weights(k=tuple(K),mmax=MMAX,start=1.15,stop=1.85):
    q=np.unique(np.r_[k,2*np.array(k)])
    x=R*taper(R,start,stop)
    x/=x.sum()
    m=np.arange(mmax+1)
    # Jacobi–Anger expansion for exp(+i k r cos(phi-psi)).
    b=jv(m[:,None,None],q[None,:,None]*R)*x
    sky=R*(R>=1.6)
    sky/=sky.sum()
    b[0]-=b[0].sum(axis=1)[:,None]*sky
    return b,np.searchsorted(q,k),np.searchsorted(q,2*np.array(k))


def plane(c,k=tuple(K),start=1.15,stop=1.85,nphi=NPHI):
    """F(k,ψ)=integral W(y-bg) exp(i k·x) / integral W."""
    mm=c.shape[-1]-1
    assert 2*mm<nphi
    w,_,_=weights(k,mm,start,stop)
    pos=np.zeros((len(c),w.shape[1],nphi),complex)
    pos[:,:,0]=c[:,:,0].real@w[0].T
    for m in range(1,mm+1):
        z=c[:,:,m]@w[m].T
        pos[:,:,m]=.5*(1j**m)*z
        pos[:,:,-m]=.5*(1j**m)*z.conj()
    return np.fft.fft(pos,axis=-1)


def spin1(b):
    return 2*np.mean(b*np.exp(2j*np.pi*np.arange(b.shape[-1])/b.shape[-1]),axis=-1)


def product(f,k=tuple(K)):
    _,j,t=weights(k)
    return spin1((f[...,j,:]**2*f[...,t,:].conj()).imag)


def corrected(f,g,ok,k=tuple(K)):
    """Unbiased cubic noise correction conditional on independent zero-mean matched skies.

    g has shape (offset,host,wavenumber,angle). Leave target skies untouched.
    Treat finite control sampling and possible sky mismatch as systematics.
    """
    _,j,t=weights(k)
    x=f[...,j,:]
    y=f[...,t,:].conj()
    a=g[...,j,:].astype(complex)
    b=g[...,t,:].conj().astype(complex)
    den=ok.sum(axis=0)[:,None,None]
    avg=lambda v:np.sum(np.where(ok[:,:,None,None],v,0),axis=0)/den
    return spin1((x*x*y-y*avg(a*a)-2*x*avg(a*b)-avg(a*a*b)).imag)


def sky(independent=False):
    a=read_sample()
    old=np.load(DERIVED/('independent_positions.npz' if independent else 'offsets.npz'))
    assert np.array_equal(old['detuid'],a.DETUID)
    nfreq=weights()[0].shape[1]
    g=np.zeros((*old['ok'].shape,nfreq,NPHI),np.complex64)
    for j,(ra,dec,ok) in enumerate(zip(old['ra'],old['dec'],old['ok'])):
        for k in range(0,len(a),160):
            idx=k+np.where(ok[k:k+160])[0]
            if not len(idx):
                continue
            c=ring_data('y',ra[idx],dec[idx],a.theta.values[idx],maximum=MMAX)
            g[j,idx]=plane(c)
        if (j+1)%4==0:
            print(j+1,'of',len(g),'offsets',flush=True)
    np.savez(DERIVED/('independent_sky.npz' if independent else 'closure_sky.npz'),
             detuid=old['detuid'],g=g,ok=old['ok'],k=K)


if __name__=='__main__':
    sky()
