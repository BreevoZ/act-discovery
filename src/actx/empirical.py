"""Apply the two empirical X-ray radial response kernels to exposure-corrected counts."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from .fetch import DERIVED
from .aperture import H,NR,basis
from .photons import measurement,centers,read,FWHM
from .measure import read_sample
from .psf_response import GRID,THETA,quadrature

EDGES=np.r_[np.linspace(0,H,NR+1),1.45,1.6,1.8,2.]
MODELS=['catalog','bright']
SPLITS=128


@lru_cache(maxsize=1)
def filters():
    d=np.load(DERIVED/'psf_kernels.npz')
    assert np.array_equal(d['grid'],GRID) and np.array_equal(d['theta'],THETA)
    return np.stack([d[k] for k in MODELS],axis=2)


def radial_profile(theta):
    # The empirical beam replaces only the second derivative contribution.
    kk=filters()
    j=np.clip(np.searchsorted(THETA,theta)-1,0,len(THETA)-2)
    f=(theta-THETA[j])/(THETA[j+1]-THETA[j])
    return kk[j]*(1-f)+kk[j+1]*f


@lru_cache(maxsize=1)
def ranges():
    out=[]
    for a,b in zip(EDGES[:-1],EDGES[1:]):
        r,wt=quadrature(a,b,120)
        mat=basis(r,0*r,a,b)
        mat[:,3:]=0
        out.append((r,mat.T*(2*np.pi*r*wt)))
    return out


def interp(r,profile):
    return np.column_stack([np.interp(r,GRID,q) for q in profile.T])


def target(profile):
    nums=[mat@interp(r,profile) for r,mat in ranges()]
    sky=np.sum(nums,axis=0)[0]/(np.pi*(2.**2-1.6**2))
    for k,(r,mat) in enumerate(ranges()):
        if np.min(r)>=1.6:
            nums[k]-=mat.sum(axis=1)[:,None]*sky
    return nums,sky


def beam_weights(z,area,visible,theta):
    """Return beam contributions to RX for the full masked count image."""
    profile=radial_profile(theta)
    aim,sky=target(profile)
    z,area,visible=(x.ravel() for x in (z,area,visible))
    r=abs(z)
    use=np.flatnonzero((r<2)&visible)
    bins=np.searchsorted(EDGES,r[use],side='right')-1
    covered=np.bincount(bins,weights=area[use],minlength=len(EDGES)-1)/(np.pi*np.diff(EDGES**2))
    if covered.min()<.5:
        return None
    k=interp(r[use],profile)-(r[use,None]>=1.6)*sky
    angle=np.angle(z[use])
    for j,(a,b) in enumerate(zip(EDGES[:-1],EDGES[1:])):
        q=np.flatnonzero(bins==j)
        ids=use[q]
        mat=basis(r[ids],angle[q],a,b)
        bt=mat.T*area[ids]
        gram=bt@mat
        if np.linalg.cond(gram)>1.e10:
            return None
        k[q]+=mat@np.linalg.solve(gram,aim[j]-bt@k[q])
    np.testing.assert_allclose(area[use]@k,0,atol=1.e-10)
    return use,k


def split_values(i,n,x,u,splits=SPLITS):
    """Poisson thinning at the photon level, reused as a numerical check on self-pair removal."""
    rng=np.random.default_rng(439001+i)
    signs=2*rng.integers(2,size=(splits,int(n.sum())),dtype=np.int8)-1
    X,R=n@x,n@u
    ds=signs.astype(float)@np.repeat(np.column_stack([x.real,x.imag,u]),n.astype(int),axis=0)
    dx=ds[:,0]+1j*ds[:,1]
    return abs(X)**2-abs(dx)**2, R*X.conj()-ds[:,2]*dx.conj()


def worker(item):
    i,b=item
    meta,(idx,k,z,area,n,e,vis)=measurement(i,b,return_pixels=True)
    scale=b.EXP/b.CTS500
    hit=n.flat[idx]>0
    ids=idx[hit]
    nk=n.flat[ids].astype(int)
    kernel=k[hit]*(scale/e.flat[ids].astype(float))[:,None]
    x=kernel[:,0]+1j*kernel[:,1]
    u=kernel[:,2]+(.5/(FWHM*b.theta))**2*kernel[:,3]
    A,B=split_values(i,nk,x,u)
    beam=beam_weights(z,area,vis,b.theta)
    row=dict(index=i,DETUID=b.DETUID,valid=beam is not None)
    if beam is not None:
        ix,v=beam
        inward=np.searchsorted(ix,ids)
        assert np.array_equal(ix[inward],ids)
        num=n.flat[ix].astype(float)
        c=v*(scale/e.flat[ix].astype(float))[:,None]
        total=num@c
        self_term=(nk*x.conj())@c[inward]
        for j,label in enumerate(MODELS):
            row[label+'_u']=total[j]
            row[label+'_br']=self_term[j].real
            row[label+'_bi']=self_term[j].imag
    return row,A,B


def main():
    a=read_sample()
    d=read(a)
    b=centers(a)
    ok=d.reason=='ok'
    with ProcessPoolExecutor(max_workers=5) as pool:
        results=list(pool.map(worker,b.loc[ok].iterrows(),chunksize=6))
    rows,A,B=zip(*results)
    out=pd.DataFrame(rows)
    assert np.array_equal(out.DETUID,a.loc[ok].DETUID)
    out.to_csv(DERIVED/'empirical.csv',index=False)
    np.savez(DERIVED/'photon_splits.npz',detuid=np.array(out.DETUID,dtype=str),A=A,B=B)
    print('Empirical response available',out.valid.sum(),'of',len(out))


if __name__=='__main__':
    main()
