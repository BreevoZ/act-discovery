"""V4. Beam-aware bands and spherical annulus averages in two ACT fields."""
import argparse
import hashlib
from time import monotonic
import numpy as np
import pandas as pd
from .matched_maps import table,COHORTS
from .matched_analysis import basic
from .angular_fields import MAXIMUM,PRESSURE,VARIANTS,coefficients
from .lensing import taper,loc,synth
from .geometry import ARCMIN
from .sky_basis import BEAM
from .fetch import DERIVED
from .bridge_measure import atomic

STEPS=[(40,100),(150,230),(350,600),(800,1000),(1300,1500),(1900,2300)]
EDGES=np.array([0.,4.,8.,12.,18.,24.,32.,45.,60.,80.,105.,135.,175.,230.])
BINS=[f'band{i}' for i in range(5)]
FOLDER=DERIVED/'scales'
KEYS=['baseline','cib4','polonly','tonly','curl','diff_f150_f090','cibdeproj','y4','triple','tsznull','cib','cib2']
PROFILES=['baseline','cib4','curl','polonly','tsznull','y4']
NATIVE_EDGES=np.array([0.,1.5,3.,5.,8.,12.,16.5])


def samples():
    a=[]
    for name in COHORTS:
        q=table(name)
        a.append(q[basic(q)].assign(cohort=name))
    u=pd.concat(a,ignore_index=True)
    assert u.id.is_unique
    return u


def beam(ell,sigma=BEAM):
    return np.exp(-.5*ell*(ell+1.)*(sigma*ARCMIN)**2)


def bands():
    ell=np.arange(MAXIMUM+1,dtype=float)
    steps=np.array([.5*(1.-np.cos(np.pi*np.clip((ell-a)/(b-a),0.,1.))) for a,b in STEPS])
    out=steps[:-1]-steps[1:]
    g=taper('long')
    np.testing.assert_allclose(out[:2].sum(axis=0)[:len(g)],g,atol=1.e-14)
    assert not out[:2,len(g):].any()
    return out


def beam_response(filters,sigma=BEAM):
    ell=np.arange(filters.shape[-1])
    return filters@((2.*ell+1.)*beam(ell,sigma)/(4*np.pi))


def annulus(edges=EDGES,cap=MAXIMUM):
    """Mean P_L in each spherical annulus. Integrate the polynomial in mu=cos(theta)."""
    if not (np.diff(edges)>0.).all() or edges[0]<0. or cap<1:
        raise ValueError('Invalid angular edges or multipoles')
    # Long double prevents cancellation for thin annuli at the pole.
    mu=np.cos(edges.astype(np.longdouble)*ARCMIN)
    p=np.ones((cap+2,len(mu)),dtype=np.longdouble)
    p[1]=mu
    for l in range(1,cap+1):
        p[l+1]=((2*l+1)*mu*p[l]-l*p[l-1])/(l+1)
    anti=p[:cap+1].copy()
    anti[0]=mu
    anti[1:]=(p[2:]-p[:-2])/(2*np.arange(1,cap+1)[:,None]+1.)
    return np.asarray(np.diff(anti,axis=1).T/np.diff(mu)[:,None],dtype=float)


def kernels(key):
    G=bands()
    values=dict(zip(BINS,G))
    if key in PROFILES:
        for sc,mask in [('full',G.sum(axis=0)),('long',G[:2].sum(axis=0))]:
            for i,row in enumerate(annulus()):
                values[sc+str(i)]=row*mask
    return values


def fingerprint(key,ell,b,windows):
    dig=hashlib.sha256()
    for x in [ell,b,np.stack(list(windows.values()))]:
        dig.update(np.ascontiguousarray(x).view(np.uint8))
    dig.update((key+','.join(windows)).encode())
    return dig.hexdigest()


def measured(where,ell,b,k):
    n=np.flatnonzero(k)
    cap=min(len(k)-1,n[-1]+1)
    use=ell<=cap
    return synth(b[use]*k[ell[use]],where,cap)


def run(keys,resume):
    FOLDER.mkdir(exist_ok=True)
    now=monotonic()
    a=samples()
    where=loc(a.ra.values,a.dec.values)
    for key in keys:
        ell,b=coefficients(key,MAXIMUM,resume=True)
        W=kernels(key)
        token=fingerprint(key,ell,b,W)
        file=FOLDER/(key+'.npz')
        if resume and file.exists():
            with np.load(file) as z:
                if z['hash'].item()!=token:
                    raise ValueError('Stale filters')
                np.testing.assert_equal(z['ids'],a.id.values)
                np.testing.assert_equal(z['coord'],where)
            continue
        out={}
        for k,f in W.items():
            out[k]=measured(where,ell,b,f)
            assert np.isfinite(out[k]).all()
        atomic(file,ids=a.id.values,coord=where,hash=token,**out)
        print(key,len(out),len(a),round(monotonic()-now,2),flush=True)


def inputs(a,key):
    with np.load(FOLDER/(key+'.npz')) as z:
        ix=pd.Index(z['ids']).get_indexer(a.id.values)
        assert ix.min()>=0
        np.testing.assert_array_equal(z['coord'][ix],loc(a.ra.values,a.dec.values))
        return {k:z[k][ix] for k in kernels(key)}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('keys',nargs='*')
    opt=parser.parse_args()
    keep=opt.keys or KEYS
    assert set(keep)<=set(KEYS)
    run(keep,opt.resume)
