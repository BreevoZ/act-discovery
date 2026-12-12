"""X2d. Joint band powers on uniform directions in the overlap, with no optical information."""
from time import monotonic
import numpy as np
import pandas as pd
import ducc0
from .planck_io import mask,mask_values,galactic,synth,WORKERS,atomic,FOLDER,OUT
from .planck_window import maps,FIELDS,MAPS,sky_blocks,L

NSIDE=256
KNOTS=np.arange(40,601,40)
EDGE=950
POWER=FOLDER/'joint_power.npz'
D=np.kron(np.eye(3),[1.,-1.])


def uniform():
    hp=ducc0.healpix.Healpix_Base(NSIDE,'RING')
    r=hp.pix2ang(np.arange(12*NSIDE**2),nthreads=WORKERS)
    ra=np.rad2deg(r[:,1])
    dec=90.-np.rad2deg(r[:,0])
    joint=(mask_values('baseline',ra,dec)[0]>.99)&mask(galactic(ra,dec))
    b=sky_blocks(ra[joint],dec[joint])
    return r[joint],b


def filtered(ell,m,v,where):
    cap=np.flatnonzero(v!=0.)[-1]
    k=ell<=cap
    return np.column_stack([synth(h[k]*v[ell[k]],where,int(cap)) for h in m])


def normalization(v):
    return v**2@((2.*np.arange(len(v))+1.)/(4.*np.pi))


def bands(where,ell,m):
    """Sine and cosine windows with squared responses summing to one inside 40–600."""
    x=np.arange(EDGE+1)
    v=np.cos(.5*np.pi*np.clip((x[None,:]-KNOTS[:,None])/40.,-1.,1.))
    v[v<1.e-12]=0.
    np.testing.assert_allclose((v[:,40:L+1]**2).sum(axis=0),1.)
    cov=[]
    for t in v:
        u=filtered(ell,m,t,where)
        cov.append(u.T@u/(len(u)*normalization(t)))
    return np.array(cov),v


def modulate(ell,m,where,b):
    """High-L rms per region. Shrink small sky patches toward the common variance."""
    x=np.arange(EDGE+1)
    v=.25*(1.-np.cos(np.pi*np.clip((x-660.)/50.,0.,1.)))*(1.-np.cos(np.pi*np.clip((950.-x)/50.,0.,1.)))
    u=filtered(ell,m,v,where)@D.T
    avg=np.mean(u*u,axis=0)
    z=u/np.sqrt(avg)
    blocks,j,n=np.unique(b,return_inverse=True,return_counts=True)
    w=np.column_stack([np.bincount(j,y*y) for y in z.T])
    scale=np.sqrt((w+100.)/(n[:,None]+100.))
    scale/=np.sqrt(np.average(scale**2,weights=n,axis=0))
    return blocks,n,scale,v


def interp(h,C):
    """Convex piecewise interpolation preserves positive semidefiniteness."""
    t=np.arange(L+1)
    z=np.stack([np.interp(t,h,y) for y in C.reshape(len(h),-1).T],axis=1)
    return z.reshape((len(t),)+C.shape[1:])


def run():
    t=monotonic()
    where,b=uniform()
    ell,m=maps(EDGE)
    print('power grid',len(where),round(monotonic()-t,2),flush=True)
    C,V=bands(where,ell,m)
    g,n,s,v=modulate(ell,m,where,b)
    c=D@C@D.T
    assert np.linalg.eigvalsh(c).min()>0.
    print('rms spread',s.min(axis=0),s.max(axis=0),'s',round(monotonic()-t,2),flush=True)
    atomic(POWER,w=V,C=C,blocks=g,n=n,scale=s,hi=v,knots=KNOTS,fields=FIELDS)
    out=[]
    for j,(p,key) in enumerate(MAPS.items()):
        for k,a in enumerate(KNOTS):
            i=j*2
            out.append(dict(field=p,act=key,ell=a,points=len(where),norm=normalization(V[k]),
                pr4_cl=C[k,i,i],act_cl=C[k,i+1,i+1],cross=C[k,i,i+1],
                rho=C[k,i,i+1]/np.sqrt(C[k,i,i]*C[k,i+1,i+1]),difference=c[k,j,j],
                **{q:c[k,j,z] for z,q in enumerate(MAPS)}))
    pd.DataFrame(out).to_csv(OUT/'pr4_joint_power.csv',index=False,float_format='%.12g')
    pd.DataFrame(dict(block=g,pixels=n,**dict(zip(MAPS,s.T)))).to_csv(
        OUT/'pr4_modulation.csv',index=False,float_format='%.12g')


def spectrum(blocks):
    with np.load(POWER) as z:
        np.testing.assert_array_equal(z['knots'],KNOTS)
        np.testing.assert_array_equal(z['fields'],FIELDS)
        corr=interp(z['knots'],z['C'])
        h=pd.Index(z['blocks']).get_indexer(blocks)
        scale=z['scale'][h]
        scale[h==-1]=1.
        return corr,scale


if __name__=='__main__':
    run()
