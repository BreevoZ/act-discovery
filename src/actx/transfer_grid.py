"""Y2. Survey-guarded equal-area test directions beyond the ACT lensing mask."""
from time import monotonic
import numpy as np
import pandas as pd
import ducc0
from .tomo_maps import (SPLIT,keep,covered,catalog,signed,loc,NZ,CAP,tracer,beam,filtered,
                        window,modes,WORKERS,sky_blocks)
from .planck_maps import mask,buffer,galactic,measure,atomic,FOLDER
from .transfer_sky import load

RES=[256,128,512]
PATH=FOLDER/'area_transfer'


def directions(nside):
    hp=ducc0.healpix.Healpix_Base(nside,'RING')
    z=hp.pix2ang(np.arange(12*nside**2),nthreads=WORKERS)
    ra=np.rad2deg(z[:,1])
    dec=90.-np.rad2deg(z[:,0])
    valid=mask(galactic(ra,dec))
    dist=buffer(ra[valid],dec[valid])
    k=dist>1.
    return pd.DataFrame(dict(res=nside,pix=np.flatnonzero(valid)[k],ra=ra[valid][k],
                             dec=dec[valid][k],guard=dist[k]))


def targets(rows):
    u=pd.concat([directions(n) for n in RES],ignore_index=True)
    cov=covered(u,rows)
    u['guard8'],u['guard30']=cov.T
    u['block']=sky_blocks(u.ra.values,u.dec.values)
    q=u[keep(cov)].reset_index(drop=True)
    for key,v in measure(galactic(q.ra.values,q.dec.values)).items():
        q[key]=v
    return q


def tracer_grid(q,rows,original,choice):
    # The first 2000 original evaluation positions allow independent validation of all fields.
    old=original.iloc[:2000]
    xy=loc(np.r_[old.ra.values,q.ra.values],np.r_[old.dec.values,q.dec.values])
    n=len(old)
    bins,w,_=signed(rows,choice)
    split=2 if choice==1 else 1
    key=np.random.default_rng(SPLIT).integers(split,size=len(rows),dtype=np.int8)
    output=np.empty((len(xy),NZ,2,split))
    ell,nu=modes(CAP)
    for j in range(NZ):
        for k in range(split):
            t=(bins==j)&(key==k)&(w!=0.)
            alm=window(w[t]*split,loc(rows[t,0],rows[t,1]),CAP)
            output[:,j,:,k]=filtered(alm*beam(ell),xy)
    expected=tracer(original,choice)[:n]
    np.testing.assert_allclose(output[:n],expected,atol=2.e-8)
    atomic(PATH/f'x{choice}.npz',pix=q.pix.values,res=q.res.values,x=output[n:])
    return abs(output[:n]-expected).max()


def read_grid():
    return pd.read_csv(PATH/'grid.csv',float_precision='round_trip')


def tracers(q,choice=1,band='long',split='mean'):
    with np.load(PATH/f'x{choice}.npz') as z:
        np.testing.assert_equal(z['pix'],q.pix.values)
        np.testing.assert_equal(z['res'],q.res.values)
        x=z['x']
    if band=='long':
        x=x.sum(axis=2)
    elif band=='both':
        x=x.reshape(len(x),NZ*2,x.shape[-1])
    elif band in ('low','middle'):
        x=x[:,:,int(band=='middle')]
    else:
        raise ValueError('Wrong band')
    if split=='mean':
        return x.mean(axis=-1)
    if split in ('first','second'):
        return x[:,:,int(split=='second')]
    if split=='null':
        return .5*(x[:,:,0]-x[:,:,1])
    raise ValueError('Wrong split choice')


def run():
    t=monotonic()
    PATH.mkdir(exist_ok=True)
    a,b,u,r=load()
    rows=catalog()
    q=targets(rows)
    print(q.groupby('res').size(),round(monotonic()-t,1),flush=True)
    q.to_csv(PATH/'grid.csv',index=False)
    for choice in (1,3,0,4):
        err=tracer_grid(q,rows,u,choice)
        print(choice,err,round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    run()
