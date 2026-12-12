"""X3d/X4. Joint spectral nulls and exact rotations about the celestial pole."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from .planck_window import (load,COHORTS,ORDERS,maps,designs,FOLDER,grid,loc,atomic,
                            WORKERS,sky_blocks,net,multiplicity,adjoint,contract,L)
from .planck_io import coefficients
from .tomo_shifts import OFFSETS

FIELDS=['MV','baseline','curl','diff_f150_f090']
NULLS=['curl','diff_f150_f090','T_P_ACT','T_P_PR4','MF']
BANDS=['long','330']


def weights(a,key,area):
    q=a[(a.cohort==key)&a[area]].reset_index(drop=True)
    w=np.column_stack([net(d) for _,d in designs(q)])
    b=sky_blocks(q.ra.values,q.dec.values)
    where=loc(q.ra.values,q.dec.values)
    return q,b,w,where


def orders(v,H,indices):
    """Complex coefficients with multiplicity included. Evaluate as Re sum_m a_m exp(i m delta)."""
    return np.add.reduceat(v.conj()*H,indices,axis=-1)


def evaluate(h,shift):
    phase=np.exp(1.j*np.arange(h.shape[-1])[:,None]*np.deg2rad(shift))
    return h.real@phase.real-h.imag@phase.imag


def calculate(a,key,area,ell,hm,hn):
    q,b,w,where=weights(a,key,area)
    blocks=np.unique(b)
    joint=area=='joint'
    centers=[i*(2*L+3-i)//2 for i in range(L+1)]
    assert np.array_equal(ell[centers],np.arange(L+1))
    h=hm if joint else hm[:1]
    data=np.empty((len(blocks),len(ORDERS),len(h),len(BANDS),L+1),dtype=complex)
    null=np.empty((len(blocks),len(ORDERS),len(hn) if joint else 0,L+1))
    def cell(k):
        index=np.flatnonzero(b==blocks[k])
        for j,u in enumerate(w.T):
            r=index[u[index]!=0.]
            if not len(r):
                data[k,j]=0.
                null[k,j]=0.
                continue
            v=adjoint(u[r],where[r])
            data[k,j]=orders(v,h,centers)
            if joint:
                null[k,j]=contract(v,hn,ell)
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        list(pool.map(cell,range(len(blocks))))
    if key=='main':
        with np.load(FOLDER/('shifts_'+area+'.npz')) as z:
            np.testing.assert_equal(z['ids'],q.id.values)
            np.testing.assert_equal(z['offsets'],OFFSETS)
            y=z['shift'].reshape(len(q),len(OFFSETS),len(BANDS),-1)
            slopes=np.einsum('ni,njkm->imkj',w,y)
            np.testing.assert_allclose(evaluate(data.sum(axis=0)[:,:y.shape[3]],OFFSETS),slopes,atol=2.e-10)
    atomic(FOLDER/f'fourier_{key}_{area}.npz',blocks=blocks,order=ORDERS,fields=FIELDS[:len(h)],windows=BANDS,
           data=data,null=null,names=NULLS if joint else [],ids=q.id.values)


def read(key,area):
    with np.load(FOLDER/f'fourier_{key}_{area}.npz') as z:
        np.testing.assert_equal(z['order'],ORDERS)
        np.testing.assert_equal(z['windows'],BANDS)
        f=FIELDS if area=='joint' else FIELDS[:1]
        np.testing.assert_equal(z['fields'],f)
        if area=='joint':
            np.testing.assert_equal(z['names'],NULLS)
        return z['blocks'],z['data'],z['null']


def run():
    t=monotonic()
    a,_=load()
    ell,m=maps(which=FIELDS+['TT','PP','tonly','polonly'])
    from .planck_window import rotate
    g=grid()
    mult=multiplicity()
    H=np.stack([m[:len(FIELDS)]*(g[t][ell]*mult) for t in BANDS],axis=1)
    _,mf=coefficients('MV',source='mf')
    N=np.array([m[2],m[3],m[6]-m[7],m[4]-m[5],rotate(mf)])*mult
    for key,area in [('main','distant')]+[(s,'joint') for s in COHORTS]:
        calculate(a,key,area,ell,H,N)
        print(key,area,round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    run()
