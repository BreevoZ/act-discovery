"""Z24. Aperture, angular wave and noise moments at the locked optical design."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import even_bound_data as d,angular_pair_data as ap
from .pair_reference import cached
from .compact import signature

VARIANTS=['strict','clear','trim']
BASE=d.BASE
OUT=d.OUT


def factors(tab,q,k,w,t,j):
    if w.shape!=(len(q),len(d.b.GRID)) or (q==0.).any():
        raise ValueError('support or score')
    sub=w[:,[0,j]]
    o=d.b.Order(abs(q),d.b.strata(tab))
    u=o.cumulative(sub)
    walk=u.T@(o.delta[:,None]*u)
    attack=np.column_stack([o.adversary(r) for r in sub.T])
    pos=d.px.unit_position(tab,k)
    patch,_=d.px.patch(pos,7.5,0.)
    sums=np.zeros((patch.max()+1,2))
    np.add.at(sums,patch,sub)
    sky=t[:,:4]
    return dict(noise=np.cov(sky.T),site=sub.T@sub,shared=sums.T@sums,
                walk=walk,attack=sub.T@attack,linear=sub.T@q,sign=sub.T@np.sign(q),
                even=sub.T@np.minimum(q*q,9.))


def waves(tab,w):
    plane=d.px.fourier(d.k.coords(tab)[:,:3])
    return (w.T@plane).reshape(w.shape[1],len(d.px.WAVE),d.px.DIRECTIONS,2)


def common(tab,q,blocks,by,info,weights,j,stamp):
    def build():
        t=ap.sky_values(tab)
        def single(k):
            ix=by[k]
            a=tab.iloc[ix]
            w=weights[ix]
            extra=factors(a,q[ix],k,w,t[ix],j)
            return dict(block=k,score=w.T@t[ix],wave=waves(a,w),**extra)
        with ThreadPoolExecutor(max_workers=d.WORKERS) as pool:
            return ap.d.stack(list(pool.map(single,blocks)))
    z=cached(BASE/'main.npz',signature(stamp,blocks,weights),build)
    np.testing.assert_array_equal(z['block'],blocks)
    for name in ['walk','site','attack']:
        diag=z[name].diagonal(axis1=1,axis2=2)
        expected=info[dict(site='energy',walk='walk',attack='transport')[name]][:,[0,j]]
        np.testing.assert_allclose(diag,expected,atol=1.e-7)
    for name in ['linear','sign','even']:
        np.testing.assert_allclose(z[name],info[name][:,[0,j]],atol=1.e-7)
    if (abs(z['attack'])>info['transport'][:,[0,j],None]+1.e-7).any():
        raise ArithmeticError('other extremizer exceeded the bound')
    old=ap.collect()
    np.testing.assert_array_equal(old['block'],blocks)
    np.testing.assert_allclose(z['score'][:,0],old['total'][:,0,1],atol=1.e-6,rtol=1.e-7)
    np.testing.assert_allclose(z['wave'][:,0],old['wave'][:,0,1],atol=1.e-6,rtol=1.e-7)
    return z


def alternatives(tab,q,blocks,by,j,stamp):
    start=monotonic()
    sky=None
    out=[]
    grid=[d.b.GRID[j]]
    def call(k):
        i=by[k]
        items=[]
        for mode in VARIANTS:
            if mode=='strict':
                ix=i[tab.strict.values[i].astype(bool)]
            elif mode=='trim':
                ix=i[abs(q[i])<3.]
            elif mode=='clear':
                ix=i
            else:
                raise ValueError(mode)
            a=tab.iloc[ix]
            meta,u=d.fit(a,q[ix],grid,'clear' if mode=='clear' else 'primary')
            items.append(dict(info=meta[0],score=u[:,0]@sky[ix],wave=waves(a,u)[0]))
        return dict(block=k,**ap.d.stack(items))
    with ThreadPoolExecutor(max_workers=d.WORKERS) as pool:
        for first in range(0,len(blocks),d.CHUNK):
            batch=blocks[first:first+d.CHUNK]
            def build():
                nonlocal sky
                if sky is None:
                    sky=ap.sky_values(tab)
                return ap.d.stack(list(pool.map(call,batch)))
            path=BASE/f'variants_{first:04d}.npz'
            z=cached(path,signature(stamp,batch,grid,VARIANTS),build)
            np.testing.assert_array_equal(z['block'],batch)
            out.append(z)
            if sky is not None:
                print('variants',first+len(batch),'of',len(blocks),round(monotonic()-start,1),flush=True)
    return {k:np.concatenate([r[k] for r in out]) for k in out[0]}


def collect(with_alternatives=True):
    tab,q,blocks,by,info,w=d.prepare()
    j=d.locked(info)
    stamp=signature(Path(__file__),Path(ap.__file__),d.key(),ap.d.d.key('lrg'),
                    d.b.GRID,j,ap.FIELDS,ap.RADII)
    z=common(tab,q,blocks,by,info,w,j,stamp)
    a=alternatives(tab,q,blocks,by,j,stamp) if with_alternatives else None
    print('selected penalty',d.b.GRID[j],'blocks',len(blocks),flush=True)
    return blocks,j,info,z,a


if __name__=='__main__':
    collect()
