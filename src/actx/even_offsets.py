"""Z24b. Matched east and west ACT controls for the smooth even design."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import even_bound_data as d,magnitude_shift_data as ms
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

BASE=d.BASE/'displaced'
OUT=d.OUT
CASES=[('usual','near'),('usual','far'),('strict','near'),('strict','far'),('usual','five')]
AMOUNTS=np.array([18,24,36,48,60,90,120,180,240,360,480,720,960,1200,1500,1800])
RA=np.ravel(AMOUNTS[:,None]*np.array([-1,1]))
LABELS={'near':['center','symmetric','odd','quadratic'],'far':['center','symmetric','odd'],
        'five':['center']+[str(x) for x in RA[:10]]+[f'pair{v}' for v in AMOUNTS[:5]]}
FIELDS=['B','y4','T','cib4']
RADII=[1.5,2.1]
LENGTH=max(map(len,LABELS.values()))


def interpolate(both,amounts):
    """Intercept weights from regressing paired means on squared RA offset."""
    if (both.ndim!=2 or both.dtype!=np.bool_ or len(amounts)!=both.shape[1]
        or (np.diff(amounts)<=0).any() or min(amounts)<=0):
        raise ValueError('invalid offsets')
    x=(amounts/amounts.max())**2
    n=both.sum(axis=1)
    u=both@x
    v=both@(x*x)
    den=n*v-u*u
    if (den<=1.e-10).any():
        raise ValueError('insufficient paired sky')
    weight=both*(v[:,None]-u[:,None]*x)/den[:,None]
    if (abs(weight.sum(axis=1)-1.).max(initial=0.)>1.e-10
        or abs(weight@x).max(initial=0.)>1.e-10 or (weight**2).sum(axis=1).max(initial=0.)>17./9.+1.e-9):
        raise ArithmeticError('unstable prediction')
    return weight


def select(mask,mode):
    both=mask[:,1::2]&mask[:,2::2]
    if both.shape[1]!=len(AMOUNTS):
        raise ValueError('RA support')
    if mode=='near':
        p=both[:,:5]
        x=AMOUNTS[:5]
        take=(p.sum(axis=1)>=2)&((p*x).max(axis=1)>=2*np.where(p,x,9999).min(axis=1))
    elif mode=='far':
        p=both[:,5:]
        take=p.sum(axis=1)>=3
    elif mode=='five':
        p=both[:,:5]
        take=p.all(axis=1)
    else:
        raise ValueError('displacement')
    return mask[:,0]&take,p


def predict(cube,both,mode):
    """Selected galaxies only. Return [galaxy, prediction, radius, field]."""
    t=cube[:,0]
    if not np.isfinite(t).all() or cube.shape[1:]!=(33,2,4):
        raise ValueError('central temperatures')
    if mode=='five':
        if not both.all():
            raise ValueError('missing side')
        pairs=cube[:,1:11].astype(float)
        y=np.concatenate([t[:,None],pairs,.5*(pairs[:,::2]+pairs[:,1::2])],axis=1)
        coeff=both/both.sum(axis=1)[:,None]
    else:
        z=cube[:,1:11] if mode=='near' else cube[:,11:]
        west,east=[np.where(both[:,:,None,None],zz,0.).astype(float) for zz in (z[:,::2],z[:,1::2])]
        pair=.5*(east+west)
        coeff=both/both.sum(axis=1)[:,None]
        def average(a):
            return np.einsum('ij,ijkl->ikl',coeff,a)
        values=[t,average(pair),average(.5*(east-west))]
        if mode=='near':
            coeff=interpolate(both,AMOUNTS[:5])
            values.append(average(pair))
        y=np.stack(values,axis=1)
    if y.shape!=(len(t),len(LABELS[mode]),2,4) or not np.isfinite(y).all():
        raise ValueError('masked plates')
    return y,(coeff**2).sum(axis=1)


def region(k,tab,q,cube,valid,strict,penalty):
    if (not np.array_equal(np.isfinite(cube),np.broadcast_to(valid[:,:,None,None],cube.shape))
        or not valid[:,0].all() or np.any(strict&~valid)):
        raise ValueError('plate alignment')
    info=np.zeros((len(CASES),len(d.INFO)))
    total=np.zeros((len(CASES),LENGTH,2,4))
    qc=np.zeros((len(CASES),4))
    for j,(name,mode) in enumerate(CASES):
        take,p=select(valid if name=='usual' else strict,mode)
        take&=(q!=0.)
        if not take.any():
            continue
        y,cost=predict(cube[take],p[take],mode)
        meta,wt=d.fit(tab.iloc[take],q[take],[penalty])
        info[j]=meta[0]
        u=wt[:,0]
        total[j,:y.shape[1]]=(u@y.reshape(len(y),-1)).reshape(y.shape[1:])
        qc[j]=p[take].sum(),cost.sum(),cost.max(),(u*u)@cost
    return dict(block=k,info=info,total=total,qc=qc)


def collect():
    start=monotonic()
    np.testing.assert_array_equal(ms.sky.RA,np.r_[0,RA])
    if RADII!=ms.sp.R or ms.sp.FIELDS!=['B','Y','T','C']:
        raise ValueError('field order')
    _,_,blocks,_,info,_w=d.prepare()
    j=d.locked(info)
    penalty=d.b.GRID[j]
    del _w
    key=signature(Path(__file__),d.key(),penalty,CASES,LABELS,d.INFO,ms.v.d.key('lrg'),
           *[Path(m.__file__) for m in (ms,ms.v,ms.sp,ms.sky)],ms.sp.path('lrg'),
           ms.sky.filename('lrg'),ms.sky.RA,ms.sp.R,ms.sp.FIELDS)
    data=None
    out=[]
    with ThreadPoolExecutor(max_workers=d.WORKERS) as pool:
        for first in range(0,len(blocks),d.CHUNK):
            batch=blocks[first:first+d.CHUNK]
            def build():
                nonlocal data
                if data is None:
                    tab=d.vd.sample('lrg')
                    e,by,q,_,_,use,cube,valid,strict=ms.prepare()
                    np.testing.assert_array_equal(blocks,e)
                    np.testing.assert_array_equal(q!=0.,use)
                    data=(tab,by,q,cube,valid,strict)
                tab,by,q,cube,valid,strict=data
                def single(k):
                    ix=by[k]
                    return region(k,tab.iloc[ix],q[ix],cube[ix],valid[ix],strict[ix],penalty)
                return stack(list(pool.map(single,batch)))
            z=cached(BASE/f'cell_{first:04d}.npz',signature(key,batch),build)
            np.testing.assert_array_equal(batch,z['block'])
            out.append(z)
            if data is not None:
                print('offset blocks',first+len(batch),'of',len(blocks),round(monotonic()-start,1),flush=True)
    u={k:np.concatenate([v[k] for v in out]) for k in out[0]}
    n=u['info'][:,:,d.INFO.index('n')]
    if (n[:,[2,3,4]]>n[:,[0,1,0]]).any() or (n>info['n'][:,0:1]).any():
        raise ArithmeticError('intersection')
    print('offset targets',n.sum(axis=0),flush=True)
    return u


if __name__=='__main__':
    collect()
