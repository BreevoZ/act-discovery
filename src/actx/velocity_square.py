"""Z25. Separate distinct tracer labels in a squared, projected motion filter."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from . import cycle as k,velocity_proxy as vp,velocity_data as vd,patch_velocity as pv
from .compact import signature,write_csv
from .sky_basis import compile_local,F64
from .pair_reference import cached

BASE=vd.FOLDER/'compact'/'velocity_square'
OUT=vd.OUT
SAMPLES=list(vd.PIVOT)
FIELDS=['diagonal','self','original','local','mass','power','max_share']
LIMIT=27000
CHUNK=6
WORKERS=3
SEED=702511
DRAWS=16


@lru_cache(maxsize=1)
def native():
    fn=compile_local('velocity_square').contributions
    fn.argtypes=[ct.c_int,F64,F64]+[ct.c_double]*3+[F64]*3
    fn.restype=ct.c_int
    return fn


def matrix(x,chi,pivot):
    """Already sorted by comoving distance. At most one dense edge matrix."""
    n=len(chi)
    if (not 4<=n<=LIMIT or x.shape!=(n,3) or chi.shape!=(n,) or
        not np.isfinite(x).all() or not np.isfinite(chi).all() or
        np.any(chi<=0.) or np.any(np.diff(chi)<0.) or not np.isfinite(pivot) or pivot<=0.):
        raise ValueError('ordered optical inputs or memory budget')
    x=np.ascontiguousarray(x,float)
    chi=np.ascontiguousarray(chi,float)
    potential,_=k.potentials(x,chi)
    if potential.shape!=(n,20) or not np.isfinite(potential).all():
        raise ArithmeticError('potential columns')
    np.testing.assert_array_equal(k.COMBINE,[0,1.,.25,.0625,0])
    np.testing.assert_array_equal(k.SCALE,[6.,12.,24.,48.,96.])
    chord=(2.*np.sin(k.ANGLE*k.ARCMIN*.5))**2
    w=np.zeros((n,n))
    local=np.zeros((n,3))
    code=native()(n,x,chi,pivot,chord,k.GAP,potential,w,local)
    if code:
        raise ValueError(('pair enumeration',code))
    return w,local


def basis(z):
    u,s,_=np.linalg.svd(z,full_matrices=False)
    return u[:,s>1.e-10*s[0]]


def product(q,a,d):
    """Distinct-neighbor cross term and the center-label remainder."""
    x=(q-a)**2-d
    p=2*q*a-a*a
    np.testing.assert_allclose(x+d+p,q*q,atol=1.e-10,rtol=1.e-12)
    return x,p


def project(w,v,rms,signs,tile=256):
    """Exact via a low-rank update in row tiles. No second dense matrix."""
    n=len(w)
    if (n<4 or w.shape!=(n,n) or v.ndim!=2 or len(v)!=n or signs.ndim!=2 or
        len(signs)!=n or not np.isfinite(rms) or rms<=0 or
        not np.isin(signs,[-1.,1.]).all() or tile<1):
        raise ValueError('projection inputs')
    summary=np.empty((n,4))
    total=np.empty(n)
    # V'W = -(WV)' by skew-symmetry.
    h=w@v
    s=w@signs
    s=(s-v@(v.T@s))/rms
    for j in range(0,n,tile):
        sl=slice(j,min(n,j+tile))
        a=w[sl]
        if abs(a+w[:,sl].T).max()>1.e-12:
            raise ValueError('skew matrix')
        u=v[sl]@h.T
        u+=a
        u/=rms
        idx=np.arange(len(u))
        total[sl]=u.sum(axis=1)
        diag=u[idx,j+idx].copy()
        u[idx,j+idx]=0.
        den=np.einsum('ij,ij->i',u,u)
        peak=abs(u).max(axis=1)**2
        share=np.divide(peak,den,out=np.zeros(len(u)),where=den>0.)
        summary[sl]=np.column_stack([den,diag,np.einsum('ij,ij->i',a,a)/rms**2,share])
        s[sl]-=diag[:,None]*signs[sl]
        if j==0:
            np.testing.assert_allclose(u[:6]@signs,s[sl][:6],atol=2.e-9,rtol=1.e-10)
    d,a,_,share=summary.T
    if (share>1.+1.e-12).any() or not np.isfinite(summary).all() or abs(a.sum())>1.e-7:
        raise ArithmeticError('projected optical labels')
    x,p=product(total,a,d)
    split=(total-a)[:,None]**2-s**2
    return summary,total,split-x[:,None]


def area(tab,q,raw,pivot,rms,rank,seed):
    perm=np.argsort(tab.chi.to_numpy(),kind='stable')
    sub=tab.iloc[perm]
    q=q[perm]
    x=vp.xyz(sub.ra.values,sub.dec.values)
    w,local=matrix(x,sub.chi.to_numpy(),pivot)
    v=basis(pv.design(sub))
    if v.shape[1]!=rank:
        raise ValueError('control span')
    np.testing.assert_allclose(w.sum(axis=1),raw[perm,0],atol=2.e-9,rtol=1.e-10)
    np.testing.assert_allclose(local[:,0],raw[perm,1],atol=2.e-9,rtol=1.e-10)
    rng=np.random.default_rng(seed)
    signs=2.*rng.integers(2,size=(len(w),DRAWS))-1.
    info,total,error=project(w,v,rms,signs)
    np.testing.assert_allclose(total,q,rtol=1.e-10,atol=2.e-9)
    # The split check is conditional on each whole region, so retain shared fluctuations.
    qa=np.column_stack([np.ones(len(q)),q,abs(q),q*q])
    dev=qa.T@error
    local/=np.array([rms,rms,rms**2])
    obs=np.column_stack([info[:,:3],local,info[:,3]])
    if not np.isfinite(obs).all() or (obs[:,4]+1.e-10<abs(obs[:,3])).any():
        raise ValueError('local mass')
    return obs[np.argsort(perm)],dev,abs(total-q).max()

def schedule(sizes,budget=7<<30):
    """Cap combined matrices and tiles. Shared data and the Python runtime are additional."""
    pack=[]
    cost=0
    for j,n0 in enumerate(sizes):
        n=int(n0)
        add=n*n*8+n*256*64+(128<<20)
        if n<4 or n>LIMIT or add>budget:
            raise ValueError('area exceeds reserved memory')
        if len(pack)==WORKERS or cost+add>budget:
            yield pack
            pack=[]
            cost=0
        pack.append(j)
        cost+=add
    if pack:
        yield pack


def key(tag):
    if tag not in vd.PIVOT:
        raise ValueError('survey')
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),
         *[Path(mod.__file__) for mod in (vd,vp,k,pv)],Path(k.__file__).with_suffix('.cpp'),
         Path(vp.xyz.__code__.co_filename),vd.path(tag),vp.path(tag),
         vd.PIVOT[tag],vd.radial()(vd.PIVOT[tag]),FIELDS,SEED,DRAWS,CHUNK)


def collect(tag,limit=None):
    start=monotonic()
    stamp=key(tag)
    tab=vd.sample(tag)
    aux=vp.load(tag,tab)
    q=aux['score'][:,0].copy()
    raw=aux['values'][:,[0,vp.COLUMNS.index('unprojected')]].copy()
    block,rms,rank=aux['block'],aux['rms'][:,0],aux['rank']
    pivot=float(vd.radial()(vd.PIVOT[tag]))
    by=tab.groupby('block').indices
    np.testing.assert_array_equal([len(by[i]) for i in block],aux['n'])
    del aux
    if (limit is not None and not 1<=limit<=len(block)) or not np.isfinite(q).all():
        raise ValueError('limit or mark')
    n=len(block) if limit is None else min(len(block),CHUNK*((limit+CHUNK-1)//CHUNK))
    obs=np.full((len(tab),len(FIELDS)),np.nan)
    parts=[]
    errors=[]
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for first in range(0,n,CHUNK):
            batch=block[first:first+CHUNK]
            idx=np.concatenate([by[k0] for k0 in batch])
            dest=BASE/tag/f'cell_{first:04d}.npz'
            def build():
                native()
                k.native()
                def single(j):
                    b0=batch[j]
                    ix=by[b0]
                    return area(tab.iloc[ix],q[ix],raw[ix],pivot,rms[first+j],rank[first+j],
                                [SEED,SAMPLES.index(tag),int(b0)])
                a=[]
                for group in schedule([len(by[b0]) for b0 in batch]):
                    a.extend(pool.map(single,group))
                print(tag,first+len(batch),'of',len(block),'seconds',round(monotonic()-start,1),flush=True)
                return dict(block=batch,values=np.vstack([v[0] for v in a]),
                    check=np.stack([v[1] for v in a]),residual=np.array([v[2] for v in a]))
            z=cached(dest,signature(stamp,batch,idx),build)
            np.testing.assert_array_equal(z['block'],batch)
            obs[idx]=z['values']
            parts.append(z['check'])
            errors.append(z['residual'])
    use=tab.block.isin(block[:n]).to_numpy()
    if np.any(np.isfinite(obs).all(axis=1)!=use) or (limit is None and not use.all()):
        raise ValueError('summary coverage')
    return (tab.iloc[use].reset_index(drop=True),q[use],dict(zip(FIELDS,obs[use].T)),
            block[:n],np.concatenate(parts),np.concatenate(errors))


def summarize(tag,tab,q,data,block,check,errors):
    d=data['diagonal']
    a=data['self']
    x,p=product(q,a,d)
    power=q@q
    np.testing.assert_allclose(power,len(q),rtol=1.e-10)
    if not np.isfinite(x).all() or np.max(errors)>2.e-9:
        raise ValueError('optical identities')
    series=dict(n=len(q),blocks=len(block),survey=tag,total=power,
              diagonal=d.sum()/power,cross=x.sum()/power,center=p.sum()/power,
              center_rms=np.sqrt(a@a/len(a)),self_power=a@a/power,original=data['original'].sum()/power,
              local_power=data['power'].sum()/power,local_abs=data['mass'].mean(),
              peak_share=np.median(data['max_share']),peak95=np.quantile(data['max_share'],.95),
              min_cross=x.min(),max_cross=x.max(),correlation=np.corrcoef(d,x)[0,1],
              max_error=errors.max())
    checks=[]
    for name,t in zip(['constant','q','magnitude','square'],check.transpose(1,0,2)):
        delta=t.sum(axis=0)/power
        mean=delta.mean()
        se=np.sqrt(t.var(axis=1,ddof=1).sum()/DRAWS)/power
        checks.append(dict(survey=tag,score=name,regions=len(block),draws=DRAWS,
                     bias=mean,mc=se,t=mean/se,low=delta.min(),high=delta.max()))
    return series,checks


def run(tags,limit=None):
    for tag in tags:
        a,h=summarize(tag,*collect(tag,limit))
        print(a,flush=True)
        print(pd.DataFrame(h).round(6).to_string(index=False),flush=True)
        if limit is None:
            write_csv(OUT/f'velocity_square_{tag}_design.csv',pd.DataFrame([a]))
            write_csv(OUT/f'velocity_square_{tag}_split.csv',pd.DataFrame(h))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tag',choices=SAMPLES+['all'])
    parser.add_argument('--limit',type=int)
    args=parser.parse_args()
    run(SAMPLES if args.tag=='all' else [args.tag],args.limit)
