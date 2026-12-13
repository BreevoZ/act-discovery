"""Z27b. Conditional optical counts, measured ACT cluster radial profiles and checks."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import slice_response as sr,cylinder_controls as m
from .pair_reference import cached
from .compact import signature
from .shell_data import stack

c,d,cx,a=m.c,m.d,m.cx,m.a
BASE=c.BASE/'bands'
BANDS=['core']+[f'bin{i}' for i in range(12)]
TRACERS=['spectra','residual','matched','other','all']
CASES=['main','joint']
COUNTS=[(3,5),(5,10),(10,20),(20,40),(40,np.inf),(3,np.inf)]
INNER=(2.*np.sin(1.5*c.ARCMIN))**2


@lru_cache(maxsize=1)
def native():
    fn=c.compile_local('cylinder_bands').cylinder_bands
    fn.argtypes=[ct.c_int]*4+[ct.c_double]*5+[c.F64,c.F64,c.ss.I64,c.F64]
    fn.restype=ct.c_int
    return fn


def observed(tab,grid,workers):
    p=c.coords(tab)
    result=np.zeros((len(tab),16))
    code=native()(len(tab),len(grid.points),grid.side,workers,grid.step,grid.zero,
                  c.R,c.L,INNER,p,grid.points,grid.ptr,result)
    if code or (result<0.).any() or not np.isfinite(result).all():
        raise ArithmeticError(('band geometry',code))
    return result


def band(u):
    if not np.isfinite(u).all():
        raise ValueError('invalid radii')
    return np.where(u<0.,0,1+np.floor(u*10.).astype(np.int64))


def area_variable(dist,chi):
    a2=INNER*chi**2
    return ((dist*chi)**2-a2)/(c.R**2-a2)


def catalog(tab,tree,z):
    xyz=c.points(tab.ra.values,tab.dec.values)
    limit=np.sqrt(1.2)*c.R/tab.chi.min()
    data=cKDTree(xyz).sparse_distance_matrix(tree,limit,output_type='ndarray')
    i,j=data['i'],data['j']
    k=band(area_variable(data['v'],tab.chi.values[i]))
    keep=k<len(BANDS)
    i,j,k=i[keep],j[keep],k[keep]
    red=tab.z.values[i]
    link=abs(z[j]-red)<.03*(1.+red)
    out=np.zeros((len(tab),2,len(BANDS)))
    np.add.at(out,(i,(~link).astype(np.int64),k),1.)
    return out


def brute(center,ref,redshift=None,z=None):
    if redshift is None:
        take=(abs(ref[:,3]-center[3])<c.L)&(ref[:,4]!=center[4])
        src=ref[take,:3]
    else:
        src=ref
    ang=np.arctan2(np.linalg.norm(np.cross(src,center[:3]),axis=1),src@center[:3])
    a=2.*center[3]*np.sin(1.5*c.ARCMIN)
    b=2.*center[3]*np.sin(.5*ang)
    edges=np.r_[0.,np.sqrt(a*a+(c.R*c.R-a*a)*(np.arange(13)/10.))]
    if redshift is None:
        return np.histogram(b,edges)[0]
    sel=abs(z-redshift)<.03*(1.+redshift)
    return np.stack([np.histogram(b[u],edges)[0] for u in [sel,~sel]])


def compare(tab,t,x,optical,labels,reference):
    n=t[:,0]
    np.testing.assert_equal(optical[:,0],t[:,6])
    np.testing.assert_equal(optical[:,1:11].sum(axis=1),n)
    actual=t[:,3]+t[:,1]**2*n
    np.testing.assert_allclose(optical[:,13:],np.column_stack([t[:,1]*n,actual,t[:,8]]),
                                 atol=2.e-11,rtol=2.e-12)
    h=np.column_stack([labels[:,:,0].sum(axis=1)>0,labels[:,0,0]>0])
    np.testing.assert_equal(h,reference)
    theory=sr.bins(n.astype(np.int64),t[:,1]*n,workers=1)
    mean,gain=theory.transpose(2,0,1)
    residual=optical[:,1:11]-mean
    np.testing.assert_allclose(residual.sum(axis=1),0.,atol=1.e-11)
    # The sum of squared deviations is linear in U conditional on the mean.
    mu,var=c.ss.moments(n.astype(np.int64),t[:,1]*n,workers=1).T
    np.testing.assert_allclose(optical[:,14]-t[:,1]**2*n-mu,np.sqrt(var)*x[:,0],atol=2.e-10)
    profiles=np.zeros((len(tab),len(TRACERS),len(BANDS)))
    profiles[:,0]=optical[:,:13]
    profiles[:,1,1:11]=residual
    profiles[:,2:4]=labels
    profiles[:,4]=labels.sum(axis=1)
    moments=np.stack([optical[:,1:11],mean,x[:,:1]*residual,gain],axis=1)
    raw=np.zeros((len(COUNTS),4,10))
    size=np.zeros(len(COUNTS),int)
    for j,(lo,hi) in enumerate(COUNTS):
        take=(n>=lo)&(n<hi)
        size[j]=take.sum()
        raw[j]=moments[take].sum(axis=0)
    np.testing.assert_allclose(raw[:-1].sum(axis=0),raw[-1],atol=1.e-9)
    den=[]
    scores=[]
    for model in CASES:
        net,p,rank=m.projection(tab,t,x,model)
        v=(net.T@profiles.reshape(len(net),-1)).reshape(4,len(TRACERS),len(BANDS))
        np.testing.assert_allclose(v[:,:2,1:11].sum(axis=2),0.,atol=2.e-8)
        np.testing.assert_allclose(v[:,2]+v[:,3],v[:,4],atol=1.e-10)
        if model=='joint':
            np.testing.assert_allclose(v[:,0,0],0.,atol=2.e-8)
        den.append(p)
        scores.append(v)
    return dict(n=len(t),size=size,raw=raw,den=np.stack(den),num=np.stack(scores),
                count=profiles.sum(axis=0),block=tab.block.iloc[0])


def populations(tag,place='act'):
    if place=='act':
        full,idx,tab,t,block=d.populations(tag)
        cat=d.cp.Catalogs.read()
        ref=cat.xy
        z=cat.z
        flags,_,_=d.catalog_sky(tab,cat)
        flags=flags[:,:2]
    elif place=='north':
        tab,t=cx.north(tag)
        use,block=c.subset(tab,t)
        t=t[use]
        tab=tab.loc[use].reset_index(drop=True)
        cat=cx.xr.catalogs()[0]
        ref,z=cat.points,cat.z
        vals,_,_=cx.xr.matches(tab,cat)
        flags=np.column_stack([vals['any3'],vals['best']])
    else:
        raise ValueError('footprint')
    return tab,t,block,ref,z,flags


def collect(tag,place='act'):
    start=monotonic()
    tab,t,block,ref,z,flags=populations(tag,place)
    x=c.evaluate(t)
    stamp=signature(*[p for v in [Path(__file__),Path(sr.__file__),Path(c.ss.__file__)]
                     for p in (v,v.with_suffix('.cpp'))],*[Path(v.__file__) for v in (m,cx,d,d.pv)],
          c.key(tag),place,block,tab.id.values,tab.chi.values,tab.ra.values,tab.dec.values,
          tab.kind.values,t,x,ref,z,flags,CASES,COUNTS,TRACERS,BANDS)
    by=tab.groupby('block').indices
    grid=None
    tree=cKDTree(ref)
    parts=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for h in range(0,len(block),c.BATCH):
            ids=block[h:h+c.BATCH]
            def build():
                nonlocal grid
                if grid is None:
                    grid=c.Grid(c.sources(tag),tab.chi.min(),np.sqrt(1.2)*c.R,c.L)
                def job(b):
                    ix=by[b]
                    target=tab.iloc[ix]
                    optical=observed(target,grid,1)
                    labels=catalog(target,tree,z)
                    check=int(optical[:,0].argmax()) if b==ids[0] else -1
                    if check>=0:
                        row=target.iloc[[check]]
                        v=c.coords(row)[0]
                        np.testing.assert_equal(brute(v,grid.points),optical[check,:13])
                        np.testing.assert_equal(brute(v,ref,row.z.iloc[0],z),labels[check])
                    return compare(target,t[ix],x[ix],optical,labels,flags[ix])
                part=stack(list(pool.map(job,ids)))
                print(tag,place,h+len(ids),len(block),round(monotonic()-start,1),flush=True)
                return part
            parts.append(cached(BASE/place/tag/f'{h:04d}.npz',signature(stamp,ids),build))
    data={key:np.concatenate([p[key] for p in parts]) for key in parts[0]}
    np.testing.assert_array_equal(data['block'],block)
    np.testing.assert_array_equal(data['size'][:,-1],data['n'])
    if not all(np.isfinite(y).all() for y in data.values()) or data['n'].sum()!=len(t):
        raise ArithmeticError('band data')
    return data


if __name__=='__main__':
    for sample in cx.TAGS:
        collect(sample)
