"""Z32. Exact pixel weights for the Z31 survey integral in memory, one area at a time."""
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
from . import pair_field_checks as checks
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

s,p,m,al=checks.s,checks.p,checks.m,checks.al
cell=p.cell
FIELDS=cell.FIELDS
CASES=['main','low','high']
FILT='broad'
BASE=p.survey.BASE/'adjoint'
BATCH=4


@lru_cache(maxsize=1)
def native():
    fn=p.grid.compile_local('pair_adjoint').pair_adjoint
    fn.argtypes=[ct.c_int]*4+[ct.c_double]*2+[p.grid.F64]*4
    fn.restype=ct.c_int
    return fn


def disk_coeff(scale,area,filt=FILT):
    """From per-radius coefficients to disk integrals including the shared hole.

    scale has axes anchor, channel, radius. Area is anchor, radius, band.
    A channel-dependent denominator is also accepted.
    """
    if area.ndim==3:
        area=area[:,None]
    if (scale.ndim!=3 or scale.shape[-1]!=3 or area.ndim!=4 or len(area)!=len(scale)
        or area.shape[1] not in [1,scale.shape[1]] or area.shape[2:]!=(3,5)
        or np.any(area<=0.) or not np.isfinite(area).all()):
        raise ValueError('ring dimensions')
    band=(scale[...,None]*al.FILTERS[filt])/area
    hole=-band[:,:,:,0].sum(axis=2,keepdims=True)
    v=-np.diff(band,axis=-1,append=0.)
    coef=np.concatenate([hole,v.reshape(*v.shape[:2],15)],axis=2)
    return np.ascontiguousarray(coef.transpose(0,2,1)*cell.STEP**2)


def scatter(patch,index,coeff,buffer):
    """Increment the row differences before the final prefix and masks."""
    xy=np.ascontiguousarray(patch.pos[index],float)
    edge=cell.boundaries(patch.chi[index])
    val=np.ascontiguousarray(coeff,float)
    ny,nx=patch.flag.shape
    n=len(xy)
    if (xy.shape!=(n,2) or edge.shape!=(n,16) or val.ndim!=3 or val.shape[:2]!=(n,16)
       or buffer.shape!=(ny,nx+1,val.shape[2]) or not buffer.flags.writeable
       or not buffer.flags.c_contiguous or buffer.dtype!=np.float64
       or not np.isfinite(val).all()):
        raise ValueError('adjoint dimensions')
    status=native()(n,ny,nx,val.shape[-1],cell.STEP,patch.dec0,xy,edge,val,buffer)
    if status:
        raise ArithmeticError(('adjoint geometry',status))


def finish(buffer,flag,outside):
    """Consume the row differences. Invalid pixels carry no weight."""
    if buffer.shape!=(len(flag),flag.shape[1]+1,len(outside)):
        raise ValueError('coverage')
    np.cumsum(buffer,axis=1,out=buffer)
    np.testing.assert_allclose(buffer[:,-1],0.,atol=5.e-13)
    weights=np.ascontiguousarray(buffer[:,:-1].transpose(2,0,1))
    for w,excise in zip(weights,outside):
        w[flag!=1 if excise else flag==0]=0.
    if not np.isfinite(weights).all():
        raise ArithmeticError('nonfinite weights')
    return weights


def dot(weights,patch):
    good=patch.flag>0
    return weights[:,good]@patch.values[good]


@dataclass
class Design:
    cases: tuple
    blocks: np.ndarray
    use: np.ndarray
    size: np.ndarray
    optical: np.ndarray
    sky: np.ndarray
    raw: np.ndarray
    target: np.ndarray
    value: np.ndarray
    delta: np.ndarray
    total: np.ndarray
    center: np.ndarray
    filt: str
    window: str


def design(z,cases=CASES,filt=FILT,window='near_minus_far'):
    """Every reference term is computed from the previous forward measurement."""
    if not cases or len(set(cases))!=len(cases) or window not in s.MAIN:
        raise ValueError('design')
    blocks=z['block']
    g,c,n=len(blocks),len(cases),len(FIELDS)
    use=np.stack([s.keep(z,case) for case in cases],axis=1)
    size=np.zeros((g,c))
    optical=np.zeros((g,c,3))
    sky=np.zeros((g,c,n,3))
    raw=np.zeros((g,c,n))
    value=np.zeros((c,n))
    delta=np.zeros((g,c,n))
    ix=p.FILTERS.index(filt)
    for j,case in enumerate(cases):
        chosen=use[:,j]
        data=s.get(z,case,chosen)
        a,y,t,x=checks.paired(data)
        fac=checks.FACTORS[checks.NAMES.index(window)]
        size[chosen,j]=a
        sky[chosen,j]=y[:,ix,:n]
        optical[chosen,j]=np.einsum('w,gwi->gi',fac,t)
        raw[chosen,j]=np.einsum('w,gwf->gf',fac,x[:,:,ix,:n])
        v,d,_=s.mode(m.fit(data),window)
        value[j]=checks.trace(v[ix,:n])
        delta[chosen,j]=checks.trace(d[:,ix,:n])
    total=size.sum(axis=0)
    center=optical.sum(axis=0)/total[:,None]
    target=(raw-np.einsum('ci,ij,gcfj->gcf',center,al.TRACE,sky))/total[:,None]
    np.testing.assert_allclose(target.sum(axis=0),value,atol=3.e-11)
    return Design(tuple(cases),blocks,use,size,optical,sky,raw,target,value,delta,
                  total,center,filt,window)


def signed(optical,ids,window):
    c=m.CROSS[ids]
    fac=checks.FACTORS[checks.NAMES.index(window)]
    return np.einsum('nq,w,nqwi->ni',c,fac,p.compress(optical))


def scale(tab,band,neighbors,ref,k):
    """Z31 selection and normalization, independent of the microwave pixel values."""
    q=tab.q.values
    ids=tab.list_id.values
    v=signed(neighbors,ids,ref.window)
    coef=(v[:,None]-m.R[ids,None,None]*ref.center[None])@al.TRACE
    coef*=q[:,None,None]/ref.total[None,:,None]
    clear=None
    area=band[...,1]
    if 'mask5' in ref.cases:
        area=np.repeat(area[:,None],len(ref.cases),axis=1)
    for j,case in enumerate(ref.cases):
        if not ref.use[k,j]:
            coef[:,j]=0.
            continue
        if case=='main':
            continue
        if case in ['low','high']:
            keep=tab.z.values<.75 if case=='low' else tab.z.values>=.75
        elif case=='strict':
            keep=p.s.fraction(band)>=.95
        elif case=='deep':
            keep=tab.kind.values%10>=3
        elif case in ['select5','mask5']:
            if clear is None:
                clear=p.k.outside(band)
            keep=p.s.fraction(clear)>=.8
            if case=='mask5':
                area[keep,j]=clear[keep,...,1]
        else:
            raise ValueError(case)
        coef[~keep,j]=0.
    return coef,area


def render(patch,tab,index,ref,k):
    """Recreate the original batches and reduce their coefficients onto one sky."""
    ny,nx=patch.flag.shape
    buf=np.zeros((ny,nx+1,len(ref.cases)))
    rng=np.random.default_rng([87413,int(ref.blocks[k])])
    order=rng.permutation(len(tab))
    count=np.zeros(3,int)
    for start in range(0,len(order),p.CHUNK):
        current=order[start:start+p.CHUNK]
        band=cell.rings(patch.measure(indices=current))
        ok=p.s.fraction(band)>=.8
        if not ok.any():
            continue
        row=current[ok]
        v=tab.iloc[row]
        count+=np.bincount(v.list_id.values,minlength=3)
        optical=index.measure(v.ra.values,v.dec.values,v.chi.values)
        a,b=scale(v,band[ok],optical,ref,k)
        scatter(patch,row,disk_coeff(a,b,ref.filt),buf)
    w=finish(buf,patch.flag,[case=='mask5' for case in ref.cases])
    np.testing.assert_allclose(w.sum(axis=(1,2)),0.,atol=2.e-11)
    direct=dot(w,patch)
    np.testing.assert_allclose(direct,ref.target[k],atol=5.e-9,rtol=0.)
    return w,count,direct


def version(ref,tag):
    cat=p.d.cp.Catalogs.read()
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),
        *[Path(x.__file__) for x in [s,checks,m]],p.version(cat,ref.blocks),
        ref.blocks,ref.cases,ref.filt,ref.window,ref.size,ref.center,ref.target,BATCH,tag)


class Data:
    def __init__(self,inputs,ref):
        self.inputs=inputs
        self.ref=ref
        self.xy=cell.cluster_xy(inputs[0],p.d.cp.Catalogs.read().xy)
        self.a,blocks,self.index,info=p.survey.prepare(inputs[0])
        p.survey.check(info)
        np.testing.assert_array_equal(blocks,ref.blocks)
        self.group=self.a.groupby('block').indices

    def get(self,k):
        tab=self.a.iloc[self.group[self.ref.blocks[k]]]
        patch=cell.prepare(self.inputs,tab.ra.values,tab.dec.values,tab.chi.values,self.xy)
        w,count,direct=render(patch,tab,self.index,self.ref,k)
        return patch,w,dict(block=self.ref.blocks[k],count=count,direct=direct,
            shape=patch.flag.shape,origin=patch.origin,dc=w.sum(axis=(1,2)),
            area=np.einsum('kyx,kyx->k',w,w))


def validate(ref,k,answer,counts):
    np.testing.assert_array_equal(answer['block'],ref.blocks[k])
    np.testing.assert_array_equal(answer['count'],counts[k])
    np.testing.assert_allclose(answer['direct'],ref.target[k],atol=5.e-9,rtol=0.)
    np.testing.assert_array_equal(answer['area']>0.,ref.use[k])
    if not all(np.isfinite(v).all() for v in answer.values()):
        raise ArithmeticError('nonfinite adjoint result')


def collect(z,ref,name,tag,measure,read_only=False,prepare=None,workers=4):
    """Run a bounded in-memory projection callback on templates, or verify prior output."""
    if (not name.isidentifier() or Path(name).name!=name or workers not in range(1,5)):
        raise ValueError('stage')
    begin=monotonic()
    stamp=version(ref,tag)
    counts=z['n'][:,0]
    np.testing.assert_array_equal(ref.blocks,z['block'])
    n=len(ref.blocks)
    paths=[BASE/name/f'{k:04d}.npz' for k in range(0,n,BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run '+name+' first')
        p.s.verify()
        cell.native()
        p.grid.native()
        native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=workers) as pool:
        for j,path in enumerate(paths):
            group=np.arange(j*BATCH,min((j+1)*BATCH,n))
            def build():
                nonlocal data
                if data is None:
                    data=Data(inputs,ref)
                    if prepare is not None:
                        prepare(data)
                def job(k):
                    patch,w,rec=data.get(k)
                    extra=measure(data,k,patch,w)
                    if rec.keys()&extra.keys():
                        raise KeyError('duplicate measurements')
                    return {**rec,**extra}
                ans=stack(list(pool.map(job,group)))
                validate(ref,group,ans,counts)
                print(name,int(group[-1]+1),n,round(monotonic()-begin,1),
                      abs(ans['direct']-ref.target[group]).max(),flush=True)
                return ans
            parts.append(cached(path,signature(stamp,group),build))
    out={key:np.concatenate([m[key] for m in parts]) for key in parts[0]}
    validate(ref,slice(None),out,counts)
    np.testing.assert_allclose(out['direct'].sum(axis=0),ref.value,atol=5.e-9,rtol=0.)
    return out
