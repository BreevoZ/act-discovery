"""Z33. Joint transpose of the pair response and the two centering directions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import pair_adjoint as a
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

p,m,cell,al=a.p,a.m,a.cell,a.al
CASES=('main','low','high','strict','select5','mask5')
BATCH=3
CHUNK=5000
BASE=p.survey.BASE/'member'


def sample(v,band,ref,k):
    """Coverage and redshift membership for the projected random sky mean."""
    take=np.broadcast_to(ref.use[k],(len(v),len(ref.cases))).copy()
    valid=band[...,1]
    area=np.repeat(valid[:,None],len(ref.cases),axis=1)
    clear=None
    for j,c in enumerate(ref.cases):
        if c=='main':
            pass
        elif c=='low':
            take[:,j]&=v.z.values<.75
        elif c=='high':
            take[:,j]&=v.z.values>=.75
        elif c=='strict':
            take[:,j]&=p.s.fraction(band)>=.95
        elif c in ['mask5','select5']:
            if clear is None:
                clear=p.k.outside(band)
            take[:,j]&=p.s.fraction(clear)>=.8
            if c=='mask5':
                sel=take[:,j]
                area[sel,j]=clear[sel,...,1]
        elif c=='deep':
            take[:,j]&=v.kind.values%10>=3
        else:
            raise ValueError(c)
    return take,area


def coefficients(v,band,optical,ref,k):
    take,area=sample(v,band,ref,k)
    ids=v.list_id.values
    h=a.signed(optical,ids,ref.window)
    q=v.q.values[:,None]*take/ref.total
    y=q*m.R[ids,None]
    main=(q[:,:,None]*h[:,None]-y[:,:,None]*ref.center[None])@al.TRACE
    coeff=np.concatenate([main[:,:,None],y[:,:,None,None]*al.Q.T],axis=2)
    return coeff,area,take


def forward(ref,k):
    """Map responses corresponding to the centered and mean-sky templates."""
    y=ref.sky[k]/ref.total[...,None,None]
    return np.concatenate([ref.target[k][...,None,:],np.swapaxes(y@al.Q,-1,-2)],axis=-2)


def render(patch,tab,index,ref,k):
    ny,nx=patch.flag.shape
    d=len(ref.cases)
    count=np.zeros((d,3),int)
    buf=np.zeros((ny,nx+1,d*3))
    for start in range(0,len(tab),CHUNK):
        current=np.arange(start,min(start+CHUNK,len(tab)))
        band=cell.rings(patch.measure(indices=current))
        ok=p.s.fraction(band)>=.8
        if not ok.any():
            continue
        row=current[ok]
        v=tab.iloc[row]
        optical=index.measure(v.ra.values,v.dec.values,v.chi.values)
        b,area,take=coefficients(v,band[ok],optical,ref,k)
        for j in range(3):
            count[:,j]+=take[v.list_id.values==j].sum(axis=0)
        val=a.disk_coeff(b.reshape(len(row),d*3,3),np.repeat(area,3,axis=1),ref.filt)
        a.scatter(patch,row,val,buf)
    outside=np.repeat([x=='mask5' for x in ref.cases],3)
    w=a.finish(buf,patch.flag,outside)
    dc=w.sum(axis=(1,2))
    np.testing.assert_allclose(dc,0.,atol=2.e-11)
    actual=a.dot(w,patch).reshape(d,3,len(a.FIELDS))
    np.testing.assert_allclose(actual,forward(ref,k),atol=5.e-9,rtol=0.)
    return w,dict(block=ref.blocks[k],count=count,direct=actual,dc=dc,
                  shape=patch.flag.shape,origin=patch.origin)


def expected(ref,z):
    x=np.stack([a.s.select(z,c,'n') for c in ref.cases],axis=1)
    return x*ref.use[...,None]


def validate(values,counts,target,block):
    np.testing.assert_array_equal(values['block'],block)
    np.testing.assert_array_equal(values['count'],counts)
    np.testing.assert_allclose(values['direct'],target,atol=5.e-9,rtol=0.)
    if any(not np.isfinite(v).all() for v in values.values()):
        raise ArithmeticError('nonfinite survey summary')


def collect(name,tag,setup,project,read_only=True,cases=CASES,filt='broad',window='near_minus_far'):
    """A restart boundary includes the response and its survey normalization projections."""
    if not name.isidentifier():
        raise ValueError('stage')
    start=monotonic()
    z=p.collect(read_only=True)
    ref=a.design(z,cases,filt,window)
    blocks=ref.blocks
    target=np.stack([forward(ref,k) for k in range(len(blocks))])
    counts=expected(ref,z)
    stamp=signature(Path(__file__),a.version(ref,tag),target,counts,BATCH,CHUNK)
    paths=[BASE/name/f'{k:04d}.npz' for k in range(0,len(blocks),BATCH)]
    if any(not file.exists() for file in paths):
        if read_only:
            raise ValueError('run '+name+' first')
        p.s.verify()
        p.grid.native()
        cell.native()
        a.native()
    data=None
    parts=[]
    with p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j,file in enumerate(paths):
            group=np.arange(j*BATCH,min((j+1)*BATCH,len(blocks)))
            def build():
                nonlocal data
                if data is None:
                    data=a.Data(inputs,ref)
                    data.extra=setup(data)
                def work(k):
                    tab=data.a.iloc[data.group[blocks[k]]]
                    patch=cell.prepare(inputs,tab.ra.values,tab.dec.values,tab.chi.values,data.xy)
                    w,record=render(patch,tab,data.index,ref,k)
                    extra=project(data,k,patch,w)
                    if extra.keys()&record.keys():
                        raise ValueError('duplicate keys')
                    return {**record,**extra}
                output=stack(list(pool.map(work,group)))
                validate(output,counts[group],target[group],blocks[group])
                print(name,group[-1]+1,len(blocks),round(monotonic()-start,1),
                      abs(output['direct']-target[group]).max(),flush=True)
                return output
            parts.append(cached(file,signature(stamp,group),build))
    result={key:np.concatenate([d[key] for d in parts]) for key in parts[0]}
    validate(result,counts,target,blocks)
    return ref,result
