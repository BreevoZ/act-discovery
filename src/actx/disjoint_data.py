"""Z15. Compact signed and unsigned support by sky region and prespecified cuts."""
from pathlib import Path
from time import monotonic
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from . import disjoint as g,quartet_data as d,cluster_partition as cp,measure
from .geometry import ARCMIN
from .compact import signature,write_npz

q,vd,va=g.q,d.vd,d.va
TAGS=['cmass','low','high','elg']
LIMITS={**d.w.LIMITS,'elg':(.8,1.6)}
BASE=vd.FOLDER/'compact'/'disjoint'
GAPS=['gap0','gap1','gap2','gap3']
PAIRS=['lower','upper','mixed']
BOTH=['all','wide','strict','local','density','edge','outside']+GAPS
FIELDS=['one','y','cib','triple','temperature','clip','act']
OUT=d.OUT


def tracer(tag):
    return 'elg' if tag=='elg' else d.w.tracer(tag)


def keys(tags):
    base=signature(Path(__file__),Path(g.__file__),Path(q.__file__),Path(vd.__file__),
          Path(va.__file__),Path(measure.__file__),Path(cp.__file__),Path(cp.catalog.__file__),
          Path(d.__file__),Path(d.w.__file__),cp.DATA/'checksums.json',cp.raw('act'))
    dep={s:d.source_key(s) for s in sorted(set(map(tracer,tags)))}
    return {(tag,band):signature(base,tag,band,LIMITS[tag],dep[tracer(tag)])
            for tag in tags for band in g.WINDOWS}


def path(tag,band):
    return BASE/f'{tag}_{band}.npz'


def population(tag):
    s=tracer(tag)
    a=vd.sample(s)
    if va.RADII[1]!=2.1 or va.COLUMNS!=['tsznull','cib4','y4','triple']:
        raise ValueError('Z1 channels')
    lo,hi=LIMITS[tag]
    use=(a.z>lo)&(a.z<hi)
    y=va.read(s,a)[use.values,1,:]
    if not np.isfinite(y).all() or not a.id.is_unique:
        raise ValueError('aperture data')
    return a.loc[use].reset_index(drop=True),y


def variants(band):
    return BOTH+(PAIRS if band=='near' else [])


@dataclass
class Sample:
    xyz:np.ndarray
    velocity:np.ndarray
    block:np.ndarray
    strict:np.ndarray
    density:np.ndarray
    central:np.ndarray
    y:np.ndarray

    @classmethod
    def make(cls,a,y,limits):
        x,v=q.sphere(a)
        n=cKDTree(x).query_ball_point(x,2.*np.sin(5.*ARCMIN),return_length=True,workers=4)
        lo,hi=q.C*np.log1p(limits)
        edge=(v>=lo+6250.)&(v<=hi-6250.)
        if n.min()<1 or len(y)!=len(a):
            raise ValueError('sample')
        return cls(x,v,a.block.values,a.strict.values,n,edge,y)


def columns(s,t,catalog,band):
    v=s.velocity[t.row]
    dv=v[:,1::2]-v[:,::2]
    lo,hi=g.WINDOWS[band]
    if (dv<lo).any() or (dv>=hi).any():
        raise ValueError('cross-edge orientation')
    block=measure.sky_blocks(*q.coordinates(t.center))
    dist=catalog.query(t.center,workers=1)[0]
    y=s.y[t.row].mean(axis=1)
    values=np.column_stack([np.ones(len(t.row)),y[:,2],y[:,1],y[:,3],y[:,0],
                           np.clip(y[:,2],-5.,5.),dist<=2.*np.sin(1.5*ARCMIN)])
    sep=np.abs(v[:,0]+v[:,1]-v[:,2]-v[:,3])*.5
    binning=np.searchsorted([1000.,2500.,6000.],sep,side='right')
    w=dict(all=np.ones(len(t.row)),wide=t.minimum>=2.5,strict=s.strict[t.row].all(axis=1),
       local=(s.block[t.row]==block[:,None]).all(axis=1),density=(10./s.density[t.row].mean(axis=1))**2,
       edge=s.central[t.row].all(axis=1),outside=dist>2.*np.sin(10.*ARCMIN))
    w.update({k:binning==j for j,k in enumerate(GAPS)})
    if band=='near':
        late=(dv>=1500.).sum(axis=1)
        w.update(lower=late==0,upper=late==2,mixed=late==1)
    if list(w)!=variants(band):
        raise ValueError('variant order')
    return block,values,w


def aggregate(store,b,mat,w):
    """Sums over the few populated cells in this term batch."""
    if (b<0).any() or b.max()>=len(store):
        raise ValueError('cell')
    blocks,key=np.unique(b,return_inverse=True)
    a=np.empty((len(blocks),len(w),mat.shape[-1]))
    m=np.ascontiguousarray(mat.T)
    for j,weights in enumerate(w.values()):
        for k,v in enumerate(m):
            a[:,j,k]=np.bincount(key,weights=v*weights,minlength=len(blocks))
    store[blocks]+=a


def accumulate(s,catalog,band,batch=3500,workers=4):
    n=len(s.velocity)
    edges=g.graph(s.xyz,s.velocity,g.WINDOWS[band])
    vnames=variants(band)
    reg=np.zeros((31000,len(vnames),len(FIELDS)*2))
    member=np.zeros((2,n))
    nrow,tied=0,0
    for term in g.stream(s.xyz,edges,batch=batch,workers=workers):
        if len(term.row)==0:
            continue
        nrow+=len(term.row)
        tied+=np.sum(term.split>1)
        np.add.at(member[0],term.row,term.norm[:,None])
        np.add.at(member[1],term.row,term.sign[:,None])
        block,vals,w=columns(s,term,catalog,band)
        matrix=(vals[:,None,:]*term.w[:,:,None]).reshape(len(block),-1)
        aggregate(reg,block,matrix,w)
    support=reg[:,0,0]+reg[:,0,len(FIELDS)]
    ix=support>0
    if ix.sum()<6:
        raise ValueError('too little support')
    counts=reg[ix].reshape((ix.sum(),len(vnames),2,len(FIELDS)))
    size=counts[:,0,:,0].sum(axis=0)
    np.testing.assert_allclose(member.sum(axis=1),4.*np.array([size.sum(),size[0]-size[1]]))
    return dict(block=np.where(ix)[0],total=counts,population=n,edges=len(edges),nrow=nrow,
               ties=tied,members=np.sum(member[0]>0.),max_incidence=member[0].max(),
               eff_members=member[0].sum()**2/np.sum(member[0]**2),
               max_signed=abs(member[1]).max(),max_fraction=member[0].max()/member[0].sum())


def check(t,band):
    x=t['total']
    v=variants(band)
    b=t['block']
    if (x.shape!=(len(b),len(v),2,len(FIELDS)) or not (np.diff(b)>0).all()
        or np.any(x[:,:,:,0]<0.) or not np.isfinite(x).all() or
        t['members']>t['population'] or x[:,0,:,0].sum()>t['nrow']+1.e-6):
        raise ValueError('bad checkpoint')
    for parts in [GAPS]+([PAIRS] if band=='near' else []):
        np.testing.assert_allclose(x[:,0],x[:,[v.index(k) for k in parts]].sum(axis=1),
                                   rtol=1.e-10,atol=1.e-8)
    if (x[:,:,:,6]>x[:,:,:,0]+1.e-9).any():
        raise ValueError('catalog incidence')


def read(tag,band,key):
    with np.load(path(tag,band),allow_pickle=False) as z:
        t={k:z[k] for k in z.files if k not in ('ident','digest')}
        if str(z['ident'])!=key or str(z['digest'])!=signature(*t.values()):
            raise ValueError('disjoint summary integrity')
    check(t,band)
    return t


def run(tags=TAGS):
    key=keys(tags)
    start=monotonic()
    cat=None
    out={}
    for tag in tags:
        s=None
        for band in g.WINDOWS:
            k=key[tag,band]
            if not path(tag,band).exists():
                if s is None:
                    s=Sample.make(*population(tag),LIMITS[tag])
                if cat is None:
                    cat=cKDTree(cp.Catalogs.read().xy)
                t={name:np.asarray(a) for name,a in accumulate(s,cat,band).items()}
                check(t,band)
                write_npz(path(tag,band),ident=k,digest=signature(*t.values()),**t)
            t=read(tag,band,k)
            out[tag,band]=t
            print(tag,band,int(t['population']),int(t['edges']),int(t['nrow']),
                  t['total'][:,0,:,0].sum(axis=0),round(monotonic()-start,1),flush=True)
    return out


if __name__=='__main__':
    run()
