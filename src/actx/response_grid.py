"""W4a. Explicit quadrature windows for the dual-graph statistic on both actual samples."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from time import monotonic
import numpy as np
from .edge_accumulate import compile_local,F64,I64,rejected
from .edge_project import EDGES,Projection,ARCMIN
from .dual_fields import SCALES,FILTERS,CHANNELS,WEIGHTS,SETS,points,setup,FOLDER,optical,atomic
from .dual_radial import Radial,REMOTE,DISTANT
from .dual_stats import read

DT=200
DS=4000
# Subdivide angular bands. Even a bin of zero signed total can contribute for a curved template.
FINE=np.r_[np.arange(3.,30.,.5),np.arange(30.,60.,1.5),np.arange(60.,120.,2.5),
           np.arange(120.,720.,10.),900.,np.inf]
assert np.isin(EDGES,FINE).all()


@lru_cache(maxsize=1)
def native():
    f=compile_local('response_grid').window_grid
    f.argtypes=[ct.c_int]*9+[F64]*5+[I64,F64]
    f.restype=ct.c_int
    return f


def dims(limits):
    lo,hi=np.log1p(limits)
    offset=int(np.floor(lo*DT))
    nt=int(np.ceil(hi*DT))-offset
    ns=int(np.ceil((hi-lo)*DS))
    return offset,nt,ns


def sweep(x,y,limits,full_covariance=False):
    same=y is None
    z=x if same else y
    u=np.column_stack([x[:,4],np.ones(len(x))])
    v=None if same else np.column_stack([y[:,4],np.ones(len(y))])
    R=[Radial(x[:,3],None if same else y[:,3],u[:,j],None if same else v[:,j],
              REMOTE,DISTANT) for j in range(2)]
    a=np.column_stack([r.a for r in R])
    C=np.column_stack([r.c for r in R])
    offset,nt,ns=dims(limits)
    p=np.ascontiguousarray(np.c_[x[:,:4],u,a[:len(x)]],float)
    q=p if same else np.ascontiguousarray(np.c_[y[:,:4],v,a[len(x):]],float)
    cut=(2.*np.sin(.5*ARCMIN*FINE[:-1]))**2
    D=np.zeros((len(a),len(cut)),np.int64)
    L=np.zeros((1 if same else 2,ns,nt,2))
    if not (0<=offset<=300 and nt<=128 and ns<=1600 and p.shape==(len(x),8) and
            q.shape==(len(z),8) and np.isfinite(p).all() and np.isfinite(q).all()):
        raise ValueError('Invalid quadrature range or sample')
    code=native()(len(x),len(z),int(same),len(cut),ns,offset,nt,DT,DS,p,q,cut,
                  np.ascontiguousarray(REMOTE[:-1]),np.ascontiguousarray(C),D,L)
    if code:
        raise ValueError(f'Invalid pair bin ({code})')
    left=np.searchsorted(FINE,EDGES[:-1])
    d=np.add.reduceat(D,left,axis=1)
    bad=rejected(x[:,:3],None if same else y[:,:3])
    P=Projection(d,bad,None if same else len(x))
    h,g=P.weights(FILTERS)
    fine=np.searchsorted(EDGES,FINE[:-1],side='right')-1
    H=.5*D.sum(axis=0)[:,None]*h[fine]-D.T@g
    angular_error=abs(np.add.reduceat(H,left,axis=0)-FILTERS).max()
    total=L.sum(axis=(0,2))
    ids=np.rint(DS*REMOTE[:-1]).astype(int)
    radial_error=max(abs(total[:ids[0]]).max(),abs(np.add.reduceat(total,ids,axis=0)-DISTANT).max())
    if max(angular_error,radial_error)>5.e-9:
        raise ValueError('Inconsistent response totals')
    angular_cov=FILTERS.T@h
    factor=R[0].dim*np.array([r.norm[0,0] for r in R])
    var=factor[:,None,None]*angular_cov if full_covariance else np.outer(factor,(FILTERS*h).sum(axis=0))
    return H,L,var,[angular_error,radial_error]


def path(tag,j):
    return FOLDER/f'windows_{tag}_{j}.npz'


def run(a,tag,workers=5):
    start=monotonic()
    native()
    q,c,z0=setup(a,tag)
    idx=[g.groupby('region').indices for g in c]
    blocks=np.unique(q.region.values)
    base=read(tag)
    np.testing.assert_equal(base['block'],blocks)
    limits=SETS[tag][2:]
    offset,nt,ns=dims(limits)
    for pair,(i,j) in enumerate(CHANNELS):
        H=np.zeros((len(blocks),len(FINE)-1,len(SCALES)))
        L=np.zeros((len(blocks),1 if i==j else 2,ns,nt,2))
        errors=[]
        def work(b):
            def get(k):
                return points(c[k].iloc[idx[k][b]])
            return sweep(get(i),None if i==j else get(j),limits)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for k,(h,l,v,e) in enumerate(pool.map(work,blocks)):
                np.testing.assert_allclose(v,base['variance'][k,pair,:,:,-1],rtol=1.e-10)
                H[k]=h
                L[k]=l
                errors.append(e)
        # Compact only the nonempty cells of the triangular spectroscopic support.
        take=np.nonzero((L!=0.).any(axis=(0,4)))
        orient,sep,mid=take
        t=(mid+offset+.5)/DT
        gap=(1.-2.*orient)*(sep+.5)/DS
        mass=L[(slice(None),)+take]
        atomic(path(tag,pair),block=blocks,n=base['n'],angular=H,theta=FINE,midpoint=t,
               gap=gap,radial=mass,weights=WEIGHTS,scales=SCALES,error=np.asarray(errors))
        print(tag,pair,len(t),np.max(errors,axis=0),round(monotonic()-start,1),flush=True)
        del H,L,mass


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        run(a,tag)

