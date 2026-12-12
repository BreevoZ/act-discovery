"""W3c. Sufficient angular pair statistics and transfer of the original aperture estimator."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from scipy.spatial import cKDTree
from .edge_project import EDGES,incidence,ARCMIN
from .sky_basis import compile_local,F64,xyz
from .lrg_catalog import I64

# Store two samples per primary bin and several bins for the large-separation tail.
FINE=np.r_[np.arange(0.,3.,.5),
           np.column_stack([EDGES[:-2],(EDGES[:-2]+EDGES[1:-1])*.5]).ravel(),
           120.,150.,180.,210.,240.,270.,300.,330.,360.,420.,480.,600.,900.,np.inf]


@lru_cache(maxsize=1)
def native():
    i=ct.c_int
    f=compile_local('edge_pairs').edge_pairs
    f.argtypes=[i]*6+[F64]*5+[I64,I64]+[F64]*4+[I64,F64]
    f.restype=i
    return f


def rejected(x,y,cut=3.):
    """Sparse incidence on removed angular pairs. Coordinates are unit vectors."""
    d=2.*np.sin(cut*.5*ARCMIN)
    t=cKDTree(x)
    if y is None:
        i,j=t.query_pairs(d,output_type='ndarray').T
        k=np.sum((x[i]-x[j])**2,axis=1)<d*d
        return incidence(i[k],j[k],len(x))
    pairs=t.sparse_distance_matrix(cKDTree(y),d,output_type='ndarray')
    i,j=pairs['i'],pairs['j']
    k=np.sum((x[i]-y[j])**2,axis=1)<d*d
    return incidence(i[k],j[k]+len(x),len(x)+len(y))


def inputs(P,z,x,raw):
    """Aperture matrix, unit vectors, and columns alternating by weight scheme."""
    u=xyz(z.ra.values,z.dec.values)
    v=np.ascontiguousarray(np.column_stack([x,raw]),float)
    if len(u)!=len(x) or len(raw)!=len(x) or x.shape!=raw.shape or P.shape[1]!=len(x):
        raise ValueError('Unaligned input arrays')
    return P,np.ascontiguousarray(u,float),v


def accumulate(first,second,alpha,edges=FINE):
    same=second is None
    p,x,u=first
    q,y,v=first if same else second
    n,m=len(x),len(y)
    if (u.shape!=(n,2*len(alpha)) or v.shape!=(m,2*len(alpha)) or p.shape[0]!=q.shape[0]
            or x.shape!=(n,3) or y.shape!=(m,3) or p.shape[1]!=n or q.shape[1]!=m
            or not np.isfinite(alpha).all() or edges[0]!=0. or edges[-1]!=np.inf
            or not (np.diff(edges)>0.).all()):
        raise ValueError('Invalid data or bins')
    L=(p.T@q).tocsr()
    L.sum_duplicates()
    L.sort_indices()
    low=(2.*np.sin(edges[:-1]*.5*ARCMIN))**2
    degree=np.zeros((n if same else n+m,len(low)),np.int64)
    hist=np.zeros((len(low),4))
    a=np.asarray(p.mean(axis=0)).ravel()
    b=np.asarray(q.mean(axis=0)).ravel()
    d=np.asarray(p.multiply(p).mean(axis=0)).ravel()-a*a
    def f(z):
        return np.ascontiguousarray(z,float)
    def i(z):
        return np.ascontiguousarray(z,np.int64)
    status=native()(n,m,len(alpha),int(same),p.shape[0],len(low),f(x),f(y),
                  f(u*np.tile(alpha,2)),f(v),f(low),i(L.indptr),i(L.indices),f(L.data),
                  f(a),f(b),f(d),degree,hist)
    if status or not np.isfinite(hist).all():
        raise ValueError(f'Native angular sweep failed ({status})')
    np.testing.assert_allclose(hist[:,2].sum(),0.,atol=5.e-9)
    return degree,hist


def reduce_bins(degree,hist,edges=EDGES,fine=FINE):
    left=np.searchsorted(fine,edges[:-1])
    np.testing.assert_equal(fine[left],edges[:-1])
    return np.add.reduceat(degree,left,axis=1),np.add.reduceat(hist,left,axis=0)
