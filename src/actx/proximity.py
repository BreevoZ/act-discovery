"""W3e. Direct line-of-sight pair similarity without interpolating galaxy maps."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from .edge_accumulate import F64,I64,xyz,compile_local,rejected
from .edge_project import EDGES,ARCMIN,Projection
from .ucenter_kernel import norm2

CUTS=np.array([.0005,.001,.002,.003,.005,.0075,.01,.015,.02,.025,.035,.05,.065,.08,.1,.13,.16])
INTERVALS=[(0.,k) for k in CUTS]+[(.01,.025),(.025,.05),(.05,.08),(.08,.13)]


@lru_cache(maxsize=1)
def native():
    i=ct.c_int
    f=compile_local('proximity').proximity
    f.argtypes=[i]*5+[F64]*4+[ct.c_double,I64,F64,F64]
    f.restype=i
    return f


def points(d):
    w=d[['balanced','raw']].to_numpy(float)
    w/=w.mean(axis=0)
    return np.ascontiguousarray(np.column_stack((xyz(d.ra.values,d.dec.values),
                                                 np.log1p(d.z.values),w)),float)


def accumulate(a,b=None,edges=EDGES,cuts=CUTS,min_z=0.):
    within=b is None
    y=a if within else b
    n,m=len(a),len(y)
    if not (a.shape==(n,6) and y.shape==(m,6) and np.isfinite(a).all() and np.isfinite(y).all()
            and (np.diff(edges)>0.).all() and edges[-1]==np.inf and (np.diff(cuts)>0.).all()
            and cuts[0]>0. and edges[0]>=0. and edges[-2]<10800.):
        raise ValueError('Invalid limits or mark data')
    chord=np.ascontiguousarray((2.*np.sin(.5*ARCMIN*edges[:-1]))**2,float)
    D=np.zeros((n if within else n+m,len(chord)),dtype=np.int64)
    partner=np.zeros((2 if min_z>0. else 1,*D.shape,2))
    U=partner[0]
    hist=np.zeros((len(chord),len(cuts)+1,2))
    status=native()(n,m,int(within),len(chord),len(cuts),np.ascontiguousarray(a,float),
                    np.ascontiguousarray(y,float),chord,np.ascontiguousarray(cuts,float),min_z,D,partner,hist)
    if status:
        raise ValueError(f'Pair sweep failed ({status})')
    u=a[:,4:] if within else np.vstack((a[:,4:],b[:,4:]))
    np.testing.assert_allclose(np.einsum('ijk,ik->jk',U,u),2.*hist.sum(axis=1),atol=1.e-7,rtol=1.e-9)
    if min_z>0.:
        return D,U,hist,partner[1]
    return D,U,hist


def radial_indices(a,b,cuts):
    """End indices for the strict condition |a-b| < cut, including floating-point ties."""
    index=np.argsort(b)
    t=b[index]
    z=a[:,None]
    # Directly compare rounded differences with the same strict cuts as the native code.
    # This also handles a repeated value exactly on one of the two boundaries.
    def boundary(left):
        h=np.searchsorted(t,z-cuts,side='right') if left else np.searchsorted(t,z+cuts)
        def before(j):
            x=t[j.clip(0,len(t)-1)]
            return z-x>=cuts if left else x-z<cuts
        larger=(h<len(t))&before(h)
        smaller=(h>0)&~before(h-1)
        if larger.any():
            h[larger]=np.searchsorted(t,t[h[larger]],side='right')
        if smaller.any():
            h[smaller]=np.searchsorted(t,t[h[smaller]-1])
        if ((h<len(t))&before(h)).any() or ((h>0)&~before(h-1)).any():
            raise ValueError('Nonmonotone separation boundaries')
        return h
    lo,hi=boundary(True),boundary(False)
    return index,lo,hi


def radial_sums(a,b,weights,cuts):
    """Weighted neighbor totals for symmetric bands."""
    index,lo,hi=radial_indices(a,b,cuts)
    prefix=np.r_[0.,np.cumsum(weights[index],dtype=np.longdouble)]
    return np.asarray(prefix[hi]-prefix[lo],float)


def kernel_norm(r,s,A,B,K,L):
    """Frobenius square of u_i v_j (k_ij - A_i - B_j). K,L sum squared partner weights."""
    first=r@K
    np.testing.assert_allclose(first,s@L,rtol=1.e-9,atol=1.e-6)
    term=first-2.*(r@(A*K)+s@(B*L))
    return term+s.sum()*(r@(A*A))+r.sum()*(s@(B*B))+2.*(r@A)*(s@B)


def kernel(x,y,U,hist,proj,j,cuts=CUTS,intervals=INTERVALS):
    same=y is None
    if same:
        y=x
    l,r=x[:,3],y[:,3]
    u,v=x[:,4+j],y[:,4+j]
    mask=np.r_[0.,cuts]
    i0,i1=np.searchsorted(mask,np.asarray(intervals)).T
    np.testing.assert_equal(np.column_stack([mask[i0],mask[i1]]),np.asarray(intervals))
    if not (i0<i1).all():
        raise ValueError('Invalid spectral interval')
    def windows(cum):
        t=np.column_stack([np.zeros(len(cum)),cum])
        return t[:,i1]-t[:,i0]
    J=windows(np.cumsum(hist[...,j],axis=1))
    a=windows(radial_sums(l,r,v,cuts))/v.sum()
    b=a if same else windows(radial_sums(r,l,u,cuts))/u.sum()
    pi=(u@a)/u.sum()
    np.testing.assert_allclose(pi,(v@b)/v.sum(),rtol=1.e-9,atol=1.e-12)
    # A band covering the complete observed support is a constant kernel.
    # Handle this algebraic zero explicitly before subtracting large nearly equal totals.
    L,R=l[u>0.],r[v>0.]
    width=max(L.max()-R.min(),R.max()-L.min())
    constant=((mask[i0]==0.)&(mask[i1]>width))|(mask[i0]>width)
    a=a-.5*pi
    b=b-.5*pi
    left=u[:,None]*a
    right=v[:,None]*b
    # Every allowed edge contributes twice to U, once for each endpoint.
    shifts=left if same else np.vstack([left,right])
    raw=J-U[...,j].T@shifts
    bad=proj.bad
    i,k=bad.indices.reshape(-1,2).T
    if not same:
        k=k-len(x)
    d=abs(l[i]-r[k])
    near=(d[:,None]>=mask[i0])&(d[:,None]<mask[i1])
    omitted=(u[i]*v[k])[:,None]*(near-a[i]-b[k])
    vertex=-(bad.T@omitted)
    diag=(u*u)[:,None]*((mask[i0]==0.)-2.*a)
    if same:
        vertex-=diag
    if constant.any():
        np.testing.assert_allclose(raw[:,constant]/np.maximum(1.,proj.count[:,None]),0.,atol=1.e-9)
        raw[:,constant]=0.
        vertex[:,constant]=0.
        diag[:,constant]=0.
    score=proj.project(raw,vertex)
    # Spectral centering makes the complete (including diagonal) matrix have zero row sums.
    # Normalize the cancellation check by the total uncentered weight of all pairs.
    delta=raw.sum(axis=0)-vertex.sum(axis=0)*.5
    if abs(delta).max()>1.e-12*(u.sum()*v.sum()):
        raise ValueError('Unbalanced radial sums after angular projection')
    G=windows(radial_sums(l,r,v*v,cuts))
    H=G if same else windows(radial_sums(r,l,u*u,cuts))
    size=kernel_norm(u*u,v*v,a,b,G,H)
    size[constant]=0.
    if same:
        size=np.array([norm2(t,d) for t,d in zip(size,diag.T)])
        var=size/(len(x)*(len(x)-3))
    else:
        var=size/((len(x)-1)*(len(y)-1))
    return score,var,pi


def process(x,y):
    D,U,H=accumulate(x,y)
    bad=rejected(x[:,:3],None if y is None else y[:,:3])
    proj=Projection(D,bad,None if y is None else len(x))
    z=[kernel(x,y,U,H,proj,j) for j in range(2)]
    score,var,pi=[np.stack(t) for t in zip(*z)]
    return dict(score=score,noise=var,baseline=pi,gram=proj.G,cov=proj.inv,
                edges=proj.count.sum(),rejected=bad.shape[0])
