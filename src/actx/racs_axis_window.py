"""Z108. Hermitian matrices and spin-2 sky windows of local-reference pair estimators."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix,eye,triu
from . import racs_axis_split as a

KINDS=['raw','split','shared','pooled']
STEP=1.e-4
MAXIMUM=1000


@dataclass
class Model:
    w: object
    geom: a.Geometry
    h: a.Kernel
    code: np.ndarray
    y: np.ndarray
    ok: np.ndarray
    count: np.ndarray
    support: np.ndarray
    scores: np.ndarray


def setup(w=None):
    if w is None:
        w=a.d.select(a.d.population(),'main')
    code=a.folds(w)
    y=np.exp(2.j*np.deg2rad(w.pa.values))
    p=a.Geometry.from_pairs(a.d.pairs(w))
    h=a.kernel(w)
    _,valid,_,(ok,count,scores)=a.fit(w,p,h,y,code,record=True)
    support=valid[p.i[ok]]&valid[p.j[ok]]
    np.testing.assert_array_equal(count,support.sum(axis=1))
    return Model(w,p,h,code,y,ok,count.astype(float),support,scores)


def projectors(m):
    n=len(m.w)
    for g in range(4):
        group=(m.code==g).astype(float)
        scale=m.h.norm@group
        norm=np.divide(1.,scale,out=np.zeros(n),where=scale>0.)
        k=m.h.numerator.multiply(group[None,:]).multiply(norm[:,None]).tocsr()
        k.eliminate_zeros()
        yield eye(n,format='csr')-k


def quadratic(m,key,ops):
    """Accumulate a real bilinear score over ordered group pairs and take its Hermitian part."""
    if key not in KINDS:
        raise ValueError('matrix kind')
    n=len(m.w)
    i,j=m.geom.i[m.ok],m.geom.j[m.ok]
    factor=m.geom.phase[m.ok]/len(i)
    if key=='raw':
        h=csr_matrix((factor,(i,j)),shape=(n,n))
    else:
        h=csr_matrix((n,n),dtype=complex)
        groups=m.count
        denom={'split':groups*(groups-1.),'shared':groups,'pooled':groups**2}[key]
        for ga,first in enumerate(ops):
            left=first.getH().tocsr()
            for gb,second in enumerate(ops):
                if (key=='shared' and ga!=gb) or (key=='split' and ga==gb):
                    continue
                k=m.support[:,ga]&m.support[:,gb]
                if not k.any():
                    continue
                link=csr_matrix(((factor/denom)[k],(i[k],j[k])),shape=(n,n))
                h=h+left@(link@second)
    h=(h+h.getH())*.5
    h.eliminate_zeros()
    h.sort_indices()
    if key in ['split','raw'] and np.count_nonzero(h.diagonal()):
        raise ArithmeticError('unexpected shared element')
    value=(m.y.conj()@(h@m.y))
    np.testing.assert_allclose(value,m.scores[:,KINDS.index(key)].mean(),atol=1.e-11)
    return h


def stats(m,h,key):
    diag=h.diagonal().real
    measured=np.vdot(m.y,h@m.y).real
    norm=np.vdot(h.data,h.data).real
    variance=norm-diag@diag
    return dict(kind=key,n=len(m.w),pairs=m.ok.sum(),elements=h.nnz,value=measured,
           diagonal=np.count_nonzero(diag),max_diagonal=np.max(abs(diag)),trace=diag.sum(),
           sd=np.sqrt(variance),norm=norm,absolute=abs(h.data).sum())


def radial(w,h,step=STEP):
    """Linear angular interpolation of Re(H_ij T_ij*) onto a bounded grid."""
    limit=int(np.ceil(8./step))+2
    weight=np.zeros(limit)
    weight[0]=h.diagonal().sum().real
    half=triu(h,k=1,format='coo')
    ra=w.ra.values
    dec=w.dec.values
    pos=a.d.r.o.rb.xyz(ra,dec)
    far=0.
    for k in range(0,half.nnz,150000):
        part=slice(k,k+150000)
        i,j=half.row[part],half.col[part]
        phase=a.d.a.transport(ra[i],dec[i],ra[j],dec[j])
        dist=a.d.r.d.arcsec(np.linalg.norm(pos[i]-pos[j],axis=1))/3600.
        far=max(far,dist.max())
        if far>7.2+1.e-8:
            raise ArithmeticError('matrix support')
        values=2.*(half.data[part]*phase.conj()).real
        raw=dist/step
        index=raw.astype(int)
        remainder=raw-index
        weight+=np.bincount(index,values*(1.-remainder),minlength=limit)
        weight+=np.bincount(index+1,values*remainder,minlength=limit)
    return weight,far


def basis(theta,lmax=MAXIMUM):
    """Wigner d^ell_22(theta) via cos(theta/2)^4 P^(0,4)_(ell-2)(cos theta)."""
    if lmax<2:
        raise ValueError('spin two requires ell >= 2')
    x=np.cos(theta)
    prev=np.cos(theta*.5)**4
    yield 2,prev
    if lmax>2:
        value=prev*(3.*x-2.)
        yield 3,value
    for k in range(2,lmax-1):
        u=2.*k+4.
        first=(u-1.)*(u*(u-2.)*x-16.)
        second=2.*(k-1.)*(k+3.)*u
        third=2.*k*(k+4.)*(u-2.)
        prev,value=value,(first*value-second*prev)/third
        yield k+2,value


def run():
    m=setup()
    ops=list(projectors(m))
    records=[]
    weights=[]
    for name in KINDS:
        h=quadratic(m,name,ops)
        row=stats(m,h,name)
        values,far=radial(m.w,h)
        # Each d is a matrix element of a rotation with generator norm <= ell.
        # Thus |d''| <= ell^2, and linear interpolation error <= ell^2 step^2/8.
        row.update(max_angle=far,step=STEP,
                   bound=row['absolute']*(MAXIMUM*np.deg2rad(STEP))**2/8.)
        print(name,h.nnz,row['value'],row['trace'],row['sd'],far,flush=True)
        del h
        records.append(row)
        weights.append(values)
    a.d.write('window_matrices',records)
    response=[]
    weights=np.stack(weights)
    grid=np.deg2rad(np.arange(weights.shape[1])*STEP)
    for ell,vec in basis(grid):
        score=weights@vec
        response.append(dict(ell=ell,**dict(zip(KINDS,score,strict=True))))
        if ell in [2,20,60,120,300,1000]:
            print(ell,score,flush=True)
    a.d.write('window_response',response)


if __name__=='__main__':
    run()
