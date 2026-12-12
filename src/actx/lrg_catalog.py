"""Q. Weighted and raw angular counts from DESI DR1 iron LRG v1.5."""
from functools import lru_cache
import ctypes as ct
from time import monotonic
import numpy as np
from astropy.io import fits
from .sky_basis import compile_local,F64
from .angular_analysis import data
from .bridge_measure import atomic
from .fetch import raw,DERIVED
from .geometry import ARCMIN

I64=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
KEYS=['lrg_ngc','lrg_sgc','lrg_ngc_random','lrg_sgc_random']
EDGES=np.array([2./60.,.2,2.,3.,8.,12.,24.,30.,45.,60.])
DEPTH=2500.
PATH=DERIVED/'lrg_counts.npz'


def catalog():
    lengths=[fits.getheader(raw(k),ext=1)['NAXIS2'] for k in KEYS]
    rows=np.empty((sum(lengths),7))
    s=0
    for j,(k,n) in enumerate(zip(KEYS,lengths)):
        with fits.open(raw(k),memmap=True) as f:
            h=f[1]
            assert h.header['EXTNAME']=='LSS' and h.header['DESIDR']=='dr1'
            d=h.data
            v=rows[s:s+n]
            for i,col in enumerate(['RA','DEC','Z','WEIGHT','NTILE']):
                v[:,i]=d[col]
            v[:,5]=0.
            if j>=2:
                v[:,5]=1+(np.random.default_rng(60413+j-2).random(n)<1./3.)
            # Optional divide out the imaging systematics weight for both data and randoms.
            v[:,6]=v[:,3]/d['WEIGHT_SYS']
            assert np.isfinite(v).all() and (v[:,2]>.4).all() and (v[:,2]<1.1).all()
            assert v[:,3].min()>=0. and v[:,4].min()>=1.
            s+=n
    return rows


@lru_cache(maxsize=1)
def methods():
    lib=compile_local('lrg')
    i=ct.c_int
    lib.prepare.argtypes=[i,F64,I64,F64,i]
    lib.prepare.restype=i
    lib.accumulate.argtypes=[i,F64,I64,F64,i,F64,i,F64,F64,i]
    lib.accumulate.restype=i
    return lib


def summarize(rows):
    values=np.zeros((3,5))
    for j in range(0,len(rows),500000):
        block=rows[j:j+500000]
        for k in range(3):
            x=block[block[:,5]==k]
            w,d=x[:,3],x[:,4]
            values[k]+=[len(w),w.sum(),w@w,w[d>=3].sum(),x[:,6].sum()]
    assert values[:,0].sum()==len(rows)
    return values


class Sky:
    """A native 0.25 degree search grid with exact chord distances and longitude wrap."""
    def __init__(self,rows=None,workers=5):
        self.workers=workers
        if rows is None:
            rows=catalog()
        if not (0<workers<=12 and 0<len(rows)<2**31 and rows.shape[1]==7 and
                (rows[:,0]>=0.).all() and (rows[:,0]<360.).all() and (abs(rows[:,1])<90.).all() and
                np.isin(rows[:,5],[0,1,2]).all()):
            raise ValueError('Invalid LRG rows')
        self.totals=summarize(rows)
        self.index=np.zeros(1440*720+1,dtype=np.int64)
        self.records=np.empty_like(rows,order='C')
        ret=methods().prepare(len(rows),np.ascontiguousarray(rows),self.index,self.records,workers)
        if ret or self.index[-1]!=len(rows) or (np.diff(self.index)<0).any():
            raise RuntimeError('Bad LRG grid')

    def counts(self,a,delta=0.,edges=EDGES,cuts=(.025,.08)):
        centers=np.column_stack([(a.ra.values+delta)%360.,a.dec.values,a.z.values])
        edges=np.ascontiguousarray(edges,dtype=float)
        assert (np.diff(edges)>0).all() and edges[0]>0 and np.isfinite(centers).all()
        assert (centers[:,2]>0).all() and (abs(centers[:,1])<88.).all()
        # object, data / background / guard, angular ring, redshift band, sign, weight choice
        cuts=np.ascontiguousarray(cuts,dtype=float)
        assert cuts.ndim==1 and (np.diff(cuts)>0).all() and cuts[0]>0.
        out=np.zeros((len(a),3,len(edges),len(cuts)+1,2,5))
        status=methods().accumulate(len(a),centers,self.index,self.records,len(edges),edges,
                                    len(cuts),cuts,out,self.workers)
        if status or not np.isfinite(out).all():
            raise RuntimeError('Angular accumulation failed')
        return out


def area(r):
    return 4*np.pi*np.sin(.5*np.asarray(r)*ARCMIN)**2*(180./np.pi)**2


def coverage(x,edges=EDGES,guard=2):
    # A guard and background split before the angular cut avoids selecting on the same random counts.
    density=DEPTH*(1./3. if guard==2 else 2./3.)
    n=x[:,guard,:,:,:,0].sum(axis=(-2,-1))
    return np.column_stack([n[:,edges<=r].sum(axis=1)/(density*area(r)) for r in [8.,30.]])


def keep(cov,req8=.6,req30=.7):
    return (cov[:,0]>=req8)&(cov[:,1]>=req30)


def read(a):
    with np.load(PATH) as z:
        np.testing.assert_equal(a.id.values,z['ids'])
        np.testing.assert_equal(z['edges'],EDGES)
        return z['x'],z['totals']


def main():
    start=monotonic()
    a=data(['cib4'])[0]
    sk=Sky()
    print('cartesian grid',sk.totals.round(2),round(monotonic()-start,1),flush=True)
    x=sk.counts(a)
    atomic(PATH,ids=a.id.values,edges=EDGES,x=x,totals=sk.totals)
    for guard in [2,1]:
        c=coverage(x,guard=guard)
        use=keep(c)
        print('guard',guard,'n',use.sum(),'coverage',c[use].mean(axis=0),flush=True)
    print('runtime',round(monotonic()-start,1))


if __name__=='__main__':
    main()
