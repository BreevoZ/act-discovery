"""Z35. Draw exactly complementary masks on actual source identities."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import numpy as np
from . import thin_pairs as p
from .compact import signature

k,a,sh=p.k,p.a,p.sh
cell=p.cell
BASIS=k.BASIS
HOLE=(2.*np.sin(1.5*k.ARCMIN))**2
SEED=706553
DRAWS=16
CHUNK=4


def stamp():
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),k.stamp(),
               SEED,DRAWS,CHUNK,HOLE)


def signs(n,count=DRAWS,seed=SEED):
    if not 0<n<=2500000 or not 1<=count<=64:
        raise ValueError('catalog or draw count')
    rng=np.random.default_rng(seed)
    return 2*rng.integers(0,2,(n,count),dtype=np.int8)-1


@lru_cache(maxsize=1)
def native():
    f=a.p.grid.compile_local('thin_colors').thin_colors
    f.argtypes=[ct.c_int]*3+[ct.c_double]+[k.F64]*5
    f.restype=ct.c_int
    np.testing.assert_allclose(a.m.CROSS[:,0],[1.,-.5,-.5])
    return f


def neighbor(anchors,rows,s):
    """One signed unnormalized contribution per anchor, independent of the ACT field."""
    n,d=len(anchors),s.shape[-1]
    if not (1<=d<=64 and n<=120000 and len(rows)<=80000):
        raise ValueError('draw dimensions')
    val=np.zeros((n,2,d))
    code=native()(n,len(rows),d,HOLE,k.checked(anchors,(n,11)),
           k.checked(rows,(len(rows),9)),k.checked(s,(len(rows),d)),BASIS,val)
    if code or not np.isfinite(val).all():
        raise ArithmeticError(('signed optical',code))
    return val.transpose(0,2,1)


def fluctuations(anchors,rows,s,baseline):
    """Each sign pair enters linearly in either leg and quadratically in their product."""
    j=anchors[:,8].astype(int)
    if ((j>=0)!=(anchors[:,7]==0.)).any() or (j>=len(rows)).any() or (j < -1).any():
        raise ValueError('anchor/source identities')
    own=np.zeros((len(j),s.shape[1],1))
    own[j>=0,:,0]=s[j[j>=0]]
    left=own*baseline[:,None]
    right=neighbor(anchors,rows,s)
    return np.stack([left,right,own*right],axis=2)
