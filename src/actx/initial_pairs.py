"""S5. Reuse all R2 centers and obtain the inner 2.7 Mpc of the original physical pair lists."""
import numpy as np
import pandas as pd
from .physical_pairs import read,DERIVED
from .pivotal_pairs import INFO
from .aperture_pairs import E
from .bridge_measure import atomic

FILE=DERIVED/'initial_pairs.npz'
MAX=2.70


def table():
    a=pd.read_csv(INFO,float_precision='round_trip')
    assert a.id.is_unique
    np.testing.assert_allclose(a.ratio.values,a.r500.values*E(a.z.values)**(1./3.))
    return a


def compact(a):
    parts=[]
    for b,q in read(a):
        ok=q['r']<=MAX
        i=q['i'][ok]
        j=b.index.values[i].astype(np.int32)
        z=b.z.values[i]
        lrg=z+(1.+z)*q['u'][ok]
        parts.append(dict(i=j,z=lrg,**{k:q[k][ok] for k in
                     ['u','r','g','high','w','unweighted_sys']}))
    v={key:np.concatenate([d[key] for d in parts]) for key in parts[0]}
    v['totals']=q['totals']
    assert (np.diff(v['i'])>=0).all()
    return v


def inputs(lo=0.,hi=MAX):
    assert 0.<=lo<hi<=MAX
    a=table()
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        assert z['limit'].item()==MAX
        r=z['r']
        use=(r>=lo)&(r<=hi)
        p={k:z[k][use] for k in ['i','u','z','g','high','w','unweighted_sys']}
        p.update(r=r[use],totals=z['totals'],n=len(a),lo=lo,hi=hi)
    return a,p


if __name__=='__main__':
    a=table()
    p=compact(a)
    print('targets',len(a),'pairs',len(p['i']),flush=True)
    atomic(FILE,ids=a.id.values,limit=MAX,**p)
