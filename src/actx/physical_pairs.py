"""R2. Close DESI pairs with angular scale determined at WH24 redshift."""
from time import monotonic
import json
import hashlib
import argparse
import numpy as np
from scipy.spatial import cKDTree
from .los_sample import sample
from .lrg_catalog import catalog,summarize,KEYS,ARCMIN
from .exclusion import arcmin_mpc
from .robustness import xyz
from .bridge_measure import atomic
from .fetch import DATA,DERIVED

ROOT=DERIVED/'physical'
BATCH=5000
LIMIT=6.01


def signature(a):
    checks=json.loads((DATA/'checksums.json').read_text())
    digests=''.join(checks[k]['sha256'] for k in KEYS)
    h=hashlib.sha256(f'v1 {BATCH} {LIMIT} {digests}'.encode())
    h.update(a[['id','ra','dec','z']].values.tobytes())
    return h.hexdigest()


def distance(z):
    return 1./(arcmin_mpc(np.asarray(z))*ARCMIN)


class Neighborhoods:
    def __init__(self,rows):
        self.totals=summarize(rows)
        self.table=rows[rows[:,5]!=2.]
        self.tree=cKDTree(xyz(self.table[:,0],self.table[:,1]))

    def pairs(self,a,limit=LIMIT,workers=5):
        z=a.z.values
        D=distance(z)
        pos=xyz(a.ra.values,a.dec.values)
        values=self.tree.query_ball_point(pos,2*np.sin(.5*limit/D),return_sorted=True,workers=workers)
        n=np.array(list(map(len,values)))
        i=np.repeat(np.arange(len(z)),n)
        j=np.concatenate(values).astype(np.int64)
        v=self.tree.data[j]-pos[i]
        chord=np.sqrt(np.einsum('ij,ij->i',v,v))
        theta=2*np.arcsin(.5*chord)
        r=D[i]*theta
        assert (r<=limit+1.e-10).all() and len(a)<65536
        dz=(self.table[j,2]-z[i])/(1.+z[i])
        group=self.table[j,5].astype(np.int8)
        return dict(i=i.astype(np.uint16),r=r,u=dz,g=group,w=self.table[j,3],
                    high=(self.table[j,4]>=3.),unweighted_sys=self.table[j,6],D=D)


def chunks(a):
    for first in range(0,len(a),BATCH):
        yield a.iloc[first:first+BATCH],ROOT/f'{first:06}.npz'


def read(a):
    meta=signature(a)
    for b,path in chunks(a):
        with np.load(path) as z:
            if z['sig']!=meta:
                raise ValueError('Incompatible physical pair cache')
            np.testing.assert_equal(z['ids'],b.id.values)
            yield b,{k:z[k] for k in z.files if k not in ['sig','ids']}


def main(resume):
    start=monotonic()
    ROOT.mkdir(parents=True,exist_ok=True)
    a=sample()
    index=Neighborhoods(catalog())
    meta=signature(a)
    n=0
    print('grid ready',round(monotonic()-start,1),flush=True)
    for k,(b,path) in enumerate(chunks(a)):
        if resume and path.exists():
            with np.load(path) as z:
                assert z['sig']==meta
                np.testing.assert_equal(z['ids'],b.id.values)
                n+=len(z['i'])
            continue
        x=index.pairs(b)
        n+=len(x['i'])
        atomic(path,sig=meta,ids=b.id.values,totals=index.totals,**x)
        if k%5==0:
            print(k,n,round(monotonic()-start,1),flush=True)
    print('angular pairs',n,round(monotonic()-start,1))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--resume',action='store_true')
    main(p.parse_args().resume)
