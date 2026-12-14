"""Z36. Retained-only repeated terms for a census target, before centering."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import inverse_kernel as k
from .compact import signature
from .pair_reference import cached

d,a,p=k.d,k.a,k.p
cell=d.cell
BASE=p.op.BASE/'inverse_pairs'
WORKERS=4


def neutral():
    return np.zeros((2,k.P)),np.zeros((2,k.P,2,k.D))


def geometry(data,i):
    cat,draw,_,_=data.extra
    original,patch=d.make_patch(data,i)
    rows=cat.patch_rows(patch)
    tab,anchors,elig,band,count=d.k.inputs(data,i,cat,rows,original,patch)
    main=elig[:,0]>0.
    x=anchors[main]
    use=elig[main,:1]
    return patch,rows,x,band[main],use,count[0],draw[rows[:,3].astype(int)]


def compute(data,i):
    _,_,records,z=data.extra
    patch,rows,x,band,use,count,mark=geometry(data,i)
    np.testing.assert_array_equal(count,z['count'][i])
    real=x[:,8]>=0.
    ids=np.sort(rows[x[real,8].astype(int),3].astype(np.int32))
    np.testing.assert_allclose(x[real,6],rows[x[real,8].astype(int),4],atol=1.e-12,rtol=1.e-12)
    if len(x):
        coef=d.k.profile(band,use)
        raw,terms=k.repeat(patch,rows,x,mark,coef)
    else:
        raw,terms=neutral()
    errors=[d.close(raw,records[i]['raw'][0]@d.FEATURES,tol=3.e-7)]
    # Cross-check the even optical term of a realization using real pairs only.
    u=k.cross(rows,x[real],mark)
    twice=np.einsum('nd,njd->dj',mark,u)
    src=z['t'][i,:,2]
    errors.append(d.close(twice/(2.*data.ref.total[0]),src,tol=1.e-10))
    return dict(block=data.ref.blocks[i],ids=ids,check=np.array(errors),even=src,
           raw=raw/data.ref.total[0],terms=terms/data.ref.total[0])


def file(b):
    return BASE/f'{int(b):05d}.npz'


def validate(ans,block,n,base):
    if (ans['block']!=block or len(ans['ids'])!=n or np.any(np.diff(ans['ids'])<=0)
        or ans['terms'].shape!=(2,k.P,2,k.D) or not all(np.isfinite(x).all() for x in ans.values())):
        raise ValueError('retained terms')
    np.testing.assert_allclose(ans['raw'],base,rtol=2.e-10,atol=5.e-11)


def collect(read_only=True):
    start=monotonic()
    ref,records,version=p.stage()
    old,z=d.collect()
    np.testing.assert_array_equal(ref.blocks,old.blocks)
    tag=signature(Path(__file__),Path(d.__file__),version,k.stamp(),z['count'],z['t'])
    blocks=ref.blocks
    fresh=any(not file(b).exists() for b in blocks)
    final=[]
    if fresh:
        if read_only:
            raise ValueError('run inverse_pairs first')
        k.native()
        a.p.s.verify()
        cell.native()
        a.p.grid.native()
    with a.p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=WORKERS) as pool:
        if fresh:
            data=a.Data(inputs,ref)
            cat=p.catalog(data)
            data.extra=cat,k.c.signs(len(cat.rows)),records,z
        def work(i):
            def build():
                if not fresh:
                    raise ValueError('archive disappeared')
                return compute(data,i)
            b=blocks[i]
            ans=cached(file(b),signature(tag,int(b)),build)
            validate(ans,b,z['count'][i,0],records[i]['raw'][0]@d.FEATURES/ref.total[0])
            return ans
        for j in range(0,len(blocks),WORKERS):
            part=list(pool.map(work,range(j,min(j+WORKERS,len(blocks)))))
            final.extend(part)
            if fresh or len(final)==len(blocks):
                print('inverse_pairs',len(final),len(blocks),round(monotonic()-start,2),
                      np.stack([v['check'] for v in part]).max(axis=0),flush=True)
    ids=np.concatenate([v['ids'] for v in final])
    if len(np.unique(ids))!=len(ids):
        raise ArithmeticError('duplicate anchor')
    return ref,records,final,tag


if __name__=='__main__':
    ref,_,rows,_=collect(False)
    print('real anchors',sum(len(v['ids']) for v in rows),'maxima',
          np.stack([v['check'] for v in rows]).max(axis=0))
