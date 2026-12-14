"""Z36b. Check independence by actual input identities before integrating over mask choices."""
from types import SimpleNamespace
import numpy as np
from scipy.sparse import csr_matrix
import pandas as pd
from . import inverse_control as c
from .compact import write_csv

e,m=c.e,c.m
d,k,cell=m.d,m.k,m.cell
s=c.stats


def count_common(sets,n):
    idx=np.concatenate(sets)
    ptr=np.cumsum([0]+[len(x) for x in sets])
    if not np.issubdtype(idx.dtype,np.integer) or idx.min()<0 or idx.max()>=n:
        raise ValueError('index range')
    a=csr_matrix((np.ones(len(idx),np.int32),idx,ptr),shape=(len(sets),n))
    if not a.has_canonical_format:
        raise ValueError('IDs must be unique and increasing')
    return (a@a.T).toarray()


def universe(ref,z):
    # Both optical changes and template contributions use the same global signs.
    # Include *all* local rows even if the source never contributes a valid pixel.
    with m.a.p.s.so.ilc_cov.strips() as inputs:
        cat=m.p.catalog(SimpleNamespace(inputs=inputs))
        ids=[]
        for i,block in enumerate(ref.blocks):
            origin=tuple(z['origin'][i])
            dec=(origin[0]-cat.h['CRPIX2']+1.)*cell.STEP
            patch=cell.Patch(None,None,dec,np.zeros(z['shape'][i],np.uint8),None,origin)
            rows=cat.patch_rows(patch)
            ids.append(np.sort(rows[:,3].astype(np.int32)))
        n=len(cat.rows)
    common=count_common(ids,n)
    np.testing.assert_array_equal(common.diagonal(),z['support'])
    if common.min()<0 or common.max()>80000:
        raise ArithmeticError('support')
    left,right=np.where(z['which']>=0)
    if common[left,z['which'][left,right]].min()==0:
        raise ArithmeticError('centering outside test support')
    return common


def classify(share,train):
    """Rows are tests and columns are optical patches."""
    if (share.shape!=train.shape or not np.array_equal(share,share.T) or np.any(share<0)
        or not np.isin(train,[0.,1.]).all()):
        raise ValueError('overlap dimensions')
    close=share>0
    target=train.astype(bool)
    if (target&close).any():
        raise ArithmeticError('training masks overlap test inputs')
    # Number of remote training patches with at least one common identity with h.
    num=target.astype(np.int32)@close.astype(np.int32)
    near=num==0
    far=(num>0)&(~close)
    mixed=(num>0)&close
    return near,far,mixed,num


def table(block,common,train):
    near,far,mixed,n=classify(common,train)
    for j,b in enumerate(block):
        active=train[j]>0
        yield dict(block=b,rows=common[j,j],shared_patches=np.sum(common[j]>0),
                   training=active.sum(),training_overlap=common[j,active].sum(),
                   local=near[j].sum(),other=far[j].sum(),mixed=mixed[j].sum(),
                   unresolved_source_sum=common[j,mixed[j]].sum(),largest_mix=n[j,mixed[j]].max(initial=0))


def run():
    ref,z=e.t.m.collect()
    common=universe(ref,z)
    tr=e.f.training(ref.blocks,24.)
    out=pd.DataFrame(table(ref.blocks,common,tr))
    print(out[['shared_patches','training_overlap','local','other','mixed','unresolved_source_sum']].agg(
               ['min','max','sum']).to_string())
    write_csv(s.OUT/'inverse_overlap.csv',out)


if __name__=='__main__':
    run()
