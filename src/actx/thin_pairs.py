"""Z35. Repeated identities in the two optical legs of the original ACT integral."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import thin_kernel as k
from .compact import signature
from .pair_reference import cached

op,a,cell,sh=k.op,k.a,k.cell,k.sh
CASES=k.CASES
KEEP=[i for i,v in enumerate(CASES) if v!='mask5']
MAP=[KEEP.index(CASES.index('select5') if v=='mask5' else i) for i,v in enumerate(CASES)]
BASE=op.BASE/'thin_pairs'
WORKERS=4


def context():
    z=a.p.collect(read_only=True)
    ref=a.design(z,CASES)
    count=op.expected(ref,z)
    # Derivative wrt a real anchor gives DD-DR. A real neighbor gives DD-RD.
    coef=np.stack([a.m.D_ALL,a.m.D_ALL.T])
    targets=[]
    for j,case in enumerate(CASES):
        t=a.s.select(z,case,'optical')
        x=np.einsum('rpq,gpqi->gri',coef,t[:,:,:,0]-t[:,:,:,1])
        targets.append((x@k.BASIS)*ref.use[:,j,None,None])
    return ref,count,np.stack(targets,axis=1)


def version(ref,count,target):
    return signature(Path(__file__),a.version(ref,k.stamp()),count,target,KEEP,MAP)


def catalog(data):
    tab=a.p.c.sources('lrg')
    if len(tab)!=2138627:
        raise ValueError('input catalog')
    return k.Catalog(data.inputs[0],tab)


def encode(rows,identity):
    """The anchor factor occurs at most once. Two cases retain the same centers."""
    present=np.any(identity!=0.,axis=(1,2,3))
    idx=rows[present,3].astype(np.int32)
    order=np.argsort(idx)
    ids=idx[order]
    v=identity[present][order]
    own=v[:,:,0]
    active=np.any(own!=0.,axis=2)
    code=(active@(1<<np.arange(len(CASES)))).astype(np.uint8)
    first=active.argmax(axis=1)
    anchor=own[np.arange(len(first)),first]
    neighbor=v[:,KEEP,1]
    rec=dict(ids=ids,code=code,anchor=anchor,neighbor=neighbor)
    np.testing.assert_array_equal(decode(rec),v)
    return rec


def decode(rec):
    active=(rec['code'][:,None]&(1<<np.arange(len(CASES))))>0
    left=active[:,:,None]*rec['anchor'][:,None,:]
    return np.stack([left,rec['neighbor'][:,MAP]],axis=2)


def direct_check(patch,rows,anchors,elig,coef,i):
    """Crop to the aperture only for the independent angular calculation."""
    x,y=anchors[i,:2]
    pad=int(np.ceil(1.2*cell.maximum(anchors[i:i+1,5])[0]/cell.STEP))+3
    ny,nx=patch.flag.shape
    x0,y0=max(0,int(x)-pad),max(0,int(y)-pad)
    x1,y1=min(nx,int(x)+pad+1),min(ny,int(y)+pad+1)
    chart=cell.Patch(None,None,patch.dec0+cell.STEP*y0,patch.flag[y0:y1,x0:x1],None)
    v=anchors[i:i+1].copy()
    pos=rows.copy()
    small=elig[i:i+1]
    weight=coef[i:i+1]
    estimated=k.contract(patch,rows,v,small,weight)
    v[:,:2]-=[x0,y0]
    pos[:,:2]-=[x0,y0]
    actual=k.direct(chart,pos,v,small,weight)
    error=[]
    for t,u in zip(actual,estimated):
        np.testing.assert_allclose(t,u,rtol=1.e-8,atol=5.e-9)
        error.append(abs(t-u).max())
    return np.array(error)


def audit(data,index,patch,rows,tab,anchors,elig,coef,values):
    rng=np.random.default_rng([463813,int(data.ref.blocks[index])])
    sums=values[:,:2].sum(axis=1)
    j=np.unique(np.r_[np.argsort(sums)[-5:],rng.integers(len(tab),size=35)])
    t=tab.iloc[j]
    direct=data.index.measure(t.ra.values,t.dec.values,t.chi.values)
    shape=a.p.compress(direct)[:,0]
    correct=shape[:,0]-shape[:,1]
    np.testing.assert_allclose(correct,values[j,2:5],atol=3.e-9,rtol=5.e-10)
    errors=np.zeros(3)
    checked=0
    if index%11==0:
        # Alternate a densely populated real and synthetic anchor.
        good=np.flatnonzero((tab.list_id.values==0)==(index%2==0))
        if len(good):
            row=good[sums[good].argmax()]
            errors=direct_check(patch,rows,anchors,elig,coef,row)
            checked=1
    return np.array([len(j),abs(correct-values[j,2:5]).max(),checked,*errors])

def region(data,index):
    ref=data.ref
    block=ref.blocks[index]
    original=data.a.iloc[data.group[block]]
    patch=cell.prepare(data.inputs,original.ra.values,original.dec.values,original.chi.values,data.xy)
    rows=data.extra.patch_rows(patch)
    tab,anchors,use,bands,counts=k.inputs(data,index,data.extra,rows,original,patch)
    if len(anchors):
        coef=k.profile(bands,use)
        ids,raw,values=k.contract(patch,rows,anchors,use,coef)
        checks=audit(data,index,patch,rows,tab,anchors,use,coef,values)
        pair=(use!=0.).astype(float).T@values[:,:2]
        peak=values[:,:2].sum(axis=1).max()
    else:
        ids=np.zeros((len(rows),len(CASES),2,2))
        raw=np.zeros((len(CASES),2,*sh.SHAPE))
        checks=np.zeros(6)
        pair=np.zeros((len(CASES),2))
        peak=0.
    # Same aperture counts and same optical derivatives before and after the disk excision.
    np.testing.assert_array_equal(ids[:,CASES.index('mask5')],ids[:,CASES.index('select5')])
    np.testing.assert_allclose(raw[:,0,:,:,:3],0.,atol=1.e-8)
    return dict(block=block,support=len(rows),counts=counts,pair=pair.astype(np.int64),
               peak=peak,checks=checks,raw=raw.reshape(len(CASES),2,sh.NCOL),**encode(rows,ids))


def validate(row,block,count,target):
    if (row['block']!=block or np.any(np.diff(row['ids'])<=0) or row['support']<len(row['ids'])
        or any(not np.isfinite(v).all() for v in row.values())):
        raise ArithmeticError('area record')
    np.testing.assert_array_equal(row['counts'],count)
    optical=decode(row).sum(axis=0)
    np.testing.assert_allclose(optical,target,atol=3.e-7,rtol=2.e-10)
    return abs(optical-target).max()


def file(block):
    return BASE/f'{int(block):05d}.npz'


def record(info,base,i,data=None):
    ref,count,target=info
    block=ref.blocks[i]
    def builder():
        if data is None:
            raise ValueError('run thin_pairs first')
        r=region(data,i)
        validate(r,block,count[i],target[i])
        return r
    r=cached(file(block),signature(base,i,int(block)),builder)
    r['optical_error']=validate(r,block,count[i],target[i])
    return r


def stage(read_only=True,limit=None):
    info=context()
    ref=info[0]
    base=version(*info)
    n=len(ref.blocks)
    if limit is not None:
        n=min(n,limit)
    fresh=any(not file(b).exists() for b in ref.blocks[:n])
    if fresh:
        if read_only:
            raise ValueError('run thin_pairs first')
        k.native()
        a.p.s.verify()
        cell.native()
        a.p.grid.native()
    start=monotonic()
    with a.p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=WORKERS) as pool:
        data=None
        if fresh:
            data=a.Data(inputs,ref)
            data.extra=catalog(data)
        def work(i):
            return record(info,base,i,data)
        out=[]
        for lo in range(0,n,WORKERS):
            group=list(pool.map(work,range(lo,min(lo+WORKERS,n))))
            out.extend(group)
            if fresh or len(out)==n:
                print('thin_pairs',len(out),n,round(monotonic()-start,2),
                      'sources',sum(len(r['ids']) for r in group),
                      'pairs',sum(r['pair'][0].sum() for r in group),
                      'optical',max(r['optical_error'] for r in group),flush=True)
    return ref,out,base


if __name__=='__main__':
    ref,rows,_=stage(False)
    checks=np.stack([v['checks'] for v in rows])
    print('assessed',checks[:,[0,2]].sum(axis=0),'errors',checks.max(axis=0),
          'pairs',sum(v['pair'][0] for v in rows),'identities',sum(len(v['ids']) for v in rows))
