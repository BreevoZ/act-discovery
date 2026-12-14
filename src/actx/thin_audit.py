"""Z35c. Integrate the fixed-fit mask changes as quadratic forms in source signs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import thin_mc as mc,thin_mean as m
from .compact import signature,write_csv
from .pair_reference import cached
from .shell_data import stack

d,t,a=mc.d,mc.t,mc.a
c,k,p,op=d.c,d.k,d.p,d.p.op
survey=k.a
cell=k.cell
OLD=4
SEED=139754
NEW=40
WIDTH=11
N=OLD+NEW
OPS=2*WIDTH+2
BATCH=3
BASE=op.BASE/'thin_audit'


def scatter(patch,tab,band,delta,z):
    """Two families of signed optical weights and two real-independent mean directions."""
    ny,nx=patch.flag.shape
    buf=np.zeros((ny,nx+1,OPS))
    for start in range(0,len(tab),4096):
        idx=np.arange(start,min(start+4096,len(tab)))
        q=tab.iloc[idx]
        raw=(delta[idx].reshape(len(idx),WIDTH*2,2)@k.al.Q.T)/z
        w=q.q.values*survey.m.R[q.list_id.values]
        mean=w[:,None,None]*k.al.Q.T/z
        val=survey.disk_coeff(np.concatenate([raw,mean],axis=1),band[idx,...,1])
        survey.scatter(patch,idx,val,buf)
    wt=survey.finish(buf,patch.flag,[False]*OPS)
    np.testing.assert_allclose(wt.sum(axis=(1,2)),0.,atol=2.e-11)
    return wt


def reduce(rows,val,sign):
    """Use the transpose of the individual-source map, without rendering a sign image."""
    if val.shape!=(len(rows),m.R,OPS) or sign.shape!=(len(rows),WIDTH):
        raise ValueError('aperture dimensions')
    l=np.zeros((WIDTH,m.G,m.R))
    q=np.zeros_like(l)
    j=np.zeros((WIDTH,2,m.G,m.R))
    base=np.zeros((2,m.G,m.R))
    for group in range(m.G):
        use=np.flatnonzero(rows[:,2]==group)
        v=val[use]
        s=sign[use]
        # Channel order is linear, quadratic for each draw, then Q mean directions.
        l[:,group]=np.einsum('nrk,nk->kr',v[:,:,:-2:2],s)
        q[:,group]=v[:,:,1:-2:2].sum(axis=0).T
        j[:,:,group]=np.einsum('nrh,nk->khr',v[:,:,-2:],s)
        base[:,group]=v[:,:,-2:].sum(axis=0).T
    return np.stack([l,q],axis=1).reshape(WIDTH,2,-1),j.reshape(WIDTH,2,-1),base.reshape(2,-1)


def region(data,i):
    cat,draw,z=data.extra
    original,patch=d.make_patch(data,i)
    rows=cat.patch_rows(patch)
    s=draw[rows[:,3].astype(int)]
    tab,anchors,elig,band,count=k.inputs(data,i,cat,rows,original,patch)
    main=elig[:,0]>0.
    tab,anchors,band=tab.iloc[np.flatnonzero(main)],anchors[main],band[main]
    np.testing.assert_array_equal(count[0],z['count'][i,0])
    subset=cell.Patch(anchors[:,:2],anchors[:,5],patch.dec0,patch.flag,patch.values,patch.origin)
    # The baseline optical values of random anchors drop out of the linear term.
    change=c.fluctuations(anchors,rows,s,anchors[:,9:])
    delta=np.stack([change[:,:,0]+change[:,:,1],change[:,:,2]],axis=2)
    del change
    tot=data.ref.total[0]
    u,h,error=[],[],[]
    for start in range(0,N,WIDTH):
        sl=slice(start,start+WIDTH)
        w=scatter(subset,tab,band,delta[:,sl],tot)
        val=k.sky_sum(patch,rows,w.transpose(1,2,0))
        proj,j,mean=reduce(rows,val,s[:,sl])
        error.append(d.close(mean,z['proj'][i,1:3]@d.FEATURES))
        u.append(proj)
        h.append(j)
        del w,val
    return dict(block=data.ref.blocks[i],raw=np.concatenate(u),sky=np.concatenate(h),
                optical=delta.sum(axis=0)/tot,error=max(error))


def collect(read_only=True):
    start=monotonic()
    original,z=d.m.collect()
    ref=survey.design(survey.p.collect(read_only=True),p.CASES)
    blocks=ref.blocks
    np.testing.assert_array_equal(blocks,original.blocks)
    tag=signature(Path(__file__),Path(d.__file__),Path(mc.__file__),c.stamp(),survey.version(ref,'signs'),
                  OLD,NEW,WIDTH,SEED,BATCH,z['proj'])
    data=None
    parts=[]
    with survey.p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for low in range(0,len(blocks),BATCH):
            file=BASE/f'{low:04d}.npz'
            idx=np.arange(low,min(len(blocks),low+BATCH))
            def build():
                nonlocal data
                if read_only:
                    raise ValueError('run thin_audit first')
                if data is None:
                    survey.p.s.verify()
                    survey.p.grid.native()
                    cell.native()
                    survey.native()
                    k.native()
                    c.native()
                    data=survey.Data(inputs,ref)
                    cat=p.catalog(data)
                    n=len(cat.rows)
                    signs=np.column_stack([c.signs(n)[:,:OLD],c.signs(n,NEW,SEED)])
                    data.extra=cat,signs,z
                batch=stack(list(pool.map(lambda i: region(data,i),idx)))
                if any(not np.isfinite(v).all() for v in batch.values()):
                    raise ArithmeticError('bad projection')
                print('thin_audit',idx[-1]+1,len(blocks),round(monotonic()-start,2),
                      batch['error'].max(),flush=True)
                return batch
            parts.append(cached(file,signature(tag,idx),build))
    values={k:np.concatenate([row[k] for row in parts]) for k in parts[0]}
    np.testing.assert_array_equal(values['block'],blocks)
    return ref,values


def centered(values,base):
    eff=values['optical'].sum(axis=0)
    ret=values['raw'].copy()
    ret[:,:,0]-=np.einsum('gdkp,dk->gdp',values['sky'],eff[:,0])
    ret[:,:,1]-=np.einsum('gkp,dk->gdp',base,eff[:,1])
    return ret


def verify(ref,raw):
    old,draw=d.collect()
    np.testing.assert_array_equal(ref.blocks,old.blocks)
    center=ref.center[0]@k.BASIS
    for j in range(OLD):
        x,y,_,_=mc.direction(draw,center,j)
        left=d.close(raw[:,j,0],y[:,1]+y[:,2],tol=2.e-11)
        right=d.close(raw[:,j,1],x[:,3],tol=2.e-11)
        yield dict(draw=j,linear_error=left,quadratic_error=right)


if __name__=='__main__':
    ref,z=collect(False)
    _,base=d.m.collect()
    raw=centered(z,base['proj'][:,1:3]@d.FEATURES)
    print('maximum mean discrepancy',z['error'].max(),list(verify(ref,raw)))
