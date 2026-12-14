"""Z35. Explicit half-samples, with complementary assignments and complete refits."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import thin_colors as c,member_projection as m,member_fit as f
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

p,k,a,sh,cell=c.p,c.k,c.a,c.sh,c.cell
D,B,F=c.DRAWS,c.CHUNK,len(m.FIELDS)
FEATURES=f.design('unit')
P=FEATURES.shape[-1]
NREP=D//B
NCH=3+3*B
BASE=p.op.BASE/'thin_draw'
BATCH=3
HEIGHT=22
I,J=np.triu_indices(P)


def make_patch(data,index):
    original=data.a.iloc[data.group[data.ref.blocks[index]]]
    patch=cell.prepare(data.inputs,original.ra.values,original.dec.values,original.chi.values,data.xy)
    return original,patch


def pixelbasis(patch,core,y):
    ny,nx=patch.flag.shape
    plane=np.ones((len(y),nx,3))
    plane[:,:,1]=(np.arange(nx)-(nx-1)*.5)/nx
    plane[:,:,2]=(y[:,None]-(ny-1)*.5)/ny
    weight=np.sqrt(np.cos(patch.dec0+y*cell.STEP))*cell.STEP
    return plane,np.broadcast_to(weight[:,None],core.shape)


def response(patch,tab,band,baseline,delta,z):
    """Uncentered raw operator, two normalized mean directions and 3 perturbations per mask."""
    mean_weight=a.m.R[tab.list_id.values]*tab.q.values
    ny,nx=patch.flag.shape
    buf=np.zeros((ny,nx+1,NCH))
    for low in range(0,len(tab),4500):
        sl=slice(low,min(len(tab),low+4500))
        ids=np.arange(sl.start,sl.stop)
        raw=baseline[sl,None]@a.al.Q.T
        mean=mean_weight[sl,None,None]*a.al.Q.T
        diff=delta[sl].reshape(len(ids),3*B,2)@a.al.Q.T
        coef=np.concatenate([raw,mean,diff],axis=1)/z
        val=a.disk_coeff(coef,band[sl,...,1])
        a.scatter(patch,ids,val,buf)
    w=a.finish(buf,patch.flag,[False]*NCH)
    np.testing.assert_allclose(w.sum(axis=(1,2)),0.,atol=5.e-11)
    return w


def remove_plane(moment,cross,same):
    """Residualize the signed templates at fixed nuisance basis, including singular patches."""
    pinv=np.linalg.pinv(moment[:3,:3],hermitian=True,rcond=1.e-12)
    u=cross[:,:,:3]
    prod=u@pinv
    diag=same-prod@u.transpose(0,2,1)
    joint=cross[:,:,3:]-prod@moment[:3,3:]
    return diag,joint


def maps(rows,sign,patch):
    loc=rows[:,:3]
    return [sh.Layer.make(np.column_stack([loc,label]),sh.RADII,sh.SHAPE[0],
             patch.flag.shape,patch.dec0) for label in [np.ones(len(rows)),sign]]


def project(patch,rows,core,w,sign,audit):
    """Training pixels are owned once. Held-out projections use the full aperture."""
    base,draws=maps(rows,sign,patch)
    ny,nx=patch.flag.shape
    q=3+P+F
    normal=np.zeros((q,q))
    cross=np.zeros((B,P,q))
    same=np.zeros((B,P,P))
    proj=np.zeros((NCH,1+B,P))
    sky=np.zeros((NCH,F))
    for j in range(0,ny,HEIGHT):
        h=min(HEIGHT,ny-j)
        sl=slice(j,j+h)
        valid=patch.flag[sl]>0
        keep=core[sl]&valid
        b=base.band(j,h)
        draw=draws.band(j,h).reshape(h,nx,sh.SHAPE[0],B,-1)
        u=w[:,sl].reshape(NCH,-1)
        proj[:,0]+=u@b.reshape(-1,P)
        sky+=u@np.where(valid[...,None],patch.values[sl],0.).reshape(-1,F)
        if np.any(keep):
            basis,amp=pixelbasis(patch,core[sl],np.arange(j,j+h))
            raw=np.column_stack([basis[keep],b[keep],patch.values[sl][keep]])
            factor=amp[keep,None]
            weighted=raw*factor
            normal+=weighted.T@weighted
        for d in range(B):
            v=np.ascontiguousarray(draw[:,:,:,d]).reshape(h,nx,P)
            proj[:,d+1]+=u@v.reshape(-1,P)
            if np.any(keep):
                signed=v[keep]*factor
                same[d]+=signed.T@signed
                cross[d]+=signed.T@weighted
            if audit:
                # Inclusive and complementary counts are both nonnegative even integers.
                sample=(np.arange(0,h,5)[:,None],np.arange(0,nx,71)[None])
                diff=b[sample]-abs(v[sample])
                if np.any(diff<0.) or np.any(diff%2.):
                    raise ArithmeticError('complementary counts')
        del draw,v
    diag,mix=remove_plane(normal,cross,same)
    return dict(proj=proj,sky=sky,diag=diag[:,I,J],mix=mix[:,:,:P],
                signal=mix[:,:,P:]),normal


def reference(z):
    idx=np.flatnonzero(FEATURES.sum(axis=1)>0.)
    if not np.array_equal(np.eye(sh.NCOL)[:,idx],FEATURES):
        raise ValueError('template order')
    cols=np.r_[np.arange(3),3+idx,np.arange(F)+3+sh.NCOL]
    return z['moment'][:,0][:,cols][:,:,cols]


def close(value,target,tol=5.e-10):
    np.testing.assert_allclose(value,target,rtol=2.e-10,atol=tol)
    return abs(value-target).max()


def group(data,i):
    ref=data.ref
    cat,draw,records,z,norm=data.extra
    rec=records[i]
    old,patch=make_patch(data,i)
    core=m.region(data.inputs[0],patch,ref.blocks[i])
    rows=cat.patch_rows(patch)
    sign=draw[rows[:,3].astype(int)]
    tab,anchors,elig,band,count=k.inputs(data,i,cat,rows,old,patch)
    select=elig[:,0]>0.
    tab,anchors,band=tab.iloc[np.flatnonzero(select)],anchors[select],band[select]
    np.testing.assert_array_equal(count[0],z['count'][i,0])
    if len(tab):
        optical=data.index.measure(tab.ra.values,tab.dec.values,tab.chi.values)
        basis=a.signed(optical,tab.list_id.values,ref.window)@k.BASIS
        raw=basis*tab.q.values[:,None]
        real=anchors[:,8]>=0.
        np.testing.assert_allclose(raw[real],anchors[real,9:],atol=1.e-9)
    else:
        raw=np.zeros((0,2))
    tot=ref.total[0]
    patch=cell.Patch(anchors[:,:2],anchors[:,5],patch.dec0,patch.flag,patch.values,patch.origin)
    change=c.fluctuations(anchors,rows,sign,raw)
    cross=change.sum(axis=0)
    identity=np.einsum('nd,nrq->drq',draw[rec['ids']],p.decode(rec)[:,0])
    checks=[close(cross[:,:2],identity,tol=5.e-8),
            close(raw.sum(axis=0),ref.optical[i,0]@k.BASIS,tol=5.e-8)]
    out=[]
    err=[]
    center=ref.center[0]@k.BASIS
    def baseline(proj,expected):
        u=proj[:3].copy()
        u[0]-=center@u[1:]
        return close(u,expected)
    for g in range(NREP):
        part=slice(B*g,B*(g+1))
        w=response(patch,tab,band,raw,change[:,part],tot)
        ans,normal=project(patch,rows,core,w,sign[:,part],g==0)
        err.append([close(normal,norm[i]),baseline(ans['proj'][:,0],z['proj'][i,:3]@FEATURES),
                    baseline(ans['sky'],z['direct'][i,0])])
        out.append(ans)
        del w
    values=stack(out)
    return dict(block=ref.blocks[i],t=cross/tot,checks=np.r_[checks,np.max(err,axis=0)],
           count=count[0],size=len(rows),**values)


def validate(z,blocks,base):
    if any(not np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('unusable mask batch')
    np.testing.assert_array_equal(z['block'],blocks)
    np.testing.assert_array_equal(z['count'],base)
    # Only the unthinned operator and means on unsplit fields repeat across batches.
    for fixed in [z['sky'][:,:,:3],z['proj'][:,:,:3,0]]:
        np.testing.assert_allclose(fixed,np.broadcast_to(fixed[:,:1],fixed.shape),atol=1.e-10)
    if z['checks'].max()>1.e-6:
        raise ArithmeticError('survey checks')


def collect(read_only=True):
    start=monotonic()
    ref,records,version=p.stage()
    other,z=m.collect()
    np.testing.assert_array_equal(ref.blocks,other.blocks)
    norm=reference(z)
    tag=signature(Path(__file__),Path(m.__file__),Path(f.__file__),c.stamp(),version,
                  BATCH,HEIGHT,FEATURES,norm,z['proj'])
    blocks=ref.blocks
    count=z['count'][:,0]
    data=None
    parts=[]
    with a.p.s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=BATCH) as pool:
        for j in range(0,len(blocks),BATCH):
            file=BASE/f'{j:04d}.npz'
            take=np.arange(j,min(j+BATCH,len(blocks)))
            def build():
                nonlocal data
                if read_only:
                    raise ValueError('run thin_draw first')
                if data is None:
                    a.p.s.verify()
                    a.p.grid.native()
                    cell.native()
                    c.native()
                    sh.native()
                    a.native()
                    data=a.Data(inputs,ref)
                    cat=p.catalog(data)
                    data.extra=cat,c.signs(len(cat.rows)),records,z,norm
                batch=stack(list(pool.map(lambda i: group(data,i),take)))
                validate(batch,blocks[take],count[take])
                print('thin_draw',take[-1]+1,len(blocks),round(monotonic()-start,2),
                      batch['checks'].max(axis=0),flush=True)
                return batch
            parts.append(cached(file,signature(tag,take),build))
    result={key:np.concatenate([v[key] for v in parts]) for key in parts[0]}
    validate(result,blocks,count)
    return ref,result


if __name__=='__main__':
    ref,z=collect(False)
    print('complement pairs',D,'errors',z['checks'].max(axis=0))
