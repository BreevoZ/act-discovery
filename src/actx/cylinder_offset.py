"""Z26e. Matched short ACT displacements for optical distance shape."""
from contextlib import nullcontext
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import cylinder_controls as m,square_offset as so
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

c,d,cx=m.c,m.d,m.cx
BASE=c.BASE/'short'
MODELS=['main','joint']
MASKS=['usual','strict','outside20','strict20']
FIELDS=so.eo.FIELDS+['any3']
LABELS=['center','symmetric','odd','quadratic']
OFFSET=so.sky.RA[:11]
IDX=[d.a.OBS.index((f,2.1)) for f in so.eo.FIELDS]


def angular(tree,tab,valid):
    i,j=np.nonzero(valid)
    pos=c.points((tab.ra.values[i]+OFFSET[j]/60.)%360.,tab.dec.values[i])
    dist=tree.query(pos,distance_upper_bound=2.*np.sin(10.*c.ARCMIN)+1.e-12)[0]
    clear=np.zeros_like(valid)
    flag=np.full(valid.shape,np.nan)
    clear[i,j]=dist>2.*np.sin(10.*c.ARCMIN)
    flag[i,j]=(dist<2.*np.sin(1.5*c.ARCMIN))
    return flag,clear


def paired(mask,fields):
    if (mask.ndim!=2 or mask.shape[1]!=11 or fields.shape[:2]!=mask.shape
        or mask.dtype!=np.bool_ or not np.isfinite(fields[mask]).all()):
        raise ValueError('paired apertures')
    take,ok=so.eo.select(np.pad(mask,((0,0),(0,22))),'near')
    if not take.any():
        return take,np.zeros((0,4,fields.shape[2])),0
    ok=ok[take]
    x=fields[take]
    w=ok/ok.sum(axis=1)[:,None]
    poly=so.eo.interpolate(ok,so.eo.AMOUNTS[:5])
    west=np.where(ok[:,:,None],x[:,1::2],0.)
    east=np.where(ok[:,:,None],x[:,2::2],0.)
    mean=.5*(west+east)
    def avg(v,q):
        return np.einsum('ij,ijk->ik',v,q)
    selected=np.stack([x[:,0],avg(w,mean),avg(w,.5*(east-west)),avg(poly,mean)],axis=1)
    if not np.isfinite(selected).all():
        raise ArithmeticError('incomplete selection')
    return take,selected,int(ok.sum())


def region(tab,t,x,plate,center,valid,strict,tree):
    cube=plate[:,:11,1].astype(float)
    if not np.array_equal(np.isfinite(cube),np.broadcast_to(valid[:,:,None],cube.shape)):
        raise ValueError('map coverage')
    np.testing.assert_array_equal(strict[:,0],tab.strict.values)
    np.testing.assert_allclose(cube[:,0],center[:,:4],atol=5.e-9,rtol=7.e-8)
    hit,clear=angular(tree,tab,valid)
    np.testing.assert_equal(hit[:,0],center[:,-1])
    fields=np.concatenate([cube,hit[:,:,None]],axis=2)
    fields[:,0]=center
    n=np.zeros((len(MASKS),2,2),int)
    den=np.zeros((len(MASKS),2,len(MODELS),4))
    num=np.zeros(den.shape+(4,len(FIELDS)))
    rank=np.zeros(den.shape[:-1],int)
    for j,mask in enumerate([valid,strict,clear,clear&strict]):
        use,out,npair=paired(mask,fields)
        for k,sel in enumerate([mask[:,0],use]):
            if sel.sum()<c.MIN:
                continue
            n[j,k]=sel.sum(),npair*k
            y=out if k else center[sel,None,:]
            for h,model in enumerate(MODELS):
                r,den[j,k,h],rank[j,k,h]=m.projection(tab.iloc[sel],t[sel],x[sel],model)
                num[j,k,h,:,:y.shape[1]]=(r.T@y.reshape(len(y),-1)).reshape(4,y.shape[1],-1)
    return dict(block=tab.block.iloc[0],n=n,rank=rank,den=den,num=num,valid=valid.sum(),
                clear=clear.sum(),err=abs(cube[:,0]-center[:,:4]).max(axis=0))


def key(tag,cat,idx,t,x,center):
    for values,expected in [(OFFSET,np.r_[0,so.eo.RA[:10]]),(so.sp.FIELDS,['B','Y','T','C']),
                             (so.sp.R,[1.5,2.1]),(FIELDS,['B','y4','T','cib4','any3'])]:
        np.testing.assert_array_equal(values,expected)
    return signature(Path(__file__),*[Path(v.__file__) for v in (m,cx,d,so.eo,so.ss,so.shift_stream,
                     so.ilc_cov,so.sp,so.sky,d.pv)],c.key(tag),d.m.v.key(tag),cat.xy,idx,t,x,center,
                     so.sky.filename(tag),so.sp.path(tag) if tag=='lrg' else 'stream')


def collect(tag):
    if tag not in cx.TAGS:
        raise ValueError('available shift data')
    start=monotonic()
    full,idx,tab,t,block=d.populations(tag)
    cat=d.cp.Catalogs.read()
    tree=cKDTree(cat.xy)
    x=c.evaluate(t)
    hit,_,_=d.catalog_sky(tab,cat)
    center=np.column_stack([d.m.plate(tag,full)[np.ix_(idx,IDX)],hit[:,0]])
    digest=key(tag,cat,idx,t,x,center)
    paths=[BASE/tag/f'{b}.npz' for b in block]
    pending=any(not path.exists() for path in paths)
    stream=pending and tag=='cmass'
    if pending:
        by=tab.groupby('block').indices
        foot,mask=so.sky.load(tag,full)
        foot=foot[idx,:11]
        mask=mask[idx,:11]
        valid=(foot>0)&(mask>0)
        strict=valid&(mask==2)
        if stream:
            so.ss.verify_sky()
        else:
            plate=so.sp.apertures('lrg',full)
    rows=[]
    with (so.ilc_cov.strips() if stream else nullcontext()) as maps:
        def one(i):
            b=block[i]
            def compute():
                k=by[b]
                a=tab.iloc[k]
                u=valid[k]
                if stream:
                    cube=so.shift_stream.block_plate(*maps[:3],a,np.pad(u,((0,0),(0,22))),4)
                else:
                    cube=plate[idx[k],:11]
                return region(a,t[k],x[k],cube,center[k],u,strict[k],tree)
            return cached(paths[i],signature(digest,int(b)),compute)
        with ThreadPoolExecutor(max_workers=1 if stream else 3) as pool:
            for i,row in enumerate(pool.map(one,range(len(block)))):
                rows.append(row)
                if pending and (i+1)%20==0:
                    print(tag,i+1,len(block),round(monotonic()-start,1),flush=True)
    z=stack(rows)
    np.testing.assert_array_equal(z['block'],block)
    n=z['n'][...,0]
    if (not all(np.isfinite(u).all() for u in z.values()) or (n[:,:,1]>n[:,:,0]).any()
        or z['n'][:,0,0,0].sum()!=len(tab) or (z['clear']>z['valid']).any()
        or np.any(z['rank']+3*(n[...,None]>0)>n[...,None])
        or np.any(z['n'][:,:,1,1]<2*n[:,:,1]) or np.any(z['den'][n==0]!=0.)
        or np.any(z['den'][n>0]<=0.) or np.any(z['num'][:,2:,:,:,:,:,-1]!=0.)):
        raise ArithmeticError('sky or mask summary')
    print(tag,'sightlines',z['valid'].sum(),z['err'].max(axis=0),round(monotonic()-start,1),flush=True)
    return z


if __name__=='__main__':
    for sample in cx.TAGS:
        collect(sample)
